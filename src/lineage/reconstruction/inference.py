"""Bounded linked autosomal inference and projection of supported calls."""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from decimal import Context, Decimal, localcontext
from math import isqrt, log
from numbers import Real
from operator import le, lt
from types import MappingProxyType
from typing import Literal, TypeAlias

import numpy as np
import numpy.typing as npt

from lineage.reconstruction._validation import _integer
from lineage.reconstruction.constraints import (
    _block_size,
    _check_evidence,
    _check_raw_kinds,
    _forced_result_bytes,
    _has_observations,
    _raw_calls,
)
from lineage.reconstruction.encoding import (
    _CARRIES,
    _ESTIMATED,
    _TWO_ANY,
    _Calls,
    _dosage,
    _pair,
)
from lineage.reconstruction.mendel import _unordered
from lineage.reconstruction.model import (
    _Codes,
    _Contraction,
    _contraction,
    _Floats,
    _Indices,
    _Inheritance,
    _inheritance,
    _log_rates,
    _observation_factors,
    _Pair,
    _rates,
    _Weights,
)
from lineage.reconstruction.pedigree import Pedigree
from lineage.reconstruction.units import Unit, _check_autosomal_region
from lineage.types import Loci, _readonly

FactSide: TypeAlias = Literal[0, 1, 2, "has0", "has1"] | None
CoupleFact: TypeAlias = tuple[FactSide, FactSide]
_Bools: TypeAlias = npt.NDArray[np.bool_]
_Masks: TypeAlias = npt.NDArray[np.uint32]
_Query: TypeAlias = tuple[tuple[str, str], tuple[CoupleFact, ...]]
_Target: TypeAlias = tuple[int, ...]
_PlanKey: TypeAlias = tuple[tuple[_Pair, ...], _Target]

_FACT_SIDES: tuple[FactSide, ...] = (None, 0, 1, 2, "has0", "has1")
_FACTS: dict[CoupleFact, CoupleFact] = {
    (left, right): (left, right) for left in _FACT_SIDES for right in _FACT_SIDES
}

# Each query retains two immutable arrays, a result object and mapping entries.
_QUERY_BYTES = 1536
# Two observed classes within this absolute support difference are tied.
_ALLELE_TIE_TOLERANCE = 1e-11


class InferenceResourceLimit(MemoryError):
    """The unit exceeds its inference byte budget or an allocation failed."""


class ZeroLikelihood(ValueError):
    """No linked inheritance path explains the chromosome's observations."""


@dataclass(frozen=True, eq=False, slots=True)
class CouplePosteriorBlock:
    """Joint probabilities for one named couple over a block.

    Attributes
    ----------
    dosage : ndarray of float64, shape (loci, 6)
        Probabilities for sorted class-1 copy counts ``(0,0), (0,1), (0,2),
        (1,1), (1,2), (2,2)``.
    supported : ndarray of float64, shape (loci, facts)
        Joint probabilities of each requested fact and its transmission
        support, in request order. Both arrays are NaN at skipped loci.
    """

    dosage: _Floats
    supported: _Floats


@dataclass(frozen=True, eq=False, slots=True)
class PosteriorBlock:
    """Aligned autosomal posterior and support rows for one unit block.

    Attributes
    ----------
    start : int
        First index in the chromosome axis.
    people : tuple of str
        Named members in unit order.
    classes : ndarray of int8, shape (loci, 2)
        Observed base codes in ascending order, with -1 for an unseen second
        class or -2 in both columns at skipped loci.
    genotype : ndarray of float64, shape (people, loci, 3)
        Marginal probabilities for 0, 1 or 2 copies of the second class.
    modeled : ndarray of bool, shape (loci,)
        True where one or two bases were observed. Probability rows are NaN
        elsewhere.
    supported_genotype : ndarray of float64, shape (people, loci, 3)
        Mass for each dosage with both copies supported by descent.
    supported_allele : ndarray of float64, shape (people, loci, 2)
        Mass for at least one supported copy of each class. Support masses
        are joint with the allele or genotype and need not sum to one.
    couples : Mapping of tuple of str to CouplePosteriorBlock
        Requested joint projections in request order.
    """

    start: int
    people: tuple[str, ...]
    classes: _Codes
    genotype: _Floats
    modeled: _Bools
    supported_genotype: _Floats
    supported_allele: _Floats
    couples: Mapping[tuple[str, str], CouplePosteriorBlock]
    _loci: Loci | None = field(default=None, repr=False, init=False)
    _locus_count: int | None = field(default=None, repr=False, init=False)
    _evidence: Mapping[str, _Calls] | None = field(default=None, repr=False, init=False)


@dataclass(frozen=True, eq=False, slots=True)
class CallBlock:
    """Projected calls in the posterior block's person and locus order.

    Attributes
    ----------
    allowed : ndarray of uint32, shape (people, loci)
        Unordered genotype masks.
    kinds : ndarray of uint8, shape (people, loci)
        Genotype kinds, including observed and estimated.
    likely_error : ndarray of bool, shape (people, loci)
        Warnings based on the posterior probability of the raw observation.
    """

    allowed: _Masks
    kinds: npt.NDArray[np.uint8]
    likely_error: _Bools


def _probability(
    value: object, label: str, low: float, high: float, *, lower_closed: bool
) -> float:
    if isinstance(value, (bool, np.bool_, np.timedelta64)) or not isinstance(
        value, Real
    ):
        raise TypeError(f"{label} must be a real number")
    in_range = (
        le(low, value) and lt(value, high)
        if lower_closed
        else lt(low, value) and le(value, high)
    )
    if in_range:
        narrowed = float(value)
        if lower_closed:
            if narrowed < high and (narrowed != 0 or value == 0):
                return narrowed
        elif narrowed > low:
            return narrowed
    raise ValueError(f"{label} is outside its allowed range")


def _side(value: object) -> bool:
    return (
        value is None
        or (isinstance(value, str) and value in ("has0", "has1"))
        or (
            isinstance(value, (int, np.integer))
            and not isinstance(value, (bool, np.bool_, np.timedelta64))
            and int(value) in (0, 1, 2)
        )
    )


def _fact_sequence(value: object) -> bool:
    return isinstance(value, Sequence) and not isinstance(value, (str, bytes))


def _query_columns(
    requests: Mapping[tuple[str, str], Sequence[CoupleFact]],
    named: Mapping[str, int],
    budget: int,
) -> int:
    """Check query cost and content without copying the requested facts."""
    items = requests.items() if isinstance(requests, Mapping) else None
    if items is None:
        raise ValueError("couples must map name pairs to fact sequences")
    try:
        pairs = len(requests)
    except OverflowError as exc:
        raise _resource(budget) from exc
    if _query_bytes(pairs, 6 * pairs) > budget:
        raise _resource(budget)
    columns = 0
    for pair, facts in items:
        if (
            not isinstance(pair, tuple)
            or len(pair) != 2
            or any(not isinstance(name, str) or name not in named for name in pair)
            or pair[0] == pair[1]
        ):
            raise ValueError(f"Invalid unit couple {pair!r}")
        if not _fact_sequence(facts):
            raise ValueError("Couple facts must be a sequence of pairs")
        try:
            columns += 6 + len(facts)
        except OverflowError as exc:
            raise _resource(budget) from exc
        if _query_bytes(pairs, columns) > budget:
            raise _resource(budget)
        if any(
            not isinstance(fact, tuple) or len(fact) != 2 or not all(map(_side, fact))
            for fact in facts
        ):
            raise ValueError("Invalid couple fact")
    return columns


def _query_bytes(pairs: int, columns: int) -> int:
    """Reserve fixed per-query allocations and the snapshot's fact references."""
    return _QUERY_BYTES * pairs + 8 * max(0, columns - 6 * pairs)


def _resource(budget: int) -> InferenceResourceLimit:
    return InferenceResourceLimit(
        f"max_bytes={budget} cannot fit inference result and solver workspace"
    )


@dataclass(frozen=True, slots=True)
class _Workspace:
    block: int
    cache: int
    factors: int


def _preflight(
    unit: Unit,
    loci: int,
    named: int,
    tested: int,
    query_columns: int,
    queries: int,
    observed: bool,
    budget: int,
    *,
    track_certainty: bool,
) -> _Workspace:
    nodes = len(unit.people)
    states = unit.states if observed else 1
    if states > np.iinfo(np.intp).max:
        raise _resource(budget)
    # The forced pass may retain a flag per trio, with copies at publication.
    forced = _forced_result_bytes(unit, loci, include_trios=observed)
    if observed:
        _block_size(nodes, loci, budget, result_bytes=2 * forced)

    columns = named * 8 + query_columns
    block = max(1, isqrt(loci))
    # Allow the retained forced result, four chromosome arrays for map analysis,
    # pattern encoding, copies of block outputs and one projected call block.
    fixed = (
        forced + 32 * loci + 65536 + 1024 * nodes + _query_bytes(queries, query_columns)
    )
    replay = block * (32 * (columns + 1) + 64 * (nodes + tested + 1))
    if observed:
        # Each topology owns tuple keys, observation pairs and state-index arrays.
        topology = (256 + 80 * tested) * (1 + named + queries)
        topology_build = 128 + 32 * tested
        fixed += states * (64 * nodes + topology + topology_build)
        checkpoints = (loci + block - 1) // block
        # Checkpoints, forward replay, emissions loaded for the block, and a
        # batch of temporary table rows that may coexist with cached copies.
        replay += states * 8 * (checkpoints + 4 * block + 33 * (columns + 2))
    if observed and track_certainty:
        # Viability rows and a single pattern table with its certainty mask.
        replay += states * (10 * (columns + 2) + 3 * block)
    remaining = budget - fixed - replay
    if remaining < 16384:
        raise _resource(budget)
    return _Workspace(block, remaining * 3 // 4, remaining // 4)


def _patterns(
    span: slice, calls: tuple[_Calls, ...]
) -> tuple[_Codes, _Bools, _Codes, _Indices]:
    """Encode unordered observed class patterns and scatter indices for a block."""
    n = span.stop - span.start
    doses = np.empty((len(calls), 4, n), dtype=np.int8)
    for i, call in enumerate(calls):
        doses[i] = _dosage(call.allowed[span])
    seen = (doses > 0).any(axis=0)
    count = seen.sum(axis=0)
    modeled = (count > 0) & (count <= 2)
    first = seen.argmax(axis=0)
    second = 3 - seen[::-1].argmax(axis=0)
    classes = np.stack((first, np.where(count == 2, second, -1)), axis=1).astype(
        np.int8
    )
    classes[~modeled] = -2
    a = np.take_along_axis(doses, first[None, None, :], axis=1)[:, 0]
    b = np.take_along_axis(doses, second[None, None, :], axis=1)[:, 0]
    b[:, count != 2] = 0
    codes = np.where(a + b == 2, 1 + b, np.where(a > 0, 4, np.where(b > 0, 5, 0)))
    codes[:, ~modeled] = 0
    unique, inverse = np.unique(codes.T, return_inverse=True, axis=0)
    return classes, modeled, unique, inverse.reshape(-1)


@dataclass(frozen=True, slots=True)
class _Group:
    """States with a common local factor graph and ordered target copies."""

    observed: tuple[_Pair, ...]
    target: _Target
    states: _Indices


def _groups(
    identities: _Indices, observed: tuple[int, ...], targets: tuple[int, ...]
) -> tuple[_Group, ...]:
    """Group isomorphic graphs by renumbering identities in factor order."""
    rows = identities[:, observed + targets].reshape(len(identities), -1)
    groups: dict[_Target, list[int]] = {}
    for state, row in enumerate(rows.tolist()):
        labels: dict[int, int] = {}
        key = tuple(labels.setdefault(value, len(labels)) for value in row)
        groups.setdefault(key, []).append(state)
    count = 2 * len(observed)
    return tuple(
        _Group(
            tuple(zip(key[:count:2], key[1:count:2], strict=True)),
            key[count:],
            np.asarray(states, dtype=np.intp),
        )
        for key, states in groups.items()
    )


def _fact_mask(
    side: FactSide, a: _Indices, b: _Indices, sa: _Bools, sb: _Bools
) -> _Bools:
    if side is None:
        return np.ones((len(sa), a.shape[1]), dtype=np.bool_)
    if side == "has0":
        return np.asarray(((a == 0) & sa) | ((b == 0) & sb), dtype=np.bool_)
    if side == "has1":
        return np.asarray(((a == 1) & sa) | ((b == 1) & sb), dtype=np.bool_)
    return np.asarray((a + b == side) & sa & sb, dtype=np.bool_)


def _retained(target: _Target) -> tuple[_Target, _Target]:
    keep = tuple(sorted(set(target)))
    return keep, tuple(keep.index(copy) for copy in target)


def _projection(
    target: _Target, identities: int, facts: tuple[CoupleFact, ...]
) -> _Floats:
    """Build indicators over the retained assignments and support subsets."""
    size = 1 << identities
    subsets = np.arange(size)[:, None]
    # Assignment axes are in C order, with the first identity varying slowest.
    bits = tuple(1 << identity for identity in target)
    class_bits = tuple(1 << (identities - 1 - identity) for identity in target)
    copies = [(subsets.T & bit > 0).astype(np.intp) for bit in class_bits]
    supported = [subsets & bit > 0 for bit in bits]
    a, b = copies[:2]
    sa, sb = supported[:2]
    dose = a + b
    if len(target) == 2:
        return (
            np.stack(
                [
                    *(np.broadcast_to(dose == d, (size, size)) for d in range(3)),
                    *((dose == d) & sa & sb for d in range(3)),
                    *(_fact_mask(side, a, b, sa, sb) for side in ("has0", "has1")),
                ],
                axis=-1,
            )
            .reshape(size * size, 8)
            .astype(np.float64)
        )
    c, d = copies[2:]
    sc, sd = supported[2:]
    low, high = np.minimum(dose, c + d), np.maximum(dose, c + d)
    return (
        np.stack(
            [
                *(
                    np.broadcast_to((low == x) & (high == y), (size, size))
                    for x in range(3)
                    for y in range(x, 3)
                ),
                *(
                    (_fact_mask(x, a, b, sa, sb) & _fact_mask(y, c, d, sc, sd))
                    | (_fact_mask(y, a, b, sa, sb) & _fact_mask(x, c, d, sc, sd))
                    for x, y in facts
                ),
            ],
            axis=-1,
        )
        .reshape(size * size, 6 + len(facts))
        .astype(np.float64)
    )


@dataclass(slots=True)
class _PlanStorage:
    """Optional plan and indicator storage drawn from the table-cache budget."""

    remaining: int
    plans: dict[_PlanKey, _Contraction] = field(default_factory=dict)

    def reserve(self, size: int) -> bool:
        if size > self.remaining:
            return False
        self.remaining -= size
        return True


@dataclass(slots=True)
class _Kernel:
    """A grouped observation or target projection."""

    groups: tuple[_Group, ...]
    facts: tuple[CoupleFact, ...]
    width: int
    track_certainty: bool = False

    plans: Mapping[_PlanKey, _Contraction] = field(default_factory=dict, init=False)
    indicators: dict[_Target, _Floats | _Indices] = field(
        default_factory=dict, init=False
    )

    def prepare(
        self, storage: _PlanStorage, factor_bytes: int, *, wide: bool, budget: int
    ) -> None:
        """Check intermediate sizes and retain plans and shared indicators that fit."""
        self.plans = storage.plans
        for group in self.groups:
            keep, relative = _retained(group.target)
            key = (group.observed, keep)
            plan = self.plans.get(key)
            if plan is None:
                plan = _contraction(*key)
                # Include the key and space for the dictionary entry.
                if storage.reserve(plan.storage_bytes() + 160):
                    storage.plans[key] = plan
            if _factor_bytes(plan, self.width, wide) > factor_bytes:
                raise _resource(budget)
            indicator_bytes = (1 << (2 * len(keep))) * self.width * 8 + 384
            if (
                relative
                and relative not in self.indicators
                and storage.reserve(indicator_bytes)
            ):
                self.indicators[relative] = self._indicator(relative, len(keep), wide)

    def _indicator(
        self, relative: _Target, identities: int, wide: bool
    ) -> _Floats | _Indices:
        indicator = _projection(relative, identities, self.facts)
        return indicator.astype(np.intp) if wide else indicator

    def evaluate(
        self,
        patterns: _Codes,
        like: _Weights,
        correct: _Weights,
        logarithmic: bool,
        factor_bytes: int,
        out: _Floats,
    ) -> None:
        for group in self.groups:
            keep, relative = _retained(group.target)
            plan = self.plans.get((group.observed, keep))
            if plan is None:
                plan = _contraction(group.observed, keep)
            size = 1 << len(keep)
            step = max(
                1, factor_bytes // _factor_bytes(plan, self.width, like.dtype == object)
            )
            projection = self.indicators.get(relative)
            if relative and projection is None:
                projection = self._indicator(relative, len(keep), like.dtype == object)
            for start in range(0, len(patterns), step):
                span = slice(start, start + step)
                rows = patterns[span]
                joint = plan.evaluate(rows, like, correct)
                if projection is None:
                    result = joint.reshape(-1, 1)
                    if logarithmic:
                        result = _log_likelihood(result)
                else:
                    # Exclusion weights give support contained in each complement.
                    # Subtract proper-subset masses to recover exact support sets.
                    mass = joint[:, ::-1].reshape(len(rows), size, size).copy()
                    for bit in range(len(keep)):
                        pairs = mass.reshape(len(rows), -1, 2, 1 << bit, size)
                        pairs[:, :, 1] -= pairs[:, :, 0]
                    np.maximum(mass, 0, out=mass)
                    result = mass.reshape(len(rows), -1) @ projection
                    marginal = joint[:, 0].reshape(len(rows), size).sum(axis=1)
                    positive = marginal > 0
                    result[positive] /= marginal[positive, None]
                    if self.track_certainty:
                        # Support is monotone in its subset. A false indicator
                        # at a positive subset sum witnesses a failing outcome.
                        subset_possible = joint[:, ::-1].reshape(len(rows), -1) > 0
                        certain = ~(subset_possible @ (projection[:, 3:] == 0))
                        # Keep the proof in the sign so the cached table needs
                        # no additional state-by-fact array.
                        result[:, 3:] *= np.where(certain, -1, 1)
                out[span, group.states, :] = result[:, None, :]


def _log_likelihood(values: _Weights) -> _Floats:
    if values.dtype == object:
        return np.array(
            [float(value.ln()) if value else -np.inf for value in values.ravel()]
        ).reshape(values.shape)
    result = np.full(values.shape, -np.inf)
    np.log(values, out=result, where=values > 0)
    return result


def _factor_bytes(plan: _Contraction, columns: int, wide: bool) -> int:
    # Covers active factors, a product pair, observation buffers and subset projection.
    size = 1 << len(plan.keep)
    item = 128 if wide else 8
    return size * (
        (len(plan.observed) + 8) * (item << max(2, plan.width))
        + 4 * item * size * columns
    )


class _Tables:
    """Retain bounded emission/projection tables keyed by observed class codes."""

    def __init__(
        self,
        kernels: tuple[_Kernel, ...],
        states: int,
        budget: int,
        factors: int,
        error: float | Decimal,
        logarithmic: bool = False,
        normalize: bool = False,
    ) -> None:
        self.logarithmic = logarithmic
        self.kernels = kernels
        self.states = states
        self.columns = sum(kernel.width for kernel in kernels)
        self.width = self.columns + int(normalize)
        self.row_bytes = 8 * states * self.width + 256
        self.capacity = max(0, budget // self.row_bytes)
        self.factors = factors
        with localcontext(Context(prec=34)):
            self.like, self.correct = _observation_factors(error)
        self.rows: OrderedDict[bytes, _Floats] = OrderedDict()

    def load(self, patterns: _Codes) -> list[_Floats]:
        """Return one table row per pattern, computing cache misses in batches."""
        keys = [row.tobytes() for row in patterns]
        miss = [i for i, key in enumerate(keys) if key not in self.rows]
        current: dict[bytes, _Floats] = {}
        for key in keys:
            if key in self.rows:
                current[key] = self.rows[key]
                self.rows.move_to_end(key)
        for start in range(0, len(miss), 32):
            indices = miss[start : start + 32]
            out = np.empty((len(indices), self.states, self.width))
            out[:, :, self.columns :] = 1.0
            rows = patterns[indices]
            column = 0
            for kernel in self.kernels:
                with localcontext(Context(prec=34)):
                    kernel.evaluate(
                        rows,
                        self.like,
                        self.correct,
                        self.logarithmic,
                        self.factors,
                        out[:, :, column : column + kernel.width],
                    )
                column += kernel.width
            for key, row in zip((keys[i] for i in indices), out, strict=True):
                owned = row.copy()
                current[key] = owned
                self.rows[key] = owned
                if len(self.rows) > self.capacity:
                    self.rows.popitem(last=False)
        return [current[key] for key in keys]


def _normalized(values: _Floats, *, logarithmic: bool) -> None:
    scale = float(values.max(axis=0) if logarithmic else values.sum())
    if not np.isfinite(scale) or (not logarithmic and scale <= 0):
        raise ZeroLikelihood("zero_likelihood")
    if logarithmic:
        values -= scale
        values -= log(float(np.exp(values).sum()))
    else:
        values /= scale


def _update(values: _Floats, likelihood: _Floats, *, logarithmic: bool) -> None:
    if logarithmic:
        values += likelihood
    else:
        values *= likelihood
    _normalized(values, logarithmic=logarithmic)


def _precision(
    unit: Unit,
    cm: _Floats,
    rates: _Floats,
    observations: int,
    error: float,
) -> tuple[float | Decimal, bool]:
    """Choose arithmetic that retains nonzero paths at the model's smallest weights."""
    log_two = log(2)
    trios = len(unit.people) - len(unit.founders)
    minimum = log(error) - log_two if error else -log_two
    emission_bound = observations * minimum - 2 * len(unit.founders) * log_two
    if emission_bound < -500:
        return Decimal.from_float(error), True
    if unit.states == 1:
        return error, False
    if ((rates[1:] == 0) & (cm[1:] > cm[:-1])).any():
        return error, True
    changes = np.flatnonzero(rates)
    gap = int(np.diff(changes, prepend=0, append=len(rates)).max(initial=1))
    transition_bound = -log(unit.states)
    if len(changes):
        transition_bound = 2 * trios * log(float(rates[changes].min(axis=0)))
    return error, 2 * transition_bound + emission_bound * (gap + 1) < -650


def _checkpoints(
    model: _Inheritance,
    calls: tuple[_Calls, ...],
    rates: _Floats,
    block: int,
    emissions: _Tables,
) -> _Floats:
    """Save the probability entering each block after validating all loci."""
    states = len(model.work)
    incoming = np.empty(((len(rates) + block - 1) // block, states))
    logarithmic = emissions.logarithmic
    forward = np.full(states, -log(states) if logarithmic else 1 / states)
    for k, start in enumerate(range(0, len(rates), block)):
        stop = min(start + block, len(rates))
        incoming[k] = forward
        _, _, patterns, index = _patterns(slice(start, stop), calls)
        likelihood = emissions.load(patterns)
        for rate, row in zip(rates[start:stop], index, strict=True):
            model.advance(forward, rate, logarithmic=logarithmic)
            if patterns[row].any():
                _update(forward, likelihood[row][:, 0], logarithmic=logarithmic)
    return incoming


def _state_weights(
    model: _Inheritance,
    incoming: _Floats,
    backward: _Floats,
    rates: _Floats,
    emissions: list[_Floats],
    index: _Indices,
    *,
    logarithmic: bool,
    viable: _Bools | None,
) -> _Floats:
    """Replay forward priors, then incorporate backward likelihoods."""
    weights = np.empty((len(index), len(incoming)))
    prior = incoming.copy()
    for i, (rate, row) in enumerate(zip(rates, index, strict=True)):
        model.advance(prior, rate, logarithmic=logarithmic)
        _update(prior, emissions[row][:, 0], logarithmic=logarithmic)
        weights[i] = prior
    for i in range(len(index) - 1, -1, -1):
        local = emissions[index[i]][:, 0]
        _update(weights[i], backward, logarithmic=logarithmic)
        if logarithmic:
            if viable is not None:
                np.isfinite(weights[i], out=viable[i])
            np.exp(weights[i], out=weights[i])
        _update(backward, local, logarithmic=logarithmic)
        model.advance(backward, rates[i], logarithmic=logarithmic)
    return weights


def _block(
    start: int,
    people: tuple[str, ...],
    queries: tuple[_Query, ...],
    classes: _Codes,
    modeled: _Bools,
    rows: _Floats,
    loci: Loci | None,
    locus_count: int,
    evidence: Mapping[str, _Calls],
) -> PosteriorBlock:
    """Copy block projections into immutable arrays in the requested order."""
    n = len(modeled)
    named = rows[:, : len(people) * 8].reshape(n, len(people), 8).transpose(1, 0, 2)
    column = len(people) * 8
    couples = {}
    for pair, facts in queries:
        end = column + 6
        couples[pair] = CouplePosteriorBlock(
            _readonly(rows[:, column:end]), _readonly(rows[:, end : end + len(facts)])
        )
        column = end + len(facts)
    block = PosteriorBlock(
        start,
        people,
        _readonly(classes),
        _readonly(named[:, :, :3]),
        _readonly(modeled),
        _readonly(named[:, :, 3:6]),
        _readonly(named[:, :, 6:]),
        MappingProxyType(couples),
    )
    object.__setattr__(block, "_loci", loci)
    object.__setattr__(block, "_locus_count", locus_count)
    object.__setattr__(block, "_evidence", evidence)
    return block


def _posterior_rows(
    patterns: _Codes,
    index: _Indices,
    modeled: _Bools,
    weights: _Floats,
    tables: _Tables,
    *,
    people: int,
    zero_error: bool,
    viable: _Bools | None,
) -> _Floats:
    out = np.full((len(index), tables.columns), np.nan)
    order = np.argsort(index, kind="stable")
    ends = np.searchsorted(index[order], np.arange(len(patterns) + 1))
    wanted = np.unique(index[modeled])
    for start in range(0, len(wanted), 16):
        indices = wanted[start : start + 16]
        for pattern, table in zip(indices, tables.load(patterns[indices]), strict=True):
            loci = order[ends[pattern] : ends[pattern + 1]]
            # Sum the unit-mass column in exactly the same order as the facts.
            # A certain fact then has the same numerator and denominator.
            selected = weights[loci]
            sums = np.einsum(
                "ij,jk->ik", selected, np.abs(table) if zero_error else table
            )
            projected = sums[:, :-1]
            projected /= sums[:, -1:]
            support = projected[:, : people * 8].reshape(len(loci), people, 8)[:, :, 3:]
            uncertain: _Bools | bool
            if zero_error:
                state_support = table[:, : people * 8].reshape(len(table), people, 8)[
                    :, :, 3:
                ]
                unproven = (~np.signbit(state_support)).reshape(len(table), -1)
                # Linear mode is chosen only when positive state weights fit.
                possible = selected > 0 if viable is None else viable[loci]
                uncertain = (possible @ unproven).reshape(support.shape)
                np.copyto(support, 1.0, where=~uncertain)
            else:
                uncertain = True
            np.minimum(support, np.nextafter(1.0, 0.0), out=support, where=uncertain)
            out[loci] = np.clip(projected, 0.0, 1.0, out=projected)
    return out


def _solve(
    unit: Unit,
    named: dict[str, int],
    evidence: Mapping[str, _Calls],
    requests: Mapping[tuple[str, str], Sequence[CoupleFact]],
    query_columns: int,
    loci: Loci | None,
    cm: _Floats,
    error: float,
    budget: int,
) -> Iterator[PosteriorBlock]:
    n = len(cm)
    if budget < 2 * _forced_result_bytes(unit, n, include_trios=False) + 65536:
        raise _resource(budget)
    observed = _has_observations(evidence, budget)
    calls = tuple(evidence[name] for name in named if name in evidence)
    work = _preflight(
        unit,
        n,
        len(named),
        len(calls),
        query_columns,
        len(requests),
        observed,
        budget,
        track_certainty=error == 0,
    )
    labels = {name: name for name in named}
    queries = tuple(
        ((labels[first], labels[second]), tuple(_FACTS[fact] for fact in facts))
        for (first, second), facts in requests.items()
    )
    widths = (8,) * len(named) + tuple(6 + len(facts) for _, facts in queries)
    if not observed:
        for start in range(0, n, work.block):
            length = min(n - start, work.block)
            yield _block(
                start,
                tuple(named),
                queries,
                np.full((length, 2), -2, dtype=np.int8),
                np.zeros(length, dtype=np.bool_),
                np.full((length, sum(widths)), np.nan),
                loci,
                n,
                evidence,
            )
        return
    targets = tuple((i,) for i in named.values()) + tuple(
        (named[pair[0]], named[pair[1]]) for pair, _ in queries
    )
    facts = ((),) * len(named) + tuple(facts for _, facts in queries)
    rates = _rates(cm)
    precision, logarithmic = _precision(unit, cm, rates, len(calls), error)
    if logarithmic:
        rates = _log_rates(cm, rates)
    model = _inheritance(unit)
    observed_indices = tuple(i for name, i in named.items() if name in evidence)
    emission = _Kernel(_groups(model.identities, observed_indices, ()), (), 1)
    kernels = tuple(
        _Kernel(
            _groups(model.identities, observed_indices, target),
            fact,
            width,
            track_certainty=error == 0 and len(target) == 1,
        )
        for target, fact, width in zip(targets, facts, widths, strict=True)
    )
    plan_budget = work.cache // 4
    storage = _PlanStorage(plan_budget)
    for kernel in (emission, *kernels):
        kernel.prepare(
            storage, work.factors, wide=isinstance(precision, Decimal), budget=budget
        )
    table_budget = work.cache - (plan_budget - storage.remaining)
    emissions = _Tables(
        (emission,),
        unit.states,
        table_budget // 16,
        work.factors,
        precision,
        logarithmic,
    )
    tables = _Tables(
        kernels,
        unit.states,
        table_budget * 15 // 16,
        work.factors,
        precision,
        normalize=True,
    )
    incoming = _checkpoints(model, calls, rates, work.block, emissions)
    backward = np.full(unit.states, 0.0 if logarithmic else 1.0)
    for k in range(len(incoming) - 1, -1, -1):
        start = k * work.block
        span = slice(start, min(start + work.block, n))
        classes, modeled, patterns, index = _patterns(span, calls)
        viable = (
            np.empty((len(index), unit.states), dtype=np.bool_)
            if error == 0 and logarithmic
            else None
        )
        weights = _state_weights(
            model,
            incoming[k],
            backward,
            rates[span],
            emissions.load(patterns),
            index,
            logarithmic=logarithmic,
            viable=viable,
        )
        rows = _posterior_rows(
            patterns,
            index,
            modeled,
            weights,
            tables,
            people=len(named),
            zero_error=error == 0,
            viable=viable,
        )
        yield _block(
            start, tuple(named), queries, classes, modeled, rows, loci, n, evidence
        )


def infer_unit(
    unit: Unit,
    pedigree: Pedigree,
    evidence: Mapping[str, _Calls],
    cm: _Floats,
    *,
    call_error: float,
    max_bytes: int,
    couples: Mapping[tuple[str, str], Sequence[CoupleFact]] | None = None,
) -> Iterator[PosteriorBlock]:
    """Yield autosomal posterior blocks from the unit's original calls.

    The Lander–Green hidden Markov model [#LanderGreen1987]_ uses an
    inheritance vector at each locus to track which chromosome copy
    each parent passed to each child.

    Validation runs on first advancement of the iterator.

    Parameters
    ----------
    unit : Unit
        The local inheritance graph.
    pedigree : Pedigree
        Pedigree containing the named members.
    evidence : Mapping of str to _Calls
        Original call blocks on one shared autosomal axis, keyed by tested
        names. Missing blocks supply no observations. The iterator snapshots
        the references on first advancement and ignores asserted phase.
    cm : ndarray of float64, shape (loci,)
        Finite, nondecreasing centimorgan coordinates on the shared axis.
    call_error : float
        Probability of a complete call error, in [0, 0.5).
    max_bytes : int
        Budget for inference, the forced pass and its retained result, and
        one projected block. Includes requested couples and bounded caches.
    couples : Mapping of tuple of str to sequence of CoupleFact, optional
        Distinct named members in the unit and their unordered facts. Each
        fact has two sides, one per member in either assignment. A side is a
        dosage of class 1 (0, 1, 2), a supported copy of class 0 or 1
        (``"has0"`` or ``"has1"``), or unconstrained (``None``). A dosage
        requires support for both copies. Assignments satisfying either
        ordering count once.

    Yields
    ------
    PosteriorBlock
        Loci are increasing within each block. Blocks may arrive in reverse
        order. Consume each block before advancing.

    Raises
    ------
    TypeError
        If the axis or evidence type is invalid or the budget is not integral.
    ValueError
        If inputs are unaligned, inferred, invalid or outside the unit.
    ZeroLikelihood
        If the chromosome has zero likelihood, before yielding any block.
    InferenceResourceLimit
        If preflight exceeds the budget or an allocation fails.

    References
    ----------
    .. [#LanderGreen1987] Lander ES, Green P (1987). Construction of
       multilocus genetic linkage maps in humans. Proceedings of the National
       Academy of Sciences 84(8):2363–2367. See p. 2365.
       https://doi.org/10.1073/pnas.84.8.2363
       `Full text <https://pmc.ncbi.nlm.nih.gov/articles/PMC304651/>`__
    """
    _check_autosomal_region(unit.region)
    error = _probability(call_error, "call_error", 0.0, 0.5, lower_closed=True)
    budget = _integer(max_bytes, "max_bytes", 1)
    if not isinstance(cm, np.ndarray) or cm.dtype != np.float64:
        raise TypeError("cm must be a float64 array")
    if cm.ndim != 1:
        raise ValueError("cm must be one-dimensional")
    try:
        named = {
            name: i
            for i, node in enumerate(unit.people)
            if (name := unit.original[node]) is not None
        }
        if any(name not in pedigree for name in named):
            raise ValueError("Unit members must belong to the pedigree")
        for start in range(0, len(cm), 4096):
            stop = min(start + 4096, len(cm))
            if (
                not np.isfinite(cm[start:stop]).all()
                or (cm[max(1, start) : stop] < cm[max(1, start) - 1 : stop - 1]).any()
            ):
                raise ValueError("cm must be finite and nondecreasing")
        snapshot = MappingProxyType(dict(evidence.items()))
        loci = _check_evidence(unit, snapshot, None)
        if loci is not None and (loci.chrom == "X" or len(loci.pos) != len(cm)):
            raise ValueError("cm must align to the shared autosomal Loci axis")
        requests = {} if couples is None else couples
        columns = _query_columns(requests, named, budget)
        if len(cm):
            yield from _solve(
                unit, named, snapshot, requests, columns, loci, cm, error, budget
            )
    except InferenceResourceLimit:
        raise
    except MemoryError as exc:
        raise _resource(budget) from exc


def project_calls(
    block: PosteriorBlock,
    evidence: Mapping[str, _Calls],
    *,
    call_threshold: float,
) -> CallBlock:
    """Report supported estimates and preserve raw calls.

    Parameters
    ----------
    block : PosteriorBlock
        Block to project.
    evidence : Mapping of str to _Calls
        Raw calls aligned to the block. For a block from ``infer_unit``,
        supply the same keys, unordered genotype masks and genotype kinds
        in the projected span. For a directly constructed block, each modeled
        observation must use the block's allele classes. Raw partials can be
        completed compatibly.
    call_threshold : float
        Minimum joint fact-and-support probability, in (0.5, 1]. For blocks
        from ``infer_unit``, a threshold of 1 requires the fact and its support
        in every possible outcome. Abstain
        from a single-allele choice when both observed classes are within
        ``1e-11`` of one another. A raw observation below the complementary
        probability threshold raises a warning.

    Returns
    -------
    CallBlock
        Raw observations and supported estimates for the block.

    Raises
    ------
    TypeError
        If a call block is derived or an input type is invalid.
    ValueError
        If evidence is inferred, unaligned, incompatible with the modeled
        classes or differs from the original evidence, or if the block start
        or the threshold is out of range.
    InferenceResourceLimit
        If allocating the projected calls fails.
    """
    threshold = _probability(
        call_threshold, "call_threshold", 0.5, 1.0, lower_closed=False
    )
    try:
        return _project_calls(block, evidence, threshold)
    except MemoryError as exc:
        raise InferenceResourceLimit("Could not allocate projected calls") from exc


def _project_calls(
    block: PosteriorBlock, evidence: Mapping[str, _Calls], threshold: float
) -> CallBlock:
    start = _integer(block.start, "start", 0)
    original = block._evidence
    if original is not None and (
        len(evidence) != len(original) or any(name not in original for name in evidence)
    ):
        raise ValueError("Projection evidence must have the original evidence names")
    if any(name not in block.people for name in evidence):
        raise ValueError("Projection evidence contains names outside the block")
    length = len(block.modeled)
    allowed = np.full((len(block.people), length), _TWO_ANY, dtype=np.uint32)
    kinds = np.zeros(allowed.shape, dtype=np.uint8)
    likely_error = np.zeros(allowed.shape, dtype=np.bool_)
    selected = np.flatnonzero(block.modeled)
    classes = block.classes[selected]
    first, second = classes.T
    safe_second = np.maximum(second, 0)
    span = slice(start, start + length)
    loci = block._loci
    carriers = np.asarray(_CARRIES, dtype=np.uint32) & _TWO_ANY
    genotype_masks = np.array(
        [_pair(a, b) | _pair(b, a) for a in range(4) for b in range(4)],
        dtype=np.uint32,
    ).reshape(4, 4)
    masks = np.stack(
        (
            genotype_masks[first, first],
            genotype_masks[first, safe_second],
            genotype_masks[safe_second, safe_second],
        ),
        axis=1,
    )
    r = np.arange(len(selected))
    for i, name in enumerate(block.people):
        if name in evidence:
            raw = _raw_calls(name, evidence[name], loci)
            loci = raw.loci
            size = len(loci.pos)
            if (
                loci.chrom == "X"
                or size < span.stop
                or (block._locus_count is not None and size != block._locus_count)
            ):
                raise ValueError(
                    f"Evidence for {name!r} must align to the autosomal block"
                )
            attributes = raw.kinds[span]
            _check_raw_kinds(name, attributes)
            unordered = _unordered(raw.allowed[span])
            expected = original[name] if original is not None else None
            if (
                expected is not None
                and raw is not expected
                and (
                    not np.array_equal(unordered, _unordered(expected.allowed[span]))
                    or not np.array_equal(attributes[:, 0], expected.kinds[span, 0])
                )
            ):
                raise ValueError(
                    f"Evidence for {name!r} differs from the original block"
                )
            allowed[i] = unordered
            kinds[i] = attributes[:, 0]
        local = allowed[i, selected]
        doses = _dosage(local)
        a, b = doses[first, r], doses[safe_second, r]
        b = np.where(second >= 0, b, 0)
        count = a + b
        if original is None and name in evidence and (count != doses.sum(axis=0)).any():
            raise ValueError(
                f"Evidence for {name!r} is incompatible with the modeled classes"
            )
        posterior = block.genotype[i, selected]
        warnings = np.where(
            count == 2,
            posterior[r, b],
            np.where(a > 0, posterior[:, :2].sum(axis=1), posterior[:, 1:].sum(axis=1)),
        )
        warning_cutoff = 1 - threshold
        likely_error[i, selected] = (count > 0) & (warnings < warning_cutoff)
        support = block.supported_genotype[i, selected]
        best = support.argmax(axis=1)
        estimate = masks[r, best]
        best_mass = support[r, best]
        complete = (
            (count < 2)
            & (best_mass >= threshold)
            & ((best == 0) | (second >= 0))
            & ((local & estimate) == estimate)
        )
        allowed[i, selected[complete]] = estimate[complete]
        kinds[i, selected[complete]] = _ESTIMATED
        allele_support = block.supported_allele[i, selected]
        # The unseen class is excluded from competition for a reportable allele.
        class0 = allele_support[:, 0]
        class1 = np.where(second >= 0, allele_support[:, 1], -1)
        allele_mass = np.maximum(class0, class1)
        partial = (
            (count == 0)
            & ~complete
            & (np.abs(class0 - class1) > _ALLELE_TIE_TOLERANCE)
            & (allele_mass >= threshold)
        )
        allele = np.where(class0 > class1, first, safe_second)
        allowed[i, selected[partial]] = carriers[allele[partial]]
        kinds[i, selected[partial]] = _ESTIMATED
    return CallBlock(_readonly(allowed), _readonly(kinds), _readonly(likely_error))
