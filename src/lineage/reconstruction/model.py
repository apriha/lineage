"""Autosomal inheritance states and local founder-allele factors."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from decimal import Decimal
from math import log
from sys import getsizeof
from typing import Any, TypeAlias

import numpy as np
import numpy.typing as npt

from lineage.reconstruction.units import Unit

_Floats: TypeAlias = npt.NDArray[np.float64]
_Indices: TypeAlias = npt.NDArray[np.intp]
_Weights: TypeAlias = npt.NDArray[Any]
_Codes: TypeAlias = npt.NDArray[np.int8]
_Pair: TypeAlias = tuple[int, int]
_Scope: TypeAlias = tuple[int, ...]


@dataclass(slots=True)
class _Inheritance:
    """Quotient states and reusable transition workspace."""

    identities: _Indices
    complements: tuple[_Indices, ...]
    work: _Floats

    def advance(self, values: _Floats, rate: float, *, logarithmic: bool) -> None:
        """Apply the symmetric transition to one state vector in place."""
        if len(values) == 1 or rate == (-np.inf if logarithmic else 0.0):
            return
        stay = float(np.log1p(-np.exp(rate))) if logarithmic else 1 - rate
        for bit in range(len(values).bit_length() - 1):
            width = 1 << bit
            pairs = values.reshape(-1, 2, width)
            work = self.work.reshape(-1, 2, width)
            if logarithmic:
                np.add(pairs, rate, out=work)
                pairs += stay
                np.logaddexp(pairs, work[:, ::-1], out=pairs)
            else:
                np.multiply(pairs, rate, out=work)
                pairs *= stay
                pairs += work[:, ::-1]
        for order in self.complements:
            np.take(values, order, out=self.work, mode="clip")
            if logarithmic:
                values += stay
                self.work += rate
                np.logaddexp(values, self.work, out=values)
            else:
                values *= stay
                self.work *= rate
                values += self.work


def _inheritance(unit: Unit) -> _Inheritance:
    """Trace both copies of every occurrence to founder identities.

    Inheritance vectors that differ only in founder phase represent
    the same state [#Kruglyak1996]_.

    References
    ----------
    .. [#Kruglyak1996] Kruglyak L, Daly MJ, Reeve-Daly MP, Lander ES (1996).
       Parametric and nonparametric linkage analysis: a unified multipoint
       approach. American Journal of Human Genetics 58:1347–1363.
       See Appendix B.
       https://kruglyak.genetics.ucla.edu/sites/default/files/media/documents/1996_Kruglyak_Parametric.pdf
    """
    states = np.arange(unit.states, dtype=np.intp)
    identities = np.empty((unit.states, len(unit.people), 2), dtype=np.intp)
    index = {node: i for i, node in enumerate(unit.people)}
    founder_masks = dict.fromkeys(unit.founders, 0)
    bit = 0
    for i, node in enumerate(unit.people):
        for copy, parent in enumerate(unit.parents[node]):
            if parent is None:
                identities[:, i, copy] = 2 * i + copy
            elif founder_masks.get(parent) == 0:
                founder_masks[parent] = -1
                identities[:, i, copy] = identities[:, index[parent], 0]
            else:
                choice = (states >> bit) & 1
                identities[:, i, copy] = identities[states, index[parent], choice]
                if parent in founder_masks:
                    founder_masks[parent] = max(0, founder_masks[parent]) | (1 << bit)
                bit += 1
    return _Inheritance(
        identities,
        tuple(states ^ mask for mask in founder_masks.values() if mask > 0),
        np.empty(unit.states),
    )


def _rates(cm: _Floats) -> _Floats:
    """Return adjacent Haldane recombination fractions.

    The map function assumes no crossover interference [#Haldane1919]_.

    References
    ----------
    .. [#Haldane1919] Haldane JBS (1919). The combination of linkage values,
       and the calculation of distances between the loci of linked factors.
       Journal of Genetics 8:299–309. See equation (3) on p. 304.
       https://jbshaldane.org/books/1990-Selected-Genetics-Papers/index.html
    """
    result = np.empty_like(cm)
    result[0] = 0.0
    # An overflowing finite distance has the same limiting fraction as infinity.
    with np.errstate(over="ignore"):
        np.subtract(cm[1:], cm[:-1], out=result[1:])
    result *= -0.02
    np.expm1(result, out=result)
    result *= -0.5
    return result


def _log_rates(cm: _Floats, rates: _Floats) -> _Floats:
    """Convert fractions to logs without rounding very short intervals to zero."""
    result = np.full_like(rates, -np.inf)
    np.log(rates, where=rates > 0, out=result)
    # At subnormal fractions, the quadratic Haldane term is below precision.
    small = (rates[1:] < np.finfo(np.float64).tiny) & (cm[1:] > cm[:-1])
    tail = result[1:]
    np.subtract(cm[1:], cm[:-1], out=tail, where=small)
    np.log(tail, out=tail, where=small)
    np.subtract(tail, log(100), out=tail, where=small)
    return result


def _observation_factors(error: float | Decimal) -> tuple[_Weights, _Weights]:
    """Return likelihood and correct support weights by call and true copy classes.

    Support weights have separate outcomes for neither, first, second and both
    copies. Call codes are missing, dosages 0 to 2, then partial classes 0 and 1.
    """
    truth = np.array([[0, 1], [1, 2]])
    dtype = object if isinstance(error, Decimal) else np.float64
    like = np.ones((6, 2, 2), dtype=dtype)
    correct = np.zeros((6, 2, 2, 4), dtype=dtype)
    for dose in range(3):
        like[dose + 1] = np.where(truth == dose, 1 - error, error / 2)
        correct[dose + 1, :, :, 3] = (truth == dose) * (1 - error)
    for allele in range(2):
        code = 4 + allele
        other = 3 * error / 4
        row = (other, 0.5, 1 - other)
        like[code] = np.array(row if allele else row[::-1], dtype=dtype)[truth]
        correct[code, allele, :, 1] = (1 - error) / 2
        correct[code, :, allele, 2] = (1 - error) / 2
    if isinstance(error, Decimal):
        for table in (like, correct):
            for i, value in enumerate(table.ravel().tolist()):
                table.flat[i] = (
                    Decimal(str(value)) if isinstance(value, float) else Decimal(value)
                )
    return like, correct


@dataclass(frozen=True, slots=True)
class _Eliminate:
    """An operation summing one binary identity out of a product."""

    inputs: tuple[int, ...]
    views: tuple[tuple[int, ...], ...]
    axis: int


@dataclass(frozen=True, slots=True)
class _Contraction:
    """A variable elimination plan retaining only named target identities."""

    observed: tuple[_Pair, ...]
    keep: _Scope
    steps: tuple[_Eliminate, ...]
    output: tuple[tuple[int, tuple[int, ...]], ...]
    width: int

    def storage_bytes(self) -> int:
        """Count owned plan containers, excluding the shared observation pairs."""
        total = getsizeof(self) + getsizeof(self.keep) + getsizeof(self.steps)
        for step in self.steps:
            total += getsizeof(step) + getsizeof(step.inputs) + getsizeof(step.views)
            total += sum(map(getsizeof, step.views))
        return (
            total
            + getsizeof(self.output)
            + sum(getsizeof(term) + getsizeof(term[1]) for term in self.output)
        )

    def evaluate(self, codes: _Codes, like: _Weights, correct: _Weights) -> _Weights:
        """Return weights by pattern, excluded identity subset, and retained alleles."""
        size = 1 << len(self.keep)
        values: dict[int, _Weights] = {}
        for i, (left, right) in enumerate(self.observed):
            first = 1 << self.keep.index(left) if left in self.keep else 0
            second = 1 << self.keep.index(right) if right in self.keep else 0
            subsets = np.arange(size)
            # Excluding every outcome that hits the subset confines total support
            # to its complement when the observation factors are multiplied.
            excludes = (subsets & first > 0, subsets & second > 0)
            likelihood = np.broadcast_to(
                like[codes[:, i], None], (len(codes), size, 2, 2)
            ).copy()
            if first or second:
                support = correct[codes[:, i]]
                likelihood[:, excludes[0]] -= support[:, None, :, :, 1]
                likelihood[:, excludes[1]] -= support[:, None, :, :, 2]
                likelihood[:, excludes[0] | excludes[1]] -= support[:, None, :, :, 3]
            if left == right:
                likelihood = np.diagonal(likelihood, axis1=-2, axis2=-1)
            elif left > right:
                likelihood = likelihood.swapaxes(-2, -1)
            values[i] = likelihood

        for i, step in enumerate(self.steps, start=len(self.observed)):
            product = _multiply(values, zip(step.inputs, step.views, strict=True))
            values[i] = product.mean(axis=step.axis)
        result = _multiply(values, self.output) / size
        return np.broadcast_to(result, (len(codes), size) + (2,) * len(self.keep))


def _multiply(
    values: dict[int, _Weights],
    terms: Iterable[tuple[int, tuple[int, ...]]],
) -> _Weights:
    """Multiply factors after aligning their binary axes."""
    product: _Weights = np.ones(
        (1, 1),
        dtype=object
        if any(value.dtype == object for value in values.values())
        else np.float64,
    )
    for i, view in terms:
        value = values.pop(i)
        product = product * value.reshape(value.shape[:2] + view)
    return product


def _view(source: _Scope, dest: _Scope) -> tuple[int, ...]:
    return tuple(2 if identity in source else 1 for identity in dest)


def _contraction(observed: tuple[_Pair, ...], keep: _Scope) -> _Contraction:
    """Plan elimination by smallest intermediate scope."""
    active = {i: tuple(sorted(set(pair))) for i, pair in enumerate(observed)}
    remaining = {value for scope in active.values() for value in scope} - set(keep)
    steps = []
    width = len(keep)
    while remaining:
        candidates = []
        for identity in remaining:
            matches = tuple(i for i, scope in active.items() if identity in scope)
            joint = tuple(sorted({value for i in matches for value in active[i]}))
            candidates.append((len(joint), identity, matches, joint))
        count, identity, matches, joint = min(candidates)
        width = max(width, count)
        remaining.remove(identity)
        steps.append(
            _Eliminate(
                matches,
                tuple(_view(active.pop(i), joint) for i in matches),
                joint.index(identity) + 2,
            )
        )
        active[len(observed) + len(steps) - 1] = tuple(
            x for x in joint if x != identity
        )
    output = tuple((i, _view(scope, keep)) for i, scope in active.items())
    return _Contraction(observed, keep, tuple(steps), output, width)
