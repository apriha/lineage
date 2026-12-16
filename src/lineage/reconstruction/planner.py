"""Assemble named autosomal calls from the original tests of a pedigree."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import numpy.typing as npt

from lineage import _grch37
from lineage.maps import GeneticMap, _stored
from lineage.reconstruction._validation import (
    _check_genetic_map,
    _check_pedigree,
    _integer,
)
from lineage.reconstruction.constraints import (
    ForcedProjection,
    _check_evidence,
    _check_raw_kinds,
    _forced_result_bytes,
    project_forced,
)
from lineage.reconstruction.encoding import (
    _ASSERTED,
    _BASES,
    _ESTIMATED,
    _FORCED,
    _GENOTYPE,
    _PHASE,
    _Bools,
    _Calls,
    _DerivedCalls,
    _dosage,
    _Masks,
    _placed,
    align,
)
from lineage.reconstruction.inference import (
    ZeroLikelihood,
    _probability,
    infer_unit,
    project_calls,
)
from lineage.reconstruction.mendel import (
    _finalize_calls,
    _forced_genotype_gain,
    _project,
    _singleton,
    _transpose,
    _unordered,
)
from lineage.reconstruction.pedigree import Pedigree
from lineage.reconstruction.units import Unit, UnitPlan, plan_units
from lineage.types import Loci, _readonly


@dataclass(frozen=True, eq=False, slots=True)
class _Diagnostic:
    """A diagnostic for sorted GRCh37 positions on one chromosome.

    An empty ``positions`` array denotes the whole chromosome. Reports
    combined across a cut have ``unit`` set to ``None``.
    """

    code: str
    chrom: str
    people: tuple[str, ...]
    unit: str | None
    detail: str
    positions: npt.NDArray[np.uint32]


@dataclass(frozen=True, eq=False, slots=True)
class PlanResult:
    """Autosomal reconstruction for every pedigree member.

    ``calls`` maps each name to derived calls by chromosome. Members of a
    component share a locus axis per chromosome. Ineligible people have
    an empty mapping.
    """

    plan: UnitPlan
    calls: Mapping[str, Mapping[str, _DerivedCalls]]
    diagnostics: tuple[_Diagnostic, ...]


@dataclass(frozen=True, slots=True)
class _Options:
    error: float
    threshold: float
    states: int
    bytes: int


@dataclass(frozen=True, eq=False, slots=True)
class _Occurrence:
    forced: _Masks
    parental: _Bools
    # Zero means the linked model abstained.
    estimated: _Masks


@dataclass(frozen=True, slots=True)
class _Region:
    pedigree: Pedigree
    genetic_map: GeneticMap
    loci: Loci
    options: _Options
    diagnostics: list[_Diagnostic]

    def report(
        self,
        code: str,
        people: tuple[str, ...],
        unit: str | None,
        detail: str,
        flags: _Bools | None = None,
    ) -> None:
        positions = self.loci.pos[:0] if flags is None else self.loci.pos[flags]
        if flags is None or len(positions):
            self.diagnostics.append(
                _Diagnostic(
                    code, self.loci.chrom, people, unit, detail, _readonly(positions)
                )
            )


def reconstruct(
    pedigree: Pedigree,
    observations: Mapping[str, Mapping[str, _Calls]],
    genetic_map: GeneticMap,
    *,
    call_error: float = 0.001,
    call_threshold: float = 0.99,
    max_states: int = 128,
    cut_at: Sequence[str] = (),
    max_bytes: int = 512 * 1024**2,
) -> PlanResult:
    """Reconstruct autosomal genotypes across a pedigree.

    Inferred calls never serve as observations. If linked inference fails,
    the result retains observed calls and independently forced calls.

    Parameters
    ----------
    pedigree : Pedigree
        People and parent links to analyze.
    observations : mapping of str to mapping of str to _Calls
        Each tested person's name maps to their original genotype calls
        by chromosome (``"1"`` to ``"22"``). Use the autosomal blocks from
        ``encoding.encode``, or an empty mapping if the test has none.
        Include untested relatives only in ``pedigree``.
    genetic_map : GeneticMap
        Map for linked inference. For multiple chromosomes, the result
        flags unmapped chromosomes and omits their linked estimates.
    call_error : float, default 0.001
        Assumed call error probability in ``[0, 0.5)``, as in ``infer_unit``.
    call_threshold : float, default 0.99
        Minimum joint probability of a call and its transmission support,
        in ``(0.5, 1]``. See ``project_calls`` for the reporting rule.
    max_states : int, default 128
        Positive limit on inheritance states per unit for linked inference.
    cut_at : sequence of str, default ()
        Split the pedigree at these tested people in the given order.
        See ``plan_units`` for automatic cuts.
    max_bytes : int, default 512 MiB
        Positive byte budget per unit and chromosome. Includes aligned
        calls and results but excludes temporary component-wide alignment.

    Returns
    -------
    PlanResult
        Unit plan, aligned calls and diagnostics.

    Raises
    ------
    TypeError
        If an argument has the wrong type or a call block is derived.
    ValueError
        If observations or cuts are invalid or an option is out of range.
    KeyError
        If the map lacks the only chromosome in the observations.
    """
    _check_pedigree(pedigree)
    _check_genetic_map(genetic_map)
    options = _Options(
        _probability(call_error, "call_error", 0.0, 0.5, lower_closed=True),
        _probability(call_threshold, "call_threshold", 0.5, 1.0, lower_closed=False),
        _integer(max_states, "max_states", 1),
        _integer(max_bytes, "max_bytes", 1),
    )
    if not isinstance(observations, Mapping):
        raise TypeError("observations must be a mapping")
    plan = plan_units(
        pedigree, tuple(observations), max_states=options.states, cut_at=cut_at
    )
    chromosomes = _validate_observations(observations, plan)
    regions = genetic_map.regions
    if len(chromosomes) == 1 and (chrom := next(iter(chromosomes))) not in regions:
        raise KeyError(f"The map has no region {chrom!r}")
    calls: dict[str, dict[str, _DerivedCalls]] = {name: {} for name in pedigree.order}
    diagnostics: list[_Diagnostic] = []
    cut_names = frozenset((*plan.requested_cuts, *plan.automatic_cuts))
    units: dict[str, list[Unit]] = defaultdict(list)
    for unit in plan.units:
        units[unit.component].append(unit)
    for component, names in plan.components.items():
        tested = {name: observations[name] for name in names if name in observations}
        aligned = align(tested, sexes={name: pedigree[name].sex for name in tested})
        for chrom in next(iter(aligned.values())):
            evidence = {
                name: blocks[chrom]
                for name, blocks in aligned.items()
                if chrom in tested[name]
            }
            loci = next(iter(evidence.values())).loci
            region = _Region(pedigree, genetic_map, loci, options, diagnostics)
            _assemble(
                region, units[component], evidence, chrom in regions, cut_names, calls
            )
    return PlanResult(
        plan,
        MappingProxyType(
            {name: MappingProxyType(blocks) for name, blocks in calls.items()}
        ),
        tuple(diagnostics),
    )


def _validate_observations(
    observations: Mapping[str, Mapping[str, _Calls]], plan: UnitPlan
) -> set[str]:
    """Check original autosomal tests and return their chromosome keys."""
    units = {name: unit for unit in plan.units for name in unit.tested}
    chromosomes: set[str] = set()
    for name, blocks in observations.items():
        if not isinstance(blocks, Mapping):
            raise TypeError(f"Evidence for {name!r} must be a chromosome mapping")
        for chrom, block in blocks.items():
            loci = _check_evidence(units[name], {name: block}, None)
            assert loci is not None
            if (
                not isinstance(chrom, str)
                or chrom == "X"
                or chrom not in _grch37.LENGTHS
            ):
                raise ValueError(
                    f"Evidence for {name!r} has a non-autosomal chromosome key {chrom!r}"
                )
            if chrom != loci.chrom:
                raise ValueError(
                    f"Evidence for {name!r} keyed {chrom!r} is on chromosome {loci.chrom!r}"
                )
            _check_raw_kinds(name, block.kinds)
            chromosomes.add(chrom)
    return chromosomes


def _assemble(
    region: _Region,
    units: Sequence[Unit],
    evidence: Mapping[str, _Calls],
    has_map: bool,
    cut_names: frozenset[str],
    calls: dict[str, dict[str, _DerivedCalls]],
) -> None:
    """Solve one chromosome of a component before publishing its cut calls."""
    blank = _placed(region.loci, 2, None)
    no_parental = np.broadcast_to(np.bool_(False), region.loci.pos.shape)
    no_estimate = np.broadcast_to(np.uint32(0), region.loci.pos.shape)
    pending: dict[str, _Occurrence] = {}
    for unit in units:
        local = {name: evidence[name] for name in unit.tested if name in evidence}
        named = tuple(
            (row, node, name)
            for row, node in enumerate(unit.people)
            if (name := unit.original[node]) is not None
        )
        names = tuple(name for _, _, name in named)
        cuts = sum(name in cut_names for name in unit.tested)
        forced, estimated = _solve_unit(region, unit, local, names, has_map, cuts)
        parental = (
            no_parental
            if forced is None
            else ~(forced.contradiction | forced.search_exhausted)
        )
        # Forced rows include implicit co-parents. Linked rows include only names.
        for linked_row, (forced_row, node, name) in enumerate(named):
            raw = evidence.get(name, blank)
            occurrence = _Occurrence(
                _unordered(raw.allowed)
                if forced is None
                else forced.allowed[forced_row],
                no_parental if node in unit.founders else parental,
                no_estimate if estimated is None else estimated[linked_row],
            )
            context: str | None = unit.id
            if name in cut_names:
                other = pending.pop(name, None)
                if other is None:
                    # Retain only the cut row, releasing the full unit's buffers.
                    pending[name] = _Occurrence(
                        occurrence.forced.copy(),
                        occurrence.parental.copy(),
                        occurrence.estimated.copy(),
                    )
                    del occurrence
                    continue
                occurrence = _merge_cut(region, name, raw, other, occurrence)
                context = None
            calls[name][region.loci.chrom] = _publish(
                region, name, raw, occurrence, context
            )
            del occurrence
        del forced, estimated, parental


def _solve_unit(
    region: _Region,
    unit: Unit,
    evidence: Mapping[str, _Calls],
    names: tuple[str, ...],
    has_map: bool,
    cuts: int,
) -> tuple[ForcedProjection | None, _Masks | None]:
    """Run forced and linked projections with independently scoped failures."""
    loci = region.loci
    n = len(loci.pos)
    forced_size = _forced_result_bytes(unit, n, include_trios=True)
    # Axis and blank calls, then aligned test buffers and published calls.
    axes_and_calls = 23 + 11 * (len(unit.tested) + len(names))
    # Copies of cut rows and the largest position arrays in each diagnostic group.
    # During linked inference the warning position reserve covers the block mask.
    trios = sum(mother is not None for mother, _ in unit.parents.values())
    diagnostics = 4 * (3 + trios + 3 * len(names) + cuts)
    reserved = n * (axes_and_calls + 18 * cuts + diagnostics)
    budget = region.options.bytes - reserved - 16 * 1024 - 4096 * len(unit.people)
    # The publish stage uses one row of mask and kind scratch at a time. Sets
    # with source assertions also require sorting and indexing whole groups.
    asserted = any(
        (calls.kinds[:, _PHASE] == _ASSERTED).any() for calls in evidence.values()
    )
    publish = n * (96 + 160 * asserted + 32 * bool(cuts))
    forced = None
    if budget < publish + forced_size:
        region.report(
            "resource_limit", names, unit.id, "Forced assembly exceeds max_bytes"
        )
    else:
        try:
            forced = project_forced(unit, evidence, loci, max_bytes=budget)
        except MemoryError as error:
            region.report(
                "resource_limit",
                names,
                unit.id,
                f"Forced projection failed with {error}",
            )
        if forced is not None:
            _forced_diagnostics(region, unit, names, forced)
    seen = np.zeros((len(_BASES), len(loci.pos)), dtype=np.bool_)
    for block in evidence.values():
        seen |= _dosage(block.allowed) > 0
    region.report(
        "multiallelic",
        names,
        unit.id,
        "More than two observed bases",
        seen.sum(axis=0, dtype=np.uint8) > 2,
    )
    del seen
    estimated = _try_linked(
        region,
        unit,
        evidence,
        names,
        has_map,
        budget=budget,
        publish=publish,
        retained=0 if forced is None else forced_size,
    )
    return forced, estimated


def _try_linked(
    region: _Region,
    unit: Unit,
    evidence: Mapping[str, _Calls],
    names: tuple[str, ...],
    has_map: bool,
    *,
    budget: int,
    publish: int,
    retained: int,
) -> _Masks | None:
    """Run linked inference when the map, state count and byte budget allow it."""
    if not has_map:
        region.report(
            "unsupported_model",
            names,
            unit.id,
            "The map has no region for linked inference",
        )
        return None
    if unit.states > region.options.states:
        region.report(
            "resource_limit", names, unit.id, "Linked inference exceeds max_states"
        )
        return None

    n = len(region.loci.pos)
    stage = 5 * len(names) * n
    # The interpolation of float coordinates and map positions finishes
    # before the engine starts. Only the returned coordinates stay live.
    map_positions = len(_stored(region.genetic_map.tables)[region.loci.chrom])
    local_peak = stage + retained + max(publish, 24 * n + 8 * map_positions)
    linked_budget = budget - stage - 8 * n
    if budget < local_peak:
        region.report(
            "resource_limit", names, unit.id, "Linked assembly exceeds max_bytes"
        )
        return None

    try:
        estimated, likely_error = _linked(region, unit, evidence, names, linked_budget)
    except MemoryError as error:
        region.report(
            "resource_limit", names, unit.id, f"Linked inference failed with {error}"
        )
        return None
    except ZeroLikelihood as error:
        region.report("zero_likelihood", names, unit.id, str(error))
        return None
    for name, flags in zip(names, likely_error, strict=True):
        region.report(
            "likely_error",
            (name,),
            unit.id,
            "The model gives the observed call low probability",
            flags,
        )
    return estimated


def _forced_diagnostics(
    region: _Region, unit: Unit, names: tuple[str, ...], result: ForcedProjection
) -> None:
    region.report(
        "contradiction",
        names,
        unit.id,
        "No joint Mendelian assignment satisfies the observations",
        result.contradiction,
    )
    for (child, mother, father), flags in result.trio_contradictions.items():
        people = tuple(
            name
            for node in (child, mother, father)
            if (name := unit.original[node]) is not None
        )
        region.report(
            "contradiction",
            people,
            unit.id,
            "Raw trio has no feasible transmission",
            flags,
        )
    region.report(
        "resource_limit",
        names,
        unit.id,
        "Forced search exhausted its edge-check limit",
        result.search_exhausted,
    )


def _linked(
    region: _Region,
    unit: Unit,
    evidence: Mapping[str, _Calls],
    names: tuple[str, ...],
    budget: int,
) -> tuple[_Masks, _Bools]:
    """Collect supported estimates and warnings in the unit's named row order."""
    shape = (len(names), len(region.loci.pos))
    estimated = np.zeros(shape, dtype=np.uint32)
    likely_error = np.zeros(shape, dtype=np.bool_)
    cm = region.genetic_map.cm(region.loci.chrom, region.loci.pos)
    for block in infer_unit(
        unit,
        region.pedigree,
        evidence,
        cm,
        call_error=region.options.error,
        max_bytes=budget,
    ):
        projected = project_calls(
            block, evidence, call_threshold=region.options.threshold
        )
        assert block.people == names
        span = slice(block.start, block.start + len(block.modeled))
        np.copyto(
            estimated[:, span], projected.allowed, where=projected.kinds == _ESTIMATED
        )
        likely_error[:, span] = projected.likely_error
        del projected, block
    return estimated, likely_error


def _merge_cut(
    region: _Region, name: str, raw: _Calls, left: _Occurrence, right: _Occurrence
) -> _Occurrence:
    """Reconcile reports at a tested cut without feeding results across it."""
    forced = left.forced & right.forced
    # Each occurrence can contribute at most one supported unordered report.
    disagree = (
        (forced == 0)
        | ((left.estimated != 0) & ((forced & left.estimated) == 0))
        | ((right.estimated != 0) & ((forced & right.estimated) == 0))
    )
    region.report(
        "unit_disagreement",
        (name,),
        None,
        "Genotype domains at the tested cut conflict",
        disagree,
    )
    if disagree.any():
        forced[disagree] = _unordered(raw.allowed[disagree])
    return _Occurrence(
        forced,
        (left.parental | right.parental) & ~disagree,
        np.where(
            (left.estimated == right.estimated) & ~disagree,
            left.estimated,
            np.uint32(0),
        ),
    )


def _publish(
    region: _Region, name: str, raw: _Calls, occurrence: _Occurrence, unit: str | None
) -> _DerivedCalls:
    """Combine compatible facts and preserve original assertions by phase set."""
    forced, estimated = occurrence.forced, occurrence.estimated
    raw_transposed = _transpose(raw.allowed)
    unordered = raw.allowed | raw_transposed
    combined = forced & estimated
    disagree = (estimated != 0) & (combined == 0)
    region.report(
        "inference_disagreement",
        (name,),
        unit,
        "The forced and estimated genotype domains conflict",
        disagree,
    )
    forced_dosage = _dosage(forced)
    forced_count = forced_dosage.sum(axis=0, dtype=np.int8)
    forced_gain = _forced_genotype_gain(unordered, forced, forced_dosage, copies=2)
    del forced_dosage
    estimated_count = _dosage(estimated).sum(axis=0, dtype=np.int8)
    combined_count = _dosage(combined).sum(axis=0, dtype=np.int8)
    gained = (
        (combined != 0)
        & (combined_count > forced_count)
        & (combined_count <= estimated_count)
    )
    allowed = np.where(disagree, unordered, np.where(gained, combined, forced))
    phase = (
        occurrence.parental
        & ~disagree
        & (_singleton(_project(forced, 0)) | _singleton(_project(forced, 1)))
    )
    kinds = raw.kinds.copy()
    kinds[forced_gain & ~disagree, _GENOTYPE] = _FORCED
    kinds[gained, _GENOTYPE] = _ESTIMATED
    calls, conflicts = _finalize_calls(
        raw, raw_transposed, phase, allowed, kinds, copies=2
    )
    region.report(
        "phase_conflict",
        (name,),
        unit,
        "Asserted phase set conflicts with forced origin",
        conflicts,
    )
    return calls
