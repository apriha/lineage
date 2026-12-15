"""Find genotypes consistent with autosomal Mendelian inheritance."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
from typing import Final

import numpy as np
import numpy.typing as npt

from lineage.reconstruction._validation import _integer
from lineage.reconstruction.encoding import (
    _ATTRIBUTES,
    _BASES,
    _CARRIES,
    _HOLDS,
    _TWO_ANY,
    _Bools,
    _Calls,
    _DerivedCalls,
    _has_inferred_kinds,
    _Masks,
)
from lineage.reconstruction.mendel import _unordered
from lineage.reconstruction.units import NodeId, Unit, _check_autosomal_region
from lineage.types import Loci, _readonly

_Trio = tuple[NodeId, NodeId, NodeId]
_Edge = tuple[int, int, int]
_IndexedTrio = tuple[int, int, int]

# For each copy and allele, store the child and parent masks that allow it.
_TRANSMISSION_MASKS: Final = tuple(
    tuple(
        (_HOLDS[copy][base] & _TWO_ANY, _CARRIES[base] & _TWO_ANY)
        for base in range(len(_BASES))
    )
    for copy in range(2)
)
_BLOCK: Final = 4096


@dataclass(frozen=True, eq=False, slots=True)
class ForcedProjection:
    """Possible allele pairs by person and locus, with per-locus conflict flags.

    Projected nonfounder pairs list the maternal allele first. Trio keys list
    the child, mother and father, and appear only for trios with a raw conflict.
    """

    loci: Loci
    people: tuple[NodeId, ...]
    allowed: _Masks
    contradiction: _Bools
    search_exhausted: _Bools
    trio_contradictions: Mapping[_Trio, _Bools]


class ProjectionResourceLimit(MemoryError):
    """The workspace reservation exceeded the limit or an allocation failed."""


class _SearchExhausted(Exception):
    """The next scan would exceed the edge-check budget for an unresolved pattern."""


@dataclass(slots=True)
class _EdgeBudget:
    remaining: int

    def charge(self, count: int) -> None:
        if self.remaining < count:
            raise _SearchExhausted
        self.remaining -= count


def _forced_result_bytes(unit: Unit, loci: int, *, include_trios: bool) -> int:
    """Reserve the retained masks and the maximum number of trio flag arrays."""
    row_bytes = 4 * len(unit.people) + 2
    if include_trios:
        row_bytes += sum(
            mother is not None and father is not None
            for mother, father in unit.parents.values()
        )
    return row_bytes * loci


def _block_size(people: int, loci: int, budget: int, *, result_bytes: int) -> int:
    """Choose how many loci fit alongside the result and fixed workspace."""
    # Search can retain one mask row per depth. Include Python and NumPy overhead.
    fixed_workspace = 64 * 1024 + 1024 * people + 64 * people * people
    # Includes per-pattern flag buffers and their scatter into locus order.
    workspace_per_locus = 128 + 64 * people
    max_loci = (budget - result_bytes - fixed_workspace) // workspace_per_locus
    if max_loci < 1:
        raise ProjectionResourceLimit(
            f"max_bytes={budget} cannot fit projection result and solver workspace "
            f"(need at least {result_bytes + fixed_workspace + workspace_per_locus} bytes)"
        )
    return min(loci, _BLOCK, max_loci)


def _raw_calls(name: str, calls: object, loci: Loci | None) -> _Calls:
    """Validate a raw block's type and optional axis before reading its arrays."""
    if not isinstance(calls, _Calls):
        raise TypeError(f"Evidence for {name!r} must be a _Calls block")
    if loci is not None and calls.loci is not loci:
        raise ValueError(f"Evidence for {name!r} must share the supplied Loci axis")
    if isinstance(calls, _DerivedCalls):
        raise TypeError(f"Evidence for {name!r} is derived")
    return calls


def _check_evidence(
    unit: Unit, evidence: Mapping[str, _Calls], loci: Loci | None
) -> Loci | None:
    """Check the supplied calls and return their shared axis, if any."""
    for name, block in evidence.items():
        if name not in unit.tested:
            raise ValueError(
                f"Evidence for {name!r} is outside the unit's tested people"
            )
        calls = _raw_calls(name, block, loci)
        if loci is None:
            loci = calls.loci
        locus_count = len(loci.pos)
        if (
            calls.allowed.shape != (locus_count,)
            or calls.allowed.dtype != np.uint32
            or calls.phase_set.shape != (locus_count,)
            or calls.phase_set.dtype != np.int32
            or calls.kinds.shape != (locus_count, len(_ATTRIBUTES))
            or calls.kinds.dtype != np.uint8
        ):
            raise ValueError(f"Evidence for {name!r} has malformed call arrays")
    return loci


def _check_raw_kinds(name: str, kinds: npt.NDArray[np.uint8]) -> None:
    """Reject inferred evidence attributes in the supplied locus span."""
    if _has_inferred_kinds(kinds):
        raise ValueError(f"Evidence for {name!r} contains inferred calls")


def _has_observations(evidence: Mapping[str, _Calls], budget: int) -> bool:
    """Return True if any unordered call restricts a genotype. Reject inferred calls."""
    # Scan one person's calls at a time before allocating the result.
    block = min(_BLOCK, budget // 128)
    has_observations = False
    for name, calls in evidence.items():
        for start in range(0, len(calls.allowed), block):
            block_slice = slice(start, start + block)
            _check_raw_kinds(name, calls.kinds[block_slice])
            if not has_observations:
                masks = calls.allowed[block_slice]
                if (masks != _TWO_ANY).any():
                    has_observations = bool((_unordered(masks) != _TWO_ANY).any())
    return has_observations


def _index_transmissions(
    unit: Unit,
) -> tuple[tuple[_Edge, ...], tuple[_IndexedTrio, ...]]:
    """Index parent-child links and trios in unit order."""
    index = {node: i for i, node in enumerate(unit.people)}
    edges = []
    trios = []
    for child, node in enumerate(unit.people):
        mother, father = unit.parents[node]
        if mother is not None:
            edges.append((child, index[mother], 0))
        if father is not None:
            edges.append((child, index[father], 1))
        if mother is not None and father is not None:
            trios.append((child, index[mother], index[father]))
    return tuple(edges), tuple(trios)


def _child_pairs_from_parent(parent: int, copy: int) -> int:
    """Return child pairs whose allele at the given copy the parent can supply."""
    return sum(
        child_pairs
        for child_pairs, parent_pairs in _TRANSMISSION_MASKS[copy]
        if parent & parent_pairs
    )


def _narrow_pair_masks(
    pair_masks: list[int], edges: tuple[_Edge, ...], work: _EdgeBudget
) -> bool:
    """Narrow pair masks in place. Return ``False`` if anyone has no possible pair."""
    changed = True
    while changed:
        work.charge(len(edges))
        changed = False
        for child, parent, copy in edges:
            old_child, old_parent = pair_masks[child], pair_masks[parent]
            child_mask = old_child & _child_pairs_from_parent(old_parent, copy)
            if not child_mask:
                return False
            compatible_parent_pairs = 0
            for child_pairs, parent_pairs in _TRANSMISSION_MASKS[copy]:
                if child_mask & child_pairs:
                    compatible_parent_pairs |= parent_pairs
            parent_mask = old_parent & compatible_parent_pairs
            pair_masks[child], pair_masks[parent] = child_mask, parent_mask
            changed |= child_mask != old_child or parent_mask != old_parent
    return True


def _find_cycle_node(
    pair_masks: list[int], edges: tuple[_Edge, ...], work: _EdgeBudget
) -> int | None:
    """Find a person on a cycle of constraints that still restrict the pairs."""
    work.charge(len(edges))
    component_links = list(range(len(pair_masks)))

    def root(node: int) -> int:
        while node != component_links[node]:
            component_links[node] = component_links[component_links[node]]
            node = component_links[node]
        return node

    for child, parent, copy in edges:
        child_mask, parent_mask = pair_masks[child], pair_masks[parent]
        # Ignore links that allow every combination of remaining pairs.
        if all(
            not (child_mask & child_pairs) or not (parent_mask & ~parent_pairs)
            for child_pairs, parent_pairs in _TRANSMISSION_MASKS[copy]
        ):
            continue
        child_root, parent_root = root(child), root(parent)
        if child_root == parent_root:
            return min((child, parent), key=lambda i: pair_masks[i].bit_count())
        component_links[child_root] = parent_root
    return None


def _find_feasible_branch(
    pair_masks: list[int], edges: tuple[_Edge, ...], work: _EdgeBudget
) -> list[int] | None:
    """Find one feasible branch by fixing allele pairs on cycles."""
    # Choices at each search depth reuse the same masks until a pair is fixed.
    pending: list[tuple[list[int], int, int]] = []
    while True:
        if _narrow_pair_masks(pair_masks, edges, work):
            node = _find_cycle_node(pair_masks, edges, work)
            if node is None:
                # On an acyclic graph, each surviving pair extends to a full solution.
                return pair_masks
            pending.append((pair_masks, node, pair_masks[node]))

        if not pending:
            return None
        pair_masks, node, remaining_pairs = pending.pop()
        pair_bit = remaining_pairs & -remaining_pairs
        if remaining_pairs != pair_bit:
            pending.append((pair_masks, node, remaining_pairs ^ pair_bit))
        pair_masks = pair_masks.copy()
        pair_masks[node] = pair_bit


def _possible_pairs(
    raw_masks: list[int], edges: tuple[_Edge, ...], work: _EdgeBudget
) -> list[int] | None:
    """Find each person's possible pairs, or return ``None`` on contradiction."""
    if all(mask == _TWO_ANY for mask in raw_masks):
        return raw_masks
    pair_masks = raw_masks.copy()
    if not _narrow_pair_masks(pair_masks, edges, work):
        return None
    if _find_cycle_node(pair_masks, edges, work) is None:
        return pair_masks

    # A feasible branch proves support for every pair left in that branch.
    possible = [0] * len(raw_masks)
    for node, mask in enumerate(pair_masks):
        candidates = mask & ~possible[node]
        while candidates:
            pair_bit = candidates & -candidates
            trial_masks = pair_masks.copy()
            trial_masks[node] = pair_bit
            branch_pairs = _find_feasible_branch(trial_masks, edges, work)
            if branch_pairs is not None:
                for i, values in enumerate(branch_pairs):
                    possible[i] |= values
            candidates &= ~(pair_bit | possible[node])
        if not possible[node]:
            return None
    return possible


def _solve_block(
    raw_masks: _Masks,
    edges: tuple[_Edge, ...],
    trios: tuple[_IndexedTrio, ...],
    *,
    max_edge_checks: int,
) -> tuple[_Masks, _Bools, _Bools, dict[_IndexedTrio, _Bools]]:
    """Solve each distinct pattern of observed calls once per block."""
    patterns, pattern_by_locus = np.unique(raw_masks, axis=0, return_inverse=True)
    pattern_by_locus = pattern_by_locus.reshape(-1)
    contradiction = np.zeros(len(patterns), dtype=np.bool_)
    exhausted = np.zeros(len(patterns), dtype=np.bool_)
    conflicts = np.zeros((len(trios), len(patterns)), dtype=np.bool_)
    for i, pattern in enumerate(patterns):
        pair_masks = pattern.tolist()
        try:
            possible_pairs = _possible_pairs(
                pair_masks, edges, _EdgeBudget(max_edge_checks)
            )
        except _SearchExhausted:
            exhausted[i] = True
        else:
            if possible_pairs is not None:
                patterns[i] = possible_pairs
                continue
            contradiction[i] = True

        # A raw trio can prove a contradiction even at the search limit.
        for row, (child, mother, father) in enumerate(trios):
            conflicts[row, i] = not (
                pair_masks[child]
                & _child_pairs_from_parent(pair_masks[mother], 0)
                & _child_pairs_from_parent(pair_masks[father], 1)
            )
    contradiction |= conflicts.any(axis=0)
    exhausted &= ~contradiction
    trio_flags = {
        trio: flags[pattern_by_locus]
        for trio, flags in zip(trios, conflicts, strict=True)
        if flags.any()
    }
    return (
        patterns[pattern_by_locus].T,
        contradiction[pattern_by_locus],
        exhausted[pattern_by_locus],
        trio_flags,
    )


def project_forced(
    unit: Unit,
    evidence: Mapping[str, _Calls],
    loci: Loci,
    *,
    max_bytes: int,
    max_edge_checks: int = 8_192,
) -> ForcedProjection:
    """Find each person's possible genotypes at aligned autosomal loci.

    Use each tested person's original unordered calls. Missing blocks contribute
    no constraints. A contradiction or an exhausted search preserves the raw
    calls for the entire unit at that locus. A raw trio conflict always proves
    a contradiction, even at the work limit.

    Raises
    ------
    TypeError
        If a limit is not an integer, the axis is not a Loci, or an evidence value
        is not a raw call block.
    ValueError
        If a limit is not positive, the axis or unit is not autosomal, or an evidence
        block is unaligned, inferred, invalid, or outside the unit.
    ProjectionResourceLimit
        If the result and solver workspace exceed the byte limit or allocation fails.
    """
    _check_autosomal_region(unit.region)
    if not isinstance(loci, Loci):
        raise TypeError("loci must be a Loci")
    if loci.chrom == "X":
        raise ValueError("Forced autosomal projection requires an autosomal Loci axis")
    budget = _integer(max_bytes, "max_bytes", 1)
    edge_budget = _integer(max_edge_checks, "max_edge_checks", 1)
    locus_count = len(loci.pos)
    person_count = len(unit.people)
    try:
        _check_evidence(unit, evidence, loci)
        # Mutable buffers coexist with their immutable copies when the result is built.
        output_bytes = 2 * _forced_result_bytes(unit, locus_count, include_trios=False)
        needed = output_bytes + 4096
        if budget < needed:
            raise ProjectionResourceLimit(
                f"max_bytes={budget} cannot fit projection result (need {needed} bytes)"
            )
        block = None
        if _has_observations(evidence, budget):
            block = _block_size(
                person_count,
                locus_count,
                budget,
                result_bytes=2
                * _forced_result_bytes(unit, locus_count, include_trios=True),
            )
        return _solve_unit(unit, evidence, loci, block, edge_budget)
    except ProjectionResourceLimit:
        raise
    except MemoryError as error:
        raise ProjectionResourceLimit(
            f"Could not allocate projection result or solver workspace under max_bytes={budget}"
        ) from error


def _solve_unit(
    unit: Unit,
    evidence: Mapping[str, _Calls],
    loci: Loci,
    block: int | None,
    max_edge_checks: int,
) -> ForcedProjection:
    """Solve the unit in blocks and collect its results."""
    person_count, locus_count = len(unit.people), len(loci.pos)
    allowed = np.full((person_count, locus_count), _TWO_ANY, dtype=np.uint32)
    contradiction = np.zeros(locus_count, dtype=np.bool_)
    search_exhausted = np.zeros(locus_count, dtype=np.bool_)
    trio_flags: dict[_IndexedTrio, _Bools] = {}
    if block is not None:
        edges, trios = _index_transmissions(unit)
        calls_by_row = tuple(
            (i, evidence[name])
            for i, node in enumerate(unit.people)
            if (name := unit.original[node]) is not None and name in evidence
        )
        for start in range(0, locus_count, block):
            stop = min(start + block, locus_count)
            span = slice(start, stop)
            raw_masks = np.full((stop - start, person_count), _TWO_ANY, dtype=np.uint32)
            for i, calls in calls_by_row:
                raw_masks[:, i] = _unordered(calls.allowed[span])
            if (raw_masks == _TWO_ANY).all():
                continue
            allowed[:, span], contradiction[span], search_exhausted[span], conflicts = (
                _solve_block(raw_masks, edges, trios, max_edge_checks=max_edge_checks)
            )
            for trio, flags in conflicts.items():
                if trio not in trio_flags:
                    trio_flags[trio] = np.zeros(locus_count, dtype=np.bool_)
                trio_flags[trio][span] = flags

    people = unit.people
    contradictions_by_trio: dict[_Trio, _Bools] = {
        (people[child], people[mother], people[father]): _readonly(flags)
        for (child, mother, father), flags in trio_flags.items()
    }
    return ForcedProjection(
        loci,
        people,
        _readonly(allowed),
        _readonly(contradiction),
        _readonly(search_exhausted),
        MappingProxyType(contradictions_by_trio),
    )
