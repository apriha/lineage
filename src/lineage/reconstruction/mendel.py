"""Pointwise Mendelian transmission on aligned genotype calls."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
import numpy.typing as npt

from lineage.reconstruction.encoding import (
    _ASSERTED,
    _BASES,
    _CARRIES,
    _FORCED,
    _GENOTYPE,
    _HOLDS,
    _MISSING,
    _NO_COPY,
    _ORIGIN,
    _PHASE,
    _UNRESTRICTED,
    _Bools,
    _Calls,
    _copies_of,
    _DerivedCalls,
    _dosage,
    _has_inferred_kinds,
    _Masks,
    _pair,
)
from lineage.types import Sex

_Alleles = npt.NDArray[np.uint8]


@dataclass(frozen=True, eq=False, slots=True)
class MendelResult:
    """Child calls, transmission masks in ACGT bit order, and conflict flags.

    The masks track maternal and paternal transmission regardless of retained source
    assertions. A zero mask indicates a contradiction or an absent transmission,
    as with the paternal mask for a son's X.
    """

    child: _Calls
    from_mother: _Alleles
    from_father: _Alleles
    contradiction: _Bools
    phase_conflict: _Bools


def transmit(
    child: _Calls,
    mother: _Calls | None,
    father: _Calls | None,
    *,
    child_sex: Sex | None,
    region: Literal["autosome", "x"],
) -> MendelResult:
    """Resolve feasible transmissions from each available parent at every locus."""
    if region not in ("autosome", "x"):
        raise ValueError(f"Unknown Mendelian region {region!r}")
    x = region == "x"
    if x != (child.loci.chrom == "X"):
        raise ValueError(
            f"Region {region!r} does not match chromosome {child.loci.chrom}"
        )
    if child_sex is not None and not isinstance(child_sex, Sex):
        raise ValueError(f"child_sex must be a Sex or None, got {child_sex!r}")
    if x and child_sex is None:
        raise ValueError("X transmission requires a known child_sex")
    son_x = x and child_sex is Sex.MALE
    copies = 1 if son_x else 2
    if son_x:
        father = None
    for role, calls, expected in (
        ("child", child, copies),
        ("mother", mother, 2),
        ("father", father, 1 if x else 2),
    ):
        if calls is None:
            continue
        if calls.loci is not child.loci:
            raise ValueError(f"The {role} must share the child's Loci axis")
        if _copies_of(calls.allowed[:1])[0] != expected:
            raise ValueError(
                f"The {role} must have {expected} copies in region {region}"
            )
        if isinstance(calls, _DerivedCalls) or _has_inferred_kinds(calls.kinds):
            raise ValueError(f"The {role} has inferred evidence")

    raw_transposed = _transpose(child.allowed) if copies == 2 else child.allowed
    raw = child.allowed | raw_transposed
    feasible = _feasible(raw, mother, father, copies)
    contradiction = feasible == 0
    maternal = _project(feasible, 0)
    paternal = _project(feasible, 1)
    forced = _singleton(maternal) | _singleton(paternal)

    allowed = np.where(contradiction, raw, feasible)
    kinds = child.kinds.copy()
    gained = _forced_genotype_gain(raw, allowed, _dosage(allowed), copies=copies)
    kinds[gained, _GENOTYPE] = _FORCED
    calls, phase_conflict = _finalize_calls(
        child, raw_transposed, forced, allowed, kinds, copies=copies
    )
    for array in (maternal, paternal, contradiction, phase_conflict):
        array.setflags(write=False)
    return MendelResult(calls, maternal, paternal, contradiction, phase_conflict)


def _forced_genotype_gain(
    raw: _Masks,
    allowed: _Masks,
    dosage: npt.NDArray[np.int8],
    *,
    copies: int,
) -> _Bools:
    """Say where constraints narrow an unknown domain or force another copy."""
    narrowed = (raw == _UNRESTRICTED[copies]) & (allowed != raw)
    gained: _Bools = narrowed | (dosage > _dosage(raw)).any(axis=0)
    return gained


def _finalize_calls(
    child: _Calls,
    raw_transposed: _Masks,
    forced: _Bools,
    allowed: _Masks,
    kinds: npt.NDArray[np.uint8],
    *,
    copies: int,
) -> tuple[_DerivedCalls, _Bools]:
    """Finalize origin, phase and missing kinds on a resolved call block."""
    kinds[forced, _ORIGIN] = _FORCED
    kinds[:, _PHASE] = _MISSING
    sets = np.full(len(allowed), -1, dtype=np.int32)
    phase_conflict = np.zeros(len(allowed), dtype=np.bool_)
    if copies == 2:
        kinds[forced, _PHASE] = _FORCED
        sets[forced] = 0
        _keep_assertions(
            child, raw_transposed, forced, allowed, kinds, sets, phase_conflict
        )
    kinds[allowed == _UNRESTRICTED[copies], _GENOTYPE] = _MISSING
    return _DerivedCalls(child.loci, allowed, sets, kinds), phase_conflict


def _transpose(allowed: _Masks) -> _Masks:
    """Swap the two copies at all diploid loci."""
    transposed = np.zeros_like(allowed)
    for a in range(len(_BASES)):
        for b in range(len(_BASES)):
            transposed |= np.where((allowed & _pair(a, b)) != 0, _pair(b, a), 0).astype(
                np.uint32
            )
    return transposed


def _unordered(allowed: _Masks) -> _Masks:
    """Include both copy orders for every allowed diploid pair."""
    return allowed | _transpose(allowed)


def _transmissible(parent: _Calls | None, base: int) -> _Bools | bool:
    """Say where a parent's domain permits transmission of a base."""
    if parent is None:
        return True
    possible: _Bools = (parent.allowed & _CARRIES[base]) != 0
    return possible


def _feasible(
    raw: _Masks, mother: _Calls | None, father: _Calls | None, copies: int
) -> _Masks:
    """Keep every child pair supported by the child and the contributing parents."""
    feasible = np.zeros_like(raw)
    bases = range(len(_BASES))
    paternal = (
        [(base, _transmissible(father, base)) for base in bases]
        if copies == 2
        else [(_NO_COPY, True)]
    )
    for a in bases:
        maternal = _transmissible(mother, a)
        for b, permitted in paternal:
            feasible |= np.where(maternal & permitted, raw & _pair(a, b), np.uint32(0))
    return feasible


def _project(allowed: _Masks, copy: int) -> _Alleles:
    """Collect the possible base values on one copy into four-bit masks."""
    projection = np.zeros(len(allowed), dtype=np.uint8)
    for base in range(len(_BASES)):
        projection[(allowed & _HOLDS[copy][base]) != 0] |= 1 << base
    return projection


def _singleton(alleles: _Alleles) -> _Bools:
    """Say where a mask contains exactly one base."""
    singleton: _Bools = (alleles != 0) & ((alleles & (alleles - 1)) == 0)
    return singleton


def _keep_assertions(
    child: _Calls,
    raw_transposed: _Masks,
    forced: _Bools,
    allowed: _Masks,
    kinds: npt.NDArray[np.uint8],
    sets: npt.NDArray[np.int32],
    phase_conflict: _Bools,
) -> None:
    asserted = np.flatnonzero(child.kinds[:, _PHASE] == _ASSERTED)
    if len(asserted) == 0:
        return
    identities, group = np.unique(child.phase_set[asserted], return_inverse=True)
    overlap = asserted[forced[asserted]]
    fits = np.ones(len(identities), dtype=np.bool_)
    fits_swapped = fits.copy()
    np.logical_and.at(
        fits, group[forced[asserted]], (allowed[overlap] & child.allowed[overlap]) != 0
    )
    np.logical_and.at(
        fits_swapped,
        group[forced[asserted]],
        (allowed[overlap] & raw_transposed[overlap]) != 0,
    )
    phase_conflict[asserted] = ~(fits | fits_swapped)[group]

    kept = asserted[~forced[asserted] & ~phase_conflict[asserted]]
    _, first, groups = np.unique(
        child.phase_set[kept], return_index=True, return_inverse=True
    )
    numbers = np.empty(len(first), dtype=np.int32)
    numbers[np.argsort(first)] = np.arange(1, len(first) + 1, dtype=np.int32)
    sets[kept] = numbers[groups]
    kinds[kept, _PHASE] = _ASSERTED
    allowed[kept] = _unordered(allowed[kept]) & child.allowed[kept]
