"""Calculate shared DNA from aligned calls and a genetic map."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import combinations
from numbers import Real
from typing import cast

import numpy as np
import numpy.typing as npt
import pandas as pd

from lineage import _grch37
from lineage.maps import GeneticMap
from lineage.reconstruction._validation import _integer
from lineage.reconstruction.encoding import _Calls, _copies_of, _dosage
from lineage.results import SharedDNA, _copy_frame
from lineage.types import SegmentFilter

__all__ = ["find_shared_dna"]

_CM_TOLERANCE = 1e-9


def find_shared_dna(
    people: Mapping[str, Mapping[str, _Calls]],
    genetic_map: GeneticMap,
    *,
    min_subsegment_cm: float,
    min_segment_snps: int,
    max_gap_cm: float,
    max_gap_bp: int,
    min_segment_cm: float | None = None,
    filters: Sequence[SegmentFilter] = (),
) -> SharedDNA:
    """Find shared DNA segments on aligned loci.

    See ``Lineage.find_shared_dna`` for the matching limits and joining
    rules.

    Parameters
    ----------
    people : mapping
        Aligned calls in participant order for at least two people.
    genetic_map : GeneticMap
        Map used to interpolate the genetic position of each locus.
    min_subsegment_cm : float
    min_segment_snps : int
    max_gap_cm : float
    max_gap_bp : int
    min_segment_cm : float or None, optional
    filters : sequence of SegmentFilter, optional
        Keep masks over the common chromosome axes. Each callback receives a
        fresh frame indexed by merged rsID or a ``<chrom>:<pos>`` placeholder for
        unnamed loci. Its columns are chrom, pos and one genotype per person,
        starting at genotype0. Masks with the same index order are positional.
        Preserve row order when giving different decisions to repeated labels.

    Returns
    -------
    SharedDNA
        Candidate segments and jointly callable autosomal length.
    """
    if len(people) < 2:
        raise ValueError("Shared DNA requires at least two individuals")
    min_subsegment_cm = _distance(min_subsegment_cm, "min_subsegment_cm")
    if min_segment_cm is not None:
        min_segment_cm = _distance(min_segment_cm, "min_segment_cm")
    max_gap_cm = _distance(max_gap_cm, "max_gap_cm")
    min_segment_snps = _integer(min_segment_snps, "min_segment_snps", 0)
    max_gap_bp = _integer(max_gap_bp, "max_gap_bp", 0)

    regions: list[tuple[str, int, int]] = []
    callbacks: list[SegmentFilter] = []
    strand = False
    for keep in filters:
        if isinstance(keep, _ExcludeRegions):
            regions.extend(keep._validated())
        elif keep is _keep_strand_unambiguous:
            strand = True
        else:
            callbacks.append(keep)

    blocks = tuple(people.values())
    for person in blocks:
        for chrom, call in person.items():
            if call.loci.chrom != chrom:
                raise ValueError(
                    f"Calls keyed as chromosome {chrom} have loci on {call.loci.chrom}"
                )
    axes = {
        chrom: tuple(person[chrom] for person in blocks)
        for chrom in _grch37.LENGTHS
        if all(chrom in person for person in blocks)
    }
    for chrom, calls in axes.items():
        loci = calls[0].loci
        if any(
            call.loci is not loci
            and (
                not np.array_equal(call.loci.pos, loci.pos)
                or not np.array_equal(call.loci.rsid, loci.rsid)
            )
            for call in calls[1:]
        ):
            raise ValueError(
                f"Align the calls on chromosome {chrom} before comparing them"
            )
    masks = _filter_masks(axes, callbacks, strand) if callbacks or strand else {}
    one: list[pd.DataFrame] = []
    two: list[pd.DataFrame] = []
    discrepancies: list[pd.DataFrame] = []
    one_rsids: list[str] = []
    two_rsids: list[str] = []
    skipped: list[str] = []
    mapped = False
    callable_cm = 0.0
    gap_limit = max_gap_cm + _CM_TOLERANCE if max_gap_cm > 0 else 0.0

    for chrom, calls in axes.items():
        loci = calls[0].loci
        dosage = [_dosage(call.allowed) for call in calls]
        copies = [int(_copies_of(call.allowed[:1])[0]) for call in calls]
        keep_rows = np.ones(len(loci.pos), dtype=bool)
        for dose, count in zip(dosage, copies, strict=True):
            keep_rows &= _complete_calls(dose, count)
        if chrom in masks:
            keep_rows &= masks[chrom]

        pos = calls[0].loci.pos
        excluded = [(start, end) for region, start, end in regions if region == chrom]
        if chrom == "X":
            excluded.extend((_grch37.PAR1, _grch37.PAR2))
        for start, end in excluded:
            keep_rows &= ~_within_region(pos, start, end)

        if not keep_rows.any():
            continue
        if chrom not in genetic_map.regions:
            skipped.append(chrom)
            continue
        mapped = True

        pos = pos[keep_rows]
        cm = genetic_map.cm(chrom, pos)
        gaps = np.diff(cm)
        linked = (gaps <= gap_limit) & (np.diff(pos) <= max_gap_bp)
        for start, end in excluded:
            linked &= ~((pos[:-1] < start) & (pos[1:] > end))
        if chrom != "X":
            callable_cm += float(gaps[linked].sum())

        can_bridge = (
            linked[:-1]
            & linked[1:]
            & (cm[2:] - cm[:-2] <= gap_limit)
            & (pos[2:] - pos[:-2] <= max_gap_bp)
        )
        observed = [dose[:, keep_rows] for dose in dosage]
        one_match = np.ones(len(pos), dtype=bool)
        two_match = np.ones(len(pos), dtype=bool)
        two_possible = all(count == 2 for count in copies)
        for first, second in combinations(observed, 2):
            one_match &= ((first > 0) & (second > 0)).any(axis=0)
            if two_possible:
                two_match &= (first == second).all(axis=0)

        one_frame, one_at = _segments(
            chrom,
            pos,
            cm,
            linked,
            can_bridge,
            one_match,
            min_subsegment_cm,
            min_segment_snps,
            min_segment_cm,
        )
        one.append(one_frame)
        two_at = np.empty(0, dtype=np.intp)
        if two_possible:
            two_frame, two_at = _segments(
                chrom,
                pos,
                cm,
                linked,
                can_bridge,
                two_match,
                min_subsegment_cm,
                min_segment_snps,
                min_segment_cm,
            )
            two.append(two_frame)
        if one_at.size or two_at.size:
            names = loci.rsid[keep_rows]
            one_rsids.extend(_rsid_labels(chrom, pos[one_at], names[one_at]).tolist())
            two_rsids.extend(_rsid_labels(chrom, pos[two_at], names[two_at]).tolist())
            either = np.union1d(one_at, two_at)
            discrepancies.append(
                pd.DataFrame(
                    {
                        "chrom": chrom,
                        "pos": pos[either],
                        "rsid": pd.Series(names[either], dtype=object),
                    }
                )
            )

    if skipped and not mapped:
        raise ValueError(
            f"Genetic map {genetic_map.name!r} has no map for jointly called regions "
            f"{', '.join(skipped)}. Supply a map covering at least one of them."
        )
    return SharedDNA(
        individuals=tuple(people),
        one_chrom=_segment_table(one),
        two_chrom=_segment_table(two),
        discrepant_snps=(
            pd.concat(discrepancies, ignore_index=True)
            if discrepancies
            else pd.DataFrame(
                {
                    "chrom": pd.Series(dtype=str),
                    "pos": pd.Series(dtype=np.uint32),
                    "rsid": pd.Series(dtype=object),
                }
            )
        ),
        one_chrom_rsids=pd.Index(one_rsids, name="rsid"),
        two_chrom_rsids=pd.Index(two_rsids, name="rsid"),
        callable_cm=callable_cm,
        parameters={
            "min_subsegment_cm": min_subsegment_cm,
            "min_segment_snps": min_segment_snps,
            "max_gap_cm": max_gap_cm,
            "max_gap_bp": max_gap_bp,
            "min_segment_cm": min_segment_cm,
            "filters": tuple(
                str(getattr(keep, "__name__", type(keep).__name__))
                for keep in callbacks
            ),
            "exclude_regions": tuple(regions),
            "exclude_strand_ambiguous": strand,
            "genetic_map": genetic_map.name,
            "genetic_map_sha256": genetic_map.sha256,
            "skipped_regions": tuple(skipped),
        },
    )


def _distance(value: object, name: str) -> float:
    if (
        type(value) not in _grch37._BOOLS
        and not isinstance(value, np.timedelta64)
        and isinstance(value, Real)
    ):
        try:
            distance = float(value)
        except OverflowError:
            pass
        else:
            if math.isfinite(distance) and (distance > 0 or value == 0):
                return distance
    raise ValueError(f"{name} must be a finite nonnegative number")


def _complete_calls(dosage: npt.NDArray[np.int8], copies: int) -> npt.NDArray[np.bool_]:
    return cast(npt.NDArray[np.bool_], dosage.sum(axis=0) == copies)


def _exclusion_bounds(
    start: object, end: object, region: object, *, zero_based_start: bool = False
) -> tuple[int, int]:
    """Validate endpoints and return a positive, inclusive interval."""
    try:
        first = _integer(start, "start", 0 if zero_based_start else 1)
        if zero_based_start:
            first += 1
        last = _integer(end, "end", 1)
        if first <= last:
            return first, last
    except (TypeError, ValueError):
        pass
    raise ValueError(f"Invalid region: {region!r}")


def _within_region(
    pos: npt.NDArray[np.uint32 | np.int64], start: int, end: int
) -> npt.NDArray[np.bool_]:
    return (pos >= start) & (pos <= end)


def _rsid_labels(
    chrom: str, pos: npt.NDArray[np.uint32], rsids: npt.NDArray[np.object_]
) -> npt.NDArray[np.object_]:
    unnamed = pd.isna(rsids)
    if unnamed.any():
        rsids = rsids.copy()
        rsids[unnamed] = f"{chrom}:" + pos[unnamed].astype(str).astype(object)
    return rsids


def _filter_masks(
    axes: Mapping[str, tuple[_Calls, ...]],
    callbacks: Sequence[SegmentFilter],
    strand: bool,
) -> dict[str, npt.NDArray[np.bool_]]:
    if not axes:
        return {}
    frames = []
    for chrom, calls in axes.items():
        loci = calls[0].loci
        rsids = _rsid_labels(chrom, loci.pos, loci.rsid) if callbacks else loci.rsid
        frame = pd.DataFrame(
            {"chrom": chrom, "pos": loci.pos}, index=pd.Index(rsids, name="rsid")
        )
        for i, call in enumerate(calls):
            dosage = _dosage(call.allowed)
            complete = _complete_calls(dosage, int(_copies_of(call.allowed[:1])[0]))
            genotype = np.full(len(loci.pos), "", dtype="U2")
            for base, dose in zip("ACGT", dosage, strict=True):
                genotype = np.char.add(genotype, np.take(["", base, base * 2], dose))
            frame[f"genotype{i}"] = pd.Series(
                genotype, index=frame.index, dtype=str
            ).where(complete)
        frames.append(frame)

    common = pd.concat(frames)
    keep_rows = np.ones(len(common), dtype=bool)
    if strand:
        keep_rows &= _keep_strand_unambiguous(common).to_numpy(dtype=bool)
    for callback in callbacks:
        mask = callback(_copy_frame(common))
        if not mask.index.equals(common.index) and mask.index.has_duplicates:
            calls_per_rsid = mask.groupby(level=0, sort=False, dropna=False)
            if calls_per_rsid.nunique(dropna=False).gt(1).any():
                raise ValueError(
                    "A reordered filter mask has conflicting calls for an rsID"
                )
            mask = mask.loc[~mask.index.duplicated()]
        if not pd.api.types.is_bool_dtype(mask) or (
            not mask.index.equals(common.index)
            and not common.index.isin(mask.index).all()
        ):
            raise ValueError("A filter must return a boolean keep mask for every locus")
        keep_rows &= mask.reindex(common.index).to_numpy(dtype=bool, na_value=False)
    offsets = np.cumsum([len(frame) for frame in frames[:-1]])
    return dict(zip(axes, np.split(keep_rows, offsets), strict=True))


def _meets_minimum_cm(
    lengths: npt.NDArray[np.float64], minimum: float
) -> npt.NDArray[np.bool_]:
    """Return True for spans meeting the minimum within roundoff."""
    qualifies = lengths >= minimum - _CM_TOLERANCE
    if minimum > 0:
        qualifies &= lengths > 0
    return qualifies


def _segments(
    chrom: str,
    pos: npt.NDArray[np.uint32],
    cm: npt.NDArray[np.float64],
    linked: npt.NDArray[np.bool_],
    can_bridge: npt.NDArray[np.bool_],
    matches: npt.NDArray[np.bool_],
    min_subsegment_cm: float,
    min_segment_snps: int,
    min_segment_cm: float | None,
) -> tuple[pd.DataFrame, npt.NDArray[np.intp]]:
    joined = linked & matches[:-1] & matches[1:]
    starts = np.flatnonzero(matches & ~np.r_[False, joined])
    ends = np.flatnonzero(matches & ~np.r_[joined, False])
    qualifies = _meets_minimum_cm(cm[ends] - cm[starts], min_subsegment_cm)
    starts, ends = starts[qualifies], ends[qualifies]
    counts = ends - starts + 1

    # Exactly one evaluated locus must separate the subsegments.
    # The two links also ensure no excluded interval lies inside the stitch.
    neighbors = np.flatnonzero(starts[1:] - ends[:-1] == 2)
    neighbors = neighbors[can_bridge[ends[neighbors]] & ~matches[ends[neighbors] + 1]]
    stitch = np.zeros(max(len(starts) - 1, 0), dtype=bool)
    stitch[neighbors] = True
    group_starts = np.flatnonzero(~np.r_[False, stitch][: len(starts)])
    group_ends = np.flatnonzero(~np.r_[stitch, False][: len(starts)])
    discrepant = ends[neighbors] + 1
    support = np.add.reduceat(counts, group_starts)
    start, end = starts[group_starts], ends[group_ends]
    lengths = cm[end] - cm[start]
    passed = support >= min_segment_snps
    if min_segment_cm is not None:
        passed &= _meets_minimum_cm(lengths, min_segment_cm)
    discrepant = discrepant[passed[np.searchsorted(group_ends, neighbors)]]
    support = support[passed]
    return pd.DataFrame(
        {
            "chrom": pd.Series(chrom, index=pd.RangeIndex(len(support)), dtype=str),
            "start": pos[start[passed]],
            "end": pos[end[passed]],
            "cMs": lengths[passed],
            "snps": support,
        }
    ), discrepant


def _segment_table(frames: list[pd.DataFrame]) -> pd.DataFrame:
    fields = {
        "chrom": str,
        "start": np.uint32,
        "end": np.uint32,
        "cMs": np.float64,
        "snps": np.int64,
    }
    result = (
        pd.concat(frames, ignore_index=True)
        if frames
        else pd.DataFrame(
            {name: pd.Series(dtype=dtype) for name, dtype in fields.items()}
        )
    )
    result.index = pd.RangeIndex(1, len(result) + 1, name="segment")
    return result


def _get_alleles(genotypes: pd.Series[str]) -> npt.NDArray[np.uint32]:
    """Get the first two alleles of each genotype as character codes.

    Comparing alleles as arrays of character codes is much faster than comparing
    characters of genotype strings with the pandas ``.str`` accessor.

    Parameters
    ----------
    genotypes : pandas.Series
        genotypes (e.g., "AG", or "A" for one allele)

    Returns
    -------
    numpy.ndarray
        (n, 2) array of character codes, where 0 indicates no allele
    """
    return genotypes.fillna("").to_numpy(dtype="U2").view(np.uint32).reshape(-1, 2)


def _no_shared_allele(
    alleles1: npt.NDArray[np.uint32], alleles2: npt.NDArray[np.uint32]
) -> npt.NDArray[np.bool_]:
    """Flag genotypes that don't share an allele (character codes from `_get_alleles`)."""
    no_shared = ~(
        (alleles1[:, :, np.newaxis] == alleles2[:, np.newaxis, :])
        & (alleles1[:, :, np.newaxis] != 0)
    ).any(axis=(1, 2))
    return cast(npt.NDArray[np.bool_], no_shared)


def _is_strand_ambiguous(df: pd.DataFrame, cols: Sequence[str]) -> pd.Series[bool]:
    """Flag strand-ambiguous (A/T and C/G) SNPs.

    A SNP is strand-ambiguous if the alleles observed across all genotype columns are
    exactly A and T, or exactly C and G; for these SNPs, a genotype reported relative to
    the opposite strand looks like a valid genotype rather than an error.

    Parameters
    ----------
    df : pandas.DataFrame
        SNPs with a genotype column for each individual
    cols : list of str
        genotype columns

    Returns
    -------
    pandas.Series
        True for each strand-ambiguous SNP
    """
    alleles = {
        base: np.stack(
            [df[col].str.contains(base, na=False).to_numpy(dtype=bool) for col in cols]
        ).any(axis=0)
        for base in "ACGT"
    }

    return pd.Series(
        (alleles["A"] & alleles["T"] & ~alleles["C"] & ~alleles["G"])
        | (alleles["C"] & alleles["G"] & ~alleles["A"] & ~alleles["T"]),
        index=df.index,
    )


def _keep_strand_unambiguous(df: pd.DataFrame) -> pd.Series[bool]:
    cols = df.filter(regex=r"^genotype[0-9]+$").columns.tolist()
    return ~_is_strand_ambiguous(df, cols)


@dataclass(frozen=True, slots=True)
class _ExcludeRegions:
    regions: tuple[tuple[str, int, int], ...]

    def _validated(self) -> tuple[tuple[str, int, int], ...]:
        return tuple(
            (region[0], *_exclusion_bounds(region[1], region[2], region))
            for region in self.regions
        )

    def __call__(self, df: pd.DataFrame) -> pd.Series[bool]:
        """Keep SNPs outside the resolved regions."""
        in_regions = np.zeros(len(df), dtype=bool)
        chromosomes = df["chrom"].to_numpy()
        positions = df["pos"].to_numpy()
        for chrom, start, end in self._validated():
            in_regions |= (chromosomes == chrom) & _within_region(positions, start, end)
        return pd.Series(~in_regions, index=df.index, dtype=bool)
