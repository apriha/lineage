"""Calculate shared DNA from SNP frames and a genetic map."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from itertools import combinations
from typing import TypedDict, cast

import numpy as np
import numpy.typing as npt
import pandas as pd

from lineage import _grch37
from lineage.maps import GeneticMap
from lineage.results import SharedDNA, _copy_frame
from lineage.types import SegmentFilter, Sex

__all__ = ["find_shared_dna"]


class _Segment(TypedDict):
    chrom: str
    start: int
    end: int
    cMs: float
    snps: np.intp


def find_shared_dna(
    frames: Sequence[pd.DataFrame],
    names: Sequence[str],
    sexes: Sequence[Sex | None],
    genetic_map: GeneticMap,
    *,
    cm_threshold: float,
    snp_threshold: int,
    filters: Sequence[SegmentFilter] = (),
) -> SharedDNA:
    """Find candidate segments compatible with sharing one or both copies.

    Parameters
    ----------
    frames : sequence of pandas.DataFrame
        GRCh37 SNPs indexed by rsID. Common rows use the first frame's
        chromosome, position and order.
    names, sexes : sequences of str and of Sex or None
        The individuals' names and sexes in frame order.
    genetic_map : GeneticMap
        Recombination rates for the comparison.
    cm_threshold : float
        Each run must exceed this length in cM before stitching.
    snp_threshold : int
        Each segment must exceed this SNP count after stitching.
    filters : sequence of SegmentFilter, optional
        Each filter returns a keep mask for the common loci. Its frame has
        ``chrom``, ``pos`` and one genotype column per individual, starting
        with ``genotype0``. Custom masks are intersected. A reordered mask
        must agree across entries with the same rsID. Region exclusions
        retain break loci even when a custom mask would drop them.
        Strand ambiguity filtering removes loci even in excluded regions.

    Returns
    -------
    SharedDNA
        Candidate segments and the discrepant loci they span.
    """
    # generate a list of dynamically named columns for each individual's genotype
    # (e.g., genotype0, genotype1, etc).
    cols = [f"genotype{i}" for i in range(len(frames))]

    # set the reference SNPs to compare to be that of the first individual
    df = frames[0]
    df = df.rename(columns={"genotype": cols[0]})

    # build-up a dataframe of SNPs that are common to all individuals
    for i, frame in enumerate(frames[1:]):
        # join SNPs for all individuals
        df = df.join(frame["genotype"], how="inner")
        df = df.rename(columns={"genotype": cols[i + 1]})

    excluded_regions: list[tuple[str, int, int]] = []
    filter_names: list[str] = []
    exclude_strand_ambiguous = False
    keep_rows: pd.Series[bool] | None = None
    for keep in filters:
        if isinstance(keep, _ExcludeRegions):
            excluded_regions.extend(keep.regions)
        elif keep is _keep_strand_unambiguous:
            exclude_strand_ambiguous = True
        else:
            # Align and validate the callback mask with pandas before intersecting.
            callback_rows = pd.Series(False, index=df.index, dtype=bool)
            mask = keep(_copy_frame(df))
            if not mask.index.equals(df.index) and mask.index.has_duplicates:
                calls_per_rsid = mask.groupby(level=0, sort=False, dropna=False)
                if calls_per_rsid.nunique(dropna=False).gt(1).any():
                    raise ValueError(
                        "A reordered filter mask has conflicting calls for an rsID"
                    )
                mask = mask.loc[~mask.index.duplicated()]
            callback_rows.loc[mask] = True
            keep_rows = (
                callback_rows if keep_rows is None else keep_rows & callback_rows
            )
            filter_names.append(str(getattr(keep, "__name__", type(keep).__name__)))

    strand_keep = _keep_strand_unambiguous(df) if exclude_strand_ambiguous else None
    df["excluded"] = False
    if excluded_regions:
        df["excluded"] = ~_ExcludeRegions(tuple(excluded_regions))(df)
        # Region exclusions must remain as breaks even when a custom filter drops them.
        if keep_rows is not None:
            keep_rows = keep_rows | df["excluded"]

    if strand_keep is not None:
        # Strand ambiguity removes the locus even inside an excluded region.
        keep_rows = strand_keep if keep_rows is None else keep_rows & strand_keep
    if keep_rows is not None:
        df = df.loc[keep_rows]

    # set a flag for if one individual is male (i.e., only one chromosome match on the X
    # chromosome is possible in the non-PAR region)
    one_x_chrom = Sex.MALE in sexes
    genetic_map_dfs = genetic_map.tables

    distances = []
    chroms_to_drop = []
    for chrom_key, chrom_df in df.groupby("chrom", sort=False):
        chrom = cast(str, chrom_key)
        if chrom == "X":
            x_tables = [
                genetic_map_dfs[region]
                for region in ("X_par1", "X", "X_par2")
                if region in genetic_map_dfs
            ]
            if not x_tables:
                chroms_to_drop.append(chrom)
                continue
            chrom_map = pd.concat(x_tables, ignore_index=True)
        elif chrom in _grch37.LENGTHS and chrom in genetic_map_dfs:
            chrom_map = genetic_map_dfs[chrom]
        else:
            chroms_to_drop.append(chrom)
            continue

        distances.append(
            _compute_snp_distances(pd.DataFrame(chrom_df["pos"]), chrom_map)
        )

    # drop chromosomes without genetic distance data (e.g., chroms MT, PAR, etc.)
    for chrom in chroms_to_drop:
        df = df.drop(df.loc[df["chrom"] == chrom].index)

    # determine the genetic distance between each SNP using the specified genetic map
    snp_distances = pd.concat(distances)

    # extract the column "cM_from_prev_snp" from the result and add that to the dataframe
    # of SNPs common to all individuals; now we have the genetic distance between each SNP
    df["cM_from_prev_snp"] = snp_distances["cM_from_prev_snp"]

    # now we apply a mask for whether all individuals match on one or two chromosomes...
    # first, set all rows for these masks to True
    one_chrom_match = np.ones(len(df), dtype=bool)
    two_chrom_match = np.ones(len(df), dtype=bool)

    # get the alleles of each individual once, as arrays of character codes
    alleles = {col: _get_alleles(df[col]) for col in cols}
    notnull = {col: df[col].notnull().to_numpy() for col in cols}

    for genotype1, genotype2 in combinations(cols, 2):
        both_notnull = notnull[genotype1] & notnull[genotype2]

        # determine where individuals share an allele on one chromosome (i.e., set to False
        # when at least one allele doesn't match for all individuals)
        one_chrom_match &= ~(
            both_notnull & _no_shared_allele(alleles[genotype1], alleles[genotype2])
        )

        # determine where individuals share alleles on two chromosomes (i.e., set to False
        # when two alleles don't match for all individuals)
        two_chrom_match &= ~(
            both_notnull & ~_same_genotype(alleles[genotype1], alleles[genotype2])
        )

    df["one_chrom_match"] = one_chrom_match
    df["two_chrom_match"] = two_chrom_match

    # SNPs in excluded regions never match, and segments aren't stitched across them
    if excluded_regions:
        df.loc[df["excluded"], ["one_chrom_match", "two_chrom_match"]] = False

    # genotype columns are no longer required for calculation
    df = df.drop(cols, axis=1)

    # find shared DNA on one chrom
    one_chrom_shared_dna, one_chrom_discrepant_snps, one_chrom_loci = (
        _segments_by_chromosome(
            df[["chrom", "pos", "cM_from_prev_snp", "excluded", "one_chrom_match"]],
            cm_threshold,
            snp_threshold,
            one_x_chrom,
        )
    )
    # find shared DNA on two chroms
    two_chrom_shared_dna, two_chrom_discrepant_snps, two_chrom_loci = (
        _segments_by_chromosome(
            df[["chrom", "pos", "cM_from_prev_snp", "excluded", "two_chrom_match"]],
            cm_threshold,
            snp_threshold,
            one_x_chrom,
        )
    )

    discrepant_loci = one_chrom_loci | two_chrom_loci
    if discrepant_loci:
        # Narrow to candidate rsIDs before checking chromosome and rsID together.
        rsids = one_chrom_discrepant_snps.append(two_chrom_discrepant_snps)
        candidates = df.loc[df.index.isin(rsids), ["chrom", "pos"]]
        discrepant = candidates.loc[
            [
                (chrom, rsid) in discrepant_loci
                for chrom, rsid in zip(
                    candidates["chrom"], candidates.index, strict=True
                )
            ]
        ]
    else:
        discrepant = df.iloc[:0][["chrom", "pos"]]
    discrepant = discrepant.rename_axis("rsid").reset_index()[["chrom", "pos", "rsid"]]
    return SharedDNA(
        individuals=tuple(names),
        one_chrom=one_chrom_shared_dna,
        two_chrom=two_chrom_shared_dna,
        discrepant_snps=discrepant,
        one_chrom_rsids=one_chrom_discrepant_snps,
        two_chrom_rsids=two_chrom_discrepant_snps,
        parameters={
            "cm_threshold": cm_threshold,
            "snp_threshold": snp_threshold,
            "filters": tuple(filter_names),
            "exclude_regions": tuple(
                (chrom, int(start), int(end)) for chrom, start, end in excluded_regions
            ),
            "exclude_strand_ambiguous": exclude_strand_ambiguous,
            "genetic_map": genetic_map.name,
            "genetic_map_sha256": genetic_map.sha256,
        },
    )


def _segments_by_chromosome(
    df: pd.DataFrame,
    cM_threshold: float,
    snp_threshold: int,
    one_x_chrom: bool,
) -> tuple[pd.DataFrame, pd.Index, set[tuple[object, object]]]:
    shared_dna: list[_Segment] = []
    discrepant_snps = pd.Index([], name="rsid")
    discrepant_loci: set[tuple[object, object]] = set()
    # Split SNPs by chromosome once, preserving the order of chromosomes.
    for chrom, chrom_df in df.groupby("chrom", sort=False):
        segments, rsids = _compute_shared_dna(
            chrom_df,
            cast(str, chrom),
            cM_threshold,
            snp_threshold,
            one_x_chrom,
        )
        shared_dna.extend(segments)
        discrepant_snps = discrepant_snps.append(rsids)
        discrepant_loci.update((chrom, rsid) for rsid in rsids)
    return _convert_shared_dna_list_to_df(shared_dna), discrepant_snps, discrepant_loci


def _convert_shared_dna_list_to_df(shared_dna: list[_Segment]) -> pd.DataFrame:
    df = pd.DataFrame(shared_dna, columns=["chrom", "start", "end", "cMs", "snps"])
    df.index.name = "segment"
    df.index = df.index + 1
    return df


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


def _same_genotype(
    alleles1: npt.NDArray[np.uint32], alleles2: npt.NDArray[np.uint32]
) -> npt.NDArray[np.bool_]:
    """Flag genotypes with the same alleles, in either order (from `_get_alleles`)."""
    same = (alleles1 == alleles2).all(axis=1) | (
        (alleles1[:, 0] == alleles2[:, 1])
        & (alleles1[:, 1] == alleles2[:, 0])
        & (alleles1[:, 1] != 0)
    )
    return cast(npt.NDArray[np.bool_], same)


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

    def __call__(self, df: pd.DataFrame) -> pd.Series[bool]:
        """Keep SNPs outside the resolved regions."""
        in_regions = np.zeros(len(df), dtype=bool)
        for chrom, start, end in self.regions:
            in_regions |= (
                (df["chrom"] == chrom) & (df["pos"] >= start) & (df["pos"] <= end)
            ).values
        return pd.Series(~in_regions, index=df.index, dtype=bool)


def _compute_snp_distances(
    temp: pd.DataFrame, genetic_map: pd.DataFrame
) -> pd.DataFrame:
    """Compute genetic distance in cMs between SNPs."""
    # merge genetic map for this chrom
    temp = pd.concat([temp, genetic_map], ignore_index=False, sort=True)

    # sort based on pos
    temp = temp.sort_values("pos")

    # fill recombination rates forward
    temp["rate"] = temp["rate"].ffill()

    # assume recombination rate of 0 for SNPs upstream of first defined rate
    temp["rate"] = temp["rate"].fillna(0)

    # get difference between positions
    pos_diffs = np.ediff1d(temp["pos"])

    # Apply the rate in cM/Mb before dividing by 1e6 to preserve threshold rounding.
    # https://www.biostars.org/p/123539/
    cMs_match_segment = (temp["rate"] * np.r_[pos_diffs, 0] / 1e6).values

    # add back into temp
    temp["cMs"] = np.r_[0, cMs_match_segment][:-1]

    temp = temp.reset_index()

    # use null `map` values to find locations of SNPs
    snp_indices = temp.loc[temp["map"].isnull()].index

    # use SNP indices to determine boundaries over which to sum cMs
    start_snp_ix = snp_indices + 1
    end_snp_ix = np.r_[snp_indices, snp_indices[-1]][1:] + 1
    snp_boundaries = np.c_[start_snp_ix, end_snp_ix]

    # sum cMs between SNPs to get total cM distance between SNPs
    # http://stackoverflow.com/a/7471967
    c = np.r_[0, temp["cMs"].cumsum()][snp_boundaries]
    cM_from_prev_snp = c[:, 1] - c[:, 0]

    temp = temp.loc[temp["map"].isna()]

    # add back into temp
    temp["cM_from_prev_snp"] = np.r_[0, cM_from_prev_snp][:-1]

    # restore index
    temp = temp.set_index("index")

    return pd.DataFrame(temp["cM_from_prev_snp"])


def _compute_shared_dna(
    df: pd.DataFrame,
    chrom: str,
    cM_threshold: float,
    snp_threshold: int,
    one_x_chrom: bool,
) -> tuple[list[_Segment], pd.Index]:
    if "one_chrom_match" in df:
        match_col = "one_chrom_match"
    else:
        match_col = "two_chrom_match"

    shared_dna = []
    discrepant_snps = pd.Index([], name="rsid")

    # set two_chrom_match in non-PAR region to False if an individual is male
    if chrom == "X" and match_col == "two_chrom_match" and one_x_chrom:
        df = df.copy()
        # https://www.ncbi.nlm.nih.gov/grc/human
        df.loc[
            (df["chrom"] == "X")
            & (df["pos"] > _grch37.PAR1[1])
            & (df["pos"] < _grch37.PAR2[0]),
            "two_chrom_match",
        ] = False

    # A trailing False closes a run that reaches the last SNP.
    # http://stackoverflow.com/a/17151327
    a = df[match_col].values
    a = np.r_[a, False]
    a_rshifted = np.roll(a, 1)
    starts = a & ~a_rshifted
    ends = ~a & a_rshifted
    a_starts = np.nonzero(starts)[0]
    a_starts = np.reshape(a_starts, (len(a_starts), 1))
    a_ends = np.nonzero(ends)[0]
    a_ends = np.reshape(a_ends, (len(a_ends), 1))

    # get the matching segments
    matches = np.hstack((a_starts, a_ends))

    # compute total cMs for each matching segment (from its first SNP to its last SNP)
    cum_cM = df["cM_from_prev_snp"].cumsum().to_numpy()
    cMs_match_segment = cum_cM[matches[:, 1] - 1] - cum_cM[matches[:, 0]]

    # get matching segments where total cMs is greater than the threshold
    matches_passed = matches[np.where(cMs_match_segment > cM_threshold)]

    # segments aren't stitched across SNPs in excluded regions
    excluded = np.r_[df["excluded"].values, False]

    # get indices where a_end boundary is adjacent to a_start, perhaps indicating a
    # discrepant SNP
    adjacent_ix = np.where(
        (np.roll(matches_passed[:, 0], -1) - matches_passed[:, 1] == 1)
        & ~excluded[matches_passed[:, 1]]
    )

    # if there are adjacent segments
    if len(adjacent_ix[0]) != 0:
        discrepant_snps = df.iloc[matches_passed[adjacent_ix[0], 1]].index
        matches_stitched = np.array([0, 0])
        prev = -1
        counter = 0

        # stitch together adjacent segments
        for x in matches_passed:
            if prev != -1 and prev + 1 == x[0] and not excluded[prev]:
                matches_stitched[counter, 1] = x[1]
            else:
                matches_stitched = np.vstack((matches_stitched, x))
                counter += 1

            prev = x[1]

        matches_passed = matches_stitched[1:]

    snp_counts = matches_passed[:, 1] - matches_passed[:, 0]

    # apply SNP count threshold for each matching segment; we now have the shared DNA
    # segments that pass the centiMorgan and SNP thresholds
    matches_passed = matches_passed[np.where(snp_counts > snp_threshold)]

    # compute total cMs for each match segment
    cMs_match_segment = cum_cM[matches_passed[:, 1] - 1] - cum_cM[matches_passed[:, 0]]

    discrepant_snps_passed = pd.Index([], name="rsid")
    # save matches for this chromosome
    for counter, x in enumerate(matches_passed):
        d: _Segment = {
            "chrom": chrom,
            "start": df.iloc[x[0]].pos,
            "end": df.iloc[x[1] - 1].pos,
            "cMs": cMs_match_segment[counter],
            "snps": x[1] - x[0],
        }

        # ensure discrepant SNPs are in shared DNA segments
        for discrepant_snp in discrepant_snps:
            if d["start"] <= df.loc[discrepant_snp].pos <= d["end"]:
                discrepant_snps_passed = discrepant_snps_passed.append(
                    df.loc[[discrepant_snp]].index
                )

        # remove found discrepant SNPs from search on next iteration
        discrepant_snps = discrepant_snps.drop(discrepant_snps_passed, errors="ignore")

        shared_dna.append(d)
    return shared_dna, discrepant_snps_passed
