"""lineage

tools for analyzing and exploring genetic relationships

"""

from __future__ import annotations

import datetime
import importlib.metadata
import logging
import os
import re

import numpy as np
import pandas as pd
from snps.utils import Parallelizer, create_dir, save_df_as_csv

from lineage.exceptions import LineageError as _LineageError
from lineage.generator import SyntheticRelatedGenerator as SyntheticRelatedGenerator
from lineage.individual import Individual
from lineage.resources import ResourceProvider as _ResourceProvider
from lineage.resources import Resources, _UnknownMap
from lineage.shared_dna import (
    _ExcludeRegions,
    _get_alleles,
    _is_strand_ambiguous,
    _keep_strand_unambiguous,
    _no_shared_allele,
    _same_genotype,
)
from lineage.shared_dna import (
    find_shared_dna as _find_shared_dna,
)
from lineage.types import SegmentFilter as _SegmentFilter
from lineage.types import Sex as _Sex
from lineage.visualization import plot_chromosomes

__version__ = importlib.metadata.version("lineage")

__all__ = [
    "PILEUP_REGIONS",
    "Individual",
    "Lineage",
    "SyntheticRelatedGenerator",
    "__version__",
]

logger = logging.getLogger(__name__)

#: The MHC region (Build 37 positions) and the cytobands of the 8p23.1 and 17q21.31
#: inversions, where unrelated individuals share long haplotypes more often than elsewhere
#: in the genome. Shared DNA there may reflect distant rather than recent ancestry. For use
#: with ``exclude_regions`` of ``Lineage.find_shared_dna``, which lists the sources.
PILEUP_REGIONS = (("6", 28477797, 33448354), "8p23.1", "17q21.31")


class Lineage:
    """Object used to interact with the `lineage` framework."""

    def __init__(
        self,
        output_dir="output",
        resources_dir="resources",
        parallelize=False,
        processes=None,
    ):
        """Initialize a ``Lineage`` object.

        Parameters
        ----------
        output_dir : str
            name / path of output directory
        resources_dir : str
            Directory for downloads and generated examples. Defaults to
            ``./resources``.
        parallelize : bool
            utilize multiprocessing to speedup calculations
        processes : int, optional
            processes to launch if multiprocessing; defaults to ``os.cpu_count()``
        """
        if processes is None:
            processes = os.cpu_count()

        self._output_dir = output_dir
        self._resources_dir = resources_dir
        self._example_dir = os.path.abspath(resources_dir)
        self._resources: _ResourceProvider = Resources(self._example_dir)
        self._parallelizer = Parallelizer(parallelize=parallelize, processes=processes)

    def create_individual(self, name, raw_data=(), **kwargs):
        """Initialize an individual in the context of the `lineage` framework.

        Parameters
        ----------
        name : str
            name of the individual
        raw_data : str, bytes, ``SNPs`` (or list or tuple thereof)
            path(s) to file(s), bytes, or ``SNPs`` object(s) with raw genotype data
        **kwargs
            parameters to ``snps.SNPs`` and/or ``snps.SNPs.merge``

        Returns
        -------
        Individual
            ``Individual`` initialized in the context of the `lineage` framework
        """
        if "output_dir" not in kwargs:
            kwargs["output_dir"] = self._output_dir
        if "resources_dir" not in kwargs:
            kwargs["resources_dir"] = self._resources_dir

        return Individual(name, raw_data, **kwargs)

    def create_example_datasets(self):
        """Create synthetic example datasets for demonstrations.

        Generates related individual pairs suitable for demonstrating
        ``find_shared_dna()`` and ``find_discordant_snps()`` functionality.

        Creates:
        - A parent-child pair (showing 100% one_chrom_shared_dna)
        - A sibling pair (showing mix of one_chrom and two_chrom_shared_dna)

        Returns
        -------
        dict
            Dictionary with keys:
            - 'parent': path to parent file
            - 'child': path to child file
            - 'sibling1': path to first sibling file
            - 'sibling2': path to second sibling file
        """
        gen = SyntheticRelatedGenerator(build=37, seed=47)

        parent_path, child_path = gen.save_parent_child_pair(
            self._example_dir,
            parent_format="23andme",
            child_format="ftdna",
            num_snps=900000,
            discordant_rate=0.0001,  # ~0.01% discordant SNPs
        )

        sib1_path, sib2_path = gen.save_sibling_pair(
            self._example_dir,
            sib1_format="23andme",
            sib2_format="ftdna",
            num_snps=900000,
        )

        return {
            "parent": parent_path,
            "child": child_path,
            "sibling1": sib1_path,
            "sibling2": sib2_path,
        }

    def find_discordant_snps(
        self,
        individual1,
        individual2,
        individual3=None,
        save_output=False,
        *,
        exclude_strand_ambiguous=False,
    ):
        """Find discordant SNPs between two or three individuals.

        Parameters
        ----------
        individual1 : Individual
            reference individual (child if `individual2` and `individual3` are parents)
        individual2 : Individual
            comparison individual
        individual3 : Individual
            other parent if `individual1` is child and `individual2` is a parent
        save_output : bool
            specifies whether to save output to a CSV file in the output directory
        exclude_strand_ambiguous : bool
            exclude SNPs where the alleles observed are exactly A and T, or exactly C and G; a
            strand flip can't be told apart from a true difference there, so both are excluded

        Returns
        -------
        pandas.DataFrame
            discordant SNPs and associated genetic data

        References
        ----------
        1. David Pike, "Search for Discordant SNPs in Parent-Child
           Raw Data Files," David Pike's Utilities,
           http://www.math.mun.ca/~dapike/FF23utils/pair-discord.php
        2. David Pike, "Search for Discordant SNPs when given data
           for child and both parents," David Pike's Utilities,
           http://www.math.mun.ca/~dapike/FF23utils/trio-discord.php
        """
        self._remap_snps_to_GRCh37([individual1, individual2, individual3])

        df = individual1.snps

        # remove nulls for reference individual
        df = df.loc[df["genotype"].notnull()]

        # add SNPs shared with `individual2`
        df = df.join(individual2.snps["genotype"].rename("genotype2"))

        genotype1 = "genotype_" + individual1.get_var_name()
        genotype2 = "genotype_" + individual2.get_var_name()

        if individual3 is None:
            df = df.rename(columns={"genotype": genotype1, "genotype2": genotype2})

            if exclude_strand_ambiguous:
                df = df.loc[~self._is_strand_ambiguous(df, [genotype1, genotype2])]

            # find discordant SNPs between reference and comparison individuals
            df = df.loc[self._is_discordant(df[genotype1], df[genotype2])]
            if save_output:
                save_df_as_csv(
                    df,
                    self._output_dir,
                    f"discordant_snps_{individual1.get_var_name()}_{individual2.get_var_name()}_GRCh37.csv",
                    comment=self._get_csv_header(),
                    prepend_info=False,
                )
        else:
            # add SNPs shared with `individual3`
            df = df.join(individual3.snps["genotype"].rename("genotype3"))

            genotype3 = "genotype_" + individual3.get_var_name()

            df = df.rename(
                columns={
                    "genotype": genotype1,
                    "genotype2": genotype2,
                    "genotype3": genotype3,
                }
            )

            if exclude_strand_ambiguous:
                df = df.loc[
                    ~self._is_strand_ambiguous(df, [genotype1, genotype2, genotype3])
                ]

            # find discordant SNPs between child and two parents; i.e., discordant with either
            # parent, or different from parents that are both homozygous for the same allele
            alleles2 = self._get_alleles(df[genotype2])
            df = df.loc[
                self._is_discordant(df[genotype1], df[genotype2])
                | self._is_discordant(df[genotype1], df[genotype3])
                | (
                    (df[genotype2].str.len() == 2).to_numpy()
                    & (alleles2[:, 0] == alleles2[:, 1])
                    & (df[genotype2] == df[genotype3]).to_numpy()
                    & (df[genotype1] != df[genotype2]).to_numpy()
                )
            ]

            if save_output:
                save_df_as_csv(
                    df,
                    self._output_dir,
                    f"discordant_snps_{individual1.get_var_name()}_{individual2.get_var_name()}_{individual3.get_var_name()}_GRCh37.csv",
                    comment=self._get_csv_header(),
                    prepend_info=False,
                )

        return df

    def find_shared_dna(
        self,
        individuals=(),
        cM_threshold=0.75,
        snp_threshold=1100,
        shared_genes=False,
        save_output=True,
        genetic_map="HapMap2",
        *,
        exclude_regions=(),
        exclude_strand_ambiguous=False,
    ):
        """Find the shared DNA between individuals.

        Computes the genetic distance in centiMorgans (cMs) between SNPs using the specified genetic
        map. Applies thresholds to determine the shared DNA. Plots shared DNA. Optionally determines
        shared genes (i.e., genes transcribed from the shared DNA).

        All output is saved to the output directory as `CSV` or `PNG` files.

        Notes
        -----
        The code is commented throughout to help describe the algorithm and its operation.

        To summarize, the algorithm first computes the genetic distance in cMs between SNPs
        common to all individuals using the specified genetic map.

        Then, individuals are compared for whether they share one or two alleles for each SNP in
        common; in this manner, where all individuals share one chromosome, for example, there
        will be several SNPs in a row where at least one allele is shared between individuals for
        each SNP. The ``cM_threshold`` is then applied to each of these "matching segments" to
        determine whether the segment could be a potential shared DNA segment (i.e., whether each
        segment has a cM value greater than the threshold).

        The matching segments that passed the ``cM_threshold`` are then checked to see if they
        are adjacent to another matching segment, and if so, the segments are stitched together,
        and the single SNP separating the segments is flagged as potentially discrepant. (This
        means that multiple smaller matching segments passing the ``cM_threshold`` could be
        stitched, identifying the SNP between each segment as discrepant.) Segments are not
        stitched across a SNP in an excluded region (see ``exclude_regions``).

        Next, the ``snp_threshold`` is applied to each segment to ensure there are enough SNPs in
        the segment and the segment is not only a few SNPs in a region with a high recombination
        rate; for each segment that passes this test, we have a segment of shared DNA, and the
        total cMs for this segment are computed.

        Finally, discrepant SNPs are checked to ensure that only SNPs internal to a shared DNA
        segment are reported as discrepant (i.e., don't report a discrepant SNP if it was part of a
        segment that didn't pass the ``snp_threshold``). Currently, no action other than reporting
        is taken on discrepant SNPs.

        Parameters
        ----------
        individuals : iterable of Individuals
        cM_threshold : float
            minimum centiMorgans for each shared DNA segment
        snp_threshold : int
            minimum SNPs for each shared DNA segment
        shared_genes : bool
            determine shared genes
        save_output : bool
            specifies whether to save output files in the output directory
        genetic_map : {'HapMap2', 'ACB', 'ASW', 'CDX', 'CEU', 'CHB', 'CHS', 'CLM', 'FIN', 'GBR', 'GIH', 'IBS', 'JPT', 'KHV', 'LWK', 'MKK', 'MXL', 'PEL', 'PUR', 'TSI', 'YRI'}
            genetic map to use for computation of shared DNA; `HapMap2` corresponds to the HapMap
            Phase II genetic map from the
            `International HapMap Project <https://www.genome.gov/10001688/international-hapmap-project/>`_
            and all others correspond to the
            `population-specific <https://www.internationalgenome.org/faq/which-populations-are-part-your-study/>`_
            genetic maps generated from the
            `1000 Genomes Project <https://www.internationalgenome.org>`_ phased OMNI data.
            Note that shared DNA is not computed on the X chromosome with the 1000 Genomes
            Project genetic maps since the X chromosome is not included in these genetic maps.
        exclude_regions : iterable of str or tuple
            regions where SNPs never match, so shared DNA segments are split at these regions
            and SNPs in them are not reported as discrepant. A region has no effect unless it
            contains a SNP common to all individuals. Each region is a cytoband (e.g.,
            ``"8p23.1"``, or ``"6p21.3"`` for all of its sub-bands), resolved with the UCSC
            cytoBand table for Build 37, or a ``(chrom, start, end)`` tuple of 1-based,
            inclusive Build 37 positions (a ``"chr"`` prefix is allowed).
            ``lineage.PILEUP_REGIONS`` lists the MHC region (Ref. 1) and the cytobands of the
            8p23.1 and 17q21.31 inversions, where unrelated individuals share long haplotypes
            more often than elsewhere in the genome (Refs. 2, 3); the published regions of
            excess sharing do not coincide exactly with these.
        exclude_strand_ambiguous : bool
            exclude SNPs where the alleles observed are exactly A and T, or exactly C and G,
            since a strand flip can't be detected there; these SNPs don't count toward
            ``snp_threshold``

        Returns
        -------
        dict
            dict with the following items:

            one_chrom_shared_dna (pandas.DataFrame)
                segments of shared DNA on one chromosome
            two_chrom_shared_dna (pandas.DataFrame)
                segments of shared DNA on two chromosomes
            one_chrom_shared_genes (pandas.DataFrame)
                shared genes on one chromosome
            two_chrom_shared_genes (pandas.DataFrame)
                shared genes on two chromosomes
            one_chrom_discrepant_snps (pandas.Index)
                discrepant SNPs discovered while finding shared DNA on one chromosome
            two_chrom_discrepant_snps (pandas.Index)
                discrepant SNPs discovered while finding shared DNA on two chromosomes

        References
        ----------
        1. Genome Reference Consortium, "GRCh37 assembly regions," NCBI, region MHC
           (chromosome 6: 28,477,797-33,448,354),
           https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.1_GRCh37/GCA_000001405.1_GRCh37_assembly_regions.txt
        2. Browning SR, Browning BL. Probabilistic Estimation of Identity by Descent Segment
           Endpoints and Detection of Recent Selection. Am J Hum Genet. 2020;107(5):895-910.
           https://doi.org/10.1016/j.ajhg.2020.09.010
        3. Gusev A, Palamara PF, Aponte G, Zhuang Z, Darvasi A, Gregersen P, Pe'er I. The
           Architecture of Long-Range Haplotypes Shared within and across Populations. Mol
           Biol Evol. 2012;29(2):473-486. https://doi.org/10.1093/molbev/msr133
        """
        # initialize all objects to be returned to be empty to start
        one_chrom_shared_dna = pd.DataFrame()
        two_chrom_shared_dna = pd.DataFrame()
        one_chrom_shared_genes = pd.DataFrame()
        two_chrom_shared_genes = pd.DataFrame()
        one_chrom_discrepant_snps = pd.Index([])
        two_chrom_discrepant_snps = pd.Index([])

        # resolve regions first, so invalid regions fail fast
        exclude_regions = self._resolve_regions(exclude_regions)

        # ensure that all individuals have SNPs that are mapped relative to Build 37
        self._remap_snps_to_GRCh37(individuals)

        # return if there aren't enough individuals to compare
        if len(individuals) < 2:
            logger.warning("find_shared_dna requires two or more individuals...")
            return self._find_shared_dna_return_helper(
                one_chrom_shared_dna,
                two_chrom_shared_dna,
                one_chrom_shared_genes,
                two_chrom_shared_genes,
                one_chrom_discrepant_snps,
                two_chrom_discrepant_snps,
            )

        # load the specified genetic map (one genetic map for each chromosome)
        try:
            resolved_map = self._resources.get_genetic_map(genetic_map)
        except _UnknownMap:
            logger.warning("Invalid genetic map")
            return self._find_shared_dna_return_helper(
                one_chrom_shared_dna,
                two_chrom_shared_dna,
                one_chrom_shared_genes,
                two_chrom_shared_genes,
                one_chrom_discrepant_snps,
                two_chrom_discrepant_snps,
            )

        filters: list[_SegmentFilter] = []
        if exclude_strand_ambiguous:
            filters.append(_keep_strand_unambiguous)
        if exclude_regions:
            filters.append(_ExcludeRegions(tuple(exclude_regions)))

        sex_by_label = {"Male": _Sex.MALE, "Female": _Sex.FEMALE}
        sexes: list[_Sex | None] = [None] * len(individuals)
        # Sex detection scans the SNPs, and one male is enough to constrain X matching.
        for i, ind in enumerate(individuals):
            sex = sex_by_label.get(ind.sex)
            sexes[i] = sex
            if sex is _Sex.MALE:
                break

        result = _find_shared_dna(
            [ind.snps for ind in individuals],
            [ind.name for ind in individuals],
            sexes,
            resolved_map,
            cm_threshold=cM_threshold,
            snp_threshold=snp_threshold,
            filters=filters,
        )
        one_chrom_shared_dna = result.one_chrom
        two_chrom_shared_dna = result.two_chrom
        one_chrom_discrepant_snps, two_chrom_discrepant_snps = result._legacy_rsids()

        if shared_genes:
            # http://seqanswers.com/forums/showthread.php?t=22336
            annotations = self._resources.get_known_genes().join(
                self._resources.get_gene_xref()
            )
            one_chrom_shared_genes = self._compute_shared_genes(
                one_chrom_shared_dna, annotations
            )
            two_chrom_shared_genes = self._compute_shared_genes(
                two_chrom_shared_dna, annotations
            )
            # Release the full transcript table before plotting.
            del annotations

        if save_output:
            self._find_shared_dna_output_helper(
                individuals,
                cM_threshold,
                snp_threshold,
                one_chrom_shared_dna,
                two_chrom_shared_dna,
                one_chrom_shared_genes,
                two_chrom_shared_genes,
                genetic_map,
            )

        return self._find_shared_dna_return_helper(
            one_chrom_shared_dna,
            two_chrom_shared_dna,
            one_chrom_shared_genes,
            two_chrom_shared_genes,
            one_chrom_discrepant_snps,
            two_chrom_discrepant_snps,
        )

    def _find_shared_dna_output_helper(
        self,
        individuals,
        cM_threshold,
        snp_threshold,
        one_chrom_shared_dna,
        two_chrom_shared_dna,
        one_chrom_shared_genes,
        two_chrom_shared_genes,
        genetic_map,
    ):
        def output_csv(df, file, float_format="%.2f"):
            save_df_as_csv(
                df,
                self._output_dir,
                file,
                comment=self._get_csv_header(),
                prepend_info=False,
                float_format=float_format,
            )

        cytobands = self._resources.get_cytobands()

        individuals_filename = ""
        individuals_plot_title = ""

        for individual in individuals:
            individuals_filename += individual.get_var_name() + "_"
            individuals_plot_title += individual.name + " / "

        individuals_filename = individuals_filename[:-1]
        individuals_plot_title = individuals_plot_title[:-3]

        cM = f"{cM_threshold:.2f}".replace(".", "p")
        filename_details = (
            f"{individuals_filename}_{cM}cM_{snp_threshold}snps_GRCh37_{genetic_map}"
        )

        if create_dir(self._output_dir):
            plot_chromosomes(
                one_chrom_shared_dna,
                two_chrom_shared_dna,
                cytobands,
                os.path.join(
                    self._output_dir,
                    f"shared_dna_{filename_details}.png",
                ),
                f"{individuals_plot_title} shared DNA",
                37,
            )

        if len(one_chrom_shared_dna) > 0:
            output_csv(
                one_chrom_shared_dna,
                f"shared_dna_one_chrom_{filename_details}.csv",
            )

        if len(two_chrom_shared_dna) > 0:
            output_csv(
                two_chrom_shared_dna,
                f"shared_dna_two_chroms_{filename_details}.csv",
            )

        if len(one_chrom_shared_genes) > 0:
            output_csv(
                one_chrom_shared_genes,
                f"shared_genes_one_chrom_{filename_details}.csv",
                None,
            )

        if len(two_chrom_shared_genes) > 0:
            output_csv(
                two_chrom_shared_genes,
                f"shared_genes_two_chroms_{filename_details}.csv",
                None,
            )

    def _find_shared_dna_return_helper(
        self,
        one_chrom_shared_dna,
        two_chrom_shared_dna,
        one_chrom_shared_genes,
        two_chrom_shared_genes,
        one_chrom_discrepant_snps,
        two_chrom_discrepant_snps,
    ):
        return {
            "one_chrom_shared_dna": one_chrom_shared_dna,
            "two_chrom_shared_dna": two_chrom_shared_dna,
            "one_chrom_shared_genes": one_chrom_shared_genes,
            "two_chrom_shared_genes": two_chrom_shared_genes,
            "one_chrom_discrepant_snps": one_chrom_discrepant_snps,
            "two_chrom_discrepant_snps": two_chrom_discrepant_snps,
        }

    def _compute_shared_genes(self, shared_dna, annotations):
        shared_genes_dfs = []
        shared_genes = pd.DataFrame()

        for shared_segment in shared_dna.itertuples():
            # determine genes transcribed from this shared DNA segment
            temp = annotations.loc[
                (annotations["chrom"] == shared_segment.chrom)
                & (annotations["txStart"] >= shared_segment.start)
                & (annotations["txEnd"] <= shared_segment.end)
            ].copy()

            # select subset of columns
            temp = temp[
                [
                    "geneSymbol",
                    "chrom",
                    "strand",
                    "txStart",
                    "txEnd",
                    "refseq",
                    "proteinID",
                    "description",
                ]
            ]

            if len(temp) > 0:
                shared_genes_dfs.append(temp)

        if len(shared_genes_dfs) > 0:
            shared_genes = pd.concat(shared_genes_dfs, sort=True)

        return shared_genes

    _get_alleles = staticmethod(_get_alleles)
    _no_shared_allele = staticmethod(_no_shared_allele)
    _same_genotype = staticmethod(_same_genotype)
    _is_strand_ambiguous = staticmethod(_is_strand_ambiguous)

    @classmethod
    def _is_discordant(cls, genotypes1, genotypes2):
        """Flag SNPs where genotypes are inconsistent with a parent-child relationship.

        Genotypes are discordant if both have one allele and the alleles differ, or if both
        have two alleles and they don't share an allele.

        Parameters
        ----------
        genotypes1, genotypes2 : pandas.Series
            genotypes of each individual

        Returns
        -------
        numpy.ndarray
            True for each discordant SNP
        """
        len1 = genotypes1.str.len().to_numpy()
        len2 = genotypes2.str.len().to_numpy()

        return ((len1 == 1) & (len2 == 1) & (genotypes1 != genotypes2).to_numpy()) | (
            (len1 == 2)
            & (len2 == 2)
            & cls._no_shared_allele(
                cls._get_alleles(genotypes1), cls._get_alleles(genotypes2)
            )
        )

    def _resolve_regions(self, regions):
        """Resolve regions to ``(chrom, start, end)`` tuples of Build 37 coordinates.

        Parameters
        ----------
        regions : iterable of str or tuple
            cytobands (e.g., ``"8p23.1"``) or ``(chrom, start, end)`` tuples of 1-based,
            inclusive positions (e.g., ``("6", 28477797, 33448354)``; a ``"chr"`` prefix is
            allowed)

        Returns
        -------
        list of tuple
            ``(chrom, start, end)`` for each region, with 1-based, inclusive positions

        Raises
        ------
        TypeError
            if `regions` is not iterable
        ValueError
            if a region is invalid, if a single region is passed instead of an iterable of
            regions, or if a cytoband can't be resolved
        """
        try:
            items = list(regions)
        except TypeError:
            raise TypeError(
                f"Expected an iterable of regions, not {regions!r}"
            ) from None

        # a single region would otherwise be iterated over as several regions
        if (
            isinstance(regions, (str, dict))
            or any(isinstance(item, (int, float, np.number)) for item in items)
            or (
                len(items) == 3
                and all(isinstance(item, str) and item.isdigit() for item in items[1:])
            )
        ):
            raise ValueError(
                f"Expected an iterable of regions, not a single region: {regions!r}"
            )

        chroms = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
        resolved = []
        cytobands = None

        for region in items:
            if not isinstance(region, str):
                try:
                    chrom, start, end = region
                except (TypeError, ValueError):
                    raise ValueError(f"Invalid region: {region!r}") from None

                chrom = str(chrom).removeprefix("chr")

                if (
                    chrom not in chroms
                    or not all(
                        isinstance(pos, (int, np.integer)) and not isinstance(pos, bool)
                        for pos in (start, end)
                    )
                    or not 0 < start <= end
                ):
                    raise ValueError(f"Invalid region: {region!r}")

                resolved.append((chrom, start, end))
                continue

            match = re.fullmatch(r"(\d+|X|Y)([pq][\d.]*)", region)
            if match is None:
                raise ValueError(f"Invalid cytoband: {region}")

            if cytobands is None:
                unavailable = None
                try:
                    cytobands = self._resources.get_cytobands()
                except _LineageError as exc:
                    unavailable = exc
                    cytobands = pd.DataFrame()

                if cytobands.empty:
                    raise ValueError(
                        f"Cytoband table not available to resolve {region}; specify the region "
                        "as a (chrom, start, end) tuple instead"
                    ) from unavailable

            # a band also matches all of its sub-bands (e.g., 6p21.3 matches 6p21.31-33)
            bands = cytobands.loc[
                (cytobands["chrom"] == match[1])
                & cytobands["name"].str.startswith(match[2])
            ]
            if bands.empty:
                raise ValueError(f"Cytoband not found: {region}")

            # cytoBand starts are 0-based and ends are 1-based, so add 1 to the start
            resolved.append((match[1], bands["start"].min() + 1, bands["end"].max()))

        return resolved

    def _remap_snps_to_GRCh37(self, individuals):
        for ind in individuals:
            if ind is None:
                continue

            ind.remap(37)

    def _get_csv_header(self):
        return (
            f"# Generated by lineage v{__version__}; https://pypi.org/project/lineage/{os.linesep}"
            f"# Generated at {datetime.datetime.now(datetime.UTC).strftime('%Y-%m-%d %H:%M:%S')} UTC{os.linesep}"
        )
