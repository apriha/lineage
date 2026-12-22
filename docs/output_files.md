# Output Files

The various output files produced by `lineage` are detailed below. Output files are saved in
the output directory, which is defined at the instantiation of the {class}`~lineage.Lineage`
object. Generation of output files can usually be enabled or disabled via a `save_output`
argument to the associated method.

## Save SNPs
See [here](https://snps.readthedocs.io/en/latest/output_files.html#save-snps).

## Find Discordant SNPs
Discordant SNPs between two or three individuals can be identified with
{meth}`~lineage.Lineage.find_discordant_snps`. One CSV file is optionally output when
`save_output=True`.

### discordant_snps_\<name1\>_\<name2\>_GRCh37.csv
Where `name1` is the name of the first {class}`~lineage.individual.Individual` and
`name2` is the name of the second {class}`~lineage.individual.Individual`.

| Column | Description |
|--------|-------------|
| rsid | SNP ID |
| chrom | Chromosome of SNP |
| pos | Position of SNP |
| genotype_\<name1\> | Genotype of first individual |
| genotype_\<name2\> | Genotype of second individual |

### discordant_snps_\<name1\>_\<name2\>_\<name3\>_GRCh37.csv
Where `name1` is the name of the first {class}`~lineage.individual.Individual`,
`name2` is the name of the second {class}`~lineage.individual.Individual`, and `name3` is
the name of the third {class}`~lineage.individual.Individual`.

| Column | Description |
|--------|-------------|
| rsid | SNP ID |
| chrom | Chromosome of SNP |
| pos | Position of SNP |
| genotype_\<name1\> | Genotype of first individual |
| genotype_\<name2\> | Genotype of second individual |
| genotype_\<name3\> | Genotype of third individual |

## Find Shared DNA
Shared DNA between two or more individuals can be identified with
{meth}`~lineage.Lineage.find_shared_dna`. One PNG file and up to two CSV files are output when
`save_output=True`.

When comparing settings, use `save_output=False` or a separate output
directory for each run. Filenames omit `min_segment_cm`, `max_gap_cm` and
`max_gap_bp`. Reusing a directory can overwrite a plot or leave an earlier
CSV in place if the new run finds no segments.

In the filenames below,

- `name1` is the name of the first {class}`~lineage.individual.Individual`
- `name2` is the name of the second {class}`~lineage.individual.Individual`
- `min_subsegment_cm` is the minimum length before joining. Filenames
  use two decimal places and replace the decimal point with `p`, as in `0p75`.
- `min_segment_snps` is the minimum matching SNP count after joining.
- `genetic_map` corresponds to the same named parameter of
  {meth}`~lineage.Lineage.find_shared_dna`.

:::{note}
If more than two individuals are compared, all {class}`~lineage.individual.Individual`
names will be included in the filenames and plot titles using the same conventions.
:::

:::{note}
The comparison covers mapped autosomes and the parts of X outside the
pseudoautosomal regions. X requires known sex for everyone and a map that
includes X. A one-copy X can support only a one-copy match.
:::

### shared_dna_\<name1\>_\<name2\>_\<min_subsegment_cm\>cM_\<min_segment_snps\>snps_GRCh37_\<genetic_map\>.png
The plot shows shared DNA segments and centromeres. In these examples,
“No shared DNA” means no match passed the [selected limits](concepts.md#understanding-thresholds). A gap
can reflect missing calls, sparse markers, exclusions or mismatches.

![Shared DNA plot example 1](https://raw.githubusercontent.com/apriha/lineage/main/docs/images/shared_dna_Parent_Child_0p75cM_1100snps_GRCh37_HapMap2.png)

The parent and child show long runs compatible with sharing one copy.

![Shared DNA plot example 2](https://raw.githubusercontent.com/apriha/lineage/main/docs/images/shared_dna_Sibling1_Sibling2_0p75cM_1100snps_GRCh37_CEU.png)

For siblings, some regions also have matching genotypes on both copies.
Those regions contribute to both segment tables. Each table counts only
the SNPs that support its match. A segment can span missing calls or an
isolated discrepancy without counting them.

(shared-dna-one-chrom)=
### shared_dna_one_chrom_\<name1\>\_\<name2\>\_\<min_subsegment_cm\>cM_\<min_segment_snps\>snps_GRCh37_\<genetic_map\>.csv
If DNA is shared on one chromosome, a CSV file details the shared segments of DNA.

| Column | Description |
|--------|-------------|
| segment | Shared DNA segment number |
| chrom | Chromosome with matching DNA segment |
| start | Start position of matching DNA segment |
| end | End position of matching DNA segment |
| cMs | CentiMorgans of matching DNA segment |
| snps | Number of called SNPs supporting the segment |

(shared-dna-two-chroms)=
### shared_dna_two_chroms_\<name1\>\_\<name2\>\_\<min_subsegment_cm\>cM_\<min_segment_snps\>snps_GRCh37_\<genetic_map\>.csv
If DNA is shared on two chromosomes, a CSV file details the shared segments of DNA.

| Column | Description |
|--------|-------------|
| segment | Shared DNA segment number |
| chrom | Pair of chromosomes with matching DNA segment |
| start | Start position of matching DNA segment on each chromosome |
| end | End position of matching DNA segment on each chromosome |
| cMs | CentiMorgans of matching DNA segment on each chromosome |
| snps | Number of called SNPs supporting the segment on each chromosome |

## Find Shared Genes
Use `shared_genes=True` with {meth}`~lineage.Lineage.find_shared_dna` to include
gene annotations. Each row describes a transcript that falls entirely within
a shared DNA segment. With `save_output=True`, the analysis writes up to two
additional CSV files.

In the filenames below, `name1` is the name of the first
{class}`~lineage.individual.Individual` and `name2` is the name of the second
{class}`~lineage.individual.Individual`. (If more individuals are compared, all
{class}`~lineage.individual.Individual` names will be included in the filenames using the same
convention.)

(shared-genes-one-chrom)=
### shared_genes_one_chrom_\<name1\>\_\<name2\>\_\<min_subsegment_cm\>cM_\<min_segment_snps\>snps_GRCh37_\<genetic_map\>.csv
This file lists transcripts within the segments compatible with sharing
at least one copy in
[shared_dna_one_chrom_\<name1\>\_\<name2\>\_\<min_subsegment_cm\>cM_\<min_segment_snps\>snps_GRCh37_\<genetic_map\>.csv](shared-dna-one-chrom).

| Column* | Description* |
|---------|--------------|
| name | Name of gene |
| geneSymbol | Gene symbol |
| chrom | Reference sequence chromosome or scaffold |
| strand | + or - for strand |
| txStart | Transcription start position (or end position for minus strand item) |
| txEnd | Transcription end position (or start position for minus strand item) |
| refseq | RefSeq ID |
| proteinID | UniProt display ID, UniProt accession, or RefSeq protein ID |
| description | Description |

\* [UCSC Genome Browser](http://genome.ucsc.edu) /
[UCSC Table Browser](http://genome.ucsc.edu/cgi-bin/hgTables)

### shared_genes_two_chroms_\<name1\>\_\<name2\>\_\<min_subsegment_cm\>cM_\<min_segment_snps\>snps_GRCh37_\<genetic_map\>.csv
This file lists transcripts within the segments compatible with sharing
both copies in
[shared_dna_two_chroms_\<name1\>\_\<name2\>\_\<min_subsegment_cm\>cM_\<min_segment_snps\>snps_GRCh37_\<genetic_map\>.csv](shared-dna-two-chroms).

The file has the same columns as [shared_genes_one_chrom_\<name1\>\_\<name2\>\_\<min_subsegment_cm\>cM_\<min_segment_snps\>snps_GRCh37_\<genetic_map\>.csv](shared-genes-one-chrom).
