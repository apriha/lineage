# Understanding Genetic Relationships

This guide explains the genetic concepts behind `lineage` and how to interpret your results.

:::{note}
**A note on genetic discoveries**: DNA analysis can sometimes reveal unexpected
relationships or information that wasn't previously known. Approach discoveries
with care and respect for everyone involved.
:::

## How DNA is Inherited
Humans have 23 pairs of chromosomes. The first 22 pairs are the **autosomes**.
For each of these pairs, you inherit one chromosome from your mother and one from your father.

- **You share 50% of your autosomal DNA with each parent** — one copy of each autosome
- **Full siblings share about 50% on average** — the amount varies from pair to pair

### Identity By Descent (IBD)
When you and a relative inherit the same stretch of DNA from a common
ancestor, your copies are **identical by descent (IBD)**. The number
after IBD tells you how many copies you share at a given position.

- **IBD0** — You share neither copy.
- **IBD1** — You share exactly one copy.
- **IBD2** — You share both copies.

### Parent-Child Relationships
The parent and child are **IBD1** across the autosomes. On the default genetic map,
that spans about **3546 centiMorgans**. Notice how the blue bar on chromosome 2
extends along almost the entire chromosome.

![Parent and child with long blue matches across chromosomes 1 through 22](images/shared_dna_Parent_Child_0p75cM_1100snps_GRCh37_HapMap2.png)

### Sibling Relationships
Full siblings inherit chromosomes from the same two parents, but which specific segments they inherit
is random due to a process called **meiotic recombination**. During the formation of egg and
sperm cells, chromosomes exchange segments, creating unique combinations.

At any given position on an autosome, full siblings have a 50% chance of inheriting the
same copy from their mother and a 50% chance of inheriting the same copy from their father.

- **IBD0 (25%)** — Siblings inherit different copies from both parents.
- **IBD1 (50%)** — Siblings inherit the same copy from exactly one parent.
- **IBD2 (25%)** — Siblings inherit the same copies from both parents.

Now look at chromosome 2 in the sibling plot. **Light blue** shows a match on one copy
and **dark purple** shows a match on both copies. Gray marks a gap in the reported
matches. The pale bands mark the centromeres.

![Full siblings with a mix of blue, gray and purple stretches along chromosome 2](images/shared_dna_Sibling1_Sibling2_0p75cM_1100snps_GRCh37_CEU.png)

## What are CentiMorgans?
A [**centiMorgan (cM)**](https://www.genome.gov/genetics-glossary/Centimorgan-cM) is a unit
that measures genetic distance based on recombination frequency. Two positions 1 cM apart
have about a 1% chance of being separated by recombination in a single generation.

Why use centiMorgans instead of base pairs?

- Recombination rates vary across the genome — some regions recombine frequently, others rarely
- CentiMorgans account for these differences, giving a more accurate measure of genetic relatedness

The total depends on the genetic map. Counting each autosome once gives about
**3546 cM** on the HapMap II map and **3191 cM** on the CEU map.

The **Shared DNA** column gives approximate ranges for maps spanning 3400–3700 cM
across the autosomes. It counts each shared stretch once (IBD1 + IBD2). The last
two columns show the averages you'd expect on a 3600 cM map.

| Relationship | Shared DNA (cM) | Average IBD1 (cM) | Average IBD2 (cM) |
|--------------|-----------------|-------------------|-------------------|
| Parent/Child | ~3400–3700 | 3600 | 0 |
| Full Siblings | ~2300–2900 | 1800 | 900 |
| Half Siblings | ~1300–2300 | 1800 | 0 |
| First Cousins | ~550–1200 | 900 | 0 |

:::{note}
**How does that add up to 50% for full siblings?** In this example, siblings share
1800 + 900 = 2700 cM of segments. Counting the second copy in the IBD2 regions adds
another 900 cM. That's 3600 cM out of 7200 cM across both copies of the autosomes.
:::

## Genetic Maps
A **genetic map** provides recombination rates across the genome, allowing `lineage` to
convert physical distances (base pairs) into genetic distances (centiMorgans).

`lineage` supports two sources of genetic maps:

### HapMap Phase II
The [International HapMap Project](https://www.genome.gov/10001688/international-hapmap-project/)
mapped genetic variation across human populations. This is the default genetic map in `lineage`.

- Covers all autosomes (chromosomes 1–22) and the X chromosome
- Good general-purpose choice for most analyses

To compare the X chromosome, `lineage` needs to know everyone's sex. It skips the regions
that X shares with Y, called the **pseudoautosomal regions**.

### 1000 Genomes Project
The [1000 Genomes Project](https://www.internationalgenome.org) provides population-specific
genetic maps. Each map reflects how often recombination occurs across the genome in
that population.

Available populations include:

- **CEU**: Utah residents with Northern/Western European ancestry
- **YRI**: Yoruba in Ibadan, Nigeria
- **CHB**: Han Chinese in Beijing, China
- And [many others](https://www.internationalgenome.org/data-portal/population)

:::{note}
The 1000 Genomes maps do not include the X chromosome, so shared DNA on chromosome X
will not be computed when using these maps. That's why X is gray in the sibling plot.
:::

To try the CEU map with the [synthetic siblings from the README](readme.md#examples),
set `genetic_map="CEU"`.

```python
>>> results = l.find_shared_dna([sibling1, sibling2], genetic_map="CEU")  # doctest: +SKIP
```

## How `lineage` Finds Shared DNA
A **SNP** (single nucleotide polymorphism) is a position where one DNA letter varies
among people. Each version is called an **allele**. At an autosomal SNP, a **genotype call**
like `AG` gives you one letter from each parent.

| Your genotype | Your relative's genotype | What matches? |
|---|---|---|
| `AA` | `GG` | Neither allele |
| `AA` | `AG` | One allele, `A` |
| `AG` | `GA` | Both alleles, `A` and `G` |

Matching alleles are **identical by state (IBS)**. They can match by chance or because
you inherit the same DNA from a common ancestor. `lineage` looks for long runs of
matching SNPs as evidence of shared ancestry.

## Understanding Thresholds
`lineage` uses two thresholds to filter out noise and reduce false positives when detecting
shared DNA segments.

- **`cM_threshold`** — Each run of matching SNPs must span at least **0.75 cM** by default.
- **`snp_threshold`** — The final segment must contain at least **1100 matching SNPs** by default.

A SNP counts only when everyone has a complete call and the calls match.
`lineage` skips missing calls and continues looking for matches.

A single disagreement can come from a genotyping error. If the runs on both sides meet
the length threshold and the gap is small enough, `lineage` joins them before applying
the SNP threshold. For example, two 1 cM runs of 1000 matching SNPs each can form one
segment with **2000 matching SNPs**. `lineage` reports the discrepant SNP separately.

Consecutive matching SNPs must be within **1 cM** and **1,000,000 base pairs** of each
other, even across a discrepancy. Two consecutive disagreements or an excluded region
keep runs separate. `lineage` measures the segment from the first matching SNP to the last.

You can adjust the minimum length and SNP count.

```python
>>> # More permissive — reveals smaller segments but may include false positives
>>> results = l.find_shared_dna([sibling1, sibling2], cM_threshold=0.5, snp_threshold=500)  # doctest: +SKIP

>>> # More conservative — requires longer runs and more matching SNPs
>>> results = l.find_shared_dna([sibling1, sibling2], cM_threshold=1.0, snp_threshold=1500)  # doctest: +SKIP
```

## Shared Genes
Beyond identifying shared DNA segments, `lineage` can identify **shared genes** — genes
located within those shared segments.

### The Science
The [Central Dogma of Molecular Biology](https://www.genome.gov/genetics-glossary/Central-Dogma)
describes how genetic information flows from a protein-coding gene to a protein.

1. **DNA** is transcribed into **messenger RNA (mRNA)**
2. **mRNA** is translated into **proteins**

A gene can produce several different RNA copies, or **transcripts**. Each row in the
shared genes table describes a transcript within a shared DNA segment. That's why
you can see the same gene in several rows.

### Using Shared Genes
Enable shared gene analysis with the `shared_genes` parameter. This example shows the
first five distinct gene symbols in the purple stretch on chromosome 2.

```python
>>> results = l.find_shared_dna([sibling1, sibling2], shared_genes=True, genetic_map="CEU")  # doctest: +SKIP
>>> genes = results["two_chrom_shared_genes"]  # doctest: +SKIP
>>> symbols = genes.loc[genes["chrom"] == "2", "geneSymbol"]  # doctest: +SKIP
>>> print(symbols.dropna().unique()[:5])  # doctest: +SKIP
```

The additional [CSV files](output_files.md#find-shared-genes) describe each transcript.

- Gene names and symbols
- Chromosomal locations
- RefSeq and protein IDs
- Gene descriptions

:::{note}
A gene can appear in the results even if it falls between two tested SNPs.
The protein ID comes from the reference database. Determining which proteins
a person produces requires other data.
:::

## Discordant SNPs
**Discordant SNPs** are positions where the reported genotypes don't follow expected
inheritance patterns (Mendelian inheritance). For example, a parent with `AA` and a child
with `GG` share no allele at that SNP.

Several factors can explain a discordant SNP.

- Genotyping errors in the raw data
- Mutations that occurred during DNA replication
- Data quality issues from the testing company

A large number of discordant SNPs may indicate data quality problems
or that the individuals may not have the expected biological relationship.

`find_discordant_snps` checks parent-child inheritance even outside shared segments.

```python
>>> discordant = l.find_discordant_snps(parent, child)  # doctest: +SKIP
>>> len(discordant)  # doctest: +SKIP
```

## Interpreting Results
The `find_shared_dna` method returns a dictionary with six keys.

| Key | Description |
|-----|-------------|
| `one_chrom_shared_dna` | Segments with at least one matching allele per pair |
| `two_chrom_shared_dna` | Segments with both alleles matching |
| `one_chrom_shared_genes` | Transcripts in the first table's segments, if requested |
| `two_chrom_shared_genes` | Transcripts in the second table's segments, if requested |
| `one_chrom_discrepant_snps` | SNP IDs where `lineage` joins runs in the first table |
| `two_chrom_discrepant_snps` | SNP IDs where `lineage` joins runs in the second table |

The two DNA tables overlap. On chromosome 2 in the sibling example, the last segment
in the first table spans about 70 cM. Its last 64 cM also appear in the second table.
That's the purple stretch at the right of the plot.

`lineage` checks each table separately. For example, `AA` and `AG` match on one copy.
The SNP can count toward the first table and appear as a discrepancy in the second.

With three or more people, each pair must match at each supporting SNP.
For example, `AG`, `AC` and `CG` share an allele in every pair, even though
no single allele occurs in all three.

### Tips for Analysis
1. **Start with defaults** — Adjust one threshold at a time to see how it affects your results

2. **Compare total centiMorgans** — Use the same genetic map when comparing totals.
   Sum `cMs` for chromosomes 1–22 in `one_chrom_shared_dna` to count the purple stretch
   once. Add the corresponding total from `two_chrom_shared_dna` to count both copies.

3. **Look at the plot first** — The visualization quickly shows the pattern of sharing across
   all chromosomes

4. **Consider the relationship type**

   - Parent-child — Expect IBD1 sharing across the autosomes
   - Full siblings — Expect a mix of IBD0, IBD1 and IBD2
   - Half siblings — Expect stretches of IBD1 interspersed with IBD0
   - More distant relatives — Expect smaller, scattered IBD1 segments

5. **Check for data quality** — Large gaps in the plot may indicate regions where SNPs weren't
   tested rather than regions of no sharing
