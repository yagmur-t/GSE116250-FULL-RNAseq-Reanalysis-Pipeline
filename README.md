# Cardiac RNA-seq reanalysis of GSE116250

## Project goal

This project reanalyzes public RNA-seq data from human left ventricular
tissue using a reproducible Snakemake workflow. The main question is
how gene expression differs between dilated cardiomyopathy (DCM) and
non-failing (NF) hearts, and which findings from the original study
can be replicated using a newer reference annotation and analysis methods.

The workflow starts from raw sequencing reads and covers quality
control, alignment to GRCh38, and gene-level counting. Planned
downstream analyses include differential expression, visualization,
and pathway enrichment.

## Dataset

[GSE116250](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116250)
contains 64 human left ventricular tissue samples from
[Sweet et al. (2018)](https://doi.org/10.1186/s12864-018-5213-9).
The study used poly(A)-enriched, stranded, single-end RNA sequencing
on an Illumina HiSeq 2500.

| Group | Samples |
|---|---:|
| Non-failing (NF) | 14 |
| Dilated cardiomyopathy (DCM) | 37 |
| Ischemic cardiomyopathy (ICM) | 13 |
| **Total** | **64** |

## Current status

**In progress.** As of 16 November 2026, 36 of 64 samples have been
processed through alignment, sorting, and indexing across the first
six processing batches. All 36 sorted BAMs passed basic integrity
checks. Alignment rates and mitochondrial read fractions were
reviewed for each batch.

A four-sample pilot tested reverse-stranded gene counting with
featureCounts and Ensembl release 115. It confirmed that both
nuclear and mitochondrial genes receive counts.

Next steps are to process the remaining samples, review quality
metrics across the full cohort, and generate the complete gene
count matrix before starting differential expression analysis.