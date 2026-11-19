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

**Upstream processing and gene counting are complete.** All 64 samples
have been aligned to GRCh38, sorted, indexed, and counted with
featureCounts using Ensembl release 115. All sorted BAMs passed
basic integrity checks.

The cohort-wide MultiQC report, alignment summaries, mitochondrial
read fractions, and gene assignment summaries have been reviewed.
Gene assignment ranged from 73.65–79.25% of input reads.

Next steps are sample-metadata validation, exploratory analysis,
and differential expression analysis in RStudio.