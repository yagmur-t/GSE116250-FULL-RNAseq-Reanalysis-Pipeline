# Cardiac RNA-seq reanalysis of GSE116250

## Project goal

This project reanalyzes public RNA-seq data from human left ventricular
tissue to investigate gene expression differences between non-failing
(NF), dilated cardiomyopathy (DCM), and ischemic cardiomyopathy (ICM)
samples. The main question is which findings from the original study can
be reproduced using a newer reference annotation and analysis methods,
while developing a reproducible workflow.

Snakemake handles processing from raw reads through quality control,
alignment to GRCh38, and gene-level counting. Downstream analysis uses
R scripts run in RStudio and includes exploratory analysis, differential
expression, visualization, and planned pathway enrichment.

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

Sample SRR7426823 was retrieved in SRA lite format because of archive
availability. Its simplified base quality scores limit interpretation.
The sample was retained following review of the available QC results.

## Current status

**Upstream processing and gene counting are complete.** All 64 samples
have been aligned to GRCh38, sorted, indexed, and counted with
featureCounts using Ensembl release 115. All sorted BAMs passed
basic integrity checks.

The cohort-wide MultiQC report, alignment summaries, mitochondrial
read fractions, and gene assignment summaries have been reviewed.
Gene assignment ranged from 73.65–79.25% of input reads.

**Downstream analysis is in progress.**
Completed work includes:

- Sample metadata validation and correspondence to count matrix columns.
- Nuclear focused dataset prepared. The 37 genes annotated on the mitochondrial
chromosome are excluded from normalization and testing.
- 19,121 genes with at least 10 counts in at least 13 samples are retained.
- Size-factor estimation and variance stabilizing transformation for
exploratory analysis.
- PCA using 500, 1000 and 2000 most variable genes along with additional
versions colored by age and sex.
- Sample distance clustering with condition, sex and age annotations.
- DESeq2 model fitting using '~age + sex +condition'
- DCM vs NF, ICM vs NF and DCM vs ICM results exacted using a 5% false
discovery rate.
- Fold change shrinkage with apeglm and export of original and shrunk MA
plots for each condition comparison.

Ongoing work includes:
- Count outlier review. Results flagged 26 genes as outliers. One as been
examined using Cook's distances and normalized counts.

The results are preliminary. Biological interpretation and pathway enrichment
are not complete yet.

## Next steps

- Summarize influential gene sample observations across 26 flagged genes.
- Annotate gene IDs and examine differential expression results using Volcano
plots.
- Compare expression patterns and pathway enrichment across three conditions.
- Compare findigns against the original publication.