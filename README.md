# Cardiac RNA-seq reanalysis of GSE116250

## Project goal

This project reanalyzes public RNA-seq data from human left ventricular tissue
to investigate gene expression differences between non-failing (NF), dilated
cardiomyopathy (DCM), and ischemic cardiomyopathy (ICM) samples. The main
question is which findings from the original study can be reproduced using a
newer reference annotation and analysis methods, while developing a reproducible
workflow.

Snakemake handles processing from raw reads through quality control, alignment
to GRCh38, and gene-level counting. Downstream analysis uses R scripts run in
RStudio and includes exploratory analysis, differential expression,
visualization, and functional enrichment.

## Dataset

[GSE116250](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116250)
contains 64 human left ventricular tissue samples from [Sweet et al.
(2018)](https://doi.org/10.1186/s12864-018-5213-9). The study used
poly(A)-enriched, stranded, single-end RNA sequencing on an Illumina HiSeq 2500.

| Group                         | Samples |
|-------------------------------|--------:|
| Non-failing (NF)              |      14 |
| Dilated cardiomyopathy (DCM)  |      37 |
| Ischemic cardiomyopathy (ICM) |      13 |
| **Total**                     |  **64** |

Sample SRR7426823 was retrieved in SRA lite format because of archive
availability at the time of downloading. Its simplified base quality scores
limit interpretation. The sample was retained following review of the available
QC results. See [NCBI's SRA format
documentation](https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/)

## Current status

**Upstream processing and gene counting are complete.** All 64 samples have been
aligned to GRCh38, sorted, indexed, and counted with featureCounts using Ensembl
release 115. All sorted BAMs passed basic integrity checks.

The cohort-wide MultiQC report, alignment summaries, mitochondrial read
fractions, and gene assignment summaries have been reviewed. Gene assignment
ranged from 73.65–79.25% of input reads.

**Differential expression analysis and its initial visualizations are complete.
GO Biological Process over-representation tests are complete for both directions
of all three comparisons. Enrichment visualization, cross-comparison review, and
biological interpretation are in progress.**

Completed work includes:

-   Sample metadata validation and matching to count matrix columns.
-   Preparation of a count dataset excluding the 37 genes annotated on the
    mitochondrial chromosome before normalization and testing.
-   Retention of 19,121 genes with at least 10 counts in at least 13 samples.
-   Size-factor estimation and variance stabilizing transformation.
-   PCA using 500, 1000 and 2000 most variable genes, with additional plots
    colored by age and sex.
-   Sample distance clustering with condition, sex and age annotations.
-   DESeq2 model fitting using '\~age + sex +condition', followed by DCM vs NF,
    ICM vs NF and DCM vs ICM comparisons.
-   Dispersion-fit review and Cook's distance diagnostics for 26 flagged genes,
    including confirmation that the same genes were flagged across comparisons.
    A heatmap of their Cook's distances, and selected gene vs sample inspections
    are also included.
-   Ensembl release 115 gene annotation and export of annotated differentional
    expression tables.
-   Fold change shrinkage with apeglm, original and shrunk MA plots, and labeled
    volcano plots for all three comparisons.
-   GO Biological Process over-representation tests for genes expressed higher
    and lower in DCM vs NF, ICM vs NF and DCM vs ICM.

All 64 samples remain included in the current analysis. Saved outputs are
available in [results/tables](results/tables/) and
[results/plots](results/plots/).

## Preliminary Findings

### Differential expression

The following gene counts use a BH-adjusted p-value threshold of `<0.05`,
applied separately within each comparison, without an additional minimum fold
change requirement.

| Comparison | Significant genes |
|------------|------------------:|
| DCM vs NF  |             7,933 |
| ICM vs NF  |             7,848 |
| DCM vs ICM |             1,372 |

### GO enrichment across comparisons

GO Biological Process over-representation tests were performed separately for
genes expressed higher and lower in each comparison. Tests used a 5% BH-adjusted
p-value threshold and considered terms associated with 10-500 background genes.

Backgrounds were prepared separately from genes with available adjusted p-values
and BP annotations. They contained 13,337 genes for DCM vs NF and ICM vs NF, and
13,084 genes for DCM vs ICM.

| Comparison | Higher expression | Lower expression |
|------------|------------------:|-----------------:|
| DCM vs NF  |                 4 |               39 |
| ICM vs NF  |               425 |               65 |
| DCM vs ICM |                 0 |              679 |

Counts are the reported GO terms. Expression directions refer to the first named
group vs the second. Zero indicates that no terms passed the reporting criteria
for that direction.

Initial review showed mitochondrial and chromosome-related terms among genes
expressed lower in DCM and ICM than NF. Immune-related terms were among genes
expressed higher in ICM than NF and among genes expressed higher in ICM than
DCM.

Selected gene sets were inspected to assess annotation overlap and examine
contributing differential-expression results. These included extracellular and
complex-assembly terms in DCM vs NF, and adaptive immune response and T cell
activation terms in ICM vs NF.

The complete reported enrichment results have been saved. Biological
interpretation remains preliminary.

### Initial GO enrichment: higher expression in DCM vs NF

GO Biological Process over-representation analysis has been completed for genes
with higher expression in DCM than NF.

After annotation matching, the analysis used **2,509 selected genes** and a
**13,337 gene background**. GO terms associated with 10-500 background genes
were considered, using clusterProfiler 4.20.0 and human annotations from
org.Hs.eg.db 3.23.1.

Four terms met the BH-adjusted p-value threshold of `<0.05`:

-   Three related extracellular organization terms, each supported by the **same
    82 genes**. Their adjusted p-values were approximately `1.0e-6`.
-   Postsynaptic actin cytoskeleton organization, supported by **nine genes**.
    Their adjusted p-values were approximately `0.0473`.

The three extracellular terms share the same 82 gene set. Their contributing
fenes include matrix components, processing enzymes, and signaling regulators.

The [enrichment results](results/tables/go_bp_dcm_vs_nf_up.csv) and contributing
gene tables have been saved. Enrichment indicates over-representation of
annotations among selected genes. The biological interpretation is preliminary
for the time being.

Counts assigned to the `MIR145` are not interpreted as direct measurements of
mature miR-145 abundance from these mRNA libraries. See [RNA-seq library
preparation
guidance](https://monashbioinformaticsplatform.github.io/RNAseq_workshop/library-preparation.html).

## Next steps

-   Plot enrichment visualizations and compare functional patters across
    conditions.
-   Continue gene level interpretation and document relevant measurement
    limitations.
-   Compare findings with the original publication while accounting for
    differences in reference annotation, statistical methods, and selection
    criteria.
