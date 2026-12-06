# Differential Expression Analysis

library(DESeq2)
library(pheatmap)
library(ggplot2)

# Load the prepared dataset that contains raw counts, metadata and size factors
dds <- readRDS("results/r_objects/dds_prepared.rds")

# Inspect and check dds
design(dds)
levels(dds$condition)
dim(dds)

# Fit the gene expression models accounting for condition, age, and sex
dds <- DESeq(dds)
resultsNames(dds)

# Create a directory for diagnostic figures
dir.create(
  "results/plots/diagnostics",
  recursive = TRUE,
  showWarnings = FALSE
)

# Draw and save the dispersion estimates plot
pdf(
  "results/plots/diagnostics/dispersion_fit.pdf",
  width = 7,
  height = 5
)
plotDispEsts(dds)
dev.off()

# Get DCM vs NF results, accounting for age and sex
res_dcm_vs_nf <- results(
  dds,
  contrast = c("condition", "DCM", "NF"),
  alpha = 0.05
)

# Summarize the differential expression results at 5% false discovery rate
summary(res_dcm_vs_nf, alpha = 0.05)

# Plot estimated expression changes vs average expression amount
plotMA(res_dcm_vs_nf, alpha = 0.05)

# Shrink DCM vs NF fold changes while keeping the existing test results
res_dcm_vs_nf_shrunk <- lfcShrink(
  dds,
  coef = "condition_DCM_vs_NF",
  res = res_dcm_vs_nf,
  type = "apeglm"
)

# Plot original estimates using a fixed vertical range
plotMA(
  res_dcm_vs_nf,
  alpha = 0.05,
  ylim = c(-3, 3),
  main = "DCM vs NF: Original Estimates"
)

# Plot shrunken estimates using a fixed vertical range
plotMA(
  res_dcm_vs_nf_shrunk,
  alpha = 0.05,
  ylim = c(-3, 3),
  main = "DCM vs NF: Shrunken Estimates"
)

# Save the fitted DESeq2 dataset, original DCM vs NF results and the shrunken results
saveRDS(
  dds,
  file = "results/r_objects/dds_fitted.rds"
)
saveRDS(
  res_dcm_vs_nf,
  file = "results/r_objects/res_dcm_vs_nf.rds"
)
saveRDS(
  res_dcm_vs_nf_shrunk,
  file = "results/r_objects/res_dcm_vs_nf_shrunk.rds"
)

# Directory for the MA plots
dir.create(
  "results/plots/ma",
  recursive = TRUE,
  showWarnings = FALSE
  )

# Save the MA plot with the original DCM vs NF results
pdf(
  "results/plots/ma/ma_dcm_vs_nf_original.pdf",
  width = 7,
  height = 5
)
plotMA(
  res_dcm_vs_nf,
  alpha = 0.05,
  ylim = c(-3, 3),
  main = "DCM vs NF: Original Estimates"
)
dev.off()

# Save the MA plot with the shrunken DCM vs NF results
pdf(
  "results/plots/ma/ma_dcm_vs_nf_shrunk.pdf",
  width = 7,
  height = 5
)
plotMA(
  res_dcm_vs_nf_shrunk,
  alpha = 0.05,
  ylim = c(-3, 3),
  main = "DCM vs NF: Shrunken Estimates"
)
dev.off()

# Get ICM vs NF results, accounting for age and sex
res_icm_vs_nf <- results(
  dds,
  contrast = c("condition", "ICM", "NF"),
  alpha = 0.05
)

# Shrink ICM vs NF fold changes while keeping the existing test results
res_icm_vs_nf_shrunk <- lfcShrink(
  dds,
  coef = "condition_ICM_vs_NF",
  res = res_icm_vs_nf,
  type = "apeglm"
)

# Save the original and shrunken ICM vs NF results
saveRDS(
  res_icm_vs_nf,
  file = "results/r_objects/res_icm_vs_nf.rds"
)
saveRDS(
  res_icm_vs_nf_shrunk,
  file = "results/r_objects/res_icm_vs_nf_shrunk.rds"
)

# Draw and save the MA plot with the original ICM vs NF results
pdf(
  "results/plots/ma/ma_icm_vs_nf_original.pdf",
  width = 7,
  height = 5
)
plotMA(
  res_icm_vs_nf,
  alpha = 0.05,
  ylim = c(-3, 3),
  main = "ICM vs NF: Original Estimates"
)
dev.off()

# Draw and save the MA plot with the shrunken ICM vs NF results
pdf(
  "results/plots/ma/ma_icm_vs_nf_shrunk.pdf",
  width = 7,
  height = 5
)
plotMA(
  res_icm_vs_nf_shrunk,
  alpha = 0.05,
  ylim = c(-3, 3),
  main = "ICM vs NF: Shrunken Estimates"
)
dev.off()

# Get DCM vs ICM results, accounting for age and sex
res_dcm_vs_icm <- results(
  dds,
  contrast = c("condition", "DCM", "ICM"),
  alpha = 0.05
)

# Copy the fitted dataset for an ICM reference version
dds_icm_ref <- dds

# Set ICM as the reference condition in this copy
dds_icm_ref$condition <- relevel(dds_icm_ref$condition, ref = "ICM")

# Re estimate model coefficients using existing size factors
dds_icm_ref <- nbinomWaldTest(dds_icm_ref)

# Inspect
resultsNames(dds_icm_ref)

# Shrink DCM vs ICM fold changes while keeping the existing test results
res_dcm_vs_icm_shrunk <- lfcShrink(
  dds_icm_ref,
  coef = "condition_DCM_vs_ICM",
  res = res_dcm_vs_icm,
  type = "apeglm"
)

# Save the original and shrunken DCM vs ICM results
saveRDS(
  res_dcm_vs_icm,
  file = "results/r_objects/res_dcm_vs_icm.rds"
)
saveRDS(
  res_dcm_vs_icm_shrunk,
  file = "results/r_objects/res_dcm_vs_icm_shrunk.rds"
)


# Draw and save the MA plot with the original DCM vs ICM results
pdf(
  "results/plots/ma/ma_dcm_vs_icm_original.pdf",
  width = 7,
  height = 5
)
plotMA(
  res_dcm_vs_icm,
  alpha = 0.05,
  ylim = c(-3, 3),
  main = "DCM vs ICM: Original Estimates"
)
dev.off()

# Draw and save the MA plot with the shrunk DCM vs ICM results
pdf(
  "results/plots/ma/ma_dcm_vs_icm_shrunk.pdf",
  width = 7,
  height = 5
)
plotMA(
  res_dcm_vs_icm_shrunk,
  alpha = 0.05,
  ylim = c(-3, 3),
  main = "DCM vs ICM: Shrunken Estimates"
)
dev.off()


# Identify expressed genes whose original Wald-test p-values are NA (DCM vs NF)
count_outlier_rows <- (
  res_dcm_vs_nf$baseMean > 0 &
  is.na(res_dcm_vs_nf$pvalue)
)

# Get gene IDs from those rows (DCM vs NF)
count_outliers <- rownames(res_dcm_vs_nf)[count_outlier_rows]

# Identify expressed genes whose original Wald-test p-values are NA (ICM vs NF)
icm_nf_outlier_rows <- (
  res_icm_vs_nf$baseMean > 0 &
    is.na(res_icm_vs_nf$pvalue)
)

# Get gene IDs (ICM vs NF)
icm_nf_outliers <- rownames(res_icm_vs_nf)[icm_nf_outlier_rows]

# Identify expressed genes whose original Wald-test p-values are NA (DCM vs ICM)
dcm_icm_outlier_rows <- (
  res_dcm_vs_icm$baseMean > 0 &
    is.na(res_dcm_vs_icm$pvalue)
)

# Get gene IDs (DCM vs ICM)
dcm_icm_outliers <- rownames(res_dcm_vs_icm)[dcm_icm_outlier_rows]

# Verify that DCM vs NF, ICM vs NF and DCM vs ICM flag the same gene IDs
setequal(count_outliers, icm_nf_outliers)
setequal(count_outliers, dcm_icm_outliers)

# Confirmed: 26 flagged genes across all comparisons are identical

# Get Cook's distances matrix calculated during model fitting
cooks_matrix <- assays(dds)[["cooks"]]

# Get the first outlier gene's Cook's distance for every sample 
# (DCM vs NF results used)
gene_cooks <- cooks_matrix[count_outliers[1], ]

# Order samples from biggest to smallest influence
gene_cooks_sorted <- sort(gene_cooks, decreasing = TRUE)

# Inspect
head(gene_cooks_sorted, n = 5)

# Get normalized counts for the first flagged gene across all samples
gene_normalized_counts <- counts(
  dds,
  normalized = TRUE
)[count_outliers[1], ]

# Inspect expression in two most influential samples
gene_normalized_counts[c("SRR7426812", "SRR7426804")]

# Inspect the metadata for the two samples with exceptionally high counts
colData(dds)[
  c("SRR7426812", "SRR7426804"),
  c("condition", "age", "sex")
]

# Plot normalized expression for the first flagged gene across all conditions
plotCounts(
  dds,
  gene = count_outliers[1],
  intgroup = "condition",
  normalized =  TRUE
)

# Draw and save the normalized expression for the first flagged gene
pdf(
  "results/plots/diagnostics/counts_ENSG00000225972.pdf",
  width = 7,
  height = 5
)
plotCounts(
  dds,
  gene = count_outliers[1],
  intgroup = "condition",
  normalized =  TRUE
)
dev.off()

# Investigating all 26 flagged genes
# Get Cook's distances for all 26 flagged genes across all samples
outlier_cooks <- cooks_matrix[count_outliers, , drop =  FALSE]
dim(outlier_cooks)

# Transform Cook's distances for visualization while keeping the original matrix
cooks_for_plot <- log10(outlier_cooks + 1)

# Visualize influence values for the flagged genes across samples
cooks_heatmap <- pheatmap(
  cooks_for_plot,
  scale = "none",
  cluster_rows =  FALSE,
  cluster_cols = FALSE,
  border_color = NA,
  fontsize_row = 7,
  fontsize_col = 6,
  main = "Cook's Distances, log10(value + 1)"
)

# 4 genes among 26 show the most distance across samples 
# Select original Cook's distances for four genes across all samples
selected_cooks <- outlier_cooks[
  c(
    "ENSG00000225972",
    "ENSG00000310581",
    "ENSG00000294153",
    "ENSG00000251129"
  ),
  ,
  drop = FALSE
]

View(selected_cooks)

# Transpose selected matrix so that samples are rows and genes are columns
selected_cooks_by_sample <- t(selected_cooks)

# Get the sample metadata
review_metadata <- as.data.frame(colData(dds))

# Match metadata rows to the sample order in the Cook's distance matrix
review_metadata <- review_metadata[
  rownames(selected_cooks_by_sample),
  c("sample_id", "condition", "age", "sex"),
  drop = FALSE
]

# Combine the selected Cook's matrix and the metadata into one table
cooks_review <- cbind(review_metadata, selected_cooks_by_sample)

View(cooks_review)

# Create directory for the review table
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# Save the review table of 4 selected genes
write.csv(
  cooks_review,
  file = "results/tables/cooks_review_flagged_genes.csv",
  row.names = FALSE
)

# Save the heatmap of all 26 flagged genes
ggsave(
  filename = "results/plots/diagnostics/cooks_heatmap_flagged_genes.pdf",
  plot = cooks_heatmap$gtable,
  width = 12,
  height = 8,
  units = "in",
  bg = "white"
)
