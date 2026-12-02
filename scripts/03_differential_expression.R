# Differential Expression Analysis

library(DESeq2)

# Load the prepared dataset that contains raw counts, metadata and size factors
dds <- readRDS("results/r_objects/dds_prepared.rds")

# Inspect and check dds
design(dds)
levels(dds$condition)
dim(dds)

# Fit the gene expression models accounting for condition, age, and sex
dds <- DESeq(dds)
resultsNames(dds)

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
