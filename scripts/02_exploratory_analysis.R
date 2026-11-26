# Exploratory Analysis
library(DESeq2)
library(ggplot2)

# Load pre-prepared dataset
dds <- readRDS('results/r_objects/dds_prepared.rds')

# Transform normalized counts for PCA and sample clustering
vsd <- vst(dds, blind = FALSE)

# Compare PCA patterns using 500, 1000 and 2000 most variable genes.
# Colored by condition.
pca_plot <- plotPCA(vsd, intgroup = "condition", ntop = 500)
pca_plot_1000 <- plotPCA(vsd, intgroup = "condition", ntop = 1000) 
pca_plot_2000 <- plotPCA(vsd, intgroup = "condition", ntop = 2000) 

# PCA plots are consistent across 500, 1000, 2000 most variable genes.
# PCA plot with 500 most variable genes is chosen for further analysis

# PCA plot using the 500 most variable genes. Colored by sex.
pca_plot_sex <- plotPCA(vsd, intgroup = "sex", ntop = 500)

# PCA plot using the 500 most variable genes. Colored by age.
pca_plot_age <- plotPCA(vsd, intgroup = "age", ntop = 500)

# Create directory for the PCA plots
dir.create("results/plots/pca", recursive = TRUE, showWarnings = FALSE)

# Save the condition PCA with 500 most variable genes
ggsave(
  filename = "results/plots/pca/pca_condition_500.png",
  plot = pca_plot,
  width = 7, height = 5, units = "in", dpi = 300
)

# Save the condition PCA with 1000 most variable genes
ggsave(
  filename = "results/plots/pca/pca_condition_1000.png",
  plot = pca_plot_1000,
  width = 7, height = 5, units = "in", dpi = 300
)

# Save the condition PCA with 2000 most variable genes
ggsave(
  filename = "results/plots/pca/pca_condition_2000.png",
  plot = pca_plot_2000,
  width = 7, height = 5, units = "in", dpi = 300
)

# Save the sex PCA with 500 most variable genes
ggsave(
  filename = "results/plots/pca/pca_sex_500.png",
  plot = pca_plot_sex,
  width = 7, height = 5, units = "in", dpi = 300
)

# Save the age PCA with 500 most variable genes
ggsave(
  filename = "results/plots/pca/pca_age_500.png",
  plot = pca_plot_age,
  width = 7, height = 5, units = "in", dpi = 300
)
