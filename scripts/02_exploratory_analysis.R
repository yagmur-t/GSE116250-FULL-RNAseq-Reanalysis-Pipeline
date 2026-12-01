# Exploratory Analysis
library(DESeq2)
library(ggplot2)
library(pheatmap)

# Load pre-prepared dataset
dds <- readRDS('results/r_objects/dds_prepared.rds')

# Transform normalized counts for PCA and sample clustering
vsd <- vst(dds, blind = FALSE)

# Define condition colors to be shared by future plots
condition_colors <- c(
  NF = "#F8766D",
  DCM = "#00BA38",
  ICM = "#619CFF"
)

# Define sex colors to be shared by future plots
sex_colors <- c(
  male = "#F8766D",
  female = "#00BFC4"
)

# Define a gradient from dark blue for younger age to light blue for older age
age_colors <- c("#132B43", "#56B1F7")

# Compare PCA patterns using 500, 1000 and 2000 most variable genes.
# Colored by condition.
pca_plot <- plotPCA(vsd, intgroup = "condition", ntop = 500) +
  scale_color_manual(values = condition_colors)

pca_plot_1000 <- plotPCA(vsd, intgroup = "condition", ntop = 1000) +
  scale_color_manual(values = condition_colors)

pca_plot_2000 <- plotPCA(vsd, intgroup = "condition", ntop = 2000) +
  scale_color_manual(values = condition_colors)

# PCA plots are consistent across 500, 1000, 2000 most variable genes.
# PCA plot with 500 most variable genes is chosen for further analysis

# PCA plot using the 500 most variable genes. Colored by sex.
pca_plot_sex <- plotPCA(vsd, intgroup = "sex", ntop = 500) +
  scale_color_manual(values = sex_colors)

# PCA plot using the 500 most variable genes. Colored by age.
pca_plot_age <- plotPCA(vsd, intgroup = "age", ntop = 500) +
  scale_color_gradientn(colors = age_colors)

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

# Extract the variance stabilized expression values for all genes and samples
transformed_expression <- assay(vsd)

# Inspection
dim(transformed_expression)
transformed_expression[1:3, 1:3]

# Transpose the expression matrix so samples are rows and genes are columns
sample_expression <- t(transformed_expression)

# Calculate Euclidean distances between samples using transformed expression
sample_distances <- dist(sample_expression, method = "euclidean")

# Convert the distances into a square matrix for inspection and plotting
distance_matrix <- as.matrix(sample_distances)

# Group the palettes by metadata column for the heatmap annotations
annotation_colors <- list(
  condition = condition_colors,
  sex = sex_colors,
  age = age_colors
)

# Full distance table as a heatmap
pheatmap(
  distance_matrix,
  clustering_distance_rows = sample_distances,
  clustering_distance_cols = sample_distances,
  scale = "none",
  main = "Sample distances across 19,121 genes"
)

# Extract sample metadata from variance stabilized data
sample_annotation <- as.data.frame(colData(vsd))

# Keep condition, sex and age for annotation
sample_annotation <- sample_annotation[
  , c("condition","sex","age"),
  drop = FALSE
]

# Plot sample distances with condition, sex and age annotations
sample_heatmap <- pheatmap(
  distance_matrix,
  clustering_distance_rows = sample_distances,
  clustering_distance_cols = sample_distances,
  scale = "none",
  annotation_col = sample_annotation,
  annotation_row = sample_annotation,
  annotation_colors = annotation_colors,
  main = "Sample distances across 19,121 genes",
  fontsize_row = 6,
  fontsize_col = 6
)

# Quick note: Sample SRR7426846 has relatively large distance from
# other samples in the heatmap

# Save annotated sample-distance heatmap as a PDF
ggsave(
  filename = "results/plots/sample_distance_heatmap.pdf",
  plot = sample_heatmap$gtable,
  width = 12,
  height = 12,
  units = "in",
  bg = "white"
)

# Investigate the flagged sample SRR7426846 by heatmap
# Get the coordinates and data from the 500 gene PCA
pca_data <- plotPCA(
  vsd,
  intgroup = "condition",
  ntop = 500,
  returnData = TRUE
)

# Select the PCA information for sample SRR7426846
sample_6846 <- pca_data[
  pca_data$name == "SRR7426846",
  ,
  drop = FALSE
  ]

# Highlight sample SRR7426846 on the PCA plot
pca_6846 <- pca_plot +
  geom_point(
    data = sample_6846,
    shape = 1,
    color = "black",
    size = 5,
    stroke = 1,
  ) +
  geom_text(
    data = sample_6846,
    mapping = aes(label = name),
    color = "black",
    vjust = -1,
    size = 3
  )

# SRR7426846 position on PCA is consistent with expectations
# SRR7426846 will be retained in the analysis.

# Save the highlighted PCA plot
ggsave(
  filename = "results/plots/pca_review_SRR7426846.png",
  plot = pca_6846,
  width = 7,
  height = 5,
  units = "in",
  dpi = 300
)
