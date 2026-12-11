# Gene annotation and visualization

library(DESeq2)

# Load the saved Ensembl 115 gene annotation lookup
gene_annotation <- read.csv(
  "results/tables/gene_annotation_ensembl115.csv",
  stringsAsFactors = FALSE
)

# Load the shrunken DCM vs NF results
res_dcm_vs_nf_shrunk <- readRDS(
  "results/r_objects/res_dcm_vs_nf_shrunk.rds"
)

# Get the Ensembl IDs for the retained genes
result_gene_ids <- rownames(res_dcm_vs_nf_shrunk)

# Find which gene IDs are absent from the annotation lookup
missing_ids <- setdiff(
  result_gene_ids,
  gene_annotation$gene_id
)

length(missing_ids)

# Locate teach gene's row in the annotation lookup
annotation_rows <- match(
  result_gene_ids,
  gene_annotation$gene_id
)

# Convert the shrunk results into a data frame
dcm_vs_nf_shrunk_annotated <- as.data.frame(res_dcm_vs_nf_shrunk)

# Store Ensembl IDs as a column
dcm_vs_nf_shrunk_annotated$gene_id <- result_gene_ids

# Add gene symbols in the same order as the results
dcm_vs_nf_shrunk_annotated$gene_name <-
  gene_annotation$gene_name[annotation_rows]

# Add gene biotypes in the same order as the results
dcm_vs_nf_shrunk_annotated$gene_biotype <- 
  gene_annotation$gene_biotype[annotation_rows]

head(dcm_vs_nf_shrunk_annotated)

# Load the shrunken ICM vs NF and DCM vs ICM results
res_icm_vs_nf_shrunk <- readRDS(
  "results/r_objects/res_icm_vs_nf_shrunk.rds"
)
res_dcm_vs_icm_shrunk <- readRDS(
  "results/r_objects/res_dcm_vs_icm_shrunk.rds"
)

# Check that ICM vs NF and DCM vs ICM has the same gene IDs in the same order
identical(result_gene_ids, rownames(res_icm_vs_nf_shrunk))
identical(result_gene_ids, rownames(res_dcm_vs_icm_shrunk))

# Annotate the shrunken ICM vs NF results using the shared mapping
icm_vs_nf_shrunk_annotated <- as.data.frame(res_icm_vs_nf_shrunk)
icm_vs_nf_shrunk_annotated$gene_id <- result_gene_ids
icm_vs_nf_shrunk_annotated$gene_name <-
  gene_annotation$gene_name[annotation_rows]
icm_vs_nf_shrunk_annotated$gene_biotype <-
  gene_annotation$gene_biotype[annotation_rows]

# Annotate the shrunken DCM vs ICM results using the shared mapping
dcm_vs_icm_shrunk_annotated <- as.data.frame(res_dcm_vs_icm_shrunk)
dcm_vs_icm_shrunk_annotated$gene_id <- result_gene_ids
dcm_vs_icm_shrunk_annotated$gene_name <-
  gene_annotation$gene_name[annotation_rows]
dcm_vs_icm_shrunk_annotated$gene_biotype <-
  gene_annotation$gene_biotype[annotation_rows]

# Save the annotated DCM vs NF, ICM vs NF and DCM vs ICM results
write.csv(
  dcm_vs_nf_shrunk_annotated,
  file = "results/tables/dcm_vs_nf_shrunk_annotated.csv",
  row.names = FALSE
)
write.csv(
  icm_vs_nf_shrunk_annotated,
  file = "results/tables/icm_vs_nf_shrunk_annotated.csv",
  row.names = FALSE
)
write.csv(
  dcm_vs_icm_shrunk_annotated,
  file = "results/tables/dcm_vs_icm_shrunk_annotated.csv",
  row.names = FALSE
)

# Create plotting data containing genes with available p-adj values
dcm_vs_nf_volcano_data <- dcm_vs_nf_shrunk_annotated[
  !is.na(dcm_vs_nf_shrunk_annotated$padj),
  ,
  drop = FALSE
]

# Create a copy ordered from smallest to largest p-adj value
dcm_vs_nf_ranked <- dcm_vs_nf_volcano_data[
  order(dcm_vs_nf_volcano_data$padj),
  ,
  drop = FALSE
]

# Select 10 genes and the related columns for inspection
dcm_vs_nf_label_candidates <- dcm_vs_nf_ranked[
  1:10,
  c("gene_id", "gene_name", "gene_biotype", "log2FoldChange", "padj"),
  drop = FALSE
]

# Set volcano plot colors (consistent with MA plot colors)
volcano_colors <- c(
  "Not significant" = "grey60",
  "Significant" = "blue"
)

# Assign each gene a category using existing FDR criteria
dcm_vs_nf_volcano_status <- ifelse(
  dcm_vs_nf_volcano_data$padj < 0.05,
  "Significant",
  "Not significant"
)

# Get each gene's color from the color palette
dcm_vs_nf_volcano_colors <- volcano_colors[dcm_vs_nf_volcano_status]

# Draw the DCM vs NF volcano plot using shrunk results and p-adj values
volcano_dcm_vs_nf <- EnhancedVolcano::EnhancedVolcano(
  dcm_vs_nf_volcano_data,
  lab = dcm_vs_nf_volcano_data$gene_name,
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 0,
  colCustom = dcm_vs_nf_volcano_colors,
  selectLab = dcm_vs_nf_label_candidates$gene_name,
  drawConnectors = TRUE,
  title = "DCM vs NF",
  subtitle = "Labels: 10 smallest adjusted p-values",
  xlab = "Shrunken log2 fold change",
  ylab = "-log10(adjusted p-value)"
)

# Create a directory for the volcano plots
dir.create("results/plots/volcano", showWarnings = FALSE)

# Save the labeled DCM vs NF volcano plot as PDF
ggplot2::ggsave(
  filename = "results/plots/volcano/volcano_dcm_vs_nf.pdf",
  plot = volcano_dcm_vs_nf,
  width = 10,
  height = 6,
  units = "in",
  bg = "white"
)

# Save the labeled DCM vs NF volcano plot as PNG
ggplot2::ggsave(
  filename = "results/plots/volcano/volcano_dcm_vs_nf.png",
  plot = volcano_dcm_vs_nf,
  width = 10,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)

# Create ICM vs NF plotting data containing genes with available p-adj values
icm_vs_nf_volcano_data <- icm_vs_nf_shrunk_annotated[
  !is.na(icm_vs_nf_shrunk_annotated$padj),
  ,
  drop = FALSE
]

# Create a copy ordered from smallest to largest p-adj value
icm_vs_nf_ranked <- icm_vs_nf_volcano_data[
  order(icm_vs_nf_volcano_data$padj),
  ,
  drop = FALSE
]

# Select 10 genes and the related columns for inspection
icm_vs_nf_label_candidates <- icm_vs_nf_ranked[
  1:10,
  c("gene_id", "gene_name", "gene_biotype", "log2FoldChange", "padj"),
  drop = FALSE
]

# Assign each gene a category using the same threshold as DCM vs NF
icm_vs_nf_volcano_status <- ifelse(
  icm_vs_nf_volcano_data$padj < 0.05,
  "Significant",
  "Not significant"
)

# Give each gene their colors using the existing shared volcano palette
icm_vs_nf_volcano_colors <- volcano_colors[
  icm_vs_nf_volcano_status
]

# Draw the ICM vs NF volcano plot using shrunk results and p-adj values
volcano_icm_vs_nf <- EnhancedVolcano::EnhancedVolcano(
  icm_vs_nf_volcano_data,
  lab = icm_vs_nf_volcano_data$gene_name,
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 0,
  colCustom = icm_vs_nf_volcano_colors,
  selectLab = icm_vs_nf_label_candidates$gene_name,
  drawConnectors = TRUE,
  title = "ICM vs NF",
  subtitle = "Labels: 10 smallest adjusted p-values",
  xlab = "Shrunken log2 fold change",
  ylab = "-log10(adjusted p-value)"
)

# Save the labeled ICM vs NF volcano plot as PDF
ggplot2::ggsave(
  filename = "results/plots/volcano/volcano_icm_vs_nf.pdf",
  plot = volcano_icm_vs_nf,
  width = 10,
  height = 6,
  units = "in",
  bg = "white"
)

# Save the labeled ICM vs NF volcano plot as PNG
ggplot2::ggsave(
  filename = "results/plots/volcano/volcano_icm_vs_nf.png",
  plot = volcano_icm_vs_nf,
  width = 10,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)

# Create DCM vs ICM plotting data containing genes with available p-adj values
dcm_vs_icm_volcano_data <- dcm_vs_icm_shrunk_annotated[
  !is.na(dcm_vs_icm_shrunk_annotated$padj),
  ,
  drop = FALSE
]

# Check how many genes remain available for plotting
nrow(dcm_vs_icm_volcano_data)

# Create a copy ordered from smallest to largest p-adj value
dcm_vs_icm_ranked <- dcm_vs_icm_volcano_data[
  order(dcm_vs_icm_volcano_data$padj),
  ,
  drop = FALSE
]

# Select 10 genes and the related columns for inspection
dcm_vs_icm_label_candidates <- dcm_vs_icm_ranked[
  1:10,
  c("gene_id", "gene_name", "gene_biotype", "log2FoldChange", "padj"),
  drop = FALSE
]

# Assign each gene a category using the same threshold as DCM vs NF & ICM vs NF
dcm_vs_icm_volcano_status <- ifelse(
  dcm_vs_icm_volcano_data$padj < 0.05,
  "Significant",
  "Not significant"
)

# Give each gene their colors using the existing shared volcano palette
dcm_vs_icm_volcano_colors <- volcano_colors[
  dcm_vs_icm_volcano_status
]

# Draw the DCM vs ICM volcano plot using shrunk results and p-adj values
volcano_dcm_vs_icm <- EnhancedVolcano::EnhancedVolcano(
  dcm_vs_icm_volcano_data,
  lab = dcm_vs_icm_volcano_data$gene_name,
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 0,
  colCustom = dcm_vs_icm_volcano_colors,
  selectLab = dcm_vs_icm_label_candidates$gene_name,
  drawConnectors = TRUE,
  title = "DCM vs ICM",
  subtitle = "Labels: 10 smallest adjusted p-values",
  xlab = "Shrunken log2 fold change",
  ylab = "-log10(adjusted p-value)"
)

# Save the labeled DCM vs ICM volcano plot as PDF
ggplot2::ggsave(
  filename = "results/plots/volcano/volcano_dcm_vs_icm.pdf",
  plot = volcano_dcm_vs_icm,
  width = 10,
  height = 6,
  units = "in",
  bg = "white"
)

# Save the labeled DCM vs ICM volcano plot as PNG
ggplot2::ggsave(
  filename = "results/plots/volcano/volcano_dcm_vs_icm.png",
  plot = volcano_dcm_vs_icm,
  width = 10,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)
