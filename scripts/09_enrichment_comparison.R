# GO BP enrichment comparison

library(clusterProfiler)
library(pheatmap)

# Get the DCM vs NF higher expression object
go_bp_dcm_vs_nf_up <- readRDS(
  "results/r_objects/go_bp_dcm_vs_nf_up.rds"
)

# Get the DCM vs NF lower expression object
go_bp_dcm_vs_nf_down <- readRDS(
  "results/r_objects/go_bp_dcm_vs_nf_down.rds"
)

# Get the ICM vs NF higher expression object
go_bp_icm_vs_nf_up <- readRDS(
  "results/r_objects/go_bp_icm_vs_nf_up.rds"
)

# Get the ICM vs NF lower expression object
go_bp_icm_vs_nf_down <- readRDS(
  "results/r_objects/go_bp_icm_vs_nf_down.rds"
)

# Get the DCM vs ICM higher expression object
go_bp_dcm_vs_icm_up <- readRDS(
  "results/r_objects/go_bp_dcm_vs_icm_up.rds"
)

# Get the DCM vs ICM lower expression object
go_bp_dcm_vs_icm_down <- readRDS(
  "results/r_objects/go_bp_dcm_vs_icm_down.rds"
)

# Convert all objects into data frames
go_bp_dcm_vs_nf_up_table <- as.data.frame(go_bp_dcm_vs_nf_up)
go_bp_dcm_vs_nf_down_table <- as.data.frame(go_bp_dcm_vs_nf_down)
go_bp_icm_vs_nf_up_table <- as.data.frame(go_bp_icm_vs_nf_up)
go_bp_icm_vs_nf_down_table <- as.data.frame(go_bp_icm_vs_nf_down)
go_bp_dcm_vs_icm_up_table <- as.data.frame(go_bp_dcm_vs_icm_up)
go_bp_dcm_vs_icm_down_table <- as.data.frame(go_bp_dcm_vs_icm_down)

# Inspect the data frames
nrow(go_bp_dcm_vs_nf_up_table)
nrow(go_bp_dcm_vs_nf_down_table)
nrow(go_bp_icm_vs_nf_up_table)
nrow(go_bp_icm_vs_nf_down_table)
nrow(go_bp_dcm_vs_icm_up_table)
nrow(go_bp_dcm_vs_icm_down_table)

# Get all 4 GO IDs for DCM vs NF higher expression
go_bp_dcm_vs_nf_up_ids <- go_bp_dcm_vs_nf_up_table$ID

# Order the DCM vs NF lower expression terms by p-adj value
go_bp_dcm_vs_nf_down_ranked <- go_bp_dcm_vs_nf_down_table[
  order(go_bp_dcm_vs_nf_down_table$p.adjust),
  ,
  drop = FALSE
]

# Select the 10 GO IDs with the smallest p-adj values
go_bp_dcm_vs_nf_down_ids <- head(
  go_bp_dcm_vs_nf_down_ranked$ID,
  n = 10
)

# Order the ICM vs NF higher expression terms by p-adj value
go_bp_icm_vs_nf_up_ranked <- go_bp_icm_vs_nf_up_table[
  order(go_bp_icm_vs_nf_up_table$p.adjust),
  ,
  drop = FALSE
]

# Select the 10 GO IDs with the smallest p-adj values
go_bp_icm_vs_nf_up_ids <- head(
  go_bp_icm_vs_nf_up_ranked$ID,
  n = 10
)

# Order the ICM vs NF lower expression terms by p-adj value
go_bp_icm_vs_nf_down_ranked <- go_bp_icm_vs_nf_down_table[
  order(go_bp_icm_vs_nf_down_table$p.adjust),
  ,
  drop = FALSE
]

# Select the 10 GO IDs with the smallest p-adj values
go_bp_icm_vs_nf_down_ids <- head(
  go_bp_icm_vs_nf_down_ranked$ID,
  n = 10
)

# Order the DCM vs ICM lower expression terms by p-adj value
go_bp_dcm_vs_icm_down_ranked <- go_bp_dcm_vs_icm_down_table[
  order(go_bp_dcm_vs_icm_down_table$p.adjust),
  ,
  drop = FALSE
]

# Select the 10 GO IDs with the smallest p-adj values
go_bp_dcm_vs_icm_down_ids <- head(
  go_bp_dcm_vs_icm_down_ranked$ID,
  n = 10
)

# Combine the GO IDs selected from the five dotplots
go_bp_selected_ids <- c(
  go_bp_dcm_vs_nf_up_ids,
  go_bp_dcm_vs_nf_down_ids,
  go_bp_icm_vs_nf_up_ids,
  go_bp_icm_vs_nf_down_ids,
  go_bp_dcm_vs_icm_down_ids
)

# Check the number of entries before removing repeated IDs
length(go_bp_selected_ids)

# Keep one occurrence of each GO ID for the heatmap rows
go_bp_heatmap_ids <- unique(go_bp_selected_ids)

# Check the number of distinct GO IDs
length(go_bp_heatmap_ids)

# Define the column names for the six directional results
go_bp_comparison_names <- c(
  "DCM vs NF up",
  "DCM vs NF down",
  "ICM vs NF up",
  "ICM vs NF down",
  "DCM vs ICM up",
  "DCM vs ICM down"
)

# Create an empty numeric matrix for the adjusted p-values
go_bp_padj_matrix <- matrix(
  data = NA_real_,
  nrow = length(go_bp_heatmap_ids),
  ncol = length(go_bp_comparison_names)
)

# Assign the selected GO IDs as row names
rownames(go_bp_padj_matrix) <- go_bp_heatmap_ids

# Assign the directional results as column names
colnames(go_bp_padj_matrix) <- go_bp_comparison_names

# Check the matrix dimensions
dim(go_bp_padj_matrix)

# Find each heatmap GO ID in the DCM vs NF higher expression table
go_bp_dcm_vs_nf_up_matches <- match(
  go_bp_heatmap_ids,
  go_bp_dcm_vs_nf_up_table$ID
)

# Fill the column with the matching adjusted p-values
go_bp_padj_matrix[, "DCM vs NF up"] <-
  go_bp_dcm_vs_nf_up_table$p.adjust[go_bp_dcm_vs_nf_up_matches]

# Inspect the first six entries in the populated column
head(go_bp_padj_matrix[, "DCM vs NF up"])

# Count the populated cells in this column
sum(!is.na(go_bp_padj_matrix[, "DCM vs NF up"]))

# Find each heatmap GO ID in the DCM vs NF lower expression table
go_bp_dcm_vs_nf_down_matches <- match(
  go_bp_heatmap_ids,
  go_bp_dcm_vs_nf_down_table$ID
)

# Fill the column with the matching adjusted p-values
go_bp_padj_matrix[, "DCM vs NF down"] <-
  go_bp_dcm_vs_nf_down_table$p.adjust[go_bp_dcm_vs_nf_down_matches]

# Inspect the first six entries in the populated column
head(go_bp_padj_matrix[, "DCM vs NF down"])

# Count the populated cells in this column
sum(!is.na(go_bp_padj_matrix[, "DCM vs NF down"]))

# Find each heatmap GO ID in the ICM vs NF higher expression table
go_bp_icm_vs_nf_up_matches <- match(
  go_bp_heatmap_ids,
  go_bp_icm_vs_nf_up_table$ID
)

# Fill the column with the matching adjusted p-values
go_bp_padj_matrix[, "ICM vs NF up"] <-
  go_bp_icm_vs_nf_up_table$p.adjust[go_bp_icm_vs_nf_up_matches]

# Inspect the first six entries in the populated column
head(go_bp_padj_matrix[, "ICM vs NF up"])

# Count the populated cells in this column
sum(!is.na(go_bp_padj_matrix[, "ICM vs NF up"]))

# Find each heatmap GO ID in the ICM vs NF lower expression table
go_bp_icm_vs_nf_down_matches <- match(
  go_bp_heatmap_ids,
  go_bp_icm_vs_nf_down_table$ID
)

# Fill the column with the matching adjusted p-values
go_bp_padj_matrix[, "ICM vs NF down"] <-
  go_bp_icm_vs_nf_down_table$p.adjust[go_bp_icm_vs_nf_down_matches]

# Inspect the first six entries in the populated column
head(go_bp_padj_matrix[, "ICM vs NF down"])

# Count the populated cells in this column
sum(!is.na(go_bp_padj_matrix[, "ICM vs NF down"]))

# The DCM vs ICM higher expression column remains NA because no terms
# passed the enrichment reporting criteria for that direction.

# Find each heatmap GO ID in the DCM vs ICM lower expression table
go_bp_dcm_vs_icm_down_matches <- match(
  go_bp_heatmap_ids,
  go_bp_dcm_vs_icm_down_table$ID
)

# Fill the column with the matching adjusted p-values
go_bp_padj_matrix[, "DCM vs ICM down"] <-
  go_bp_dcm_vs_icm_down_table$p.adjust[go_bp_dcm_vs_icm_down_matches]

# Inspect the first six entries in the populated column
head(go_bp_padj_matrix[, "DCM vs ICM down"])

# Count the populated cells in this column
sum(!is.na(go_bp_padj_matrix[, "DCM vs ICM down"]))

# Transform adjusted p-values into values for the heatmap color scale
go_bp_heatmap_matrix <- -log10(go_bp_padj_matrix)

# Inspect the first six rows of the transformed matrix
head(go_bp_heatmap_matrix)


