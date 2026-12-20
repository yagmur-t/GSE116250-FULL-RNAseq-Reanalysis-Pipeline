# Functional Enrichment: DCM vs ICM

library(clusterProfiler)
library(org.Hs.eg.db)

# Read the annotated DCM vs ICM results (shrunk)
dcm_vs_icm_results <- read.csv(
  "results/tables/dcm_vs_icm_shrunk_annotated.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Inspect the number of rows and columns
dim(dcm_vs_icm_results)

# Keep the genes with an available p-adj value
dcm_vs_icm_eligible <- dcm_vs_icm_results[
  !is.na(dcm_vs_icm_results$padj),
  ,
  drop = FALSE
]

# Store eligible gene IDs
dcm_vs_icm_background <- dcm_vs_icm_eligible$gene_id

# Select significant genes using the existing p-adj threshold (<0.05)
dcm_vs_icm_significant <- dcm_vs_icm_eligible[
  dcm_vs_icm_eligible$padj < 0.05,
  ,
  drop = FALSE
]

# Get gene IDs of significant genes with higher expression in DCM than ICM
dcm_vs_icm_up <- dcm_vs_icm_significant$gene_id[
  dcm_vs_icm_significant$log2FoldChange > 0
]

# Get gene IDs of significant genes with lower expression in DCM than ICM
dcm_vs_icm_down <- dcm_vs_icm_significant$gene_id[
  dcm_vs_icm_significant$log2FoldChange < 0
]

# Get GO annotations related to the background genes Ensembl IDs
dcm_vs_icm_go_annotations <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = dcm_vs_icm_background,
  keytype = "ENSEMBL",
  columns = c("GOALL", "ONTOLOGYALL")
)

# Keep rows with an available Biological Process (BP) annotation
dcm_vs_icm_bp_annotations <- dcm_vs_icm_go_annotations[
  !is.na(dcm_vs_icm_go_annotations$ONTOLOGYALL) &
    dcm_vs_icm_go_annotations$ONTOLOGYALL == "BP",
  ,
  drop = FALSE
]

# Store each BP annotated background gene ID only once
dcm_vs_icm_bp_background <- unique(
  dcm_vs_icm_bp_annotations$ENSEMBL
)

# Keep higher expression genes that have BP annotation
dcm_vs_icm_up_bp <- intersect(
  dcm_vs_icm_up,
  dcm_vs_icm_bp_background
)

# Keep lower expression genes that have BP annotation
dcm_vs_icm_down_bp <- intersect(
  dcm_vs_icm_down,
  dcm_vs_icm_bp_background
)

# Get the GO ID and Ensembl ID columns for enrichment
go_bp_gene_map <- dcm_vs_icm_bp_annotations[
  ,
  c("GOALL", "ENSEMBL"),
  drop = FALSE
]

# Keep each unique GO-gene pair once
go_bp_gene_map <- unique(go_bp_gene_map)

# Get each GO ID from the BP mapping table
go_bp_term_ids <- unique(go_bp_gene_map$GOALL)

# Get the names associated with each GO ID
go_bp_term_names <- AnnotationDbi::select(
  GO.db::GO.db,
  keys = go_bp_term_ids,
  keytype = "GOID",
  columns = "TERM"
)

# Test BP overrepresentation among genes with higher expression in DCM
go_bp_dcm_vs_icm_up <- clusterProfiler::enricher(
  gene = dcm_vs_icm_up_bp,
  universe = dcm_vs_icm_bp_background,
  TERM2GENE = go_bp_gene_map,
  TERM2NAME = go_bp_term_names,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 1,
  minGSSize = 10,
  maxGSSize = 500
)

# Convert enrichment results into a data frame for inspection
go_bp_dcm_vs_icm_up_table <- as.data.frame(go_bp_dcm_vs_icm_up)

# Inspect the table
nrow(go_bp_dcm_vs_icm_up_table)

# No GO BP terms passed the set criteria for higher expression in DCM
# than ICM, using BH adjustment and pvalueCutoff = 0.05.
# The test used 311 BP annotated genes and a background of 13,084 genes.
# The enrichment object is valid, but the reported table contains 0 rows.

# Save the enrichment object for later plotting and analysis
saveRDS(
  go_bp_dcm_vs_icm_up,
  file = "results/r_objects/go_bp_dcm_vs_icm_up.rds"
)

# Test GO BP for genes expressed lower in DCM than ICM, using the same settings
go_bp_dcm_vs_icm_down <- clusterProfiler::enricher(
  gene = dcm_vs_icm_down_bp,
  universe = dcm_vs_icm_bp_background,
  TERM2GENE = go_bp_gene_map,
  TERM2NAME = go_bp_term_names,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 1,
  minGSSize = 10,
  maxGSSize = 500
)

# Convert the enrichment results into a data frame
go_bp_dcm_vs_icm_down_table <- as.data.frame(go_bp_dcm_vs_icm_down)

# Inspect the table
nrow(go_bp_dcm_vs_icm_down_table)

# Order the enrichment results from the smallest to largest p-adj value
go_bp_dcm_vs_icm_down_ranked <- go_bp_dcm_vs_icm_down_table[
  order(go_bp_dcm_vs_icm_down_table$p.adjust),
  ,
  drop = FALSE
]

# Inspect the first 10 terms and their statistics
go_bp_dcm_vs_icm_down_ranked[
  1:10,
  c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust", "Count"),
  drop = FALSE
]


# Save the DCM vs ICM low expression GO BP enrichment results
write.csv(
  go_bp_dcm_vs_icm_down_table,
  file = "results/tables/go_bp_dcm_vs_icm_down.csv",
  row.names = FALSE
)

# Save the enrichment object for later plotting and analysis
saveRDS(
  go_bp_dcm_vs_icm_down,
  file = "results/r_objects/go_bp_dcm_vs_icm_down.rds"
)
