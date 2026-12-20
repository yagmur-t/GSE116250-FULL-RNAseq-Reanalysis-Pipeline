# Functional Enrichment: ICM vs NF

library(clusterProfiler)
library(org.Hs.eg.db)

# Read the annotated ICM vs NF results (shrunk)
icm_vs_nf_results <- read.csv(
  "results/tables/icm_vs_nf_shrunk_annotated.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

dim(icm_vs_nf_results)

# Keep the genes with an available p-adj value
icm_vs_nf_eligible <- icm_vs_nf_results[
  !is.na(icm_vs_nf_results$padj),
  ,
  drop = FALSE
]

# Store eligible gene IDs
icm_vs_nf_background <- icm_vs_nf_eligible$gene_id

# Select significant genes using the existing p-adj threshold (<0.05)
icm_vs_nf_significant <- icm_vs_nf_eligible[
  icm_vs_nf_eligible$padj < 0.05,
  ,
  drop = FALSE
]

# Get gene IDs of significant genes with higher expression in ICM than NF
icm_vs_nf_up <- icm_vs_nf_significant$gene_id[
  icm_vs_nf_significant$log2FoldChange > 0
]

# Get gene IDs of significant genes with lower expression in ICM than NF
icm_vs_nf_down <- icm_vs_nf_significant$gene_id[
  icm_vs_nf_significant$log2FoldChange < 0
]

# Get GO annotations related to the background genes Ensembl IDs
icm_vs_nf_go_annotations <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = icm_vs_nf_background,
  keytype = "ENSEMBL",
  columns = c("GOALL", "ONTOLOGYALL")
)

# Keep rows with an available Biological Process (BP) annotation
icm_vs_nf_bp_annotations <- icm_vs_nf_go_annotations[
  !is.na(icm_vs_nf_go_annotations$ONTOLOGYALL) &
    icm_vs_nf_go_annotations$ONTOLOGYALL == "BP",
  ,
  drop = FALSE
]

# Store each BP annotated background gene ID only once
icm_vs_nf_bp_background <- unique(
  icm_vs_nf_bp_annotations$ENSEMBL
)

# Keep higher expression genes that have BP annotation
icm_vs_nf_up_bp <- intersect(
  icm_vs_nf_up,
  icm_vs_nf_bp_background
)

# Keep lower expression genes that have BP annotation
icm_vs_nf_down_bp <- intersect(
  icm_vs_nf_down,
  icm_vs_nf_bp_background
)

# Get the GO ID and Ensembl ID columns for enrichment
go_bp_gene_map <- icm_vs_nf_bp_annotations[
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

# Test BP overrepresentation among genes with higher expression in ICM
go_bp_icm_vs_nf_up <- clusterProfiler::enricher(
  gene = icm_vs_nf_up_bp,
  universe = icm_vs_nf_bp_background,
  TERM2GENE = go_bp_gene_map,
  TERM2NAME = go_bp_term_names,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 1,
  minGSSize = 10,
  maxGSSize = 500
)

# Convert enrichment results into a data frame for inspection
go_bp_icm_vs_nf_up_table <- as.data.frame(go_bp_icm_vs_nf_up)

# Inspect the table
nrow(go_bp_icm_vs_nf_up_table)

# Order the enrichment results from the smallest to largest p-adj value
go_bp_icm_vs_nf_up_ranked <- go_bp_icm_vs_nf_up_table[
  order(go_bp_icm_vs_nf_up_table$p.adjust),
  ,
  drop = FALSE
]

# Inspect the first 10 terms and their statistics
go_bp_icm_vs_nf_up_ranked[
  1:10,
  c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust", "Count"),
  drop = FALSE
]

# Keep GO associations for the selected high expression genes (ICM vs NF)
icm_vs_nf_up_go_map <- go_bp_gene_map[
  go_bp_gene_map$ENSEMBL %in% icm_vs_nf_up_bp,
  ,
  drop = FALSE
]

# Get selected genes related to adaptive immune response
icm_vs_nf_up_adaptive_immune <- icm_vs_nf_up_go_map$ENSEMBL[
  icm_vs_nf_up_go_map$GOALL == "GO:0002250"
]

# Get selected genes related to T cell activation
icm_vs_nf_up_t_cell <- icm_vs_nf_up_go_map$ENSEMBL[
  icm_vs_nf_up_go_map$GOALL == "GO:0042110"
]

# Get selected genes shared by the two terms
icm_vs_nf_up_immune_overlap <- intersect(
  icm_vs_nf_up_adaptive_immune,
  icm_vs_nf_up_t_cell
)

# Get gene names and related expression results for the adaptive immune set
icm_vs_nf_up_adaptive_immune_table <- icm_vs_nf_results[
  icm_vs_nf_results$gene_id %in% icm_vs_nf_up_adaptive_immune,
  c("gene_id", "gene_name", "baseMean", "log2FoldChange", "padj"),
  drop = FALSE
]

# Get gene names and related expression results for the T cell set
icm_vs_nf_up_t_cell_table <- icm_vs_nf_results[
  icm_vs_nf_results$gene_id %in% icm_vs_nf_up_t_cell,
  c("gene_id", "gene_name", "baseMean", "log2FoldChange", "padj"),
  drop = FALSE
]

# Save the ICM vs NF high expression GO BP enrichment results
write.csv(
  go_bp_icm_vs_nf_up_table,
  file = "results/tables/go_bp_icm_vs_nf_up.csv",
  row.names = FALSE
)

# Save the adaptive immune genes and their expression results
write.csv(
  icm_vs_nf_up_adaptive_immune_table,
  file = "results/tables/go_bp_icm_vs_nf_up_adaptive_immune_genes.csv",
  row.names = FALSE
)

# Save the T cell genes and their expression results
write.csv(
  icm_vs_nf_up_t_cell_table,
  file = "results/tables/go_bp_icm_vs_nf_up_t_cell_genes.csv",
  row.names = FALSE
)

# Save the enrichment object for later plotting and analysis
saveRDS(
  go_bp_icm_vs_nf_up,
  file = "results/r_objects/go_bp_icm_vs_nf_up.rds"
)

# Test GO BP for genes expressed lower in ICM than NF, using the same settings
go_bp_icm_vs_nf_down <- clusterProfiler::enricher(
  gene = icm_vs_nf_down_bp,
  universe = icm_vs_nf_bp_background,
  TERM2GENE = go_bp_gene_map,
  TERM2NAME = go_bp_term_names,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 1,
  minGSSize = 10,
  maxGSSize = 500
)

# Convert the enrichment results into a data frame
go_bp_icm_vs_nf_down_table <- as.data.frame(go_bp_icm_vs_nf_down)

# Inspect the table
nrow(go_bp_icm_vs_nf_down_table)

# Order the enrichment results from the smallest to largest p-adj value
go_bp_icm_vs_nf_down_ranked <- go_bp_icm_vs_nf_down_table[
  order(go_bp_icm_vs_nf_down_table$p.adjust),
  ,
  drop = FALSE
]

# Inspect the first 10 terms and their statistics
go_bp_icm_vs_nf_down_ranked[
  1:10,
  c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust", "Count"),
  drop = FALSE
]

# Inspect the remaining entries
go_bp_icm_vs_nf_down_ranked[
  11:nrow(go_bp_icm_vs_nf_down_ranked),
  c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust", "Count"),
  drop = FALSE
]

# Save the ICM vs NF low expression GO BP enrichment results
write.csv(
  go_bp_icm_vs_nf_down_table,
  file = "results/tables/go_bp_icm_vs_nf_down.csv",
  row.names = FALSE
)

# Save the enrichment object for later plotting and analysis
saveRDS(
  go_bp_icm_vs_nf_down,
  file = "results/r_objects/go_bp_icm_vs_nf_down.rds"
)
