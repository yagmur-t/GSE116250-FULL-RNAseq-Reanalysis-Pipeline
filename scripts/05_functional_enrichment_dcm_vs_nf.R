# Functional Enrichment: DCM vs NF

library(clusterProfiler)
library(org.Hs.eg.db)

# Read the annotated DCM vs NF results (shrunk)
dcm_vs_nf_results <- read.csv(
  "results/tables/dcm_vs_nf_shrunk_annotated.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

dim(dcm_vs_nf_results)

# Keep the genes with an available p-adj value
dcm_vs_nf_eligible <- dcm_vs_nf_results[
  !is.na(dcm_vs_nf_results$padj),
  ,
  drop = FALSE
]

# Store eligible gene IDs
dcm_vs_nf_background <- dcm_vs_nf_eligible$gene_id

# Select significant genes using the existing p=adj threshold (<0.05)
dcm_vs_nf_significant <- dcm_vs_nf_eligible[
  dcm_vs_nf_eligible$padj < 0.05,
  ,
  drop = FALSE
]

# Get gene IDs of significant genes with higher expression in DCM than NF
dcm_vs_nf_up <- dcm_vs_nf_significant$gene_id[
  dcm_vs_nf_significant$log2FoldChange > 0
]

# Get gene IDs of significant genes with lower expression in DCM than NF
dcm_vs_nf_down <- dcm_vs_nf_significant$gene_id[
  dcm_vs_nf_significant$log2FoldChange < 0
]

# Get GO annotations related to the background genes Ensembl IDs
dcm_vs_nf_go_annotations <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = dcm_vs_nf_background,
  keytype = "ENSEMBL",
  columns = c("GOALL", "ONTOLOGYALL")
)

# Keep rows with an available Biological Process (BP) annotation
dcm_vs_nf_bp_annotations <- dcm_vs_nf_go_annotations[
  !is.na(dcm_vs_nf_go_annotations$ONTOLOGYALL) &
    dcm_vs_nf_go_annotations$ONTOLOGYALL == "BP",
  ,
  drop = FALSE
]

# Store each BP annotated background gene ID only once
dcm_vs_nf_bp_background <- unique(
  dcm_vs_nf_bp_annotations$ENSEMBL
)

# Keep higher expression genes that have BP annotation
dcm_vs_nf_up_bp <- intersect(
  dcm_vs_nf_up,
  dcm_vs_nf_bp_background
)

# Keep lower expression genes that have BP annotation
dcm_vs_nf_down_bp <- intersect(
  dcm_vs_nf_down,
  dcm_vs_nf_bp_background
)

# Get the GO ID and Ensembl ID columns for enrichment
go_bp_gene_map <- dcm_vs_nf_bp_annotations[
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
go_bp_dcm_vs_nf_up <- clusterProfiler::enricher(
  gene = dcm_vs_nf_up_bp,
  universe = dcm_vs_nf_bp_background,
  TERM2GENE = go_bp_gene_map,
  TERM2NAME = go_bp_term_names,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 1,
  minGSSize = 10,
  maxGSSize = 500
)

# Convert enrichment results into a data frame for inspection
go_bp_dcm_vs_nf_up_table <- as.data.frame(go_bp_dcm_vs_nf_up)

# Inspect the table
nrow(go_bp_dcm_vs_nf_up_table)
go_bp_dcm_vs_nf_up_table[
  ,
  c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust", "Count"),
  drop = FALSE
]

# Keep GO associations for the selected high expression genes (DCM vs NF)
dcm_vs_nf_up_go_map <- go_bp_gene_map[
  go_bp_gene_map$ENSEMBL %in% dcm_vs_nf_up_bp,
  ,
  drop = FALSE
]

# Get selected genes related to extracellular matrix organization
dcm_vs_nf_up_ecm <- dcm_vs_nf_up_go_map$ENSEMBL[
  dcm_vs_nf_up_go_map$GOALL == "GO:0030198"
]

# Get selected genes related to extracellular structure organization
dcm_vs_nf_up_structure <- dcm_vs_nf_up_go_map$ENSEMBL[
  dcm_vs_nf_up_go_map$GOALL == "GO:0043062"
]

# Get selected genes related to external encapsulating structure organization
dcm_vs_nf_up_encapsulating <- dcm_vs_nf_up_go_map$ENSEMBL[
  dcm_vs_nf_up_go_map$GOALL == "GO:0045229"
]

# Confirm that each extracted set contains 82 genes
length(dcm_vs_nf_up_ecm)
length(dcm_vs_nf_up_structure)
length(dcm_vs_nf_up_encapsulating)

# Compare the ECM set with the other two
setequal(dcm_vs_nf_up_ecm, dcm_vs_nf_up_structure)
setequal(dcm_vs_nf_up_ecm, dcm_vs_nf_up_encapsulating)

# Get selected genes related to postsynaptic actin cytoskeleton organization
dcm_vs_nf_up_cytoskeleton <- dcm_vs_nf_up_go_map$ENSEMBL[
  dcm_vs_nf_up_go_map$GOALL == "GO:0098974"
]

# Get the gene names and the related differential expression results
dcm_vs_nf_up_cytoskeleton_table <- dcm_vs_nf_results[
  dcm_vs_nf_results$gene_id %in% dcm_vs_nf_up_cytoskeleton,
  c("gene_id", "gene_name", "baseMean", "log2FoldChange", "padj"),
  drop = FALSE
]

# Get the gene names and related diff. expression results for the ECM gene set
dcm_vs_nf_up_ecm_table <- dcm_vs_nf_results[
  dcm_vs_nf_results$gene_id %in% dcm_vs_nf_up_ecm,
  c("gene_id", "gene_name", "baseMean", "log2FoldChange", "padj"),
  drop = FALSE
]

# Save the DCM vs NF high expression GO BP enrichment results
write.csv(
  go_bp_dcm_vs_nf_up_table,
  file = "results/tables/go_bp_dcm_vs_nf_up.csv",
  row.names = FALSE
)

# Save the 9 cytoskeleton genes and their expression results
write.csv(
  dcm_vs_nf_up_cytoskeleton_table,
  file = "results/tables/go_bp_dcm_vs_nf_up_cytoskeleton_genes.csv",
  row.names = FALSE
)

# Save the 82 gene ECM set and its expression results
write.csv(
  dcm_vs_nf_up_ecm_table,
  file = "results/tables/go_bp_dcm_vs_nf_up_ecm_genes.csv",
  row.names = FALSE
)

# Save the enrichment object for later plotting and analysis
saveRDS(
  go_bp_dcm_vs_nf_up,
  file = "results/r_objects/go_bp_dcm_vs_nf_up.rds"
)

# Test GO BP for genes expressed lower in DCM than NF, using the same settings
go_bp_dcm_vs_nf_down <- clusterProfiler::enricher(
  gene = dcm_vs_nf_down_bp,
  universe = dcm_vs_nf_bp_background,
  TERM2GENE = go_bp_gene_map,
  TERM2NAME = go_bp_term_names,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 1,
  minGSSize = 10,
  maxGSSize = 500
)

# Convert the enrichment results into a data frame
go_bp_dcm_vs_nf_down_table <- as.data.frame(go_bp_dcm_vs_nf_down)

# Order the enrichment results from the smallest to largest p-adj value
go_bp_dcm_nf_down_ranked <- go_bp_dcm_vs_nf_down_table[
  order(go_bp_dcm_vs_nf_down_table$p.adjust),
  ,
  drop = FALSE
]

# Inspect the first 10 terms and their statistics
go_bp_dcm_nf_down_ranked[
  1:10,
  c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust", "Count"),
  drop = FALSE
]

# Inspect the remaining entries
go_bp_dcm_nf_down_ranked[
  11:39,
  c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust", "Count"),
  drop = FALSE
]

# Keep GO associations for the selected low expression genes (DCM vs NF)
dcm_vs_nf_down_go_map <- go_bp_gene_map[
  go_bp_gene_map$ENSEMBL %in% dcm_vs_nf_down_bp,
  ,
  drop = FALSE
]

# Get selected genes related to NADH dehydrogenase complex assembly
dcm_vs_nf_down_nadh <- dcm_vs_nf_down_go_map$ENSEMBL[
  dcm_vs_nf_down_go_map$GOALL == "GO:0010257"
]

# Get selected genes related to mitochondrial complex I assembly
dcm_vs_nf_down_complex1 <- dcm_vs_nf_down_go_map$ENSEMBL[
  dcm_vs_nf_down_go_map$GOALL == "GO:0032981"
]

# Check the number of genes in each set
length(dcm_vs_nf_down_nadh)
length(dcm_vs_nf_down_complex1)

# Check whether both contain the same gene IDs
setequal(
  dcm_vs_nf_down_nadh,
  dcm_vs_nf_down_complex1
)

# Get the differential expression results for the shared 19 gene set
dcm_vs_nf_down_nadh_table <- dcm_vs_nf_results[
  dcm_vs_nf_results$gene_id %in% dcm_vs_nf_down_nadh,
  c("gene_id", "gene_name", "baseMean", "log2FoldChange", "padj"),
  drop = FALSE
]

# Save the DCM vs NF low expression GO BP enrichment results
write.csv(
  go_bp_dcm_vs_nf_down_table,
  file = "results/tables/go_bp_dcm_vs_nf_down.csv",
  row.names = FALSE
)

# Save the shared 19 gene table (NADH & complex I)
write.csv(
  dcm_vs_nf_down_nadh_table,
  file = "results/tables/go_bp_dcm_vs_nf_down_nadh_genes.csv",
  row.names = FALSE
)

# Save the enrichment object for later plotting and analysis
saveRDS(
  go_bp_dcm_vs_nf_down,
  file = "results/r_objects/go_bp_dcm_vs_nf_down.rds"
)