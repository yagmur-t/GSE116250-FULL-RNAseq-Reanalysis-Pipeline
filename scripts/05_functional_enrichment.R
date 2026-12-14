# Functional Enrichment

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

