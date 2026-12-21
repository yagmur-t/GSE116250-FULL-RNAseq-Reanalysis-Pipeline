# GO Biological Process Enrichment Visualization

library(clusterProfiler)
library(enrichplot)
library(ggplot2)

# Get the DCM vs NF higher expression object
go_bp_dcm_vs_nf_up <- readRDS(
  "results/r_objects/go_bp_dcm_vs_nf_up.rds"
)

# Convert the object into a data frame
go_bp_dcm_vs_nf_up_table <-as.data.frame(go_bp_dcm_vs_nf_up)

# Inspect the table
nrow(go_bp_dcm_vs_nf_up_table)

go_bp_dcm_vs_nf_up_table[
  ,
  c("ID", "Description", "GeneRatio", "Count", "p.adjust"),
  drop = FALSE
]

# There are 4 terms, therefore all 4 will be plotted

# Plot the DCM vs NF higher expression GO BP dotplot
go_bp_dcm_vs_nf_up_dotplot <- enrichplot::dotplot(
  go_bp_dcm_vs_nf_up,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  showCategory = 4,
  font.size = 10,
  label_format = 40,
  title = "Go BP: Higher expression in DCM than NF"
)

# Save the DCM vs NF higher expression dotplot as PDF
ggsave(
  filename = "results/plots/go_bp_dcm_vs_nf_up_dotplot.pdf",
  plot = go_bp_dcm_vs_nf_up_dotplot,
  width = 10,
  height = 5,
  units = "in"
)

# Save the DCM vs NF higher expression dotplot as PNG
ggsave(
  filename = "results/plots/go_bp_dcm_vs_nf_up_dotplot.png",
  plot = go_bp_dcm_vs_nf_up_dotplot,
  width = 10,
  height = 5,
  units = "in",
  dpi = 300
)

# Get the DCM vs NF lower expression object
go_bp_dcm_vs_nf_down <- readRDS(
  "results/r_objects/go_bp_dcm_vs_nf_down.rds"
)

# Convert the object into a data frame
go_bp_dcm_vs_nf_down_table <-as.data.frame(go_bp_dcm_vs_nf_down)

# Inspect the table
nrow(go_bp_dcm_vs_nf_down_table)

# Order the table from smallest to largest p-adj value
go_bp_dcm_vs_nf_down_ranked <- go_bp_dcm_vs_nf_down_table[
  order(go_bp_dcm_vs_nf_down_table$p.adjust),
  ,
  drop = FALSE
]

# Inspect the ordered table
head(
  go_bp_dcm_vs_nf_down_ranked[
    ,
    c("ID", "Description", "GeneRatio", "Count", "p.adjust"),
    drop = FALSE
  ]
)

# Select the top 10 (out of 39) GO BPs with the smallest p-adj values
go_bp_dcm_vs_nf_down_plot_terms <- head(
  go_bp_dcm_vs_nf_down_ranked$Description,
  n = 10
)

# Inspect the selected GO BP names
go_bp_dcm_vs_nf_down_plot_terms

# Plot the DCM vs NF lower expression GO BP dotplot
go_bp_dcm_vs_nf_down_dotplot <- enrichplot::dotplot(
  go_bp_dcm_vs_nf_down,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  showCategory = go_bp_dcm_vs_nf_down_plot_terms,
  font.size = 10,
  label_format = 40,
  title = "Go BP: Lower expression in DCM than NF"
)

# Save the DCM vs NF lower expression dotplot as PDF
ggsave(
  filename = "results/plots/go_bp_dcm_vs_nf_down_dotplot.pdf",
  plot = go_bp_dcm_vs_nf_down_dotplot,
  width = 10,
  height = 7,
  units = "in"
)

# Save the DCM vs NF lower expression dotplot as PNG
ggsave(
  filename = "results/plots/go_bp_dcm_vs_nf_down_dotplot.png",
  plot = go_bp_dcm_vs_nf_down_dotplot,
  width = 10,
  height = 7,
  units = "in",
  dpi = 300
)

