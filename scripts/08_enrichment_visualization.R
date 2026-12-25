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

# Get the ICM vs NF higher expression object
go_bp_icm_vs_nf_up <- readRDS(
  "results/r_objects/go_bp_icm_vs_nf_up.rds"
)

# Convert it into a data frame
go_bp_icm_vs_nf_up_table <- as.data.frame(go_bp_icm_vs_nf_up)

# Check the table
nrow(go_bp_icm_vs_nf_up_table)

# Order the table form smallest to largest p-adj value
go_bp_icm_vs_nf_up_ranked <- go_bp_icm_vs_nf_up_table[
  order(go_bp_icm_vs_nf_up_table$p.adjust),
  ,
  drop = FALSE
]

# Inspect the top 10 terms (out of 425) with the smallest p-adj values
head(
  go_bp_icm_vs_nf_up_ranked[
  c("ID", "Description", "GeneRatio", "Count", "p.adjust"),
  drop =  FALSE
  ],
  n = 10
)

# Select the 10 GO terms with the smallest p-adj values
go_bp_icm_vs_nf_up_plot_terms <- head(
  go_bp_icm_vs_nf_up_ranked$Description,
  n = 10
)

# Plot the ICM vs NF higher expression GO BP dotplot
go_bp_icm_vs_nf_up_dotplot <- enrichplot::dotplot(
  go_bp_icm_vs_nf_up,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  showCategory = go_bp_icm_vs_nf_up_plot_terms,
  font.size = 10,
  label_format = 40,
  title = "GO BP: Higher expression in ICM than NF"
)

# Save the ICM vs NF higher expression GO BP dotplot as a PDF
ggsave(
  filename = "results/plots/go_bp_icm_vs_nf_up_dotplot.pdf",
  plot = go_bp_icm_vs_nf_up_dotplot,
  width = 10,
  height = 7,
  units = "in"
)

# Save the ICM vs NF higher expression GO BP dotplot as a PNG
ggsave(
  filename = "results/plots/go_bp_icm_vs_nf_up_dotplot.png",
  plot = go_bp_icm_vs_nf_up_dotplot,
  width = 10,
  height = 7,
  units = "in",
  dpi = 300
)

# Get the ICM vs NF lower expression object
go_bp_icm_vs_nf_down <- readRDS(
  "results/r_objects/go_bp_icm_vs_nf_down.rds"
)

# Convert it into a data frame
go_bp_icm_vs_nf_down_table <- as.data.frame(go_bp_icm_vs_nf_down)

# Check the table
nrow(go_bp_icm_vs_nf_down_table)

# Order the table from smallest to largest p-adj value
go_bp_icm_vs_nf_down_ranked <- go_bp_icm_vs_nf_down_table[
  order(go_bp_icm_vs_nf_down_table$p.adjust),
  ,
  drop = FALSE
]

# Inspect the 10 terms with the smallest p-adj values
head(
  go_bp_icm_vs_nf_down_ranked[
    ,
    c("ID", "Description", "GeneRatio", "Count", "p.adjust"),
    drop = FALSE
  ],
  n = 10
)

# Select the top 10 GO terms with the smallest p-adj values
go_bp_icm_vs_nf_down_plot_terms <- head(
  go_bp_icm_vs_nf_down_ranked$Description,
  n = 10
)

# Plot the ICM vs NF higher expression GO BP dotplot
go_bp_icm_vs_nf_down_dotplot <- enrichplot::dotplot(
  go_bp_icm_vs_nf_down,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  showCategory = go_bp_icm_vs_nf_down_plot_terms,
  font.size = 10,
  label_format = 40,
  title = "GO BP: Lower expression in ICM than NF"
)

# Save the ICM vs NF lower expression GO BP dotplot as a PDF
ggsave(
  filename = "results/plots/go_bp_icm_vs_nf_down_dotplot.pdf",
  plot = go_bp_icm_vs_nf_down_dotplot,
  width = 10,
  height = 7,
  units = "in"
)

# Save the ICM vs NF lower expression GO BP dotplot as a PNG
ggsave(
  filename = "results/plots/go_bp_icm_vs_nf_down_dotplot.png",
  plot = go_bp_icm_vs_nf_down_dotplot,
  width = 10,
  height = 7,
  units = "in",
  dpi = 300
)

# No DCM vs ICM higher expression dotplot is created because no GO BP terms
# passed the enrichment reporting criteria for that direction.

# Get the DCM vs ICM lower expression object
go_bp_dcm_vs_icm_down <- readRDS(
  "results/r_objects/go_bp_dcm_vs_icm_down.rds"
)

# Convert it into a data frame
go_bp_dcm_vs_icm_down_table <- as.data.frame(go_bp_dcm_vs_icm_down)

# Inspect the table
nrow(go_bp_dcm_vs_icm_down_table)

# Order the table from smallest to largest p-adj value
go_bp_dcm_vs_icm_down_ranked <- go_bp_dcm_vs_icm_down_table[
  order(go_bp_dcm_vs_icm_down_table$p.adjust),
  ,
  drop = FALSE
]

# Inspect the 10 terms with the smallest p-adj values
head(
  go_bp_dcm_vs_icm_down_ranked[
    ,
    c("ID", "Description", "GeneRatio", "Count", "p.adjust"),
    drop = FALSE
  ],
  n = 10
)

# Select the 10 GO terms with the smallest p-adj values
go_bp_dcm_vs_icm_down_plot_terms <- head(
  go_bp_dcm_vs_icm_down_ranked$Description,
  n = 10
)

# Plot the DCM vs ICM lower expression GO BP dotplot
go_bp_dcm_vs_icm_down_dotplot <- enrichplot::dotplot(
  go_bp_dcm_vs_icm_down,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  showCategory = go_bp_dcm_vs_icm_down_plot_terms,
  font.size = 10,
  label_format = 40,
  title = "GO BP: lower expression in DCM than ICM"
)

# Save the DCM vs ICM lower expression GO BP dotplot as a PDF
ggsave(
  filename = "results/plots/go_bp_dcm_vs_icm_down_dotplot.pdf",
  plot = go_bp_dcm_vs_icm_down_dotplot,
  width = 10,
  height = 7,
  units = "in"
)

# Save the DCM vs ICM lower expression GO BP dotplot as a PNG
ggsave(
  filename = "results/plots/go_bp_dcm_vs_icm_down_dotplot.png",
  plot = go_bp_dcm_vs_icm_down_dotplot,
  width = 10,
  height = 7,
  units = "in",
  dpi = 300
)
