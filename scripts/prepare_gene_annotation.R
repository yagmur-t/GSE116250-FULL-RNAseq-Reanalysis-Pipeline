# Define a reusable function that prepares and saves gene annotations
prepare_gene_annotation <- function(gtf_path) {
  # Import gene records from the GTF file
  gene_records <- rtracklayer::import(
    gtf_path,
    format = "gtf",
    feature.type = "gene"
  )
  
  # Convert the gene records into an ordinary data frame
  gene_table <- as.data.frame(gene_records)
  
  # Keep gene identifiers, names and biological classifications
  gene_annotation <- gene_table[
    ,
    c("gene_id", "gene_name", "gene_biotype"),
    drop = FALSE
  ]
  
  # Save the lookup table in the directory
  write.csv(
    gene_annotation,
    file = "results/tables/gene_annotation_ensembl115.csv",
    row.names = FALSE
  )
  
  # Return the completed table for inspection
  return(gene_annotation)
}