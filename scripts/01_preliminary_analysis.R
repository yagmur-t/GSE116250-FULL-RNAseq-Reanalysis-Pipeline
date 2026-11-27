# Preliminary Analysis & Matrix Preparation

library(DESeq2)

# Read the counts matrix
counts_raw <- read.delim(
  "results/counts/featurecounts_matrix.txt",
  comment.char = "#",
  check.names = FALSE
)

# Read metadata
metadata <- read.csv(
  "data/metadata.csv",
  stringsAsFactors = FALSE
)

dim(counts_raw)
dim(metadata)

# Extract Sample IDs from counts matrix
sample_columns <- colnames(counts_raw)[7:ncol(counts_raw)]

count_sample_ids <- basename(sample_columns)

count_sample_ids <- sub(
  "_sorted.bam",
  "",
  count_sample_ids,
  fixed = TRUE
)

# Sample ID check
anyDuplicated(count_sample_ids)
anyDuplicated(metadata$sample_id)
setequal(count_sample_ids, metadata$sample_id)
identical(count_sample_ids, metadata$sample_id)

# Create the numeric count matrix
count_matrix <- as.matrix(counts_raw[, sample_columns])

rownames(count_matrix) <- counts_raw$Geneid
colnames(count_matrix) <- count_sample_ids

# Validate the count matrix
dim(count_matrix)
is.numeric(count_matrix)
anyDuplicated(rownames(count_matrix))
all(is.finite(count_matrix))
all(count_matrix >= 0)
all(count_matrix == floor(count_matrix))

# Metadata inspection
str(metadata)
table(metadata$condition, useNA = "ifany")
table(metadata$sex, useNA = "ifany")
summary(metadata$age)
table(metadata$condition, metadata$sex)
colSums(is.na(metadata))
aggregate(
  age ~ condition,
  data = metadata,
  FUN = summary
)

# Set categories
metadata$condition <- factor(
  metadata$condition,
  levels = c("NF", "DCM", "ICM")
)

metadata$sex <- factor(
  metadata$sex,
  levels = c("male", "female")
)

rownames(metadata) <- metadata$sample_id

# Check if metadata row names are identical to count matrix column names
identical(colnames(count_matrix), rownames(metadata))

# Split chromosome annotations into one list element per gene
chromosomes_by_gene <- strsplit(
  counts_raw$Chr,
  split = ";",
  fixed = TRUE
)

# Define a function to check a gene's chromosome name
contains_mt <- function(chromosomes) {
  return("MT" %in% chromosomes)
}

# Apply contains_mt to each gene
mt_rows <- sapply(
  chromosomes_by_gene,
  contains_mt
)

# Count number of genes that got identified as mitochondrial
sum(mt_rows)

# Mitochondrial counts matrix
mitochondrial_counts <- count_matrix[
  mt_rows,
  ,
  drop = FALSE
]

dim(mitochondrial_counts)

# Nuclear gene count matrix
nuclear_counts <- count_matrix[
  !mt_rows,
  ,
  drop = FALSE
]

dim(nuclear_counts)

# Create DESeq2 Data Object
dds <- DESeqDataSetFromMatrix(
  countData = nuclear_counts,
  colData = metadata,
  design = ~ age + sex + condition
)

# Count genes with zero reads across all samples
gene_totals <- rowSums(counts(dds))
sum(gene_totals == 0)

# Count samples with at least 10 counts for each gene
samples_with_min_count <- rowSums(counts(dds) >= 10)

# Identify genes that meet the 10 count threshold in at least 13 samples
keep_low_count_filter <- samples_with_min_count >= 13

# Count how many genes would remain
sum(keep_low_count_filter)

# Keep genes that have at least 10 counts in at least 13 samples
dds <- dds[keep_low_count_filter, ]

dim(dds)

# Size factor estimation with kept genes
dds <- estimateSizeFactors(dds)
summary(sizeFactors(dds))

# Directory for saved R objects
dir.create(
  "results/r_objects",
  recursive = TRUE,
  showWarnings = FALSE
)

# Save the prepared DESeq2 data set for downstream scripts.
saveRDS(
  dds,
  file = "results/r_objects/dds_prepared.rds"
)
