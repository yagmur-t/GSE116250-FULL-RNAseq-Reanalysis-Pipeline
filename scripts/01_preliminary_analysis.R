# Preliminary Analysis & Matrix Preparation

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

# Select mitochondrial genes from the numeric count matrix
mitochondrial_counts <- count_matrix[
  mt_rows,
  ,
  drop = FALSE
]

dim(mitochondrial_counts)
