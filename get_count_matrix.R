#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(rtracklayer)
})

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:5) {
  stop(
    "Usage: Rscript get_count_matrix.R",
    " <mapping_folder> <reference_gtf_file> <output_file.tsv>",
    " [<strand> [<pattern>]]"
  )
}

# Give descriptive names and use defaults if missing
mapping_folder <- args[1]
reference_gtf_file <- args[2]
output_filename <- args[3]
strand <- data.table::fcoalesce(
  args[4],
  "reverse"
)
strand <- match.arg(strand, c("unstranded", "forward", "reverse"))
pattern <- data.table::fcoalesce(
  args[5],
  "^(.*)_ReadsPerGene.out.tab"
)

# Identify all read count files and infer sample names
reads_files <- list.files(
  mapping_folder,
  pattern = "_ReadsPerGene.out.tab",
  recursive = TRUE
)

sample_names <- reads_files |>
  basename() |>
  stringr::str_match(pattern)
sample_names <- sample_names[, 2] |>
  setNames(reads_files)

# Load reference genome GTF for only protein coding genes
ref <- rtracklayer::import(reference_gtf_file) |>
  data.table::as.data.table()
ref <- ref[
  type == "gene" & gene_biotype == "protein_coding"
]

# Function to load each file
load_counts <- function(
  filename
) {
  # Read file
  data.table::fread(
    filename,
    col.names = c(
      "gene",
      "unstranded",
      "forward",
      "reverse"
    )
  )[
    # Filter
    gene %in% ref$gene_id,
    .SD,
    .SDcols = c("gene", strand)
  ] |>
    # Cleanup names and index
    data.table::setnames(c("gene", sample_names[filename])) |>
    data.table::setindex(gene)
}

# Load all files
counts <- lapply(
  reads_files,
  load_counts
)

# Combine all reads into a single matrix
Reduce(
  \(l, r) {
    l[r, on = "gene"]
  },
  counts
)[
  # Add gene symbols
  ref[, .(gene_id, gene_name)],
  on = c(gene = "gene_id")
] |>
  data.table::setcolorder(c("gene", "gene_name")) |>
  # Save data
  data.table::fwrite(output_filename)
