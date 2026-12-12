#!/usr/bin/env Rscript
# Rules barcode_ranks, ambient_profile and empty_drops: run one DropletUtils tool on a capture's raw
# matrix, Gene Expression features only, and write the pair that `drop-test import` reads: a table
# under the tool's own column names and a one-row summary with the capture, the settings and the
# DropletUtils version. Each function follows the tool's snippet in drop-test's
# docs/tool_results.md, which also says what each column means.

suppressPackageStartupMessages({
  library(DropletUtils)
})

GENE_EXPRESSION <- "Gene Expression"

# The raw matrix's Gene Expression counts (genes by barcodes) and their features.
read_gene_expression <- function(raw_matrix) {
  raw <- read10xCounts(raw_matrix, col.names = TRUE)
  gex <- rowData(raw)$Type == GENE_EXPRESSION
  # Read the sparse counts once. Repeated HDF5 access dominates the ambient profile on large runs.
  list(counts = as(counts(raw)[gex, , drop = FALSE], "dgCMatrix"), features = rowData(raw)[gex, ])
}

dropletutils_version <- function() as.character(packageVersion("DropletUtils"))

# The knee and inflection of the barcode rank curve, and the curve's points above `lower` UMIs.
barcode_ranks <- function(gex, capture, lower, exclude_from) {
  ranks <- barcodeRanks(gex$counts, lower = lower, exclude.from = exclude_from)
  above <- ranks$total > lower
  list(
    table = data.frame(
      barcode = rownames(ranks)[above], rank = ranks$rank[above], total = ranks$total[above]
    ),
    summary = data.frame(
      capture = capture, lower = lower, exclude_from = exclude_from,
      knee = metadata(ranks)$knee, inflection = metadata(ranks)$inflection,
      dropletutils_version = dropletutils_version()
    )
  )
}

# Each gene's UMIs in the barcodes of `lower` UMIs or fewer, and its Good-Turing share of them.
ambient_profile <- function(gex, capture, lower) {
  list(
    table = data.frame(
      gene_id = gex$features$ID, gene_name = gex$features$Symbol,
      umi = ambientProfileEmpty(gex$counts, lower = lower, good.turing = FALSE),
      proportion = ambientProfileEmpty(gex$counts, lower = lower)
    ),
    summary = data.frame(capture = capture, lower = lower, dropletutils_version = dropletutils_version())
  )
}

# The test of each barcode above `lower` UMIs against the ambient profile. The Monte Carlo P values
# depend on the seed, so it is set here and recorded.
empty_drops <- function(gex, capture, lower, niters, seed) {
  set.seed(seed)
  result <- emptyDrops(gex$counts, lower = lower, niters = niters)
  tested <- !is.na(result$FDR)
  list(
    table = data.frame(barcode = rownames(result)[tested], as.data.frame(result[tested, ]), row.names = NULL),
    summary = data.frame(
      capture = capture, lower = lower, niters = niters, seed = seed,
      retain = metadata(result)$retain, dropletutils_version = dropletutils_version()
    )
  )
}

write_pair <- function(pair, table_path, summary_path) {
  gz <- gzfile(table_path, "w")
  write.table(pair$table, gz, sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
  write.table(pair$summary, summary_path, sep = "\t", quote = FALSE, row.names = FALSE)
}

main <- function(sm) {
  log_con <- file(sm@log[[1]], open = "wt")
  sink(log_con, type = "output")
  sink(log_con, type = "message")
  on.exit({ sink(type = "message"); sink(type = "output"); close(log_con) }, add = TRUE)

  capture <- sm@wildcards[["capture"]]
  p <- sm@params
  gex <- read_gene_expression(sm@input[["raw_matrix"]])
  pair <- switch(sm@rule,
    barcode_ranks = barcode_ranks(gex, capture, p[["lower"]], p[["exclude_from"]]),
    ambient_profile = ambient_profile(gex, capture, p[["lower"]]),
    empty_drops = empty_drops(gex, capture, p[["lower"]], p[["niters"]], p[["seed"]]),
    stop("no DropletUtils tool for rule ", sm@rule)
  )
  write_pair(pair, sm@output[["table"]], sm@output[["summary"]])
  print(pair$summary)
}

if (exists("snakemake")) main(snakemake)
