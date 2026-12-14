#!/usr/bin/env Rscript
# Tests of workflow/scripts/droplet_tools.R (rules barcode_ranks, ambient_profile, empty_drops).
#
# The fixture is a small raw matrix written in Cell Ranger's HDF5 layout: 300 cells of 150 to 5,000
# UMIs and 3,000 empty droplets of a few UMIs over 60 Gene Expression genes, and two Antibody
# Capture features with counts in every barcode. The test checks that only the Gene Expression
# features are read, and runs each rule once through a mock `snakemake` object.
#
# Needs R with DropletUtils (workflow/envs/swapped_drops.yaml). Run from the repository root:
#   Rscript .tests/unit/test_droplet_tools.R
# GitHub CI has no R, so CI does not run it.

suppressPackageStartupMessages({
  library(DropletUtils)
  library(Matrix)
})

script <- normalizePath(file.path("workflow", "scripts", "droplet_tools.R"), mustWork = TRUE)
n_fail <- 0L
check <- function(label, ok) {
  if (isTRUE(ok)) {
    cat("ok   ", label, "\n")
  } else {
    cat("FAIL ", label, "\n")
    n_fail <<- n_fail + 1L
  }
}

fns <- new.env(parent = globalenv())
sys.source(script, envir = fns)
dir <- tempfile("droplet_tools_test_")
dir.create(dir)

# ---- Fixture -------------------------------------------------------------------------------
set.seed(1)
n_genes <- 60
sizes <- round(exp(runif(300, log(150), log(5000))))
cells <- sapply(sizes, function(n) rmultinom(1, n, runif(n_genes)))
empties <- sapply(rpois(3000, 20) + 1, function(n) rmultinom(1, n, seq_len(n_genes)))
gex <- cbind(cells, empties)
antibody <- matrix(rpois(2 * ncol(gex), 50), nrow = 2)
counts <- as(rbind(gex, antibody), "CsparseMatrix")
barcodes <- sprintf("%s-1", replicate(ncol(counts), paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse = "")))
ids <- c(sprintf("ENSG%011d", 1:n_genes), "ADT_1", "ADT_2")
types <- c(rep("Gene Expression", n_genes), rep("Antibody Capture", 2))
raw <- file.path(dir, "raw_feature_bc_matrix.h5")
write10xCounts(raw, counts, barcodes = barcodes, gene.id = ids, gene.symbol = ids, gene.type = types,
               type = "HDF5", version = "3", overwrite = TRUE)

read <- fns$read_gene_expression(raw)
check("only Gene Expression features are read",
      identical(as.character(read$features$ID), ids[types == "Gene Expression"]))

# ---- Each rule through a mock snakemake object ---------------------------------------------
setClass("MockSnakemake", representation(input = "list", output = "list", params = "list",
                                         wildcards = "list", log = "list", rule = "character"))
settings <- list(barcode_ranks = list(lower = 100, exclude_from = 50),
                 ambient_profile = list(lower = 100),
                 empty_drops = list(lower = 100, niters = 1000, seed = 100))
for (rule in names(settings)) {
  out <- file.path(dir, rule)
  dir.create(out)
  sm <- new("MockSnakemake", input = list(raw_matrix = raw),
            output = list(table = file.path(out, paste0(rule, ".tsv.gz")), summary = file.path(out, "summary.tsv")),
            params = settings[[rule]], wildcards = list(capture = "cap1"),
            log = list(file.path(out, "log.txt")), rule = rule)
  fns$main(sm)
  table <- read.delim(sm@output$table)
  summary <- read.delim(sm@output$summary)
  check(paste(rule, "writes a table and a summary that names the capture"),
        nrow(table) > 0 && nrow(summary) == 1 && summary$capture == "cap1")
}

unlink(dir, recursive = TRUE)
cat(sprintf("\n%d failure(s)\n", n_fail))
quit(status = if (n_fail) 1L else 0L)
