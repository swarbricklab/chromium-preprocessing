#!/usr/bin/env Rscript
# Tests of the per-barcode sex rule in workflow/scripts/pdmx_sex.R.
#
# Part 1 calls classify_sex() on plain vectors: every row of the rule, the worked
# cases of the README, a deep cell, a shallow cell, and min-marker-umis 1 against
# the rule on the CP10K test alone. Part 2 runs the whole script through a mock
# `snakemake` object on two small 10x folders (nine cells, and no cell) and checks
# the written sex_calls.csv.
#
# Needs R with Matrix, argparser, dplyr, readr and tibble (the rule's env,
# workflow/envs/predemux_sex.yaml). Run from the repository root:
#   Rscript .tests/unit/test_pdmx_sex.R
# GitHub CI has no R, so CI does not run it.

suppressPackageStartupMessages(library(Matrix))

script <- normalizePath(file.path("workflow", "scripts", "pdmx_sex.R"), mustWork = TRUE)
n_fail <- 0L
check <- function(label, ok) {
  if (isTRUE(ok)) {
    cat("ok   ", label, "\n")
  } else {
    cat("FAIL ", label, "\n")
    n_fail <<- n_fail + 1L
  }
}

# ---- Part 1: the rule on plain vectors -------------------------------------
# Evaluate only the top-level definition of classify_sex(), not the rest of the script.
rule_env <- new.env()
for (e in parse(script)) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("classify_sex"))) {
    eval(e, rule_env)
  }
}
check("classify_sex() is defined at the top level of pdmx_sex.R", exists("classify_sex", envir = rule_env))
classify_sex <- get("classify_sex", envir = rule_env)

# One call per cell, with the module's defaults unless given.
call_cells <- function(y, x, umi, genes = 1000, min_umi = 200, min_genes = 100,
                       cp_y = 1.0, cp_x = 1.0, min_marker_umis = 2) {
  classify_sex(chrY_counts = y, xist_counts = x,
               chrY_cp10k = 1e4 * y / pmax(umi, 1), xist_cp10k = 1e4 * x / pmax(umi, 1),
               callable = (umi >= min_umi) & (genes >= min_genes),
               chry_min_cp10k = cp_y, xist_min_cp10k = cp_x, min_marker_umis = min_marker_umis)
}

# The rule on the CP10K test alone (a side counts at one UMI in a cell of 10,000
# UMIs or fewer). min-marker-umis 1 must give the same male, female and ambiguous calls.
cp10k_only_call <- function(y, x, umi, genes = 1000, min_umi = 200, min_genes = 100,
                            cp_y = 1.0, cp_x = 1.0) {
  male_ev <- 1e4 * y / pmax(umi, 1) >= cp_y
  female_ev <- 1e4 * x / pmax(umi, 1) >= cp_x
  callable <- (umi >= min_umi) & (genes >= min_genes)
  out <- rep("no_signal", length(y))
  out[callable & male_ev & !female_ev] <- "male"
  out[callable & !male_ev & female_ev] <- "female"
  out[callable & male_ev & female_ev] <- "ambiguous"
  out[!callable] <- "low_quality"
  out
}

# The README's worked cases: y chrY UMIs, x XIST UMIs, in a cell of `umi` UMIs.
cases <- data.frame(
  y   = c(1, 0, 2, 1, 1, 2, 0, 2),
  x   = c(0, 1, 1, 2, 1, 2, 0, 0),
  umi = c(5000, 5000, 5000, 5000, 5000, 5000, 5000, 30000),
  row = c(4, 4, 2, 3, 4, 1, 5, 4),
  evidence = c("low_support", "low_support", "y_supported", "xist_supported",
               "low_support", "mixed_marker_signal", "no_signal", "low_support"),
  call = c("low_support", "low_support", "male", "female",
           "low_support", "ambiguous", "no_signal", "low_support"),
  call_min1 = c("male", "female", "ambiguous", "ambiguous",
                "ambiguous", "ambiguous", "no_signal", "low_support"),
  stringsAsFactors = FALSE
)
got <- call_cells(cases$y, cases$x, cases$umi)
for (i in seq_len(nrow(cases))) {
  lab <- sprintf("y=%g x=%g umi=%g -> row %d (%s, %s)", cases$y[i], cases$x[i], cases$umi[i],
                 cases$row[i], cases$evidence[i], cases$call[i])
  check(lab, got$sex_marker_evidence[i] == cases$evidence[i] && got$sex_call[i] == cases$call[i])
}
check("every row of the rule (1 to 5) is covered by the cases", setequal(cases$row, 1:5))
check("the deep cell's two chrY UMIs are under 1.0 per 10,000", 1e4 * 2 / 30000 < 1.0)

# min-marker-umis 1 on the same cases.
got1 <- call_cells(cases$y, cases$x, cases$umi, min_marker_umis = 1)
check("min-marker-umis 1 gives the README's last column",
      identical(got1$sex_call, cases$call_min1))
check("min-marker-umis 1 gives the CP10K-only calls on the six cells of 5,000 UMIs",
      identical(got1$sex_call[1:6], cp10k_only_call(cases$y[1:6], cases$x[1:6], cases$umi[1:6])))

# A shallow cell: low_quality, with its evidence still written.
sh <- call_cells(y = 2, x = 0, umi = 150, genes = 80)
check("shallow cell (150 UMIs, 80 genes): sex_call low_quality",
      sh$sex_call == "low_quality")
check("shallow cell: sex_marker_evidence still written (y_supported)",
      sh$sex_marker_evidence == "y_supported")
check("a cell under min-genes alone is low_quality",
      call_cells(y = 3, x = 0, umi = 5000, genes = 99)$sex_call == "low_quality")

# The minimum is added to the CP10K test, not put in its place.
check("3 chrY UMIs in 40,000 UMIs (0.75 CP10K) are not supported",
      call_cells(y = 3, x = 0, umi = 40000)$sex_marker_evidence == "low_support")
check("chrY-min-cp10k 0.5 then supports them",
      call_cells(y = 3, x = 0, umi = 40000, cp_y = 0.5)$sex_call == "male")
check("min-marker-umis 3 needs three UMIs",
      call_cells(y = 2, x = 0, umi = 5000, min_marker_umis = 3)$sex_call == "low_support" &&
      call_cells(y = 3, x = 0, umi = 5000, min_marker_umis = 3)$sex_call == "male")

# A grid: with min-marker-umis 1, male, female and ambiguous are the CP10K-only calls,
# and the calls differ only where a marker UMI fails its CP10K test (no_signal there,
# low_support here).
g <- expand.grid(y = 0:4, x = 0:4, umi = c(150, 1000, 5000, 10000, 20000, 40000))
g$genes <- ifelse(g$umi < 200, 80, 1000)
new1 <- call_cells(g$y, g$x, g$umi, g$genes, min_marker_umis = 1)$sex_call
old <- cp10k_only_call(g$y, g$x, g$umi, g$genes)
called <- c("male", "female", "ambiguous")
check(sprintf("grid of %d cells: min-marker-umis 1 keeps every male, female and ambiguous call", nrow(g)),
      identical(new1 %in% called, old %in% called) && all(new1[old %in% called] == old[old %in% called]))
diff_rows <- which(new1 != old)
check("grid: the only other change is no_signal to low_support, where a marker UMI is present",
      length(diff_rows) > 0 && all(old[diff_rows] == "no_signal") && all(new1[diff_rows] == "low_support") &&
      all(g$y[diff_rows] + g$x[diff_rows] > 0))
check("zero cells in, zero rows out", nrow(call_cells(numeric(), numeric(), numeric())) == 0)

# ---- Part 2: the whole script through a mock snakemake object ---------------
setClass("MockSnakemake", representation(input = "list", output = "list", params = "list",
                                         wildcards = "list", log = "list"))
markers <- c("RPS4Y1", "DDX3Y", "UTY", "USP9Y", "EIF1AY", "KDM5D")
genes <- c(markers, "XIST", sprintf("FILLER%03d", 1:150))

write_10x <- function(dir, cells) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  m <- Matrix(0, nrow = length(genes), ncol = nrow(cells), sparse = TRUE)
  for (j in seq_len(nrow(cells))) {
    m[1, j] <- cells$y[j]                      # every chrY UMI on RPS4Y1
    m[7, j] <- cells$x[j]                      # XIST
    rest <- cells$umi[j] - cells$y[j] - cells$x[j]
    k <- cells$genes[j]                        # filler genes that carry the rest
    m[7 + seq_len(k), j] <- rest %/% k + (seq_len(k) <= rest %% k)
  }
  tmp <- tempfile()
  writeMM(as(m, "CsparseMatrix"), tmp)
  con <- gzfile(file.path(dir, "matrix.mtx.gz"), "w"); writeLines(readLines(tmp), con); close(con)
  con <- gzfile(file.path(dir, "features.tsv.gz"), "w")
  writeLines(paste(sprintf("ENSG%05d", seq_along(genes)), genes, "Gene Expression", sep = "\t"), con)
  close(con)
  con <- gzfile(file.path(dir, "barcodes.tsv.gz"), "w")
  if (nrow(cells) > 0) writeLines(sprintf("CELL%02d-1", seq_len(nrow(cells))), con)
  close(con)
}

run_script <- function(dir, params) {
  out_csv <- file.path(dir, "sex_calls.csv")
  assign("snakemake", new("MockSnakemake",
    input = list(barcodes = file.path(dir, "barcodes.tsv.gz"), matrix = file.path(dir, "matrix.mtx.gz"),
                 features = file.path(dir, "features.tsv.gz")),
    output = list(sex_calls = out_csv), params = params,
    wildcards = list(capture = "synthetic"), log = list(NA_character_)), envir = globalenv())
  suppressMessages(source(script, local = new.env(parent = globalenv())))
  rm("snakemake", envir = globalenv())
  read.csv(out_csv, colClasses = "character", na.strings = character())   # keep the text as written
}

expected_cols <- c("barcode", "capture_id", "chrY_counts", "chrY_score", "xist_counts", "xist_score",
                   "n_umi", "n_genes", "sex_score", "sex_call", "confidence", "sex_marker_evidence")
# The README's cases plus the shallow cell. Params as the rule passes them, without
# min_marker_umis, so the script takes its default of 2.
params <- list(min_umi = 200, min_genes = 100, chry_min_cp10k = 1.0, xist_min_cp10k = 1.0,
               chry_markers = paste(markers, collapse = ","), xist_gene = "XIST")
cells <- rbind(cases[, c("y", "x", "umi")], data.frame(y = 2, x = 0, umi = 150))
cells$genes <- c(rep(150, nrow(cases)), 80)
work <- tempfile("pdmx_sex_test_")
write_10x(file.path(work, "nine_cells"), cells)
res <- run_script(file.path(work, "nine_cells"), params)
check("script: columns in order, sex_marker_evidence last", identical(names(res), expected_cols))
check("script: one row per barcode", nrow(res) == nrow(cells))
check("script: n_umi and n_genes as built", all(as.numeric(res$n_umi) == cells$umi) &&
      all(as.integer(res$n_genes) == cells$genes + (cells$y > 0) + (cells$x > 0)))
check("script: worked cases with the default min-marker-umis (2)",
      identical(res$sex_call[1:8], cases$call) && identical(res$sex_marker_evidence[1:8], cases$evidence))
check("script: shallow cell low_quality with evidence y_supported and confidence NA",
      res$sex_call[9] == "low_quality" && res$sex_marker_evidence[9] == "y_supported" && res$confidence[9] == "NA")

res1 <- run_script(file.path(work, "nine_cells"), c(params, list(min_marker_umis = 1)))
check("script: min_marker_umis 1 gives the README's last column", identical(res1$sex_call[1:8], cases$call_min1))
check("script: only sex_call and sex_marker_evidence depend on min_marker_umis",
      identical(res1[, expected_cols[1:9]], res[, expected_cols[1:9]]) && identical(res1$confidence, res$confidence))

bad <- tryCatch({ run_script(file.path(work, "nine_cells"), c(params, list(min_marker_umis = 0))); "ran" },
                error = function(e) conditionMessage(e))
check("script: min_marker_umis 0 stops with a message", grepl("min-marker-umis", bad))

write_10x(file.path(work, "no_cell"), cells[0, ])
res0 <- run_script(file.path(work, "no_cell"), params)
header0 <- readLines(file.path(work, "no_cell", "sex_calls.csv"))
check("script: no cell gives a header-only file", nrow(res0) == 0 && length(header0) == 1)
check("script: the empty file has the same columns", identical(strsplit(header0, ",")[[1]], expected_cols))
unlink(work, recursive = TRUE)

cat(sprintf("\n%d failed\n", n_fail))
quit(status = if (n_fail > 0) 1 else 0)
