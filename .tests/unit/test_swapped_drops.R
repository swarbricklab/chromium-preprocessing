#!/usr/bin/env Rscript
# Tests of workflow/scripts/swapped_drops.R (rule swapped_drops).
#
# The fixtures are DropletUtils' own (internal) simulated molecule files: three libraries with hopped
# molecules (simSwappedMolInfo), and one library with chimeric molecules (simBasicMolInfo with
# short UMIs, so barcode+UMI pairs recur across genes). Each raw matrix is built from its
# molecule file, as Cell Ranger's would be. The script's results are checked against
# DropletUtils' exported swappedDrops() and chimericDrops() on the same files, and the whole
# script is run once through a mock `snakemake` object.
#
# Needs R with DropletUtils, Matrix, hdf5r and jsonlite (workflow/envs/swapped_drops.yaml).
# Run from the repository root:
#   Rscript .tests/unit/test_swapped_drops.R
# GitHub CI has no R, so CI does not run it.

suppressPackageStartupMessages({
  library(DropletUtils)
  library(Matrix)
})

script <- normalizePath(file.path("workflow", "scripts", "swapped_drops.R"), mustWork = TRUE)
n_fail <- 0L
check <- function(label, ok) {
  if (isTRUE(ok)) {
    cat("ok   ", label, "\n")
  } else {
    cat("FAIL ", label, "\n")
    n_fail <<- n_fail + 1L
  }
}

# Load the script's functions without running main().
fns <- new.env(parent = globalenv())
sys.source(script, envir = fns)

dir <- tempfile("swapped_drops_test_")
dir.create(dir)

# Raw matrix (Cell Ranger HDF5) of every molecule in a library, for the given library type.
write_raw <- function(mol_path, raw_path, library_type) {
  mol <- fns$read_library_molecules(mol_path, library_type)
  mi <- read10xMolInfo(mol_path, extract.library.info = TRUE, get.library = TRUE)
  features <- if (is.null(mi$feature.type)) mi$genes else mi$genes[mi$feature.type == library_type]
  barcodes <- sort(unique(mol$cell))
  m <- fns$count_matrix(mol, features, barcodes)
  write10xCounts(raw_path, m, barcodes = barcodes, gene.id = features, gene.symbol = features,
                 gene.type = library_type, type = "HDF5", version = "3", overwrite = TRUE)
  raw_path
}

# Align DropletUtils' matrix (molecule-file barcodes without suffix) to ours.
align <- function(m, like) {
  colnames(m) <- paste0(colnames(m), "-1")
  out <- like * 0
  out <- drop0(out)
  r <- match(rownames(m), rownames(like)); cc <- match(colnames(m), colnames(like))
  t <- as(m, "TsparseMatrix")
  keep <- !is.na(r[t@i + 1L]) & !is.na(cc[t@j + 1L])
  sparseMatrix(i = r[t@i + 1L][keep], j = cc[t@j + 1L][keep], x = t@x[keep],
               dims = dim(like), dimnames = dimnames(like))
}
same <- function(a, b) isTRUE(all.equal(as.matrix(a), as.matrix(b), check.attributes = FALSE))

# ---- Part 1: swappedDrops on three libraries ---------------------------------
set.seed(42)
swap_files <- DropletUtils:::simSwappedMolInfo(file.path(dir, "swap"), nsamples = 3, nmolecules = 20000,
                                swap.frac = 0.2, barcode.length = 4, version = "3")
raw1 <- write_raw(swap_files[1], file.path(dir, "raw1.h5"), "A")

res <- fns$clean_capture(swap_files[1], swap_files[2:3], raw1, min_frac = 0.8, library_type = "A")
ref <- swappedDrops(swap_files, min.frac = 0.8, get.swapped = TRUE)
check("cleaned matrix equals swappedDrops()$cleaned for the capture",
      same(res$cleaned, align(ref$cleaned[[1]], res$cleaned)))
check("molecules removed equal swappedDrops()$swapped for the capture",
      res$summary$n_molecules_removed_swapped == sum(ref$swapped[[1]]))
check("some molecules were removed", res$summary$n_molecules_removed_swapped > 0)
check("raw = cleaned + removed",
      res$summary$n_umi_raw == res$summary$n_umi_cleaned + res$summary$n_molecules_removed_swapped)
check("per-barcode table sums to the removed molecules",
      sum(res$per_barcode$n_umi_removed_swapped) == res$summary$n_molecules_removed_swapped)
check("molecule file matches the raw matrix", res$summary$molecule_file_matches_raw)

res95 <- fns$clean_capture(swap_files[1], swap_files[2:3], raw1, min_frac = 0.95, library_type = "A")
ref95 <- swappedDrops(swap_files, min.frac = 0.95)
check("min-frac is passed through (0.95)", same(res95$cleaned, align(ref95$cleaned[[1]], res95$cleaned)))

res_alone <- fns$clean_capture(swap_files[1], character(0), raw1, min_frac = 0.8, library_type = "A")
check("no lane mates: nothing removed, matrix unchanged",
      res_alone$summary$n_molecules_removed_swapped == 0 &&
        res_alone$summary$n_umi_cleaned == res_alone$summary$n_umi_raw)

# ---- Part 2: chimericDrops on one file with two library types -------------------
# DropletUtils' simulators never reuse a UMI, so they make no chimeras. Build the molecule table
# here and write it with DropletUtils' own (internal) writer: 3,000 molecules, then 600 copies of
# a barcode+UMI on another gene with fewer reads (chimeras), split across library A (genes 1-15)
# and library B (genes 16-20), so library filtering is exercised too.
set.seed(7)
n <- 3000; ngenes <- 20
feature_types <- c(rep("A", 15), rep("B", 5))
base <- S4Vectors::DataFrame(cell = sample(64L, n, TRUE), umi = sample(4L^10, n),
                             gene = sample(ngenes, n, TRUE), reads = rpois(n, 10) + 1L,
                             gem_group = 1L)
dup <- base[sample(n, 600), ]
dup$gene <- ((dup$gene - 1L + sample(1:(ngenes - 1L), 600, TRUE)) %% ngenes) + 1L
dup$reads <- pmax(1L, dup$reads %/% sample(2:8, 600, TRUE))
chim_tab <- rbind(base, dup)
chim_tab$library <- match(feature_types[chim_tab$gene], c("A", "B"))
chim_file <- file.path(dir, "chim.h5")
DropletUtils:::.write_stripped_mol_info(
  chim_file, chim_tab, barcode.length = 3, gene.names = sprintf("ENSG%i", seq_len(ngenes)),
  feature.types = feature_types,
  library.info = list(list(library_type = "A", library_id = 0L, gem_group = 1L),
                      list(library_type = "B", library_id = 1L, gem_group = 1L)),
  version = "3")
raw_chim <- write_raw(chim_file, file.path(dir, "raw_chim.h5"), "A")
res_chim <- fns$clean_capture(chim_file, character(0), raw_chim, min_frac = 0.8,
                              chimeric_drops = TRUE, chimeric_min_frac = 0.8, library_type = "A")
ref_chim <- chimericDrops(chim_file, use.library = "A", min.frac = 0.8, get.chimeric = TRUE)
check("cleaned matrix equals chimericDrops()$cleaned (library A only)",
      same(res_chim$cleaned, align(ref_chim$cleaned, res_chim$cleaned)))
check("chimeric molecules removed equal chimericDrops()$chimeric",
      res_chim$summary$n_molecules_removed_chimeric == sum(ref_chim$chimeric))
check("some chimeric molecules were removed", res_chim$summary$n_molecules_removed_chimeric > 0)
check("only library A's features are in the output",
      all(rownames(res_chim$cleaned) %in% ref_chim$cleaned@Dimnames[[1]]))

partial <- fns$count_matrix(list(gene = c("G1", "G2"), cell = c("A", "A")), "G1", "A")
check("a missing feature counts as a removal outside the raw matrix",
      attr(partial, "outside") == 1 && sum(partial) == 1)

# ---- Part 3: both steps, and the input checks --------------------------------------
res_both <- fns$clean_capture(swap_files[1], swap_files[2:3], raw1, min_frac = 0.8,
                              chimeric_drops = TRUE, library_type = "A")
check("both steps: raw = cleaned + chimeric + swapped",
      with(res_both$summary, n_umi_raw == n_umi_cleaned + n_molecules_removed_chimeric +
             n_molecules_removed_swapped))

# A raw matrix missing counts the molecule file holds must stop the job.
short_raw <- file.path(dir, "raw_short.h5")
m <- read10xCounts(raw1, col.names = TRUE)
counts <- SingleCellExperiment::counts(m)
removed_cols <- colnames(res$cleaned)[which(colSums(res$cleaned) != colSums(counts))]
counts[, removed_cols[1]] <- 0
write10xCounts(short_raw, as(counts, "CsparseMatrix"), barcodes = colnames(m),
               gene.id = rownames(m), gene.symbol = rownames(m), gene.type = "A", type = "HDF5",
               version = "3", overwrite = TRUE)
err <- tryCatch({
  fns$clean_capture(swap_files[1], swap_files[2:3], short_raw, min_frac = 0.8, library_type = "A")
  NULL
}, error = function(e) conditionMessage(e))
check("removing a molecule the raw matrix does not count is an error",
      !is.null(err) && grepl("negative", err))

# ---- Part 4: the whole script through a mock snakemake object ------------------------
setClass("MockSnakemake", representation(input = "list", output = "list", params = "list",
                                         wildcards = "list", log = "list"))
out <- file.path(dir, "out"); dir.create(out)
sm <- new("MockSnakemake",
  input = list(molecule_info = swap_files[1], raw_matrix = raw1,
               mate_molecule_info = as.list(swap_files[2:3])),
  output = list(matrix = file.path(out, "raw_feature_bc_matrix.h5"),
                barcodes = file.path(out, "removed_by_barcode.tsv.gz"),
                summary = file.path(out, "summary.tsv")),
  params = list(mates = list("mate2", "mate3"), min_frac = 0.8, chimeric_drops = FALSE,
                chimeric_min_frac = 0.8, library = "A"),
  wildcards = list(capture = "cap1"),
  log = list(file.path(out, "log.txt")))
fns$main(sm)
written <- read10xCounts(sm@output$matrix, col.names = TRUE)
check("written HDF5 reads back equal to the cleaned matrix",
      same(SingleCellExperiment::counts(written), res$cleaned))
check("written HDF5 keeps every raw barcode", ncol(written) == ncol(read10xCounts(raw1)))
tab <- read.delim(sm@output$barcodes)
check("written per-barcode table matches", sum(tab$n_umi_removed_swapped) == res$summary$n_molecules_removed_swapped)
summ <- read.delim(sm@output$summary)
check("written summary names the capture and its mates",
      summ$capture == "cap1" && summ$mates == "mate2;mate3")
check("no staging file left behind", !file.exists(paste0(sm@output$matrix, ".tmp")))

unlink(dir, recursive = TRUE)
cat(sprintf("\n%d failure(s)\n", n_fail))
quit(status = if (n_fail) 1L else 0L)
