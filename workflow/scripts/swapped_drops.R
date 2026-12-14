#!/usr/bin/env Rscript
# Rule swapped_drops: remove index-hopped molecules (DropletUtils::removeSwappedDrops) and,
# optionally, PCR-chimeric molecules (the rule of DropletUtils::chimericDrops) from one capture's
# Gene Expression molecules, and write a cleaned copy of its raw feature-barcode matrix.
#
# Steps
#   1. Read the molecule file of the capture and of each lane mate once, keeping the Gene
#      Expression library's molecules, with genes re-indexed against one shared list of Gene
#      Expression feature IDs (a molecule is the same molecule in two libraries only if its
#      barcode, UMI and gene match).
#   2. With chimeric-drops on, drop chimeric molecules within each library: of the molecules
#      sharing a barcode and UMI, keep the one with the most reads if it has at least
#      chimeric-min-frac of their reads, otherwise drop them all.
#   3. removeSwappedDrops across the capture and its mates: keep a molecule only in the library
#      that gives it the most reads, and only if those reads are at least min-frac of its reads
#      over all libraries.
#   4. Subtract the capture's removed molecules from Cell Ranger's raw matrix (Gene Expression
#      rows only), so molecules the steps keep are counted exactly as Cell Ranger counted them.
#      Removing a molecule Cell Ranger did not count is an error.
#
# Outputs: the cleaned matrix (Cell Ranger HDF5 layout, the raw matrix's Gene Expression features
# and all its barcodes), a per-barcode table of molecules removed (barcodes with at least one),
# and a one-row capture summary.

suppressPackageStartupMessages({
  library(DropletUtils)
  library(Matrix)
})

GENE_EXPRESSION <- "Gene Expression"

# Read one molecule file and keep the given library's molecules. Returns cell (barcode with
# its GEM-group suffix), umi, gene (feature ID), reads.
read_library_molecules <- function(path, library_type = GENE_EXPRESSION) {
  mi <- read10xMolInfo(path, get.library = TRUE, extract.library.info = TRUE)
  data <- mi$data
  keep_features <- rep(TRUE, length(mi$genes))
  if (!is.null(data$library) && !is.null(mi$library.info)) {
    types <- vapply(mi$library.info, `[[`, i = "library_type", FUN.VALUE = "")
    wanted <- which(types == library_type)
    if (!length(wanted)) {
      stop(sprintf("%s has no '%s' library (it has: %s)", path, library_type,
                   paste(unique(types), collapse = ", ")))
    }
    data <- data[data$library %in% wanted, , drop = FALSE]
    if (!is.null(mi$feature.type)) keep_features <- mi$feature.type == library_type
  }
  data <- data[keep_features[data$gene], , drop = FALSE]
  gems <- unique(data$gem_group)
  if (length(gems) > 1) {
    stop(sprintf("%s holds more than one GEM group (%s); not supported", path,
                 paste(gems, collapse = ", ")))
  }
  list(
    cell = paste0(data$cell, "-", gems, recycle0 = TRUE),
    umi = data$umi,
    gene = mi$genes[data$gene],
    reads = data$reads
  )
}

# The per-molecule keep mask of chimericDrops' rule (DropletUtils' own implementation).
chimeric_keep <- function(mol, min_frac) {
  find_chimeric <- get0("find_chimeric", envir = asNamespace("DropletUtils"), inherits = FALSE)
  if (is.null(find_chimeric)) {
    stop("DropletUtils:::find_chimeric is missing in this DropletUtils version")
  }
  if (!length(mol$cell)) return(logical(0))
  find_chimeric(mol$cell, mol$umi, mol$reads, min_frac, FALSE)[[1]]
}

subset_molecules <- function(mol, keep) lapply(mol, `[`, keep)

# A removal outside the raw matrix must stop the job before the cleaned matrix is written.
count_matrix <- function(mol, features, barcodes) {
  rows <- match(mol$gene, features)
  cols <- match(mol$cell, barcodes)
  inside <- !is.na(rows) & !is.na(cols)
  m <- makeCountMatrix(
    rows[inside], cols[inside],
    all.genes = seq_along(features), all.cells = seq_along(barcodes)
  )
  dimnames(m) <- list(features, barcodes)
  attr(m, "outside") <- sum(!inside)
  m
}

clean_capture <- function(molecule_info, mate_molecule_info, raw_matrix, min_frac,
                          chimeric_drops = FALSE, chimeric_min_frac = 0.8,
                          library_type = GENE_EXPRESSION) {
  paths <- c(molecule_info, mate_molecule_info)
  mols <- lapply(paths, read_library_molecules, library_type = library_type)

  # One shared list of features, so a gene index means the same gene in every library.
  features <- sort(unique(unlist(lapply(mols, function(m) unique(m$gene)))))

  n_molecules <- length(mols[[1]]$cell)
  removed_chimeric <- NULL
  if (chimeric_drops) {
    keeps <- lapply(mols, chimeric_keep, min_frac = chimeric_min_frac)
    removed_chimeric <- subset_molecules(mols[[1]], !keeps[[1]])
    mols <- Map(subset_molecules, mols, keeps)
  }

  if (length(mols) > 1) {
    swap <- removeSwappedDrops(
      cells = lapply(mols, `[[`, "cell"),
      umis = lapply(mols, `[[`, "umi"),
      genes = lapply(mols, function(m) match(m$gene, features)),
      nreads = lapply(mols, `[[`, "reads"),
      ref.genes = features,
      min.frac = min_frac, get.swapped = TRUE
    )
    # Columns of the swapped matrix are the capture's barcodes, rows the shared features.
    swapped <- swap$swapped[[1]]
  } else {
    swapped <- NULL
  }

  raw <- read10xCounts(raw_matrix, col.names = TRUE)
  gex <- SummarizedExperiment::rowData(raw)$Type == library_type
  raw <- raw[gex, ]
  raw_counts <- as(SingleCellExperiment::counts(raw), "CsparseMatrix")
  raw_ids <- SummarizedExperiment::rowData(raw)$ID
  raw_barcodes <- colnames(raw)
  dimnames(raw_counts) <- list(raw_ids, raw_barcodes)

  # Removed molecules aligned to the raw matrix.
  removed_swap_m <- sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                 dims = dim(raw_counts), dimnames = dimnames(raw_counts))
  outside_swapped <- 0
  if (!is.null(swapped)) {
    s <- as(swapped, "TsparseMatrix")
    gene_id <- rownames(swapped)[s@i + 1L]
    barcode <- colnames(swapped)[s@j + 1L]
    row <- match(gene_id, raw_ids)
    col <- match(barcode, raw_barcodes)
    ok <- !is.na(row) & !is.na(col)
    outside_swapped <- sum(s@x[!ok])
    removed_swap_m <- sparseMatrix(i = row[ok], j = col[ok], x = s@x[ok],
                                   dims = dim(raw_counts), dimnames = dimnames(raw_counts))
  }
  removed_chim_m <- if (chimeric_drops) count_matrix(removed_chimeric, raw_ids, raw_barcodes) else
    sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                 dims = dim(raw_counts), dimnames = dimnames(raw_counts))
  outside_chimeric <- if (chimeric_drops) attr(removed_chim_m, "outside") else 0

  if (outside_swapped > 0 || outside_chimeric > 0) {
    stop(sprintf(paste(
      "%d swapped and %d chimeric molecules fall on a feature or barcode absent from the raw",
      "matrix; the molecule file and raw matrix do not match"), outside_swapped, outside_chimeric))
  }

  removed <- removed_swap_m + removed_chim_m
  cleaned <- raw_counts - removed
  if (length(cleaned@x) && min(cleaned@x) < 0) {
    stop(sprintf(paste(
      "%d entries would go negative: molecules removed that Cell Ranger did not count in the raw",
      "matrix"), sum(cleaned@x < 0)))
  }
  cleaned <- drop0(cleaned)

  per_barcode <- data.frame(
    barcode = raw_barcodes,
    n_umi_raw = colSums(raw_counts),
    n_umi_removed_chimeric = colSums(removed_chim_m),
    n_umi_removed_swapped = colSums(removed_swap_m),
    stringsAsFactors = FALSE
  )
  per_barcode$n_umi_cleaned <- per_barcode$n_umi_raw - per_barcode$n_umi_removed_chimeric -
    per_barcode$n_umi_removed_swapped
  per_barcode <- per_barcode[per_barcode$n_umi_removed_chimeric + per_barcode$n_umi_removed_swapped > 0, ]
  rownames(per_barcode) <- NULL

  list(
    cleaned = cleaned,
    features = SummarizedExperiment::rowData(raw),
    per_barcode = per_barcode,
    summary = data.frame(
      n_mates = length(mate_molecule_info),
      min_frac = min_frac,
      chimeric_drops = chimeric_drops,
      chimeric_min_frac = if (chimeric_drops) chimeric_min_frac else NA,
      n_molecules = n_molecules,
      n_umi_raw = sum(raw_counts),
      n_molecules_removed_chimeric = sum(removed_chim_m),
      n_molecules_removed_swapped = sum(removed_swap_m),
      n_umi_cleaned = sum(cleaned),
      n_barcodes_with_removals = nrow(per_barcode),
      # The capture's Gene Expression molecules in the molecule file equal the UMIs of the raw
      # matrix when the two describe the same counts; a mismatch is worth a look.
      molecule_file_matches_raw = isTRUE(n_molecules == sum(raw_counts)),
      dropletutils_version = as.character(packageVersion("DropletUtils")),
      stringsAsFactors = FALSE
    )
  )
}

# Genome name of the raw matrix's features, for the written file.
raw_genome <- function(raw_matrix) {
  h5 <- hdf5r::H5File$new(raw_matrix, mode = "r")
  on.exit(h5$close_all())
  if (h5$exists("matrix/features/genome")) unique(h5[["matrix/features/genome"]][])[1] else "unknown"
}

write_outputs <- function(result, raw_matrix, out_matrix, out_barcodes, out_summary, capture, mates) {
  features <- result$features
  staging <- paste0(out_matrix, ".tmp")
  if (file.exists(staging)) unlink(staging)
  write10xCounts(
    staging, result$cleaned,
    barcodes = colnames(result$cleaned),
    gene.id = features$ID, gene.symbol = features$Symbol, gene.type = GENE_EXPRESSION,
    type = "HDF5", version = "3", genome = raw_genome(raw_matrix), overwrite = TRUE
  )
  if (!file.rename(staging, out_matrix)) stop("Cannot write ", out_matrix)

  gz <- gzfile(out_barcodes, "w")
  write.table(result$per_barcode, gz, sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)

  summary <- cbind(capture = capture, mates = paste(mates, collapse = ";"), result$summary)
  write.table(summary, out_summary, sep = "\t", quote = FALSE, row.names = FALSE)
}

main <- function(sm) {
  log_file <- sm@log[[1]]
  log_con <- file(log_file, open = "wt")
  sink(log_con, type = "output")
  sink(log_con, type = "message")
  on.exit({ sink(type = "message"); sink(type = "output"); close(log_con) }, add = TRUE)

  capture <- sm@wildcards[["capture"]]
  mates <- as.character(unlist(sm@params[["mates"]]))
  mate_paths <- as.character(unlist(sm@input[["mate_molecule_info"]]))
  message(sprintf("capture %s; %d lane mate(s): %s", capture, length(mates),
                  if (length(mates)) paste(mates, collapse = ", ") else "none"))

  result <- clean_capture(
    molecule_info = sm@input[["molecule_info"]],
    mate_molecule_info = mate_paths,
    raw_matrix = sm@input[["raw_matrix"]],
    min_frac = as.numeric(sm@params[["min_frac"]]),
    chimeric_drops = isTRUE(as.logical(sm@params[["chimeric_drops"]])),
    chimeric_min_frac = as.numeric(sm@params[["chimeric_min_frac"]]),
    library_type = sm@params[["library"]]
  )
  write_outputs(result, sm@input[["raw_matrix"]], sm@output[["matrix"]],
                sm@output[["barcodes"]], sm@output[["summary"]], capture, mates)
  print(result$summary)
}

if (exists("snakemake")) main(snakemake)
