#!/usr/bin/env Rscript
# PREP stage: merge GEM-barcode columns for flex datasets.
#
# Reads the raw h5ad (one pool per dataset) + called cells TSV, sums counts
# for every column sharing a GEM barcode and writes the merged matrix with
# called-cells TSV collapsed to the same GEM-level ids

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Matrix)
  library(anndataR)
  library(data.table)
})

source("src/common/cli.R")
p <- arg_parser("PREP: merge GEM-barcode columns (flex)")
p <- add_base_args(p)
p <- add_stage_args(p, "PREP")
args <- parse_args(p, argv = strip_output_args())

cat(sprintf("Full command: %s\n", paste(commandArgs(trailingOnly = FALSE), collapse = " ")))
cat(sprintf("LOG: command line args\n----------------------------------\n"))
for (i in 1:length(args)) {
  cat(sprintf("  %s: %s\n", names(args)[i], args[[i]]))
}
cat(sprintf("----------------------------------\n"))

merge_gems <- function(sce) {
  if (!"probe_id" %in% colnames(colData(sce))) {
    return(sce)
  }

  # column name is "{gem_barcode}_{probe_id}"
  gem_id <- sub("_[^_]+$", "", colnames(sce))
  if (!any(duplicated(gem_id))) {
    message("  flex dataset: no GEM barcode appears under more than one probe_id -- nothing to merge")
    # still drop to GEM-level colnames for consistency with the merged case
    colnames(sce) <- gem_id
    colData(sce)$probe_id <- NULL
    return(sce)
  }
  message("  flex dataset: merging raw counts for columns sharing the same GEM barcode ..")

  # sum counts for every column sharing a GEM barcode into one column
  ind <- Matrix::fac2sparse(gem_id)
  merged_counts <- counts(sce) %*% Matrix::t(ind)
  colnames(merged_counts) <- rownames(ind)

  # one colData row per distinct GEM
  first_idx <- match(colnames(merged_counts), gem_id)
  merged_cd <- colData(sce)[first_idx, , drop = FALSE]
  rownames(merged_cd) <- colnames(merged_counts)
  merged_cd$probe_id <- NULL

  message(sprintf("  merged %d raw GEM x probe_id columns into %d GEM barcodes",
    ncol(sce), ncol(merged_counts)))

  SingleCellExperiment(
    assays = list(counts = merged_counts),
    rowData = rowData(sce),
    colData = merged_cd
  )
}


main <- function() {
  dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)

  message("  reading raw h5ad ..")
  sce_raw <- read_h5ad(args$rawdata_h5ad, as = "SingleCellExperiment", x_mapping = "counts")
  sce_merged <- merge_gems(sce_raw)

  out_h5ad <- file.path(args$output_dir, paste0(args$name, ".h5ad"))
  write_h5ad(sce_merged, out_h5ad, x_mapping = "counts")
  message(sprintf("  wrote: %s", out_h5ad))

  cells_dt <- fread(args$called_cells_tsv)
  collapsed <- data.table(cell_id =  unique(sub("_[^_]+$", "", cells_dt$cell_id)))

  out_called <- file.path(args$output_dir, paste0(args$name, "_called_cells.tsv"))
  fwrite(collapsed, out_called, sep = "\t", quote = FALSE)
  message(sprintf("  collapsed %d called cell(s) to %d GEM barcode(s); wrote: %s",
    nrow(cells_dt), nrow(collapsed), out_called))
}

if (sys.nframe() == 0L) {
  main()
}
