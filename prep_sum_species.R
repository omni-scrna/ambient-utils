#!/usr/bin/env Rscript
# PREP stage: merge ortholog gene pairs for mixed-species datasets.
#
# Reads the raw h5ad (one pool per dataset) + called cells TSV, sums each
# ortholog pair's human/mouse rows into one and 
# writes the merged matrix  plus a called-cells TSV
# only works for mouse-human mixtures, could be made more generic

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Matrix)
  library(anndataR)
  library(data.table)
  library(babelgene)
})

source("src/common/cli.R")
p <- arg_parser("PREP: merge ortholog gene pairs (mixed-species)")
p <- add_base_args(p)
p <- add_stage_args(p, "PREP")
args <- parse_args(p, argv = strip_output_args())

cat(sprintf("Full command: %s\n", paste(commandArgs(trailingOnly = FALSE), collapse = " ")))
cat(sprintf("LOG: command line args\n----------------------------------\n"))
for (i in 1:length(args)) {
  cat(sprintf("  %s: %s\n", names(args)[i], args[[i]]))
}
cat(sprintf("----------------------------------\n"))

merge_orthologs <- function(sce) {
  if (!"species" %in% colnames(rowData(sce))) {
    return(sce)
  }
  message("  mixed-species dataset: merging orthologs ..")

  is_human <- rowData(sce)$species == "human"
  is_mouse <- rowData(sce)$species == "mouse"

  # strip the genome prefix to get ensembl_ids
  bare_geneids  <- sub("^[^_]+_", "", rownames(sce))
  human_geneids <- bare_geneids[is_human]
  mouse_geneids <- bare_geneids[is_mouse]

  # find othologs
  ortho_dt <- babelgene::orthologs(genes = human_geneids, species = "mouse", human = TRUE) %>%
    as.data.table() %>%
    setnames(c("ensembl", "symbol"), c("mouse_ensembl", "mouse_symbol")) %>%
    .[mouse_ensembl %in% mouse_geneids, ] %>%
    .[, n_human := .N, by = human_ensembl] %>%
    .[, n_mouse := .N, by = mouse_ensembl] %>%
    # drop any gene that has more than one match
    .[n_human == 1 & n_mouse == 1, .(human_ensembl, human_symbol, mouse_ensembl, mouse_symbol)]

  # merge orthologs
  human_rows <- setNames(which(is_human), human_geneids)
  mouse_rows <- setNames(which(is_mouse), mouse_geneids)

  human_rows_ortho <- human_rows[ortho_dt$human_ensembl]
  mouse_rows_ortho <- mouse_rows[ortho_dt$mouse_ensembl]

  merged_counts <- counts(sce)[human_rows_ortho, , drop = FALSE] + counts(sce)[mouse_rows_ortho, , drop = FALSE]
  rownames(merged_counts) <- paste(ortho_dt$human_ensembl, ortho_dt$mouse_ensembl, sep = '_')

  # sort out rowData
  merged_rd <- rowData(sce)[human_rows_ortho, , drop = FALSE]
  rownames(merged_rd) <- rownames(merged_counts)
  merged_rd$species <- "ortholog"
  if ("ID" %in% colnames(merged_rd)) merged_rd$ID <- rownames(merged_rd)
  if ("Symbol" %in% colnames(merged_rd)) merged_rd$Symbol <- paste(ortho_dt$human_symbol, ortho_dt$mouse_symbol, sep = '_')

  # return sce with merged counts (the output only ever contains these merged rows, every
  # non-orthologous human/mouse gene is dropped)
  SingleCellExperiment(
    assays = list(counts = merged_counts),
    rowData = merged_rd,
    colData = colData(sce)
  )
}

main <- function() {
  dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)

  message("  reading raw h5ad ..")
  sce_raw <- read_h5ad(args$rawdata_h5ad, as = "SingleCellExperiment", x_mapping = "counts")
  sce_merged <- merge_orthologs(sce_raw)

  out_h5ad <- file.path(args$output_dir, paste0(args$name, ".h5ad"))
  write_h5ad(sce_merged, out_h5ad, x_mapping = "counts")
  message(sprintf("  wrote: %s", out_h5ad))

  # ortholog merge only affects rows (called cell barcodes are unchanged so only a hard copy is made)
  out_called <- file.path(args$output_dir, paste0(args$name, "_called_cells.tsv"))
  if (file.exists(out_called)) file.remove(out_called)
  ok <- file.link(args$called_cells_tsv, out_called)
  if (!ok) stop(sprintf("file.link() failed: %s -> %s", args$called_cells_tsv, out_called))
  Sys.setFileTime(out_called, Sys.time()) # prep_passthrough.R script explains why this is necessary
  message(sprintf("  hard-linked: %s -> %s", args$called_cells_tsv, out_called))
}

if (sys.nframe() == 0L) {
  main()
}
