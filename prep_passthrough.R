#!/usr/bin/env Rscript
# PREP stage: passthrough for datasets/branches that don't need summing
#
# creates hard links for rawdata_h5ad -> prepped_h5ad and called_cells_tsv -> prepped_called_cells_tsv

source("src/common/cli.R")
p <- arg_parser("PREP: passthrough (no merge needed)")
p <- add_base_args(p)
p <- add_stage_args(p, "PREP")
args <- parse_args(p, argv = strip_output_args())

cat(sprintf("Full command: %s\n", paste(commandArgs(trailingOnly = FALSE), collapse = " ")))
cat(sprintf("LOG: command line args\n----------------------------------\n"))
for (i in 1:length(args)) {
  cat(sprintf("  %s: %s\n", names(args)[i], args[[i]]))
}
cat(sprintf("----------------------------------\n"))

hardlink <- function(src, dst) {
  if (file.exists(dst)) file.remove(dst)
  ok <- file.link(src, dst)
  if (!ok) stop(sprintf("file.link() failed: %s -> %s", src, dst))
  # file.link() doesn't give dst its own mtime -- it just keeps src's
  # original one, so right after linking, src and dst have the exact same
  # timestamp. Snakemake's check expects every output to be newer
  # than its inputs, and two files sharing one timestamp result in a failure.
  # Setting dst's mtime to now after linking avoids that.
  Sys.setFileTime(dst, Sys.time())
  message(sprintf("  hard-linked: %s -> %s", src, dst))
}

main <- function() {
  dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)

  out_h5ad <- file.path(args$output_dir, paste0(args$name, ".h5ad"))
  hardlink(args$rawdata_h5ad, out_h5ad)

  out_called <- file.path(args$output_dir, paste0(args$name, "_called_cells.tsv"))
  hardlink(args$called_cells_tsv, out_called)
}

if (sys.nframe() == 0L) {
  main()
}
