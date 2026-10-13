#!/usr/bin/env Rscript
# 12_metadata_dump.R -- read-only first-hand enumeration of every place in the
# Seurat5 .Rds where a capture / replicate / transduction / lane / batch label
# could live. Does not touch the frozen representation.
# Usage: Rscript 12_metadata_dump.R <input.Rds> <outdir> <modality>
suppressPackageStartupMessages(library(Matrix))
a <- commandArgs(trailingOnly = TRUE)
input <- a[1]; outdir <- a[2]; modality <- a[3]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
op <- function(...) file.path(outdir, paste0(..., collapse = ""))
wcsv <- function(d, f) write.csv(d, f, row.names = FALSE, na = "NA")
md5b <- unname(tools::md5sum(input))
x <- readRDS(input)
stopifnot("Seurat" %in% class(x))
m <- attr(x, "meta.data")

con <- gzfile(op("metadata_full_", modality, ".csv.gz"), "w")
write.csv(cbind(cell = rownames(m), m), con, row.names = FALSE, na = "NA")
close(con)

inv <- data.frame(
  field = names(m),
  class = vapply(m, function(z) paste(class(z), collapse = ";"), ""),
  unique_values = vapply(m, function(z) length(unique(z)), 0L),
  missing = vapply(m, function(z) sum(is.na(z)), 0L),
  is_numeric = vapply(m, is.numeric, TRUE),
  levels_if_few = vapply(m, function(z)
    if (!is.numeric(z) && length(unique(z)) <= 60)
      paste(sort(unique(as.character(z))), collapse = "|") else "", ""))
wcsv(inv, op("metadata_inventory_", modality, ".csv"))

assays <- attr(x, "assays")
wcsv(data.frame(
  item = c("assays", "reductions", "graphs", "neighbors", "commands",
           "misc", "images", "tools", "project.name", "active.assay",
           "stored_version", "meta.data_columns"),
  value = c(paste(names(assays), collapse = ";"),
            paste(names(attr(x, "reductions")), collapse = ";"),
            paste(names(attr(x, "graphs")), collapse = ";"),
            paste(names(attr(x, "neighbors")), collapse = ";"),
            paste(names(attr(x, "commands")), collapse = ";"),
            paste(names(attr(x, "misc")), collapse = ";"),
            paste(names(attr(x, "images")), collapse = ";"),
            paste(names(attr(x, "tools")), collapse = ";"),
            as.character(attr(x, "project.name")),
            as.character(attr(x, "active.assay")),
            as.character(attr(x, "version")),
            paste(names(m), collapse = ";"))),
  op("object_slots_", modality, ".csv"))

# capture/lane labels frequently ride on the cell barcode itself
cnm <- rownames(m)
suf <- sub("^[ACGTNacgtn]+", "", cnm)
sf <- as.data.frame(table(suffix = suf), stringsAsFactors = FALSE)
sf <- sf[order(-sf$Freq), ]
wcsv(sf, op("barcode_suffix_", modality, ".csv"))
wcsv(data.frame(n_cells = length(cnm),
                all_pure_ACGT = all(grepl("^[ACGTNacgtn]+$", cnm)),
                distinct_suffixes = nrow(sf),
                barcode_lengths = paste(sort(unique(nchar(cnm))), collapse = ";")),
     op("barcode_pattern_", modality, ".csv"))

fm <- list()
for (an in names(assays)) {
  z <- attr(assays[[an]], "meta.data")
  fm[[an]] <- data.frame(assay = an, feature_meta_rows = if (is.null(z)) 0L else nrow(z),
                         feature_meta_cols = if (is.null(z)) "" else paste(names(z), collapse = ";"),
                         layers = paste(names(attr(assays[[an]], "layers")), collapse = ";"))
}
wcsv(do.call(rbind, fm), op("assay_feature_meta_", modality, ".csv"))

stopifnot(identical(md5b, unname(tools::md5sum(input))))
cat("METADATA_OK", modality, nrow(m), ncol(m), "\n")
