#!/usr/bin/env Rscript
# 18_export_full_matrix.R -- per-cell log1p-normalised expression for every retained gene,
# as a float32 binary, so that agreement can be computed with NO gene sets at all.
#
# This is the basis-free control for the question "does the Hallmark projection discard the
# guides' real effect?". Every gene is present, whether or not any collection contains it,
# so a gene-space result cannot be blamed on the choice of sets.
#
# Reuses the frozen method of 10_export_frozen.R unchanged: same normalisation, same gene
# filter, same seeded control pools, same cell order (asserted against the existing export).
#
# Layout: row-major cells x genes float32, i.e. for each cell all genes contiguously.
# Read with: np.memmap(path, dtype=np.float32, mode="r").reshape(n_cells, n_genes)
#
# Usage: Rscript 18_export_full_matrix.R <input.Rds> <modality> <outdir> <seed>
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
input <- args[1]; modality <- args[2]; outdir <- args[3]; seed <- as.integer(args[4])
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

md5_before <- unname(tools::md5sum(input))
x <- readRDS(input)
m <- attr(x, "meta.data"); assays <- attr(x, "assays")
map_names <- function(a, which, layer) {
  z <- attr(a, which); dn <- attr(z, "dimnames"); dims <- attr(z, "dim")
  raw <- z; attributes(raw) <- NULL
  dn[[1]][matrix(raw, nrow = dims[1], ncol = dims[2])[, match(layer, dn[[2]])]]
}
a <- assays[["RNA"]]
counts <- attr(a, "layers")[["counts"]]
fn <- map_names(a, "features", "counts"); cn <- map_names(a, "cells", "counts")
m <- m[match(cn, rownames(m)), , drop = FALSE]
rm(x, assays, a); invisible(gc())
n_cells <- length(cn)
lib <- Matrix::colSums(counts)

lab <- as.character(m$Guide)
lab[is.na(lab)] <- "<MISSING>"; lab[trimws(lab) == ""] <- "<BLANK>"
has_sp <- grepl("_[ACGT]{20}$", lab)
is_ctrl <- grepl("^INTERGENIC_CONTROL", lab) & has_sp
set.seed(seed)
pool <- rep(NA_character_, n_cells)
for (gl in sort(unique(lab[is_ctrl]))) {
  j <- which(lab == gl); j <- j[sample.int(length(j))]
  cyc <- sample(c("calibration", "construction", "evaluation"))
  pool[j] <- rep_len(cyc, length(j))
}
calib <- which(pool == "calibration")
keep_gene <- (Matrix::rowSums(counts[, calib, drop = FALSE] > 0) / length(calib)) >= 0.01
gk <- fn[keep_gene]
say("cells=%d genes_retained=%d", n_cells, length(gk))

ref <- file.path(dirname(outdir), "export", sprintf("cells_%s.csv.gz", modality))
rc <- read.csv(gzfile(ref), stringsAsFactors = FALSE)
stopifnot(identical(rc$cell, cn), identical(rc$pool, pool))
say("cell order and pool assignment reproduce %s", ref)

X <- counts[keep_gene, , drop = FALSE]
rm(counts); invisible(gc())
colidx <- rep.int(seq_len(ncol(X)), diff(X@p))
X@x <- 1e4 * X@x / lib[colidx]
rm(colidx); invisible(gc())
X@x <- log1p(X@x)

bin <- file.path(outdir, sprintf("expr_%s.f32", modality))
con <- file(bin, "wb")
CH <- 4000L
for (s in seq(1L, n_cells, by = CH)) {
  e <- min(s + CH - 1L, n_cells)
  writeBin(as.numeric(as.matrix(X[, s:e, drop = FALSE])), con, size = 4)
  if (((s - 1L) %/% CH) %% 5 == 0) say("  wrote cells %d-%d", s, e)
}
close(con)
writeLines(gk, file.path(outdir, sprintf("genes_%s.txt", modality)))
writeLines(as.character(c(n_cells, length(gk))), file.path(outdir, sprintf("shape_%s.txt", modality)))
stopifnot(identical(md5_before, unname(tools::md5sum(input))))
say("wrote %s (%.1f GB)", bin, file.info(bin)$size / 1e9)
say("FULL_MATRIX_OK %s", modality)
