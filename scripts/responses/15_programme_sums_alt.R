#!/usr/bin/env Rscript
# 15_programme_sums_alt.R -- per-cell programme sums for gene-set collections other
# than Hallmark, reusing the frozen method of 10_export_frozen.R unchanged:
# the same normalisation (1e4 * x / lib over ALL genes, then log1p), the same gene
# filter (detected in >=1% of calibration controls), the same seeded control-pool
# partition, and the same cell order. Only the gene sets differ.
#
# Writes, per collection, into <outroot>/<tag>/ :
#   programme_sums_own_<modality>.csv.gz   cell x set sums of log1p-normalised expression
#   programme_info_own_<modality>.csv      set, n_set_genes, n_measured, measured_members
# so that each directory can stand in for results/responses/export in the Python
# agreement code. The shared tables (cells_, targets_, group_info_, target_expr_norm_)
# are symlinked by the caller, not rewritten.
#
# A special tag "RANDOM" builds size-matched random sets from the retained gene
# universe: a null basis carrying no pathway structure.
#
# Usage:
#   Rscript 15_programme_sums_alt.R <input.Rds> <modality> <outroot> <seed> \
#           <maxsets> <minsize> <maxsize> <tag=gmt> [<tag=gmt> ...] [RANDOM=<n>]
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
input <- args[1]; modality <- args[2]; outroot <- args[3]
seed <- as.integer(args[4]); MAXSETS <- as.integer(args[5])
MINSIZE <- as.integer(args[6]); MAXSIZE <- as.integer(args[7])
specs <- args[-(1:7)]
say <- function(...) cat(sprintf(...), "\n", sep = "")
wgz <- function(d, f) { con <- gzfile(f, "w"); write.csv(d, con, row.names = FALSE, na = "NA", quote = FALSE); close(con) }

md5_before <- unname(tools::md5sum(input))
x <- readRDS(input)
stopifnot("Seurat" %in% class(x))
m <- attr(x, "meta.data"); assays <- attr(x, "assays")
map_names <- function(a, which, layer) {
  z <- attr(a, which); dn <- attr(z, "dimnames"); dims <- attr(z, "dim")
  stopifnot(length(dims) == 2, layer %in% dn[[2]])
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
stopifnot(all(lib > 0))

lab <- as.character(m$Guide)
lab[is.na(lab)] <- "<MISSING>"; lab[trimws(lab) == ""] <- "<BLANK>"
has_sp <- grepl("_[ACGT]{20}$", lab)
is_ctrl <- grepl("^INTERGENIC_CONTROL", lab) & has_sp

## --- control pools: identical draw to 10_export_frozen.R -----------------
set.seed(seed)
pool <- rep(NA_character_, n_cells)
for (gl in sort(unique(lab[is_ctrl]))) {
  j <- which(lab == gl)
  j <- j[sample.int(length(j))]
  cyc <- sample(c("calibration", "construction", "evaluation"))
  pool[j] <- rep_len(cyc, length(j))
}
calib <- which(pool == "calibration")
keep_gene <- (Matrix::rowSums(counts[, calib, drop = FALSE] > 0) / length(calib)) >= 0.01
say("cells=%d genes_retained=%d calibration=%d", n_cells, sum(keep_gene), length(calib))

## --- the frozen cell order must match the existing export ----------------
ref <- file.path(dirname(outroot), "export", sprintf("cells_%s.csv.gz", modality))
if (file.exists(ref)) {
  rc <- read.csv(gzfile(ref), stringsAsFactors = FALSE)
  stopifnot(identical(rc$cell, cn), identical(rc$pool, pool))
  say("cell order and pool assignment reproduce %s", ref)
} else say("!! %s absent - cell order not cross-checked", ref)

## --- scaled, log1p-transformed expression over retained genes ------------
X <- counts[keep_gene, , drop = FALSE]
gk <- fn[keep_gene]
rm(counts); invisible(gc())
colidx <- rep.int(seq_len(ncol(X)), diff(X@p))
X@x <- 1e4 * X@x / lib[colidx]
rm(colidx); invisible(gc())
X@x <- log1p(X@x)

emit <- function(tag, sets, n_set_genes) {
  dir.create(file.path(outroot, tag), recursive = TRUE, showWarnings = FALSE)
  ii <- integer(0); jj <- integer(0); info <- list()
  for (k in seq_along(sets)) {
    meas <- sets[[k]]
    r <- match(meas, gk)
    ii <- c(ii, rep.int(k, length(r))); jj <- c(jj, r)
    info[[k]] <- data.frame(programme = names(sets)[k], n_set_genes = n_set_genes[k],
                            n_measured = length(meas),
                            measured_members = paste(meas, collapse = ";"))
  }
  P <- sparseMatrix(i = ii, j = jj, x = 1, dims = c(length(sets), length(gk)))
  S <- as.matrix(P %*% X)
  rownames(S) <- names(sets)
  d <- as.data.frame(t(signif(S, 7)), check.names = FALSE); d <- cbind(cell = cn, d)
  wgz(d, file.path(outroot, tag, sprintf("programme_sums_own_%s.csv.gz", modality)))
  write.csv(do.call(rbind, info), file.path(outroot, tag, sprintf("programme_info_own_%s.csv", modality)),
            row.names = FALSE, na = "NA", quote = FALSE)
  say("[%s] %d sets written; measured size median %.0f (range %d-%d)", tag, length(sets),
      median(lengths(sets)), min(lengths(sets)), max(lengths(sets)))
  invisible(lengths(sets))
}

kept_sizes <- NULL
for (sp in specs) {
  tag <- sub("=.*$", "", sp); val <- sub("^[^=]*=", "", sp)
  if (identical(tag, "RANDOM")) next
  gl <- strsplit(readLines(val), "\t", fixed = TRUE)
  gl <- gl[vapply(gl, length, 1L) > 2]
  nm <- vapply(gl, function(z) z[1], "")
  mem <- lapply(gl, function(z) unique(z[-c(1, 2)]))
  meas <- lapply(mem, function(z) intersect(z, gk))
  nmeas <- lengths(meas)
  ok <- which(nmeas >= MINSIZE & nmeas <= MAXSIZE)
  say("[%s] %d sets in file, %d with %d-%d measured genes", tag, length(gl), length(ok), MINSIZE, MAXSIZE)
  if (length(ok) > MAXSETS) {
    set.seed(seed); ok <- sort(sample(ok, MAXSETS))
    say("[%s] subsampled to %d sets (seed %d)", tag, MAXSETS, seed)
  }
  sets <- meas[ok]; names(sets) <- nm[ok]
  sz <- emit(tag, sets, lengths(mem)[ok])
  if (is.null(kept_sizes)) kept_sizes <- sz
}

## --- size-matched random sets: a basis with no pathway structure ---------
rnd <- specs[startsWith(specs, "RANDOM=")]
if (length(rnd)) {
  n <- as.integer(sub("^RANDOM=", "", rnd[1]))
  stopifnot(!is.null(kept_sizes))
  set.seed(seed + 1L)
  sizes <- sample(kept_sizes, n, replace = TRUE)
  sets <- lapply(sizes, function(s) sample(gk, s))
  names(sets) <- sprintf("RANDOM_%03d", seq_len(n))
  emit("RANDOM", sets, sizes)
}

stopifnot(identical(md5_before, unname(tools::md5sum(input))))
say("PROGRAMME_SUMS_ALT_OK %s", modality)
