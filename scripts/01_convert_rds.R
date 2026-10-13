#!/usr/bin/env Rscript
# 01_convert_rds.R -- Seurat-free conversion of a Perturb-seq .Rds into the interim
# sparse export that notebooks 01-09 read through src/ogfg/io.py.
#
# RECONSTRUCTED on the cluster: the authors' original script was not available, and the
# output format was inferred from the access patterns in the notebooks themselves
# (cells.csv columns, genes_all.csv, and the three counts_csc_* binaries with their
# exact dtypes). The notebooks assert their own invariants, so a wrong reconstruction
# fails loudly in notebook 01 rather than silently.
#
# The .Rds is opened read-only; its md5 is reported before and after.
#
# Usage: Rscript 01_convert_rds.R <input.Rds> <outdir>

suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
input <- args[1]; outdir <- args[2]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
op  <- function(...) file.path(outdir, paste0(...))
say <- function(...) cat(sprintf(...), "\n", sep = "")

md5_before <- unname(tools::md5sum(input))
say("input=%s bytes=%.0f md5=%s", input, file.info(input)$size, md5_before)

x <- readRDS(input)
stopifnot("Seurat" %in% class(x))
m <- attr(x, "meta.data"); assays <- attr(x, "assays")

# Seurat5 stores layer names indirectly; resolve them by attribute rather than with Seurat,
# which is not installed on this cluster. Reused verbatim from scripts/02_preliminary_audit.R.
map_names <- function(a, which, layer) {
  z <- attr(a, which); dn <- attr(z, "dimnames"); dims <- attr(z, "dim")
  stopifnot(length(dims) == 2, layer %in% dn[[2]])
  raw <- z; attributes(raw) <- NULL
  dn[[1]][matrix(raw, nrow = dims[1], ncol = dims[2])[, match(layer, dn[[2]])]]
}

a <- assays[["RNA"]]
counts <- attr(a, "layers")[["counts"]]
stopifnot(inherits(counts, "dgCMatrix"), all(is.finite(counts@x)), all(counts@x >= 0))
fn <- map_names(a, "features", "counts")   # genes, in matrix row order
cn <- map_names(a, "cells", "counts")      # cells, in matrix column order
stopifnot(!anyDuplicated(fn), !anyDuplicated(cn), setequal(cn, rownames(m)))
m <- m[match(cn, rownames(m)), , drop = FALSE]
stopifnot(identical(rownames(m), cn), nrow(m) == ncol(counts), length(fn) == nrow(counts))
say("genes=%d cells=%d nnz=%.0f", nrow(counts), ncol(counts), length(counts@x))

# Drop the Seurat object before writing. It also carries a `data` layer of the same
# order of magnitude as `counts`, and holding both is what exhausts memory on a
# default allocation. `counts`, `fn`, `cn` and `m` are independent of it by now.
assays <- NULL; a <- NULL; x <- NULL; invisible(gc())

# --- the three binaries, in the dtypes the notebooks memmap ---
writeBin(counts@i, op("counts_csc_i.int32.bin"), size = 4)
writeBin(as.double(counts@p),  op("counts_csc_p.float64.bin"), size = 8)
writeBin(as.integer(counts@x), op("counts_csc_x.int32.bin"), size = 4)

write.csv(data.frame(gene = fn), op("genes_all.csv"), row.names = FALSE, quote = FALSE)

# --- cells.csv ---
# `Guide` is the full guide label; `target` is its gene prefix, NA for the intergenic
# controls. Note the modality column is NOT used to select cells: the CRISPRi object
# carries the value "CRISPRko" for some guides, and filtering on it silently drops cells.
guide <- as.character(m[["Guide"]])
is_control <- grepl("^INTERGENIC_CONTROL", guide)
target <- sub("_[ACGTN]+$", "", guide)
target[is_control] <- NA

n_detected <- diff(counts@p)
cells <- data.frame(
  cell             = cn,
  Guide            = guide,
  target           = target,
  total_counts     = as.numeric(m[["nCount_RNA"]]),
  n_genes_detected = as.integer(n_detected),
  pct_mito         = as.numeric(m[["percent.mt"]]),
  is_control       = is_control,
  orig.ident       = as.character(m[["orig.ident"]]),
  nCount_RNA       = as.numeric(m[["nCount_RNA"]]),
  nFeature_RNA     = as.numeric(m[["nFeature_RNA"]]),
  percent.mt       = as.numeric(m[["percent.mt"]]),
  modality         = as.character(m[["modality"]]),
  check.names      = FALSE, stringsAsFactors = FALSE)

# The notebooks assert these; check here too so a failure is attributable to the export.
stopifnot(all(cells$total_counts > 0),
          all(abs(colSums(counts) - cells$total_counts) < 1e-6),
          !anyDuplicated(cells$cell))
write.csv(cells, op("cells.csv"), row.names = FALSE, na = "", quote = FALSE)

say("controls=%d targets=%d", sum(is_control), length(unique(na.omit(target))))
say("md5_after=%s unchanged=%s", unname(tools::md5sum(input)),
    identical(md5_before, unname(tools::md5sum(input))))
say("done -> %s", outdir)
