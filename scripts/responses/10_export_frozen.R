#!/usr/bin/env Rscript
# 10_export_frozen.R -- Seurat-free export of the quantities the frozen response
# method needs, from a Seurat5 .Rds. Read-only with respect to the input file.
# map_names() is reused verbatim from scripts/02_preliminary_audit.R.
#
# Usage:
#   Rscript 10_export_frozen.R detect <input.Rds> <modality> <outdir> <seed>
#   Rscript 10_export_frozen.R export <input.Rds> <modality> <outdir> <seed> <gmt> <common_genes.txt>
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]; input <- args[2]; modality <- args[3]; outdir <- args[4]
seed <- as.integer(args[5])
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
op <- function(...) file.path(outdir, paste0(...))
wcsv <- function(d, f) write.csv(d, f, row.names = FALSE, na = "NA", quote = FALSE)
wgz <- function(d, f) { con <- gzfile(f, "w"); write.csv(d, con, row.names = FALSE, na = "NA", quote = FALSE); close(con) }
say <- function(...) cat(sprintf(...), "\n", sep = "")

md5_before <- unname(tools::md5sum(input))
say("input=%s bytes=%.0f md5=%s", input, file.info(input)$size, md5_before)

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
stopifnot(inherits(counts, "dgCMatrix"), all(is.finite(counts@x)), all(counts@x >= 0))
fn <- map_names(a, "features", "counts"); cn <- map_names(a, "cells", "counts")
stopifnot(!anyDuplicated(fn), !anyDuplicated(cn), setequal(cn, rownames(m)))
m <- m[match(cn, rownames(m)), , drop = FALSE]
rm(x, assays, a); invisible(gc())
n_cells <- length(cn); n_genes <- length(fn)
say("cells=%d genes=%d", n_cells, n_genes)

## --- library size over ALL genes (frozen rule) ---------------------------
lib <- Matrix::colSums(counts)
stopifnot(all(lib > 0))

## --- guide label parsing (by 20-nt spacer, never by g-label) -------------
lab <- as.character(m$Guide)
lab[is.na(lab)] <- "<MISSING>"; lab[trimws(lab) == ""] <- "<BLANK>"
has_sp <- grepl("_[ACGT]{20}$", lab)
spacer <- ifelse(has_sp, substr(lab, nchar(lab) - 19L, nchar(lab)), NA_character_)
is_ctrl <- grepl("^INTERGENIC_CONTROL", lab) & has_sp
target <- ifelse(!is_ctrl & has_sp, sub("_[ACGT]{20}$", "", lab), NA_character_)
say("unparsed_labels=%d cells_unparsed=%d control_cells=%d",
    length(unique(lab[!has_sp])), sum(!has_sp), sum(is_ctrl))

## --- three disjoint intergenic control pools, stratified by control guide -
set.seed(seed)
pool <- rep(NA_character_, n_cells)
for (gl in sort(unique(lab[is_ctrl]))) {
  j <- which(lab == gl)
  j <- j[sample.int(length(j))]                 # shuffle cells of this guide
  cyc <- sample(c("calibration", "construction", "evaluation"))  # rotate start
  pool[j] <- rep_len(cyc, length(j))
}
calib <- which(pool == "calibration")
say("pool sizes: calibration=%d construction=%d evaluation=%d",
    sum(pool == "calibration", na.rm = TRUE), sum(pool == "construction", na.rm = TRUE),
    sum(pool == "evaluation", na.rm = TRUE))

## --- gene filter: detected in >= 1% of CALIBRATION control cells ---------
det_n <- Matrix::rowSums(counts[, calib, drop = FALSE] > 0)
det_frac <- det_n / length(calib)
keep_gene <- det_frac >= 0.01
say("genes retained (>=1%% of %d calibration controls) = %d", length(calib), sum(keep_gene))

## --- per-guide / per-target cell tables ----------------------------------
gtab <- as.data.frame(table(lab), stringsAsFactors = FALSE)
names(gtab) <- c("guide_label", "n_cells")
gtab$spacer <- spacer[match(gtab$guide_label, lab)]
gtab$target_gene <- target[match(gtab$guide_label, lab)]
gtab$is_control <- is_ctrl[match(gtab$guide_label, lab)]
targets <- sort(unique(na.omit(target)))
ttab <- do.call(rbind, lapply(targets, function(t) {
  z <- gtab[!is.na(gtab$target_gene) & gtab$target_gene == t, ]
  data.frame(target_gene = t, n_guide_labels = nrow(z),
             n_distinct_spacers = length(unique(z$spacer)),
             min_cells = min(z$n_cells), max_cells = max(z$n_cells),
             cells = sum(z$n_cells),
             target_gene_measured = t %in% fn[keep_gene],
             target_gene_in_assay = t %in% fn)
}))
ttab$four_guide <- ttab$n_distinct_spacers == 4L & ttab$n_guide_labels == 4L
ttab$four_guide_min210 <- ttab$four_guide & ttab$min_cells >= 210
wcsv(ttab, op("targets_", modality, ".csv"))
wcsv(gtab, op("guides_", modality, ".csv"))
say("targets=%d four_guide=%d four_guide_min210=%d", nrow(ttab), sum(ttab$four_guide), sum(ttab$four_guide_min210))
say("four_guide targets: %s", paste(ttab$target_gene[ttab$four_guide], collapse = ","))

panel_targets <- ttab$target_gene[ttab$four_guide]
in_panel <- is_ctrl | (!is.na(target) & target %in% panel_targets)
say("cells in four-guide panel plus controls = %d", sum(in_panel))

cells <- data.frame(cell = cn, orig_ident = as.character(m$orig.ident),
                    modality_field = as.character(m$modality),
                    guide_label = lab, spacer = spacer, target_gene = target,
                    is_control = is_ctrl, pool = pool, lib = lib,
                    n_features = Matrix::colSums(counts > 0),
                    in_panel = in_panel)
wgz(cells, op("cells_", modality, ".csv.gz"))

gd <- data.frame(gene = fn, detected_cells_calibration = det_n,
                 detected_frac_calibration = signif(det_frac, 6), retained = keep_gene)
wgz(gd, op("gene_detection_", modality, ".csv.gz"))
writeLines(fn[keep_gene], op("retained_genes_", modality, ".txt"))

if (identical(mode, "detect")) {
  stopifnot(identical(md5_before, unname(tools::md5sum(input))))
  say("DETECT_OK %s", modality); quit(save = "no", status = 0)
}

gmt_path <- args[6]; common_path <- args[7]
common <- readLines(common_path)
say("common gene list: %d genes", length(common))

## --- target-gene expression per cell (pre-log normalised) ----------------
trow <- match(targets, fn)
tpresent <- targets[!is.na(trow)]
tmat <- as.matrix(counts[trow[!is.na(trow)], , drop = FALSE])
tmat <- sweep(tmat, 2, lib, "/") * 1e4
rownames(tmat) <- tpresent
texp <- as.data.frame(t(signif(tmat, 7)), check.names = FALSE); texp <- cbind(cell = cn, texp)
wgz(texp, op("target_expr_norm_", modality, ".csv.gz"))
rm(tmat, texp); invisible(gc())

## --- scaled counts over retained genes ----------------------------------
X <- counts[keep_gene, , drop = FALSE]
gk <- fn[keep_gene]
rm(counts); invisible(gc())
colidx <- rep.int(seq_len(ncol(X)), diff(X@p))
X@x <- 1e4 * X@x / lib[colidx]
rm(colidx); invisible(gc())

## --- group means (guides + control pools) -------------------------------
grp_labels <- sort(unique(lab))
grp <- c(grp_labels, "POOL_calibration", "POOL_construction", "POOL_evaluation", "POOL_allcontrols")
gi <- match(lab, grp)
rows <- seq_len(n_cells); cols <- gi
for (nm in c("POOL_calibration", "POOL_construction", "POOL_evaluation")) {
  j <- which(pool == sub("^POOL_", "", nm))
  rows <- c(rows, j); cols <- c(cols, rep.int(match(nm, grp), length(j)))
}
j <- which(is_ctrl); rows <- c(rows, j)
cols <- c(cols, rep.int(match("POOL_allcontrols", grp), length(j)))
W <- sparseMatrix(i = rows, j = cols, x = 1, dims = c(n_cells, length(grp)))
nper <- Matrix::colSums(W)
W <- W %*% Diagonal(x = 1 / nper)
Xg <- as.matrix(X %*% W); colnames(Xg) <- grp; rownames(Xg) <- gk
wgz(cbind(group = grp, as.data.frame(signif(t(Xg), 7), check.names = FALSE)), op("group_gene_mean_norm_", modality, ".csv.gz"))
rm(Xg); invisible(gc())

## --- log1p transform in place -> Y --------------------------------------
X@x <- log1p(X@x)
Yg <- as.matrix(X %*% W); colnames(Yg) <- grp; rownames(Yg) <- gk
wgz(cbind(group = grp, as.data.frame(signif(t(Yg), 7), check.names = FALSE)), op("group_gene_mean_log1p_", modality, ".csv.gz"))
rm(Yg); invisible(gc())
wcsv(data.frame(group = grp, n_cells = nper,
                kind = ifelse(grepl("^POOL_", grp), "pool", "guide"),
                is_control = grp %in% grp_labels[is_ctrl[match(grp_labels, lab)]],
                spacer = spacer[match(grp, lab)], target_gene = target[match(grp, lab)]),
     op("group_info_", modality, ".csv"))

## --- Hallmark programme sums per cell -----------------------------------
gl <- strsplit(readLines(gmt_path), "\t", fixed = TRUE)
gl <- gl[vapply(gl, function(z) length(z) > 2 && grepl("^HALLMARK_", z[1]), TRUE)]
pnames <- vapply(gl, function(z) z[1], "")
say("hallmark sets in gmt = %d", length(pnames))
mk_sum <- function(gene_universe, tag) {
  ii <- integer(0); jj <- integer(0); info <- list()
  for (k in seq_along(gl)) {
    mem <- unique(gl[[k]][-c(1, 2)])
    meas <- intersect(mem, gene_universe)
    r <- match(meas, gk)
    ii <- c(ii, rep.int(k, length(r))); jj <- c(jj, r)
    info[[k]] <- data.frame(programme = pnames[k], n_set_genes = length(mem),
                            n_measured = length(meas),
                            measured_members = paste(meas, collapse = ";"))
  }
  P <- sparseMatrix(i = ii, j = jj, x = 1, dims = c(length(gl), length(gk)))
  S <- as.matrix(P %*% X)
  rownames(S) <- pnames
  d <- as.data.frame(t(signif(S, 7)), check.names = FALSE); d <- cbind(cell = cn, d)
  wgz(d, op("programme_sums_", tag, "_", modality, ".csv.gz"))
  wcsv(do.call(rbind, info), op("programme_info_", tag, "_", modality, ".csv"))
  invisible(NULL)
}
mk_sum(gk, "own")
mk_sum(intersect(gk, common), "common")

stopifnot(identical(md5_before, unname(tools::md5sum(input))))
writeLines(c(sprintf("input=%s", input), sprintf("md5=%s", md5_before),
             sprintf("modality=%s", modality), sprintf("seed=%d", seed),
             sprintf("cells=%d", n_cells), sprintf("genes_in_assay=%d", n_genes),
             sprintf("genes_retained=%d", sum(keep_gene)),
             sprintf("calibration=%d", sum(pool == "calibration", na.rm = TRUE)),
             sprintf("construction=%d", sum(pool == "construction", na.rm = TRUE)),
             sprintf("evaluation=%d", sum(pool == "evaluation", na.rm = TRUE)),
             sprintf("control_cells=%d", sum(is_ctrl)),
             sprintf("panel_plus_controls=%d", sum(in_panel)),
             sprintf("four_guide_targets=%s", paste(panel_targets, collapse = ",")),
             sprintf("gmt=%s", gmt_path), sprintf("gmt_md5=%s", unname(tools::md5sum(gmt_path)))),
           op("export_summary_", modality, ".txt"))
say("EXPORT_OK %s", modality)
