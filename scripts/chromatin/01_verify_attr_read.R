
# 01_verify_attr_read.R -- confirm the Seurat-free attribute read path works.
# map_names is reused verbatim from scripts/02_preliminary_audit.R (no Seurat dispatch).
suppressPackageStartupMessages(library(Matrix))
input <- "/l/users/n.adikessavane/projects/crispri_perturbseq/data/raw/K562_Day14_CRISPRi.Rds"
cat("file:", input, " bytes:", file.info(input)$size, "\n")
x <- readRDS(input)
stopifnot('Seurat' %in% class(x))
m <- attr(x, 'meta.data'); assays <- attr(x, 'assays')
map_names <- function(a, which, layer) {
  z <- attr(a,which); dn <- attr(z,'dimnames'); dims <- attr(z,'dim')
  stopifnot(length(dims)==2, layer %in% dn[[2]])
  raw <- z; attributes(raw) <- NULL
  dn[[1]][matrix(raw,nrow=dims[1],ncol=dims[2])[,match(layer,dn[[2]])]]
}
cat("object class:", paste(class(x), collapse=";"), "\n")
cat("stored Seurat version:", as.character(attr(x,'version')), "\n")
cat("CELL COUNT (meta.data rows):", nrow(m), "  metadata columns:", ncol(m), "\n")
cat("metadata fields:", paste(names(m), collapse=";"), "\n")
cat("assays:", paste(names(assays), collapse=";"), "\n")
for (an in names(assays)) {
  a <- assays[[an]]; layers <- attr(a, 'layers')
  stopifnot(!is.null(layers))
  cat("assay", an, "class", paste(class(a), collapse=";"),
      "ASSAY LAYER NAMES:", paste(names(layers), collapse=";"), "\n")
  for (ln in names(layers)) {
    z <- layers[[ln]]
    fn <- map_names(a,'features',ln); cn <- map_names(a,'cells',ln)
    stopifnot(length(fn)==nrow(z), length(cn)==ncol(z))
    cat("  layer", ln, "class", class(z)[1], "dim",
        paste(dim(z), collapse="x"), "mapped_features", length(fn),
        "mapped_cells", length(cn), "\n")
  }
}
g <- as.character(m$Guide)
cat("n_unique_Guide_labels:", length(unique(g)), "\n")
cat("ATTR_READ_OK\n")
