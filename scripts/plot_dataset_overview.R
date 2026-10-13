#!/usr/bin/env Rscript
# Run from the project root: Rscript scripts/plot_dataset_overview.R
# Base R only; read stored metadata without loading or printing expression data.
input <- "data/raw/K562_Day14_CRISPRi.Rds"
out <- "results/simple_plots"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
object <- readRDS(input)
stopifnot("Seurat" %in% class(object))
# Direct attribute access allows inspection without installing Seurat.
metadata <- attr(object, "meta.data")
stopifnot(is.data.frame(metadata))
guide_col <- "Guide"
count_col <- "nCount_RNA"
gene_col <- "nFeature_RNA"
reductions <- attr(object, "reductions")
notes <- c(
  paste("Input:", input),
  paste("Object class:", paste(class(object), collapse = ", ")),
  paste("Metadata table: meta.data; cells:", nrow(metadata)),
  paste("Available metadata columns:", paste(names(metadata), collapse = ", ")),
  "Selected perturbation column: Guide (guide-level labels, not aggregated target genes).",
  "Selected total RNA count/UMI column: nCount_RNA.",
  "Selected detected-gene column: nFeature_RNA.",
  paste("Stored reductions:", if (length(reductions)) paste(names(reductions), collapse = ", ") else "none"),
  "The input is read only; the expression matrix is neither displayed nor used.",
  ""
)
created <- character()
save_plot <- function(filename, draw, width = 1200, height = 850) {
  png(file.path(out, filename), width = width, height = height, res = 130)
  on.exit(dev.off())
  par(mar = c(5, 5, 4, 2), las = 1, col.axis = "#333333",
      col.lab = "#333333", fg = "#555555")
  draw()
  created <<- c(created, filename)
}
has_numeric <- function(column) {
  column %in% names(metadata) && is.numeric(metadata[[column]]) &&
    any(is.finite(metadata[[column]]))
}
if (guide_col %in% names(metadata)) {
  guides <- as.character(metadata[[guide_col]])
  valid <- !is.na(guides) & nzchar(trimws(guides))
  top <- head(sort(table(guides[valid]), decreasing = TRUE), 20)
  if (length(top)) {
    save_plot("01_top_20_perturbations.png", function() {
      par(mar = c(5, 30, 4, 2))
      labels <- vapply(rev(names(top)), function(s)
        paste(substring(s, seq(1, nchar(s), 48),
                        pmin(seq(1, nchar(s), 48) + 47, nchar(s))), collapse = "\n"), "")
      barplot(rev(top), horiz = TRUE, names.arg = labels, space = 0.8,
              col = "#427AA1", border = NA, cex.names = 0.75,
              main = "20 most frequent CRISPR guide perturbations",
              xlab = "Number of cells")
    }, width = 1600, height = 1500)
    notes <- c(notes, "01_top_20_perturbations.png: Each bar counts cells assigned to one Guide label. The 20 most frequent labels are shown, with the largest at the top. Longer bars indicate more cells, not stronger biological effects. Long labels are split across lines without shortening them.",
               paste("Missing or blank guide labels excluded:", sum(!valid)), "")
  }
}
if (has_numeric(count_col)) {
  counts <- metadata[[count_col]]
  save_plot("02_total_rna_counts.png", function() {
    hist(counts[is.finite(counts)], breaks = 60, col = "#427AA1", border = "white",
         main = "Total RNA counts per cell", xlab = "Total RNA counts / UMIs (nCount_RNA)",
         ylab = "Number of cells")
  })
  notes <- c(notes, "02_total_rna_counts.png: The histogram groups cells by their total RNA counts (nCount_RNA). Bar height is the number of cells in each count range. This shows variation in RNA captured per cell; no quality threshold is applied.", "")
}
if (has_numeric(gene_col)) {
  genes <- metadata[[gene_col]]
  save_plot("03_detected_genes.png", function() {
    hist(genes[is.finite(genes)], breaks = 60, col = "#548C70", border = "white",
         main = "Detected genes per cell", xlab = "Number of detected genes (nFeature_RNA)",
         ylab = "Number of cells")
  })
  notes <- c(notes, "03_detected_genes.png: The histogram shows how many genes were detected in each cell (nFeature_RNA). Bar height is the number of cells in each gene-count range. This describes detection breadth, not the expression of individual genes.", "")
}
if (has_numeric(count_col) && has_numeric(gene_col)) {
  eligible <- which(is.finite(counts) & is.finite(genes))
  set.seed(42)
  selected <- eligible[sample.int(length(eligible), min(10000L, length(eligible)))]
  if (length(selected)) {
    save_plot("04_counts_vs_detected_genes.png", function() {
      plot(counts[selected], genes[selected], pch = 16, cex = 0.45,
           col = adjustcolor("#427AA1", alpha.f = 0.25),
           main = sprintf("RNA counts versus detected genes (%s sampled cells)",
                          format(length(selected), big.mark = ",")),
           xlab = "Total RNA counts / UMIs (nCount_RNA)",
           ylab = "Number of detected genes (nFeature_RNA)")
    })
    notes <- c(notes, sprintf("04_counts_vs_detected_genes.png: Each dot represents one cell, comparing total RNA counts with detected genes. A reproducible random sample of %s cells is used (seed 42, without replacement). Transparency makes overlapping cells easier to see. This is a descriptive plot; no statistical model is fitted.", length(selected)), "")
  }
}
# Inspection of this dataset found an empty reductions list. Never calculate UMAP.
if (!length(reductions)) {
  notes <- c(notes, "UMAP skipped: the Seurat reductions list is empty, so no existing UMAP coordinates are available. No UMAP was recalculated and no control/perturbed grouping was needed.")
} else {
  stop("Stored reductions differ from the inspected input; inspect coordinates before plotting.")
}
notes <- c(notes, "", "Histograms use all cells with finite values in the relevant column; the scatter uses cells with finite values in both columns.",
           paste("Plots created:", length(created)))
writeLines(notes, file.path(out, "plot_explanations.txt"))
cat(paste(notes[1:9], collapse = "\n"), "\n")
cat("Created", length(created), "PNG plots in", out, "\n")
cat(paste(created, collapse = "\n"), "\n")
cat("UMAP skipped: no stored reductions.\n")
cat("Explanations:", file.path(out, "plot_explanations.txt"), "\n")
