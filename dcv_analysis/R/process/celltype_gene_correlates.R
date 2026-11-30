#!/usr/bin/env Rscript
# Screen every scored gene for a correlation with EM DCV density across mapped cell types.
#
# What it computes: for each gene, a Spearman correlation across cell types between the gene's fold
# change (each type's mean over its own atlas's mean, log2_fc) and the type's DCV density, separately
# within each transcriptome arm (CX, MB, OPTIC, ORN, PN). Working within an arm means no raw expression
# value is compared across atlases. Arm correlations are combined by Stouffer's method on Fisher's z,
# Z = sum(sqrt(n - 3) * atanh(rho)) / sqrt(n_arms). The p value is two-sided, and the Benjamini-Hochberg
# correction runs over the genes testable in at least two arms.
#
# Inputs : data/single_cell/np_celltype_expr_fold.csv    (python/single_cell/np_expression_vs_atlas.py)
#          data/derived/dcv_appearance/np_gene_dcv_celltype_matrix.csv  (R/process/np_gene_dcv_correlation.R)
# Output : data/derived/single_cell/celltype_gene_correlates.csv, only with --write
# Run    : Rscript R/process/celltype_gene_correlates.R [--write] [--fold PATH] [--matrix PATH]
#          Run from the repository root. Without --write it prints the difference from the committed
#          table and writes nothing. --fold and --matrix point at other versions of the inputs.

command_args <- commandArgs(trailingOnly = TRUE)
option_value <- function(flag, default) {
  position <- match(flag, command_args)
  if (is.na(position)) default else command_args[position + 1]
}
write_output <- "--write" %in% command_args
fold_path <- option_value("--fold", "data/single_cell/np_celltype_expr_fold.csv")
matrix_path <- option_value("--matrix", "data/derived/dcv_appearance/np_gene_dcv_celltype_matrix.csv")
output_path <- "data/derived/single_cell/celltype_gene_correlates.csv"

MIN_TYPES_PER_ARM <- 4   # atanh(rho) has variance 1 / (n - 3), so an arm needs at least four types
MIN_DISTINCT_VALUES <- 3 # a gene seen in one type gives two distinct values, one outlier and the rest tied
MIN_ARMS <- 2            # one arm alone gives no combined test

fold_table <- read.csv(fold_path, stringsAsFactors = FALSE)
dcv_matrix <- read.csv(matrix_path, stringsAsFactors = FALSE)

# The matrix repeats each type's DCV density once per gene. Keep one row per (arm, cell type), so a gene
# absent from the matrix but present in the atlas still gets its correlation.
type_density <- unique(dcv_matrix[, c("arm", "cell_type", "dcv_density")])
if (anyDuplicated(type_density[, c("arm", "cell_type")]))
  stop("a cell type carries two DCV densities in one arm: ", matrix_path)
joined <- merge(fold_table[, c("arm", "cell_type", "gene", "family", "log2_fc")], type_density,
                by = c("arm", "cell_type"))
joined <- joined[!is.na(joined$log2_fc) & !is.na(joined$dcv_density), ]

# Print the group sizes first: they show whether the inputs are the same snapshot as the committed table.
types_per_arm <- tapply(joined$cell_type, joined$arm, function(x) length(unique(x)))
cat("cell types per arm:", paste(names(types_per_arm), types_per_arm, collapse = ", "),
    "| total", sum(types_per_arm), "\n")

correlate_gene <- function(gene_rows) {
  arm_rhos <- numeric(0)
  arm_sizes <- integer(0)
  for (arm_rows in split(gene_rows, gene_rows$arm)) {
    # A gene flat across the arm's types, or detected in only one type, has no real rank order to
    # correlate, so that arm is skipped.
    if (nrow(arm_rows) < MIN_TYPES_PER_ARM ||
        length(unique(arm_rows$log2_fc)) < MIN_DISTINCT_VALUES) next
    arm_rhos <- c(arm_rhos, cor(rank(arm_rows$log2_fc), rank(arm_rows$dcv_density)))
    arm_sizes <- c(arm_sizes, nrow(arm_rows))
  }
  if (length(arm_rhos) < MIN_ARMS) return(NULL)
  z_combined <- sum(sqrt(arm_sizes - 3) * atanh(arm_rhos)) / sqrt(length(arm_rhos))
  data.frame(gene = gene_rows$gene[1], family = gene_rows$family[1], n_arms = length(arm_rhos),
             mean_rho = mean(arm_rhos), min_rho = min(arm_rhos), max_rho = max(arm_rhos),
             Z = z_combined, p = 2 * pnorm(-abs(z_combined)), stringsAsFactors = FALSE)
}

gene_results <- do.call(rbind, lapply(split(joined, joined$gene), correlate_gene))
gene_results$q_BH <- p.adjust(gene_results$p, method = "BH")
gene_results <- gene_results[order(-gene_results$Z), ]
rownames(gene_results) <- NULL
cat("genes tested:", nrow(gene_results), "\n")

# Compare against the committed table, gene by gene, on every numeric column.
if (file.exists(output_path)) {
  committed <- read.csv(output_path, stringsAsFactors = FALSE)
  cat("rows committed:", nrow(committed), "| rows now:", nrow(gene_results), "\n")
  only_committed <- setdiff(committed$gene, gene_results$gene)
  only_now <- setdiff(gene_results$gene, committed$gene)
  cat("genes only in committed:", length(only_committed), paste(only_committed, collapse = " "), "\n")
  cat("genes only in this run:", length(only_now), paste(only_now, collapse = " "), "\n")
  paired <- merge(committed, gene_results, by = "gene", suffixes = c("_committed", "_now"))
  for (column in c("n_arms", "mean_rho", "min_rho", "max_rho", "Z", "p", "q_BH")) {
    gap <- abs(paired[[paste0(column, "_committed")]] - paired[[paste0(column, "_now")]])
    worst <- which.max(gap)
    cat(sprintf("%-9s genes differing by >1e-9: %3d | largest gap %.6g (%s)\n", column,
                sum(gap > 1e-9), max(gap), paired$gene[worst]))
  }
  moved <- paired[abs(paired$Z_committed - paired$Z_now) > 1e-9, c("gene", "Z_committed", "Z_now")]
  if (nrow(moved)) print(moved[order(-abs(moved$Z_committed - moved$Z_now)), ], digits = 5, row.names = FALSE)
}

if (write_output) {
  write.csv(gene_results, output_path, row.names = FALSE, quote = FALSE)
  cat("wrote", output_path, "\n")
} else {
  cat("compare only; pass --write to replace", output_path, "\n")
}
