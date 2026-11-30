# Neurosecretory-cell (NSC) classes for the Figure S7 NSC block, taken from the clusters of the Allen et al. 2026
# neuroendocrine object (GSE296540_endo.rds), the strategy of McKim et al. 2025 (eLife 102684): a class is a
# cluster, not a per-cell marker cut. The atlas carries no cell-type names, so each class is INFERRED from markers.
#
# Rule (one rule for every class; markers in data/reference/allen_nsc_markers.csv). For each class, every cell gets a
# marker score: the mean, over the class's marker genes, of the gene's log-normalised expression (log1p of
# counts per 10,000) z-scored across all cells of the object. Each cluster is scored by the AUC of that score,
# its cells against every other cell. The class is the top-scoring cluster. A cluster score, not per-cell
# co-detection, because several markers are detected in about half of all cells of every cluster here
# (CG13248 51%, Phm 59%) and dropout leaves few cells with every marker, so a per-cell ">= k markers" cut
# picks noise; the AUC uses the expression level of every marker at once.
#
# m_NSC_DH44 (Meet Zandawala, Doc comment 2026-11-25: Dh44 is broadly expressed, so Dh44 + CG13248, CG13743, Lkr,
# Phm). Dh44 alone is >= 94% detected in three clusters (c17-AstC, c19-Dh44,Ms, c23-Crz,sNPF). With the five
# markers, c19 scores 0.93 against 0.81 (c17) and 0.76 (c23); c19 has the highest Dh44 level (mean log-norm 5.1 vs
# 2.9 and 3.0), and CG13743 is enriched there (73% of cells vs 34% of all cells); CG13248, Lkr and Phm are not
# enriched in any Dh44 cluster in this atlas. 4 of the 5 cells with all five markers detected are in c19
# (Fisher p = 6e-7). The rule therefore keeps c19, now on the five-marker evidence.
#
# EXPECTED_CLUSTERS are the clusters Meet Zandawala chose on 2026-11-11. The rule is applied, and a class whose top
# cluster differs from the expected one stops the script, so a changed object or marker list cannot silently
# re-assign a class.
#
# Outputs
#   data/single_cell/allen_endo_nsc_cells.csv (cell_id, endo_cluster, cell_type): the cells of the chosen clusters.
#     cell_id is the atlas barcode, which joins 1:1 to allen_percell_expr_brain.csv.gz; that table supplies the
#     expression, so the NSC rows share the normalisation and background of every other Allen arm.
#   data/single_cell/allen_endo_nsc_cluster_scores.csv: per class x cluster, the marker-score AUC and each
#     marker's detection (% of cells) and AUC, the evidence for every call.
#   Rscript R/process/allen_endo_nsc_clusters.R
suppressMessages({ source("R/startup/gcs_functions.R"); library(Seurat) })   # gcs_functions.R gives dcv_ext()

EXPECTED_CLUSTERS <- c(m_NSC_DILP = "c03-Ilp2,Ilp3,Ilp5", m_NSC_DMS = "c08-Ms",
                       l_NSC_ITP = "c06-ITP,sNPF", m_NSC_DH44 = "c19-Dh44,Ms")
markers <- read.csv("data/reference/allen_nsc_markers.csv", stringsAsFactors = FALSE)
marker_sets <- split(markers$gene, markers$cell_type)
if (!setequal(names(marker_sets), names(EXPECTED_CLUSTERS)))
  stop("allen_endo_nsc_clusters: classes in data/reference/allen_nsc_markers.csv differ from EXPECTED_CLUSTERS")

src <- dcv_ext("allen_et_al_2026", "GSE296540_endo.rds")
if (!file.exists(src)) stop("allen_endo_nsc_clusters: missing ", src)
endo <- readRDS(src)
md <- endo@meta.data
if (!"cell_type_with_gene" %in% colnames(md)) stop("allen_endo_nsc_clusters: no cell_type_with_gene column in ", src)
cluster <- as.character(md$cell_type_with_gene)
counts <- SeuratObject::LayerData(endo, assay = "RNA", layer = "counts")
library_size <- Matrix::colSums(counts)

# AUC (Mann-Whitney) of x for the cells in `inside` against all other cells
auc_inside <- function(x, inside) {
  r <- rank(x); n1 <- sum(inside); n0 <- sum(!inside)
  (sum(r[inside]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

scores <- list(); cells_out <- list()
for (ct in names(EXPECTED_CLUSTERS)) {
  genes <- marker_sets[[ct]]
  absent <- setdiff(genes, rownames(counts))
  if (length(absent)) stop("allen_endo_nsc_clusters: ", ct, " markers not in the object: ", paste(absent, collapse = ", "))
  log_norm <- log1p(as.matrix(counts[genes, , drop = FALSE]) %*% Matrix::Diagonal(x = 1e4 / library_size))
  log_norm <- as.matrix(log_norm)
  marker_score <- colMeans(t(scale(t(log_norm))))
  tab <- do.call(rbind, lapply(sort(unique(cluster)), function(k) {
    inside <- cluster == k
    row <- data.frame(cell_type = ct, endo_cluster = k, n_cells = sum(inside),
                      marker_score_auc = round(auc_inside(marker_score, inside), 3))
    for (g in genes) {
      row[[paste0("det_pct_", g)]] <- round(100 * mean(counts[g, inside] > 0))
      row[[paste0("auc_", g)]] <- round(auc_inside(log_norm[g, ], inside), 3)
    }
    row
  }))
  tab <- tab[order(-tab$marker_score_auc), ]
  chosen <- tab$endo_cluster[1]
  message(sprintf("%-11s markers %s: top %s (AUC %.2f, %d cells); next %s (%.2f)", ct, paste(genes, collapse = ","),
                  chosen, tab$marker_score_auc[1], tab$n_cells[1], tab$endo_cluster[2], tab$marker_score_auc[2]))
  if (chosen != EXPECTED_CLUSTERS[[ct]])
    stop("allen_endo_nsc_clusters: ", ct, " top cluster is ", chosen, ", expected ", EXPECTED_CLUSTERS[[ct]],
         ". Check the object version and data/reference/allen_nsc_markers.csv before changing EXPECTED_CLUSTERS.")
  scores[[ct]] <- tidyr::pivot_longer(tab, -c(cell_type, endo_cluster, n_cells, marker_score_auc),
                                      names_to = c(".value", "gene"), names_pattern = "(det_pct|auc)_(.*)")
  cells_out[[ct]] <- data.frame(cell_id = rownames(md)[cluster == chosen], endo_cluster = chosen, cell_type = ct)
}
out <- do.call(rbind, cells_out)
dir.create("data/single_cell", showWarnings = FALSE)
write.csv(out, "data/single_cell/allen_endo_nsc_cells.csv", row.names = FALSE)
write.csv(do.call(rbind, scores), "data/single_cell/allen_endo_nsc_cluster_scores.csv", row.names = FALSE)
message("wrote data/single_cell/allen_endo_nsc_cells.csv: ", nrow(out), " cells; and allen_endo_nsc_cluster_scores.csv")
