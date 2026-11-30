# Allen et al. 2026 central brain (GSE296540): per-cell log1p CP10K for the genes figure S6 adds beyond the
# peptide panel (data/derived/single_cell/expression_added_genes.csv: the S4e volcano labels plus Rab2, Sytbeta, unc-13;
# ASB 2026-11-09). The existing per-cell caches (allen_brain_peptides.R, allen_typeII_percell.R) hold the
# panel genes only, so this writes companion caches keyed on `cell_id`, with the same normalisation:
# log1p(counts / nCount_RNA * 1e4). One gene already in each cache (`CHECK_GENE`) is recomputed and compared
# against it, so a normalisation mismatch stops the script instead of writing wrong folds.
#
#   Rscript R/process/allen_added_genes_percell.R      (~15 min: reads the 11 GB and 2.5 GB objects once)
# Writes, under dcv_ext("allen_et_al_2026"):
#   allen_percell_expr_brain_added.csv.gz     all central-brain neurons, KCs excluded (the CX/PI background)
#   allen_typeII_percell_expr_added.csv.gz    the type-II object (the CX arm's cell types)

suppressMessages({ library(Seurat); library(Matrix); library(readr) })
source("R/startup/gcs_functions.R")    # dcv_ext()
source("R/startup/get_gene_panels.R")  # resolve_gene_symbols(): the project gene-symbol rule

# Plus the Arc capsid genes (ASB 2026-11-14, "S6 also has some gaps"): the type-II cache carries Arc1/Arc2 but the
# central-brain background cache did not, so S6's CX and PI rows could not draw them.
# Plus the control sets of data/reference/control_gene_sets.csv (ASB 2026-11-24: glycogen GlyS, GlyP, Glycogenin; mevalonate
# Hmgs), written under our spelling; their older symbols are tried as aliases.
genes <- unique(c(read_csv("data/derived/single_cell/expression_added_genes.csv", show_col_types = FALSE)$gene, "Arc1", "Arc2",
                  control_gene_sets()$gene))
CHECK_GENE <- "Ilp2"
out_dir <- dcv_ext("allen_et_al_2026")

extract <- function(rds, existing_cache, out) {
  # Rebuild only when the cache lacks a wanted gene (or a gene the main cache already carries); old columns are rewritten
  # from the same object and normalisation, so they do not change.
  if (file.exists(out) && file.size(out) > 0) {
    have <- sub("^expr_", "", setdiff(names(read_csv(file.path(out_dir, out), n_max = 0, show_col_types = FALSE)), "cell_id"))
    main <- sub("^expr_", "", names(read_csv(file.path(out_dir, existing_cache), n_max = 0, show_col_types = FALSE)))
    if (all(genes %in% c(have, main))) { message("up to date: ", out); return(invisible()) }
    message("rebuilding ", out, ": lacks ", paste(setdiff(genes, c(have, main)), collapse = ", "))
  }
  message("Loading ", rds, " ...")
  obj <- readRDS(dcv_single_cell_file("allen_et_al_2026", rds))  # absent: stops with whom to ask
  counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  n_umi <- obj@meta.data$nCount_RNA
  if (is.null(n_umi)) stop(rds, ": no nCount_RNA column -- cannot normalise as the existing caches do")
  res <- resolve_gene_symbols(c(genes, CHECK_GENE), rownames(counts), aliases = control_gene_aliases(),
                              context = paste("Allen", rds))
  found <- names(res)[!is.na(res)]
  if (any(is.na(res))) warning(rds, ": NOT in this atlas, written as absent: ",
                               paste(names(res)[is.na(res)], collapse = ", "), call. = FALSE)
  m <- as.matrix(counts[unname(res[found]), , drop = FALSE])
  expr <- round(log1p(t(m) / pmax(n_umi, 1) * 1e4), 4)
  colnames(expr) <- paste0("expr_", found)
  df <- data.frame(cell_id = colnames(counts), expr, check.names = FALSE)
  rm(obj, counts, m); invisible(gc())
  # the normalisation check against the existing cache
  old <- read_csv(file.path(out_dir, existing_cache), col_select = c("cell_id", paste0("expr_", CHECK_GENE)),
                  show_col_types = FALSE)
  j <- match(old$cell_id, df$cell_id)
  if (mean(!is.na(j)) < 0.99) stop(rds, ": only ", round(100 * mean(!is.na(j)), 1),
                                   "% of the existing cache's cells found -- not the same cell set")
  dif <- max(abs(old[[2]] - df[[paste0("expr_", CHECK_GENE)]][j]), na.rm = TRUE)
  if (dif > 1e-3) stop(rds, ": ", CHECK_GENE, " differs from ", existing_cache, " by up to ", dif,
                       " -- normalisation mismatch, nothing written")
  message(sprintf("  %s check vs %s: max |diff| %.2g over %d cells", CHECK_GENE, existing_cache, dif, sum(!is.na(j))))
  df[[paste0("expr_", CHECK_GENE)]] <- NULL
  write_csv(df, file.path(out_dir, out))
  message("  wrote ", out, " (", nrow(df), " cells x ", ncol(df) - 1, " genes)")
}

extract("GSE296540_typeII.rds", "allen_typeII_percell_expr.csv.gz", "allen_typeII_percell_expr_added.csv.gz")
extract("GSE296540_central_brain_neuron__noKCs.rds", "allen_percell_expr_brain.csv.gz",
        "allen_percell_expr_brain_added.csv.gz")
