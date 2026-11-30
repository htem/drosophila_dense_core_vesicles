#!/usr/bin/env Rscript
########################################################################
#### Ozel 2021 ADULT optic lobe: per-population pseudobulk of the  ####
#### co-expression gene set -- the fourth arm of figure S7(a)      ####
########################################################################
# Adult optic-lobe arm of figure S7(a) (ASB, 2026-10-16): Ozel et al. 2021 (GSE142787) is adult,
# whereas the Kurmangaliyev arm is pupal. Computes the same quantity as
# python/single_cell/optic_type_pseudobulk.py: mean cp10k over each population's cells (library size over all
# genes) for the genes in np_gene_families.csv AND the cord arm.
#
# Two possible inputs, under dcv_path("singlecell_root"):
#   1. ozel_lab/Adult.rds (preferred): Ozel's reclassified object with cell-type names; split types
#      are pooled over cells (Pm3a+Pm3b -> Pm09, Tm9d+Tm9v -> Tm9) and can join the DCV row.
#   2. GSE142787_ozel_2021_et_al/GSE142787_Adult.rds.gz (GEO): same cells, but only numeric
#      clusters, so the unit is the cluster and nothing joins the connectome.
# The run records which source it used in `unit`/`source`. If Adult.rds is a 0-byte Dropbox
# online-only placeholder, make it available offline and re-run.
# The GEO file is double-gzipped, so it is streamed through gzcon(gzfile()).
#
#   Rscript R/process/ozel_adult_type_pseudobulk.R          (~2 min, ~25 GB RAM peak)
suppressMessages({ library(dplyr); library(Matrix) })
if (!exists("dcv_path")) source("R/startup/gcs_functions.R")   # dcv_path() only; no meta load
if (!exists("resolve_gene_symbols")) source("R/startup/get_gene_panels.R")   # the gene-symbol rule

OZP_OUT   <- "data/single_cell/ozel_adult_type_gene_pseudobulk.csv"
OZP_MIN_CELLS <- 20L   # same floor as python/single_cell/optic_type_pseudobulk.py
# Split types the connectome carries as one (as in R/process/ozel_adult_type_expression.R).
OZP_MERGE <- c(Pm3a = "Pm09", Pm3b = "Pm09", Tm9d = "Tm9", Tm9v = "Tm9")
# The committed group sizes this recipe must reproduce in annotated mode (the vintage test).
OZP_VINTAGE <- "data/derived/optic_lobe/ozel_adult_type_expression.csv"

# Paths of the two candidate objects (annotated first, then GEO).
.ozp_sources <- function() {
  root <- dcv_path("singlecell_root")
  c(annotated = file.path(root, "ozel_lab", "Adult.rds"),
    geo = file.path(root, "GSE142787_ozel_2021_et_al", "GSE142787_Adult.rds.gz"))
}

#' Read whichever object is actually on disk, the annotated one first, and say which.
.ozp_read <- function() {
  s <- .ozp_sources()
  if (file.exists(s[["annotated"]]) && file.size(s[["annotated"]]) > 1e6) {
    message("ozel pseudobulk: reading the ANNOTATED object ", s[["annotated"]])
    return(list(obj = readRDS(s[["annotated"]]), source = "annotated"))
  }
  warning("ozel pseudobulk: the ANNOTATED object ", s[["annotated"]], " is ",
          if (file.exists(s[["annotated"]])) paste0(file.size(s[["annotated"]]), " bytes (a Dropbox ",
                                                    "online-only placeholder?)") else "ABSENT",
          ". FALLING BACK to the GEO object, whose clusters are NUMERIC: the arm is written per ",
          "Ozel CLUSTER, not per cell type, and NO population can join the connectome's DCV row.",
          call. = FALSE)
  if (!file.exists(s[["geo"]])) stop("ozel pseudobulk: the GEO object ", s[["geo"]], " is absent too")
  message("ozel pseudobulk: reading the GEO object ", s[["geo"]], " (double gzip, streamed)")
  list(obj = readRDS(gzcon(gzfile(s[["geo"]], "rb"))), source = "geo")
}

#' The genes S7(b) can draw: in the family table AND in the cord arm (as optic_type_pseudobulk.py), plus the S4e hits.
# PLUS THE S4e VOLCANO HITS (ASB 2026-11-10, "add the S4e hits to figure S7"): the rows of
# data/derived/single_cell/expression_added_genes.csv whose `source` starts "S4e". They are not in the family table, so they are
# added after the intersection; the cord arm carries them in cachero_hemilineage_gene_expression_s4e.csv.
.ozp_genes <- function() {
  fam  <- utils::read.csv("data/derived/dcv_appearance/np_gene_families.csv", stringsAsFactors = FALSE)$gene
  cord <- utils::read.csv("data/single_cell/cachero_hemilineage_gene_expression.csv",
                          stringsAsFactors = FALSE)$gene
  s4e  <- utils::read.csv("data/derived/single_cell/expression_added_genes.csv", stringsAsFactors = FALSE)
  s4e  <- s4e$gene[startsWith(as.character(s4e$source), "S4e")]
  if (!length(s4e)) stop("ozel pseudobulk: no S4e rows in data/derived/single_cell/expression_added_genes.csv")
  sort(union(intersect(fam, cord), s4e))
}

# Per-population mean cp10k for the S7(a) gene set; writes OZP_OUT and returns the long table.
ozel_adult_type_pseudobulk <- function() {
  rd <- .ozp_read(); obj <- rd$obj
  md <- obj@meta.data
  cnt <- tryCatch(SeuratObject::LayerData(obj, assay = "RNA", layer = "counts"),
                  error = function(e) Seurat::GetAssayData(obj, assay = "RNA", slot = "counts"))
  message(sprintf("ozel pseudobulk: RNA counts %d genes x %d cells", nrow(cnt), ncol(cnt)))
  lib <- Matrix::colSums(cnt)   # library size over ALL genes, as the Kurmangaliyev arm

  if (rd$source == "annotated") {
    # LOCATE the type column, never assume it (a wrong guess returns zero cells and writes NAs).
    want <- names(OZP_MERGE)
    hits <- vapply(names(md), function(cc) sum(want %in% unique(as.character(md[[cc]]))), integer(1))
    if (max(hits) == 0L) stop("ozel pseudobulk: no meta.data column carries ",
                              paste(want, collapse = ", "), "; columns: ",
                              paste(names(md), collapse = ", "))
    ct_col <- names(md)[which.max(hits)]
    raw <- as.character(md[[ct_col]])
    # Numeric levels are unannotated clusters: kept as populations (they still inform gene-gene
    # co-expression), prefixed so no number can collide with a connectome name.
    pop <- ifelse(raw %in% names(OZP_MERGE), OZP_MERGE[raw],
                  ifelse(grepl("^[0-9]+$", raw), paste0("cluster_", raw), raw))
    unit <- ifelse(grepl("^cluster_", pop), "cluster", "cell type")
    message("ozel pseudobulk: types from `", ct_col, "`")
  } else {
    raw <- as.character(md[["FinalIdents"]])
    if (is.null(md[["FinalIdents"]])) stop("ozel pseudobulk: GEO object has no FinalIdents column")
    pop <- paste0("cluster_", raw)
    unit <- rep("cluster", length(pop))
  }
  ok <- !is.na(raw) & raw != "" & lib > 0
  rm(obj); invisible(gc())

  genes <- .ozp_genes()
  # The project gene-symbol rule (resolve_gene_symbols: exact, then a unique case-insensitive
  # match). Unresolved genes are named by the resolver and left out rather than zero-filled.
  .gres <- resolve_gene_symbols(genes, rownames(cnt), context = "Ozel adult pseudobulk")
  present <- names(.gres)[!is.na(.gres)]

  # MEAN cp10k OVER THE POPULATION'S CELLS, merged over CELLS (a split type's cells are pooled
  # before averaging, never its subtypes' means). One sparse product, never densified.
  cp <- cnt[unname(.gres[present]), ok, drop = FALSE] %*% Matrix::Diagonal(x = 1e4 / lib[ok])
  rownames(cp) <- present
  f  <- factor(pop[ok])
  ind <- Matrix::sparse.model.matrix(~ 0 + f)
  colnames(ind) <- levels(f)
  n  <- Matrix::colSums(ind)
  pb <- as.matrix(cp %*% ind) %*% diag(1 / n, nrow = length(n))
  colnames(pb) <- levels(f)
  keep <- n >= OZP_MIN_CELLS
  message(sprintf("ozel pseudobulk: %d populations, %d reach %d cells (%s cells kept)",
                  length(n), sum(keep), OZP_MIN_CELLS, format(sum(n[keep]), big.mark = ",")))
  out <- as.data.frame(as.table(pb[, keep, drop = FALSE]), stringsAsFactors = FALSE) %>%
    stats::setNames(c("gene", "population", "pseudobulk")) %>%
    dplyr::mutate(n_cells = as.integer(n[.data$population]),
                  unit = unit[match(.data$population, pop)],
                  source = rd$source) %>%
    dplyr::select(population, gene, pseudobulk, n_cells, unit, source) %>%
    dplyr::arrange(population, gene)

  # Vintage test: compare group sizes with the committed table before trusting values (needs names).
  if (rd$source == "annotated" && file.exists(OZP_VINTAGE)) {
    old <- dplyr::distinct(utils::read.csv(OZP_VINTAGE, stringsAsFactors = FALSE), cell_type, n_cells)
    cmp <- dplyr::left_join(old, dplyr::distinct(out, cell_type = population, n_new = n_cells),
                            by = "cell_type")
    print(cmp)
    if (any(is.na(cmp$n_new) | cmp$n_new != cmp$n_cells))
      warning("ozel pseudobulk: group sizes DIFFER from ", OZP_VINTAGE, " -- not the same subset ",
              "of the object; say so, do not tune towards it.", call. = FALSE)
    else message("ozel pseudobulk: all ", nrow(cmp), " group sizes match ", OZP_VINTAGE)
  } else if (rd$source == "geo") {
    message("ozel pseudobulk: vintage test against ", OZP_VINTAGE, " NOT POSSIBLE -- the GEO ",
            "object carries no type names; total cells ", format(sum(ok), big.mark = ","),
            " (the annotated object has 109,743).")
  }
  utils::write.csv(out, OZP_OUT, row.names = FALSE)
  message("wrote ", OZP_OUT, " (", dplyr::n_distinct(out$population), " populations x ",
          dplyr::n_distinct(out$gene), " genes, source = ", rd$source, ")")
  invisible(out)
}
if (identical(environment(), globalenv()) && !interactive()) invisible(ozel_adult_type_pseudobulk())
