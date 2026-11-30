########################################################################
#### PER-CELL scored-gene values for the brain and optic arms of the rule calibration ####
########################################################################
# Writes per-cell cp10k values of every gene the scan (hemilineage_dcv_gene_scan.csv) nominates,
# for the brain (Clowney GSE298900 Seurat RDS) and optic lobe (Kurmangaliyev per-cell cache),
# plus nUMI and nGene. The cord arm reads the Cachero loom directly in python.
# Per cell, not per-hemilineage means, because the calibration asks what PROPORTION of each
# population clears one global threshold. cp10k everywhere (brain from the `counts` layer, not
# Seurat's log1p `data` layer) so a cord-fitted threshold can transfer (ASB, 2026-09-09); any
# fallback to `data` is recorded in the `normalisation` column and warned about.
# Brain pooling map: copied from population_dcv_rich_fraction.R -- if you change one, change both.
#
#   Rscript R/analysis/percell_machinery_brain_optic.R
# Writes: data/single_cell/percell_machinery_brain_optic.csv.gz
suppressMessages({ library(dplyr) })
source("R/startup/load_light.R")   # dcv_path()/dcv_ext(); this script is run standalone

OUT <- "data/single_cell/percell_machinery_brain_optic.csv.gz"
RDS <- file.path(dcv_path("singlecell_root"), "GSE298900_elkahlah_2026_et_al",
                  "GSE298900_Final_integrated.rds")
SCAN <- "data/derived/single_cell/hemilineage_dcv_gene_scan.csv"
MIN_CELLS <- 20

# ---- which genes to score: panel (b)'s own verdict, not a literal --------------------------
# Genes ranking at or above amon on the DCV rho and clearing the family-wise bar, plus amon/Pal2/7B2.
scored_genes <- function(limit_gene = "amon", max_q = 0.05) {
  if (!file.exists(SCAN))
    stop("percell_machinery_brain_optic: ", SCAN, " ABSENT -- refusing to guess a gene list")
  s <- readr::read_csv(SCAN, show_col_types = FALSE, progress = FALSE)
  # MUST MATCH top_correlates() in python/single_cell/three_region_rule_calibration.py EXACTLY, or genes are
  # scored in the cord only. If you change one, change both.
  .rho <- if ("rho_dcv_density" %in% names(s)) "rho_dcv_density" else "rho_dcv_count"
  lim <- s[[.rho]][s$gene == limit_gene]
  if (!length(lim))
    stop("percell_machinery_brain_optic: ", limit_gene, " is not in ", SCAN)
  curated <- intersect(c(limit_gene, "Pal2", "7B2"), s$gene)
  keep <- if ("clears_fwer_05" %in% names(s)) {
    s %>% dplyr::filter(as.logical(.data$clears_fwer_05), .data[[.rho]] >= lim[1])
  } else {
    warning("percell_machinery_brain_optic: ", SCAN, " has no `clears_fwer_05` column -- ",
            "selecting on BH, which was measured as anticonservative for this family.",
            call. = FALSE)
    s %>% dplyr::filter(.data[[.rho]] >= lim[1], !is.na(.data$q_BH), .data$q_BH < max_q)
  }
  keep <- keep %>% dplyr::arrange(dplyr::desc(.data[[.rho]]))
  unique(c(keep$gene, curated))
}
GENES <- scored_genes()
message("scoring ", length(GENES), " gene(s): ", paste(GENES, collapse = ", "))

BRAIN_POOL <- list(
  ALad1B         = "ALad1",
  ALv1A          = "ALv1",
  PSa1_PCD       = "PSa1",
  SLPpm3B        = "SLPpm3",
  SMPad1A        = "SMPad1",
  SMPad2_PCD     = "SMPad2",
  ALl1A          = c("ALl1_dorsal", "ALl1_ventral"),
  `ALl1B-PNs`    = c("ALl1_dorsal", "ALl1_ventral"),
  `ALl1B-nonPNs` = c("ALl1_dorsal", "ALl1_ventral"),
  CREa1A         = c("CREa1_dorsal", "CREa1_ventral"),
  CREa1B         = c("CREa1_dorsal", "CREa1_ventral"),
  `SMPp&v1A`     = c("SMPp&v1_posterior", "SMPp&v1_ventral"))
# Clowney name -> the POOLED BANC unit label used by population_dcv_rich_fraction.R
pool_lab <- vapply(BRAIN_POOL, function(v) paste(sort(unique(v)), collapse = "+"), character(1))

out <- list()

# ---- BRAIN: Clowney GSE298900 ------------------------------------------------------------
if (!file.exists(RDS)) {
  warning("percell_machinery_brain_optic: ", RDS, " ABSENT -- THE BRAIN ARM WILL BE MISSING ",
          "from the calibration, not silently replaced by something else. Fetch GSE298900.",
          call. = FALSE)
} else {
  message("Loading ", RDS, " (~865 MB) -- once ...")
  obj <- readRDS(RDS)
  md <- obj@meta.data
  hcol <- intersect(c("Hemilineage", "hemilineage"), colnames(md))[1]
  if (is.na(hcol)) stop("no Hemilineage column in GSE298900")

  # Counts first, so values are cp10k like the cord.
  norm <- "cp10k"
  dat <- tryCatch(SeuratObject::LayerData(obj, assay = "RNA", layer = "counts"),
                  error = function(e) NULL)
  if (is.null(dat) || !nrow(dat)) {
    warning("percell_machinery_brain_optic: GSE298900 has NO `counts` layer -- falling back to ",
            "the `data` layer. The brain values are then log1p of Seurat's own normalisation, ",
            "NOT cp10k, so a threshold calibrated on the cord MUST NOT be transferred to them. ",
            "This is recorded in the `normalisation` column as `seurat_data`.", call. = FALSE)
    dat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
    norm <- "seurat_data"
  }
  # The project gene-symbol rule (exact, then a unique case-insensitive match); the resolver
  # names every rescue, ambiguity and absence. Absent genes are left ABSENT, never zero-filled.
  .gres <- resolve_gene_symbols(GENES, rownames(dat), context = "Elkahlah GSE298900")
  found <- names(.gres)[!is.na(.gres)]
  found_sym <- unname(.gres[found])
  if (!"amon" %in% found)
    stop("percell_machinery_brain_optic: amon absent from GSE298900 -- the calibrated ",
         "rule cannot be scored in the brain")
  h <- as.character(md[[hcol]])
  # POOL to the same unit labels the target table uses; unmapped names stay as themselves.
  unit <- ifelse(h %in% names(pool_lab), unname(pool_lab[h]), h)
  keep <- !is.na(unit) & nzchar(unit) & !unit %in% c("NA", "unknown", "Unknown") &
    !grepl("^[0-9]+$", unit)          # 28 of Clowney's 55 labels are bare cluster numbers
  message("  ", sum(keep), " of ", length(h), " cells carry a usable hemilineage name")
  m <- as.matrix(Matrix::t(dat[found_sym, keep, drop = FALSE]))
  colnames(m) <- found
  if (norm == "cp10k") {
    numi <- Matrix::colSums(dat[, keep, drop = FALSE])
    if (any(numi <= 0))
      message("  ", sum(numi <= 0), " cells have zero counts and are dropped")
    m <- m / pmax(as.numeric(numi), 1) * 1e4
  }
  # nUMI is carried through: a cp10k threshold is not depth-neutral (the smallest non-zero value is
  # 1e4/nUMI), so transfer between atlases needs thinning to a common depth.
  # nGene (number of detected genes) is carried as a per-cell denominator for cross-atlas transfer:
  # unlike a vesicle-gene "housekeeping" set, it barely tracks DCV load.
  # For a dgCMatrix, per-column nnz is diff(p); otherwise colSums(> 0).
  ngene <- if (methods::is(dat, "dgCMatrix")) diff(dat@p)[keep]
           else Matrix::colSums(dat[, keep, drop = FALSE] > 0)
  br <- tibble::as_tibble(m) %>%
    dplyr::mutate(region = "central brain", population = unit[keep],
                  cell = colnames(dat)[keep], normalisation = norm,
                  nUMI = if (norm == "cp10k") as.numeric(numi) else NA_real_,
                  nGene = as.numeric(ngene))
  if (norm == "cp10k") br <- br[as.numeric(numi) > 0, ]
  tab <- table(br$population)
  br <- br %>% dplyr::filter(population %in% names(tab)[tab >= MIN_CELLS])
  message("  ", dplyr::n_distinct(br$population), " hemilineage units with >= ", MIN_CELLS,
          " cells; normalisation = ", norm)
  out$brain <- br
  rm(obj, dat, m); invisible(gc())
}

# ---- OPTIC: Kurmangaliyev per-cell cache -------------------------------------------------
# Searched for under `singlecell_root`. Prefer the scored-gene cache from
# python/single_cell/optic_percell_scored_genes.py (cp10k, every nominated gene); the older
# kurmangaliyev_percell_np.csv.gz (raw counts, peptide panel only) is a warned fallback.
.sc <- dcv_path("singlecell_root")
find_one <- function(pat) {
  if (is.na(.sc) || !dir.exists(.sc)) return(NA_character_)
  cand <- list.files(.sc, pattern = pat, recursive = TRUE, full.names = TRUE)
  if (length(cand)) cand[1] else NA_character_
}
op_scored <- find_one("^kurmangaliyev_percell_scored_genes\\.csv\\.gz$")
op_np <- find_one("^kurmangaliyev_percell_np\\.csv\\.gz$")

op_raw <- NULL
if (!is.na(op_scored)) {
  kp <- readr::read_csv(op_scored, show_col_types = FALSE, progress = FALSE)
  have <- intersect(GENES, names(kp))
  if (length(setdiff(GENES, have)))
    warning("percell_machinery_brain_optic: OPTIC scored-gene cache lacks ",
            paste(setdiff(GENES, have), collapse = ", "), " -- absent, never zero-filled",
            call. = FALSE)
  op_raw <- kp %>%
    dplyr::filter(!is.na(type), .data$type != "", !is.na(.data$nUMI), .data$nUMI > 0) %>%
    # nGene must be selected here or the transmute below writes NA silently.
    dplyr::select(type, barcode, nUMI, dplyr::any_of("nGene"), dplyr::all_of(have))
  message("optic: ", nrow(op_raw), " cells x ", length(have), " genes from the scored cache")
} else if (!is.na(op_np)) {
  warning("percell_machinery_brain_optic: the scored-gene optic cache is ABSENT; falling back ",
          "to kurmangaliyev_percell_np.csv.gz, which carries only the peptide panel. The optic ",
          "arm will then be scored on amon/Pal2 ALONE and every other gene will be missing from ",
          "figure 3(d)'s optic facet. Run python/single_cell/optic_percell_scored_genes.py to fix this.",
          call. = FALSE)
  kp <- readr::read_csv(op_np, show_col_types = FALSE, progress = FALSE)
  have <- intersect(GENES, sub("^n_", "", grep("^n_", names(kp), value = TRUE)))
  op_raw <- kp %>%
    dplyr::filter(!is.na(type), .data$type != "", !is.na(.data$nUMI), .data$nUMI > 0) %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(paste0("n_", have)),
                                ~ .x / .data$nUMI * 1e4)) %>%
    dplyr::select(type, barcode, dplyr::all_of(paste0("n_", have))) %>%
    dplyr::rename_with(~ sub("^n_", "", .x), dplyr::all_of(paste0("n_", have)))
} else {
  warning("percell_machinery_brain_optic: no optic per-cell cache found -- THE OPTIC ARM WILL ",
          "BE MISSING from the calibration, not silently replaced.", call. = FALSE)
}

if (!is.null(op_raw)) {
  # `type` is Kurmangaliyev's own cluster name, not connectome vocabulary: map it through
  # cell_types_V1.1a.tsv, Matsliah name first, then Schlegel, then Nern (as in
  # gene_dcv_rho_three_datasets.R).
  .ct <- find_one("^cell_types_V1\\.1a\\.tsv$")
  if (is.na(.ct)) {
    warning("cell_types_V1.1a.tsv NOT FOUND -- optic populations stay as raw cluster names ",
            "and most will NOT join the connectome targets", call. = FALSE)
    keymap <- NULL
  } else {
    keymap <- readr::read_tsv(.ct, show_col_types = FALSE, progress = FALSE) %>%
      dplyr::transmute(type = .data$type2,
                       unit = dplyr::coalesce(
                         dplyr::na_if(trimws(.data$Matsliah_type), ""),
                         dplyr::na_if(trimws(.data$Schlegel_type), ""),
                         dplyr::na_if(trimws(.data$Nern_type), ""),
                         .data$type2)) %>%
      dplyr::distinct(type, .keep_all = TRUE)
  }
  op <- op_raw %>% dplyr::mutate(type = as.character(.data$type))
  if (!is.null(keymap)) {
    op <- op %>% dplyr::left_join(keymap, by = "type") %>%
      dplyr::mutate(unit = dplyr::coalesce(.data$unit, .data$type))
    message("optic: ", sum(op$unit != op$type), " of ", nrow(op),
            " cells renamed into connectome nomenclature")
  } else {
    op <- op %>% dplyr::mutate(unit = .data$type)
  }
  # Comma-separated names (one cluster spanning several connectome types) are KEPT verbatim;
  # the calibration pools both sides of them, per ASB 2026-09-08.
  gcols <- setdiff(names(op), c("type", "barcode", "unit", "nUMI", "nGene", "class", "time"))
  op <- op %>%
    dplyr::transmute(region = "optic lobe", population = .data$unit,
                     cell = as.character(.data$barcode), normalisation = "cp10k",
                     nUMI = as.numeric(.data$nUMI),
                     # nGene carried through (see the brain arm)
                     nGene = if ("nGene" %in% names(op)) as.numeric(.data$nGene) else NA_real_,
                     dplyr::across(dplyr::all_of(gcols)))
  tab <- table(op$population)
  op <- op %>% dplyr::filter(population %in% names(tab)[tab >= MIN_CELLS])
  message("optic: ", nrow(op), " cells in ", dplyr::n_distinct(op$population), " types")
  out$optic <- op
}

if (!length(out)) stop("neither arm produced rows -- refusing to write an empty file")
res <- dplyr::bind_rows(out) %>%
  dplyr::select(region, population, cell, normalisation, nUMI, nGene,
                dplyr::any_of(GENES))
readr::write_csv(res, OUT)
message("wrote ", OUT, " (", nrow(res), " cells)")
print(res %>% dplyr::count(region, normalisation, name = "cells"))
