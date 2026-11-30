# Which neuropeptide-related genes track DCV density, and which track DCV count, across cell
# types in each single-cell population: ORN (axonal DCV), central complex, PN, optic lobe,
# mushroom body and neurosecretory cells (soma DCV). Feeds the gene x population heatmap in the single-cell supplement.
# Density and count are kept separate: they are different claims and are never averaged.
# Samples are small (about 9-17 types), so a gene counts only if its |rho| beats a permutation
# family-wise threshold: the 95th percentile of the largest |rho| over all genes when the DCV
# vector is shuffled across types.
# Inputs: data/single_cell/*_np_expression*.csv, data/fafb/fafb_783_axonal_dcv_density.csv,
#   fafb.meta, the two threshold RDS files. Outputs: the three NGD_* CSVs below.
#   source("R/startup/startup.R"); source("R/startup/load_meta.R")
#   source("R/process/np_gene_dcv_correlation.R"); build_np_gene_dcv_correlation()

suppressMessages({ library(dplyr) })

NGD_OUT  <- "data/derived/dcv_appearance/np_gene_dcv_correlation.csv"
# Per-type expression x DCV matrix the correlations are computed from, so the panel can draw
# the cell types themselves (ASB, 2026-08-19).
NGD_TYPES <- "data/derived/dcv_appearance/np_gene_dcv_celltype_matrix.csv"
NGD_NULL <- "data/derived/dcv_appearance/np_gene_dcv_correlation_null.csv"

#' Spearman of every gene against one DCV measure, plus the permutation family-wise threshold.
#'
#' @param wide types x genes matrix of expression.
#' @param y named vector of the DCV measure, one per type, in `rownames(wide)` order.
#' @return list(rho = per-gene rho, thresh = 95% family-wise |rho|, null_max = shuffle maxima).
.ngd_arm <- function(wide, y, B = 2000, seed = 1) {
  stopifnot(nrow(wide) == length(y))
  rho <- suppressWarnings(apply(wide, 2, function(g)
    if (stats::sd(g) == 0) NA_real_ else stats::cor(g, y, method = "spearman")))

  set.seed(seed)
  maxes <- vapply(seq_len(B), function(i) {
    ys <- sample(y)
    max(abs(suppressWarnings(apply(wide, 2, function(g)
      if (stats::sd(g) == 0) NA_real_ else stats::cor(g, ys, method = "spearman")))),
      na.rm = TRUE)
  }, numeric(1))

  list(rho = rho, thresh = as.numeric(stats::quantile(maxes, 0.95)), null_max = maxes)
}

# Long expression table -> types x genes matrix (mean over duplicate rows).
.ngd_wide <- function(d, type_col, gene_col = "gene", val_col = NULL) {
  # The ORN table calls its expression column `mean_log_expr`, the others `mean_expr`.
  if (is.null(val_col)) {
    val_col <- intersect(c("mean_expr", "mean_log_expr"), names(d))[1]
    if (is.na(val_col))
      stop("np_gene_dcv_correlation: no expression column found -- expected `mean_expr` or ",
           "`mean_log_expr`, saw: ", paste(names(d), collapse = ", "))
  }
  w <- d %>%
    dplyr::select(type = dplyr::all_of(type_col), gene = dplyr::all_of(gene_col),
                  val = dplyr::all_of(val_col)) %>%
    dplyr::group_by(type, gene) %>% dplyr::summarise(val = mean(val), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = gene, values_from = val)
  m <- as.matrix(w[, -1]); rownames(m) <- w$type
  m
}


# Allen central-complex label -> connectome cell types. A trailing "*" marks an uncertain call;
# "FB6E, FB7E" names two types the atlas cannot separate. Must stay at TOP LEVEL: the panel
# script sources this file and calls it.
.cx_members <- function(label) {
  trimws(strsplit(trimws(gsub("[*]$", "", label)), ",")[[1]])
}

# Optic-lobe atlas label -> connectome cell types. Top level for the same reason. Name resolution,
# which never invents a correspondence:
#   1. A dot is a slash: Seurat turns "T4/T5" into `T4.T5`, a cluster the atlas could not
#      separate, so its FAFB constituents are pooled (as for ORN "DP1m_DC4").
#   2. A lower-case letter suffix is a subtype (Dm3 -> Dm3p/q/v, T4 -> T4a-d). Letters only:
#      digits would let `Tm2` swallow `Tm20`, a different type.
#   3. FAFB zero-pads optic numbers (`Pm3` -> `Pm03`); both spellings are tried.
# Most atlas types are unnamed `N###` clusters with no connectome identity; they cannot match.
.optic_members <- function(label) {
  parts <- trimws(strsplit(gsub("[.]", "/", label), "/")[[1]])
  parts <- parts[nzchar(parts)]
  pad <- sub("^([A-Za-z]+)([0-9])$", "\\10\\2", parts)
  parts <- unique(c(parts, pad[pad != parts]))
  hits <- unlist(lapply(parts, function(b)
    grep(paste0("^", b, "[a-z]{0,2}$"), unique(fafb.meta$cell_type), value = TRUE)))
  unique(c(parts, hits))
}

# Axonal DCV metric: whichever one the cell-DCV threshold was calibrated on.
.NPG_MET <- tryCatch(readRDS("data/thresholds/cell_dcv_threshold.rds")$metric, error = function(e) { warning("np_gene_dcv_correlation.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
if (is.null(.NPG_MET)) {
  .NPG_MET <- "dcv_per_um_axon"
  warning("data/thresholds/cell_dcv_threshold.rds is unreadable -- falling back FROM the threshold's own ",
          "declared metric TO dcv_per_um_axon. If the threshold was rebuilt on a per-volume ",
          "denominator, this comparison is on the wrong scale.")
}
build_np_gene_dcv_correlation <- function(B = 2000) {
  arms <- list()

  # ---- ORN: axonal measures, somata are outside the volume --------------------------------
  ex <- readr::read_csv("data/single_cell/orn_np_expression_by_type.csv", show_col_types = FALSE)
  cov <- readr::read_csv("data/fafb/fafb_783_axonal_dcv_density.csv", show_col_types = FALSE,
                         col_types = readr::cols(id = "c", .default = readr::col_guess())) %>%
    dplyr::filter(grp == "sensory", !is.na(.data[[.NPG_MET]]))
  orn_neu <- fafb.meta %>%
    dplyr::filter(grepl("^ORN_", cell_type)) %>%
    dplyr::transmute(id = as.character(root_783), type = sub("^ORN_", "", cell_type)) %>%
    dplyr::inner_join(cov, by = "id")
  w <- .ngd_wide(ex, "glomerulus")
  # Compound atlas names ("DP1m_DC4") pool their constituent FAFB types, as in
  # panels_orn_np_expression.R: the atlas could not resolve those cells to one glomerulus.
  orn <- dplyr::bind_rows(lapply(rownames(w), function(t) {
    m <- orn_neu[orn_neu$type %in% strsplit(t, "_")[[1]], ]
    if (!nrow(m)) return(NULL)
    data.frame(type = t, density = stats::median(m[[.NPG_MET]]),
               count = stats::median(m$n_dcv_axon), stringsAsFactors = FALSE)
  }))
  keep <- intersect(rownames(w), orn$type)
  arms$ORN <- list(w = w[keep, , drop = FALSE], y = orn[match(keep, orn$type), ],
                   label = "ORN (axonal)")

  # ---- central complex and PN: soma measures, somata are inside the volume -----------------
  .npcol <- dcv_rich_density_col("fafb")
  if (!.npcol %in% names(fafb.meta)) stop("np_gene_dcv_correlation: fafb.meta has no `", .npcol, "` (NP-DCV soma density).")
  soma_by_type <- function(types, members = identity) {
    vapply(types, function(t) {
      m <- fafb.meta %>% dplyr::filter(cell_type %in% members(t),
                                       is.finite(soma_dcv_density), soma_dcv_density > 0)
      # `soma_dcv_count` is the canonical count (not the legacy `soma_dcv_n`).
      # third value: median soma NP-DCV density, the metric of the DCV-rich call
      if (!nrow(m)) c(NA_real_, NA_real_, NA_real_) else
        c(stats::median(m$soma_dcv_density), stats::median(m$soma_dcv_count, na.rm = TRUE),
          stats::median(m[[.npcol]], na.rm = TRUE))
    }, numeric(3))
  }

  cx <- readr::read_csv("data/single_cell/allen_cx_typeII_np_expression.csv",
                        show_col_types = FALSE) %>%
    dplyr::filter(grouping == "cell_type", cell_type != "Vmat/VAChT")
  wc <- .ngd_wide(cx, "cell_type")
  sc <- soma_by_type(rownames(wc), .cx_members)
  okc <- !is.na(sc[1, ])
  arms$CX <- list(w = wc[okc, , drop = FALSE],
                  y = data.frame(density = sc[1, okc], count = sc[2, okc], np_density = sc[3, okc]),
                  label = "central complex (soma)")

  pn <- readr::read_csv("data/single_cell/pn_type_np_expression_by_gene.csv",
                        show_col_types = FALSE)
  wp <- .ngd_wide(pn, "cell_type")
  sp <- soma_by_type(rownames(wp),
                     function(t) fafb.meta$cell_type[fafb.meta$cell_type == t |
                                                       grepl(paste0("^", t, "_"), fafb.meta$cell_type)])
  okp <- !is.na(sp[1, ])
  arms$PN <- list(w = wp[okp, , drop = FALSE],
                  y = data.frame(density = sp[1, okp], count = sp[2, okp], np_density = sp[3, okp]),
                  label = "projection neuron (soma)")

  # ---- optic lobe (Kurmangaliyev atlas; ASB, 2026-08-28) -------------------------------------
  # Atlas `type` is already FAFB nomenclature, so it joins on `cell_type`. Soma measure (optic
  # somata are in-volume). Table from python/single_cell/optic_type_np_expression.py (raw counts); if absent
  # the arm is skipped with a warning. Names resolve through .optic_members() above.
  optic_path <- "data/single_cell/optic_type_np_expression_by_gene.csv"
  if (!file.exists(optic_path)) {
    warning("np_gene_dcv_correlation: ", optic_path, " ABSENT -- the OPTIC arm is SKIPPED. ",
            "Build it with python3 python/single_cell/optic_type_np_expression.py.")
  } else {
    optic <- readr::read_csv(optic_path, show_col_types = FALSE)
    wo <- .ngd_wide(optic, "cell_type")
    so <- soma_by_type(rownames(wo), .optic_members)
    oko <- !is.na(so[1, ])
    message("  OPTIC arm: ", sum(oko), " of ", nrow(wo), " atlas types have a FAFB soma measure")
    if (any(oko))
      arms$OPTIC <- list(w = wo[oko, , drop = FALSE],
                         y = data.frame(density = so[1, oko], count = so[2, oko], np_density = so[3, oko]),
                         label = "optic lobe (soma)")
  }

  # ---- mushroom body (Aso et al. 2019 bulk RNA-seq) ------------------------------------------
  # One Aso type can name several connectome types (KC-a/b -> KCab, KCab-p);
  # `mb_aso2019_type_map.csv` (written by the panel builder) gives that expansion, and the EM
  # measure pools the members.
  mb_expr <- "data/single_cell/mb_aso2019_np_per_gene.csv"
  mb_map  <- "data/derived/single_cell/mb_aso2019_type_map.csv"
  if (!all(file.exists(mb_expr, mb_map))) {
    warning("np_gene_dcv_correlation: MB arm SKIPPED -- missing ",
            paste(c(mb_expr, mb_map)[!file.exists(c(mb_expr, mb_map))], collapse = ", "))
  } else {
    mb <- readr::read_csv(mb_expr, show_col_types = FALSE) %>%
      dplyr::rename(cell_type = aso_type, mean_expr = expr_mean)
    map <- readr::read_csv(mb_map, show_col_types = FALSE)
    wm <- .ngd_wide(mb, "cell_type")
    sm <- soma_by_type(rownames(wm),
                       function(t) map$connectome_cell_type[map$aso_type == t])
    okm <- !is.na(sm[1, ])
    message("  MB arm: ", sum(okm), " of ", nrow(wm), " Aso types have a FAFB soma measure")
    if (any(okm))
      arms$MB <- list(w = wm[okm, , drop = FALSE],
                      y = data.frame(density = sm[1, okm], count = sm[2, okm], np_density = sm[3, okm]),
                      label = "mushroom body (soma, bulk RNA-seq)")
  }

  # ---- neurosecretory cells (Allen et al. 2026 central brain; ASB, 2026-11-09) -----------------
  # Four NSC classes selected per cell by marker level in python/single_cell/np_expression_vs_atlas.py (arm_pi);
  # the atlas labels ARE the connectome cell types (m_NSC_DILP, m_NSC_DMS, l_NSC_ITP, m_NSC_DH44), so
  # the soma measure joins on `cell_type`. Expression = the arm's pseudobulk cp10k from the fold table.
  # Four types sit below the five-point floor, so the arm is drawn but never correlated (loop below).
  pi_fold <- readr::read_csv("data/single_cell/np_celltype_expr_fold.csv", show_col_types = FALSE) %>%
    dplyr::filter(arm == "PI")
  if (!nrow(pi_fold)) {
    warning("np_gene_dcv_correlation: no PI rows in np_celltype_expr_fold.csv -- the PI arm is ",
            "SKIPPED. Run python3 python/single_cell/np_expression_vs_atlas.py --arms PI.", call. = FALSE)
  } else {
    wpi <- .ngd_wide(pi_fold, "cell_type", val_col = "pseudobulk_type")
    spi <- soma_by_type(rownames(wpi))
    okpi <- !is.na(spi[1, ])
    message("  PI arm: ", sum(okpi), " of ", nrow(wpi), " NSC classes have a FAFB soma measure")
    if (any(okpi))
      arms$PI <- list(w = wpi[okpi, , drop = FALSE],
                      y = data.frame(density = spi[1, okpi], count = spi[2, okpi], np_density = spi[3, okpi]),
                      label = "neurosecretory cells (soma)")
  }

  # DCV-rich restriction (ASB, 2026-08-19): repeat each arm on DCV-rich types only (type median
  # above the threshold read from the RDS). ORN uses the axonal threshold, the rest the soma one.
  th_soma <- tryCatch(readRDS("data/thresholds/peptidergic_threshold.rds"), error = function(e) { warning("np_gene_dcv_correlation.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  th_axon <- tryCatch(readRDS("data/thresholds/cell_dcv_threshold.rds"),   error = function(e) { warning("np_gene_dcv_correlation.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(th_soma) || is.null(th_axon))
    warning("np_gene_dcv_correlation: a threshold RDS is ABSENT, so the DCV-rich arms are ",
            "SKIPPED (not silently computed on all types).", call. = FALSE)
  rich_of <- function(nm, a) {
    if (nm == "ORN") { if (is.null(th_axon)) return(NULL); a$y$density >= th_axon$threshold }
    else             { if (is.null(th_soma)) return(NULL); a$y$np_density >= dcv_rich_cut("fafb", th_soma)$cut }
  }
  for (nm in names(arms)) {
    ri <- rich_of(nm, arms[[nm]])
    if (is.null(ri)) next
    ri[is.na(ri)] <- FALSE
    # Always reported, so a too-small restriction reads as a coverage limit, not a missing arm.
    message(sprintf("  %-4s DCV-rich types: %d of %d", nm, sum(ri), length(ri)))
    if (sum(ri) >= 5)
      arms[[paste0(nm, "_rich")]] <- list(w = arms[[nm]]$w[ri, , drop = FALSE],
                                          y = arms[[nm]]$y[ri, , drop = FALSE],
                                          label = paste0(arms[[nm]]$label, ", DCV-rich only"))
    else
      warning(sprintf(paste("np_gene_dcv_correlation: the %s arm has only %d DCV-rich cell",
                            "types of %d, below the five-point floor, so the DCV-rich",
                            "restriction is NOT computed for it. This is a coverage limit of",
                            "the atlas overlap, not evidence that the restricted correlation",
                            "is absent."), nm, sum(ri), length(ri)), call. = FALSE)
  }

  rows <- list(); nulls <- list()
  for (nm in names(arms)) {
    a <- arms[[nm]]
    if (nrow(a$w) < 5) {
      warning("np_gene_dcv_correlation: arm ", nm, " has only ", nrow(a$w),
              " types after the join -- SKIPPED rather than correlated, a rho on fewer than ",
              "five points is not a measurement.")
      next
    }
    for (mt in c("density", "count")) {
      r <- .ngd_arm(a$w, as.numeric(a$y[[mt]]), B = B)
      rows[[paste(nm, mt)]] <- tibble::tibble(
        arm = nm, arm_label = a$label, metric = mt, n_types = nrow(a$w),
        gene = names(r$rho), rho = unname(r$rho), fwer_threshold = r$thresh)
      nulls[[paste(nm, mt)]] <- tibble::tibble(arm = nm, metric = mt, null_max = r$null_max)
      message(sprintf("  %-4s %-8s n=%2d genes=%3d  max|rho| %.2f  5%% family-wise threshold %.2f  -> %d gene(s) clear it",
                      nm, mt, nrow(a$w), ncol(a$w), max(abs(r$rho), na.rm = TRUE), r$thresh,
                      sum(abs(r$rho) > r$thresh, na.rm = TRUE)))
    }
  }
  # Per-type matrix, long: one row per (arm, cell type, gene) plus the type's DCV measures.
  # Built from the same `arms` object as the correlations, so panel and statistic agree.
  tmat <- dplyr::bind_rows(lapply(names(arms), function(nm) {
    a <- arms[[nm]]
    if (is.null(a) || !nrow(a$w)) return(NULL)
    w <- as.data.frame(a$w)
    w$cell_type <- rownames(a$w)
    long <- tidyr::pivot_longer(w, -cell_type, names_to = "gene", values_to = "expr")
    long$arm <- nm
    long$arm_label <- a$label
    long$dcv_count   <- as.numeric(a$y$count)[match(long$cell_type, rownames(a$w))]
    long$dcv_density <- as.numeric(a$y$density)[match(long$cell_type, rownames(a$w))]
    # soma NP-DCV density, the DCV-rich call's metric (NA for the axonal ORN arm, which uses the per-um cell-DCV cut)
    long$dcv_np_density <- if ("np_density" %in% names(a$y)) as.numeric(a$y$np_density)[match(long$cell_type, rownames(a$w))] else NA_real_
    long
  }))
  readr::write_csv(tmat, NGD_TYPES)
  message("  wrote ", NGD_TYPES, " (", dplyr::n_distinct(tmat$cell_type), " cell types x ",
          dplyr::n_distinct(tmat$gene), " genes)")

  out <- dplyr::bind_rows(rows)
  readr::write_csv(out, NGD_OUT)
  readr::write_csv(dplyr::bind_rows(nulls), NGD_NULL)
  message("  wrote ", NGD_OUT, ", ", NGD_NULL)
  invisible(out)
}
