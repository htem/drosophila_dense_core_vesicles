#!/usr/bin/env Rscript
########################################################################
#### Figure S6 robustness: does the negative depend on normalization? ####
########################################################################
# ASB, 2026-11-04: "Should expression in figure S6 be normalised against a house keeping gene?"
#
# S6 (np_gene_dcv_correlation_combined) ranks each gene's pooled type-mean cp10k against DCV density
# per atlas, against the family-wise 95% chance level of 2,000 shuffles over the displayed genes
# (.ngd_arm). This repeats EXACTLY that test -- same types, genes, y, seed and function -- on the matrix
# re-expressed four ways. It changes no figure, number or Methods text.
#
#   cp10k        the published statistic (every S6 arm's chance level, strongest |rho| and per-gene rho must
#                reproduce the panel's sidecar; the script stops if an arm is missing or differs, and prints
#                the coverage)
#   hk           cp10k / G, G = geometric mean over Act5C, Gapdh1, alphaTub84B, RpL32, RpS17 of
#                (type mean + 1), the +1 in the atlas's own unit (cp10k; TPM in MB) on each type mean.
#                No pseudocount on the numerator, so a type with zero reads of a gene stays tied at zero.
#   hk_numpc     (cp10k + 1) / G, the form a log-fold fill would use. Zero-read types then rank by 1/G:
#                a sensitivity arm, and a warning about what pseudocounts do to Spearman on sparse genes.
#   rpl32        cp10k / (RpL32 + 1), the single classic reference gene.
#   lib_ex       library size recomputed without the neuropeptide and machinery genes. For a pooled
#                estimator this is exact from the pooled table: cp10k * ALL / (ALL - sum(excluded)), one
#                factor per type, so per-cell counts add nothing. ALL is the measured pooled sum.
#
# Also written: how the housekeeping genes themselves vary with DCV density, FAFB soma volume and
# median library size across types, which is the argument against dividing by them.
#
# Extra arms not on S6, from committed tables of R/analysis/gene_dcv_rho_three_datasets.R: `CORD`
# (Cachero x BANC hemilineages; the one place genes clear chance) and `OPTIC_V11A` (Kurmangaliyev V1.1a).
#
#   Rscript R/analysis/expression_normalization_check.R --extract-cx   (reads GSE296540_typeII.rds into the inputs)
#   Rscript R/analysis/expression_normalization_check.R
# Reads:  data/derived/single_cell/expression_normalization_inputs.csv (python/dcv_appearance/expression_normalization_inputs.py, and --extract-cx)
# Writes: data/derived/single_cell/expression_normalization_check.csv, data/derived/single_cell/expression_normalization_housekeeping.csv
suppressMessages({ library(dplyr); library(tidyr); library(readr) })

INPUTS <- "data/derived/single_cell/expression_normalization_inputs.csv"
OUT    <- "data/derived/single_cell/expression_normalization_check.csv"
OUT_HK <- "data/derived/single_cell/expression_normalization_housekeeping.csv"
HK     <- c("Act5C", "Gapdh1", "alphaTub84B", "RpL32", "RpS17")
CONTROL <- c("amon", "Pal2", "sNPF")
SIDECAR <- "figures/figure_1/links/np_gene_dcv_correlation_combined_stats.txt"

# ---- CX: the one atlas held as an R object ---------------------------------------------------
if ("--extract-cx" %in% commandArgs(TRUE)) {
  suppressMessages({ library(Seurat); library(Matrix) })
  source("R/startup/gcs_functions.R")
  obj <- readRDS(dcv_single_cell_file("allen_et_al_2026", "GSE296540_typeII.rds"))
  md  <- obj@meta.data
  dat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
  rm(obj); invisible(gc())
  absent <- setdiff(c(HK, CONTROL), rownames(dat))
  if (length(absent)) warning("CX: not in the atlas, so absent from the inputs: ",
                              paste(absent, collapse = ", "), call. = FALSE)
  # The masks and pooling of arm_cx() in python/single_cell/np_expression_vs_atlas.py.
  ct  <- as.character(md$cell_type); ct[is.na(ct)] <- ""
  ok  <- !startsWith(ct, "unknown_") & ct != "" & ct != "Vmat/VAChT" & ct != "nan"
  umi <- md$nCount_RNA
  dat@x <- expm1(dat@x)      # log1p cp10k -> cp10k
  all_cell <- Matrix::colSums(dat)
  message(sprintf("CX: per-cell cp10k sum over all genes: median %.1f", median(all_cell)))
  genes <- intersect(c(HK, CONTROL), rownames(dat))
  g <- as.matrix(Matrix::t(dat[genes, , drop = FALSE]))
  rows <- lapply(sort(unique(ct[ok])), function(t) {
    m <- ct == t
    tibble::tibble(arm = "CX", cell_type = t, gene = c("__ALL__", genes),
                   pb_cp10k = c(sum(all_cell[m] * umi[m]) / sum(umi[m]),
                                colSums(g[m, , drop = FALSE] * umi[m]) / sum(umi[m])),
                   n_cells = sum(m), median_lib = stats::median(umi[m]))
  })
  new <- dplyr::bind_rows(rows)
  old <- if (file.exists(INPUTS)) readr::read_csv(INPUTS, show_col_types = FALSE) else NULL
  if (!is.null(old)) old <- dplyr::filter(old, arm != "CX")
  dplyr::bind_rows(old, new) %>% dplyr::arrange(arm, cell_type, gene) %>%
    readr::write_csv(INPUTS)
  message("wrote ", INPUTS, ": CX ", nrow(new), " rows")
  quit(save = "no")
}

source("R/startup/load_light.R")
source("R/figures/panels_np_gene_dcv_correlation.R")   # ngd_load(), .ngd_arm(), .cx_members(), .optic_members()

inp <- readr::read_csv(INPUTS, show_col_types = FALSE)
tm  <- ngd_load()
ARMS <- c("ORN", "CX", "PN", "OPTIC", "MB")

# ---- FAFB soma volume per atlas type: the same type -> connectome mapping as the arm's own y --------
.mb_map <- readr::read_csv("data/derived/single_cell/mb_aso2019_type_map.csv", show_col_types = FALSE)
.members <- function(arm, t) switch(arm,
  CX = .cx_members(t),
  PN = fafb.meta$cell_type[fafb.meta$cell_type == t | startsWith(fafb.meta$cell_type, paste0(t, "_"))],
  OPTIC = .optic_members(t),
  MB = .mb_map$connectome_cell_type[.mb_map$aso_type == t],
  character(0))                      # ORN: somata are outside the volume, so no size is measured
if (!"soma_volume_um3" %in% names(fafb.meta)) stop("fafb.meta has no soma_volume_um3")
.soma_vol <- function(arm, t) {
  v <- suppressWarnings(as.numeric(fafb.meta$soma_volume_um3[fafb.meta$cell_type %in% .members(arm, t)]))
  v <- v[is.finite(v) & v > 0]
  if (length(v)) stats::median(v) else NA_real_
}

# ---- one arm: all normalizations through .ngd_arm ----------------------------------------------
one_arm <- function(arm, m, y, hk_mat, all_t, excl_t, compare_to = NULL) {
  G <- exp(rowMeans(log(hk_mat + 1)))
  norm <- list(cp10k = m, hk = m / G, hk_numpc = (m + 1) / G)
  if ("RpL32" %in% colnames(hk_mat)) norm$rpl32 <- m / (hk_mat[, "RpL32"] + 1)
  if (!is.null(all_t)) norm$lib_ex <- m * (all_t / (all_t - excl_t))
  base <- NULL
  out <- list()
  for (nm in names(norm)) {
    r <- .ngd_arm(norm[[nm]], y, B = 2000)
    if (nm == "cp10k") base <- r
    ok <- is.finite(r$rho) & is.finite(base$rho)
    top <- max(abs(r$rho), na.rm = TRUE)
    cl <- which(abs(r$rho) > r$thresh)
    cl <- cl[order(-abs(r$rho[cl]))]
    out[[nm]] <- tibble::tibble(
      arm = arm, normalization = nm, n_types = nrow(m), n_genes_tested = sum(is.finite(r$rho)),
      max_abs_rho = round(top, 3), top_gene = names(r$rho)[which.max(abs(r$rho))],
      chance_fw95 = round(r$thresh, 3),
      fw_p_top = round(mean(r$null_max >= top), 4),
      n_above_chance = length(cl),
      genes_above_chance = paste(sprintf("%s %+.2f", names(r$rho)[cl], r$rho[cl]), collapse = "; "),
      rank_rho_vs_cp10k = round(stats::cor(r$rho[ok], base$rho[ok], method = "spearman"), 3),
      median_abs_delta_rho = round(stats::median(abs(r$rho[ok] - base$rho[ok])), 3),
      max_abs_delta_rho = round(max(abs(r$rho[ok] - base$rho[ok])), 3))
  }
  dplyr::bind_rows(out)
}

hk_block <- function(arm, hk_mat, y, soma, lib, excl_frac) {
  G <- exp(rowMeans(log(hk_mat + 1)))
  v <- c(as.list(as.data.frame(hk_mat)), list(hk_geomean = G))
  if (!is.null(excl_frac)) v$excluded_gene_share <- excl_frac
  .sp <- function(a, b) {
    ok <- is.finite(a) & is.finite(b)
    if (sum(ok) < 5 || stats::sd(a[ok]) == 0 || stats::sd(b[ok]) == 0) return(c(NA_real_, NA_real_, sum(ok)))
    t <- suppressWarnings(stats::cor.test(a[ok], b[ok], method = "spearman", exact = FALSE))
    c(unname(t$estimate), t$p.value, sum(ok))
  }
  dplyr::bind_rows(lapply(names(v), function(n) {
    x <- as.numeric(v[[n]])
    d <- .sp(x, y); s <- .sp(x, soma); l <- .sp(x, lib)
    tibble::tibble(arm = arm, measure = n, n_types = length(x),
                   median_value = signif(stats::median(x), 4),
                   fold_q90_q10 = round(stats::quantile(x, .9) / max(stats::quantile(x, .1), 1e-9), 2),
                   rho_dcv_density = round(d[1], 3), p_dcv_density = signif(d[2], 2),
                   rho_soma_volume = round(s[1], 3), p_soma_volume = signif(s[2], 2),
                   n_soma_volume = s[3],
                   rho_median_library = round(l[1], 3), p_median_library = signif(l[2], 2))
  }))
}

res <- list(); hkres <- list(); ctrl <- list(); gene_rho <- list()
for (a in ARMS) {
  z <- tm %>% dplyr::filter(arm == a)
  w <- z %>% dplyr::select(cell_type, gene, mean_norm_type) %>%
    tidyr::pivot_wider(names_from = gene, values_from = mean_norm_type)
  m <- as.matrix(w[, -1]); rownames(m) <- w$cell_type
  yt <- z %>% dplyr::distinct(cell_type, dcv_density)
  y <- yt$dcv_density[match(rownames(m), yt$cell_type)]
  ia <- inp %>% dplyr::filter(arm == a)
  if (!nrow(ia)) stop(a, ": NO housekeeping inputs, so this arm cannot be checked")
  miss <- setdiff(rownames(m), ia$cell_type)
  if (length(miss)) stop(a, ": types with no input row: ", paste(miss, collapse = ", "))
  val <- function(g) ia$pb_cp10k[ia$gene == g][match(rownames(m), ia$cell_type[ia$gene == g])]
  hk_mat <- sapply(intersect(HK, ia$gene), val); rownames(hk_mat) <- rownames(m)
  if (ncol(hk_mat) < length(HK)) warning(a, ": housekeeping panel is short: ",
    paste(setdiff(HK, colnames(hk_mat)), collapse = ", "), call. = FALSE)
  # the control genes must match S6's own values, or the masks or estimator differ
  for (g in intersect(CONTROL, intersect(ia$gene, colnames(m)))) {
    ctrl[[paste(a, g)]] <- tibble::tibble(arm = a, gene = g,
      max_rel_diff = max(abs(val(g) - m[, g]) / pmax(abs(m[, g]), 1e-6), na.rm = TRUE))
  }
  excl <- z %>% dplyr::filter(family %in% c("neuropeptide", "machinery")) %>%
    dplyr::group_by(cell_type) %>% dplyr::summarise(s = sum(mean_norm_type, na.rm = TRUE), .groups = "drop")
  excl_t <- excl$s[match(rownames(m), excl$cell_type)]
  all_t <- val("__ALL__")
  res[[a]] <- one_arm(a, m, y, hk_mat, all_t, excl_t)
  gene_rho[[a]] <- suppressWarnings(stats::cor(m, y, method = "spearman"))[, 1]
  soma <- vapply(rownames(m), function(t) .soma_vol(a, t), numeric(1))
  lib <- ia$median_lib[ia$gene == "__ALL__"][match(rownames(m), ia$cell_type[ia$gene == "__ALL__"])]
  hkres[[a]] <- hk_block(a, hk_mat, y, soma, lib, excl_t / all_t)
  if (sum(is.finite(soma)) >= 5)
    message(sprintf("%s: rho(DCV, soma volume) %.2f over %d types", a,
                    suppressWarnings(stats::cor(y, soma, method = "spearman", use = "complete.obs")),
                    sum(is.finite(soma))))
}

# ---- the two arms of the three-dataset table that carry housekeeping genes in committed files ------
ref <- readr::read_csv("data/derived/single_cell/gene_dcv_rho_by_dataset.csv", show_col_types = FALSE)
.cord <- local({
  genes <- ref$gene[ref$dataset == "nerve cord" & ref$gene != "all neuropeptides"]
  ex <- readr::read_csv("data/single_cell/cachero_hemilineage_gene_expression.csv", show_col_types = FALSE)
  d <- readr::read_csv("data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv", show_col_types = FALSE)
  sz <- readr::read_csv("data/derived/dcv_appearance/banc_hemilineage_soma_size.csv", show_col_types = FALSE)
  # The cord's panel table has no housekeeping genes; the genome-wide table has them as a mean of each
  # cell's cp10k rather than pooled. That table's own `gene` spelling is the atlas symbol.
  hk <- readr::read_csv("data/single_cell/cachero_hemilineage_pseudobulk.csv.gz", show_col_types = FALSE) %>%
    dplyr::filter(gene %in% HK) %>% dplyr::select(hemilineage, gene, mean_cp10k) %>%
    tidyr::pivot_wider(names_from = gene, values_from = mean_cp10k)
  wide <- ex %>% dplyr::filter(gene %in% genes) %>% dplyr::distinct(hemilineage, gene, pseudobulk) %>%
    tidyr::pivot_wider(names_from = gene, values_from = pseudobulk) %>%
    dplyr::inner_join(hk, by = "hemilineage") %>%
    dplyr::inner_join(dplyr::select(d, hemilineage, y = banc_med_dcv_density), by = "hemilineage")
  fam <- dplyr::distinct(ref[ref$dataset == "nerve cord", ], gene, family)
  xg <- fam$gene[fam$family %in% c("neuropeptide", "machinery")]
  list(m = as.matrix(wide[, genes]), hk = as.matrix(wide[, HK]), y = wide$y,
       excl = rowSums(as.matrix(wide[, intersect(xg, colnames(wide))]), na.rm = TRUE),
       s = sz$med_soma_volume[match(wide$hemilineage, sz$hemilineage)])
})
res$CORD <- one_arm("CORD", .cord$m, .cord$y, .cord$hk, rep(1e4, nrow(.cord$m)), .cord$excl)
hkres$CORD <- hk_block("CORD", .cord$hk, .cord$y, .cord$s,
                       rep(NA_real_, length(.cord$y)), .cord$excl / 1e4)

.v11 <- local({
  genes <- ref$gene[ref$dataset == "optic lobe" & ref$gene != "all neuropeptides"]
  v <- readr::read_csv("data/derived/optic_lobe/kurmangaliyev_v11a_type_expression.csv", show_col_types = FALSE) %>%
    dplyr::mutate(unit = dplyr::coalesce(dplyr::na_if(trimws(Matsliah_type), ""),
                                         dplyr::na_if(trimws(Schlegel_type), ""),
                                         dplyr::na_if(trimws(Nern_type), ""), type2)) %>%
    dplyr::filter(!grepl(",", unit)) %>% dplyr::group_by(unit, gene) %>%
    dplyr::summarise(v = sum(expr_sum_time, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = gene, values_from = v)
  ot <- fafb.meta %>%
    dplyr::filter(super_class %in% c("optic_lobe_intrinsic", "visual_projection"),
                  !is.na(cell_type), cell_type != "", !is.na(soma_dcv_count)) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(n = dplyr::n(), y = stats::median(soma_dcv_density),
                     s = stats::median(as.numeric(soma_volume_um3), na.rm = TRUE), .groups = "drop") %>%
    dplyr::filter(n >= 5)
  w <- dplyr::inner_join(v, ot, by = c(unit = "cell_type"))
  genes <- genes[vapply(genes, function(g) g %in% names(w) && all(is.finite(w[[g]])) && stats::sd(w[[g]]) > 0, TRUE)]
  list(m = as.matrix(w[, genes]), hk = as.matrix(w[, HK]), y = w$y, s = w$s)
})
res$OPTIC_V11A <- one_arm("OPTIC_V11A", .v11$m, .v11$y, .v11$hk, NULL, NULL)
hkres$OPTIC_V11A <- hk_block("OPTIC_V11A", .v11$hk, .v11$y, .v11$s, rep(NA_real_, length(.v11$y)), NULL)

check <- dplyr::bind_rows(res)
hkt <- dplyr::bind_rows(hkres)
ctrl <- dplyr::bind_rows(ctrl)
print(as.data.frame(ctrl))
if (nrow(ctrl) && any(ctrl$max_rel_diff > 0.01))
  warning("a control gene differs from the S6 fold table by > 1%: the masks or estimator are NOT S6's. ",
          "See the table above.", call. = FALSE)

# The cp10k row of each S6 arm must reproduce the panel's own sidecar, or this is not S6's test. An arm
# the sidecar or this script lacks is an error: it cannot then be claimed as reproduced.
side <- readLines(SIDECAR)
side_tab <- grep("^[|][^:-]", side, value = TRUE)[-1]
side_tab <- do.call(rbind, strsplit(sub("^[|]", "", side_tab), "[|]"))
coverage <- dplyr::bind_rows(lapply(ARMS, function(a) {
  l <- grep(sprintf("^  %s +n = ", a), side, value = TRUE)
  if (length(l) != 1) stop(a, ": ", length(l), " summary lines in ", SIDECAR, ", expected 1")
  b <- check[check$arm == a & check$normalization == "cp10k", ]
  if (nrow(b) != 1) stop(a, ": no cp10k result, so this arm is not checked")
  ch <- as.numeric(sub(".*chance ([0-9.]+);.*", "\\1", l))
  top <- as.numeric(sub(".*strongest [|]rho[|] ([0-9.]+);.*", "\\1", l))
  if (abs(ch - b$chance_fw95) > 0.006)
    stop(a, ": cp10k chance ", b$chance_fw95, " does not reproduce the sidecar's ", ch)
  if (abs(top - b$max_abs_rho) > 0.006)
    stop(a, ": cp10k strongest |rho| ", b$max_abs_rho, " does not reproduce the sidecar's ", top)
  st <- side_tab[trimws(side_tab[, 1]) == a, , drop = FALSE]
  sr <- stats::setNames(as.numeric(st[, 3]), trimws(st[, 2]))
  shared <- intersect(names(sr), names(gene_rho[[a]]))
  if (!length(shared)) stop(a, ": no gene shared with the sidecar table")
  d <- max(abs(sr[shared] - gene_rho[[a]][shared]), na.rm = TRUE)
  if (d > 0.001) stop(a, ": per-gene rho differs from the sidecar by up to ", signif(d, 2))
  tibble::tibble(arm = a, n_types = b$n_types, chance_sidecar = ch, chance_here = b$chance_fw95,
                 top_sidecar = top, top_here = b$max_abs_rho, n_genes_compared = length(shared),
                 max_abs_gene_rho_diff = signif(d, 2))
}))
message("cp10k reproduces the sidecar in ", nrow(coverage), " of ", length(ARMS), " S6 arms:")
print(as.data.frame(coverage))
for (nm in c("CORD", "OPTIC_V11A")) {
  ds <- c(CORD = "nerve cord", OPTIC_V11A = "optic lobe")[[nm]]
  message(sprintf("%s: cp10k chance %.3f against the three-dataset table's %.3f (its gene set includes no collapsed sum)",
                  nm, check$chance_fw95[check$arm == nm & check$normalization == "cp10k"],
                  ref$fw_bar[ref$dataset == ds & ref$gene != "all neuropeptides"][1]))
}

readr::write_csv(check, OUT)
readr::write_csv(hkt, OUT_HK)
message("wrote ", OUT, " (", nrow(check), " rows) and ", OUT_HK, " (", nrow(hkt), " rows)")
print(as.data.frame(check), right = FALSE)
print(as.data.frame(hkt), right = FALSE)
