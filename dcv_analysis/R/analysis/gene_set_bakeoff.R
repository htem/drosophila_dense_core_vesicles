#!/usr/bin/env Rscript
########################################################################
#### Which genes actually predict EM-detected vesicle load?           ####
########################################################################
# Which gene sets, or single genes, best predict EM-detected DCV load across cell types
# (ASB, 2026-08-11)? A discovery search: every gene alone plus hand-built sets, Spearman rho with
# bootstrap 95% CIs (n is small, so near-ties are not separable), and candidates that replicate
# across populations (same sign) ranked by the weaker |rho|.
#
# Populations and EM measures:
#   ORN glomeruli  -- axonal DCV per um (somata are outside the volume), and DCV per um cable
#   CX cell types  -- FAFB soma DCV density per type (median), the paper's one metric.
#
#   Rscript R/analysis/gene_set_bakeoff.R
# Output: data/derived/single_cell/gene_set_bakeoff.csv

suppressMessages({ library(dplyr); library(tidyr) })
source("R/startup/load_light.R")

N_BOOT <- 2000
CORE       <- c("amon", "svr", "Cadps")            # the confirmed general peptide panel
CORE_AMN   <- c("amn", "svr", "Cadps")             # sanity check: peptide precursor swap
MACHINERY  <- c("amon", "Phm", "Pal1", "Pal2", "7B2", "svr")
FATE       <- c("dimm", "CrebA")

.boot_rho <- function(x, y, n = N_BOOT) {
  if (length(x) < 5) return(c(NA, NA))
  set.seed(1)
  v <- replicate(n, {
    i <- sample.int(length(x), replace = TRUE)
    if (stats::sd(x[i]) == 0 || stats::sd(y[i]) == 0) NA_real_
    else suppressWarnings(stats::cor(x[i], y[i], method = "spearman"))
  })
  stats::quantile(v, c(0.025, 0.975), na.rm = TRUE)
}

#' Score every candidate on one population and return a long table.
.bakeoff <- function(expr, em, pop, measure) {
  # expr: cell_type, gene, value ; em: cell_type, dcv
  d <- dplyr::inner_join(expr, em, by = "cell_type")
  types <- sort(unique(d$cell_type))
  genes <- sort(unique(d$gene))
  wide <- d %>% dplyr::select(cell_type, gene, value) %>%
    tidyr::pivot_wider(names_from = gene, values_from = value) %>%
    dplyr::arrange(cell_type)
  y <- em$dcv[match(wide$cell_type, em$cell_type)]

  score_of <- function(gs) {
    gs <- intersect(gs, names(wide))
    if (!length(gs)) return(NULL)
    rowMeans(as.data.frame(wide[, gs, drop = FALSE]))
  }
  # per type, its own highest-expressed NEUROPEPTIDE gene (machinery/fate excluded)
  np_only <- setdiff(genes, unique(c(MACHINERY, FATE, "Cadps", "amn")))
  top_np <- vapply(seq_len(nrow(wide)), function(i) {
    v <- unlist(wide[i, intersect(np_only, names(wide))]); names(which.max(v)) }, "")
  top_np_val <- vapply(seq_len(nrow(wide)), function(i)
    max(unlist(wide[i, intersect(np_only, names(wide))])), 0)

  cand <- list(
    `core panel (amon+svr+Cadps)`      = score_of(CORE),
    `core, amn swapped for amon`       = score_of(CORE_AMN),
    `core + type's top NP gene`        = { s <- score_of(CORE); if (is.null(s)) NULL else (s + top_np_val) / 2 },
    `type's top NP gene alone`         = top_np_val,
    `full NP census panel`             = score_of(setdiff(genes, c(MACHINERY, FATE))),
    `processing machinery only`        = score_of(MACHINERY),
    `fate genes (dimm, CrebA)`         = score_of(FATE))
  cand <- cand[!vapply(cand, is.null, TRUE)]

  set_rows <- dplyr::bind_rows(lapply(names(cand), function(nm) {
    x <- cand[[nm]]
    if (stats::sd(x) == 0) return(NULL)
    ci <- .boot_rho(x, y)
    data.frame(population = pop, measure = measure, kind = "gene set", candidate = nm,
               rho = suppressWarnings(stats::cor(x, y, method = "spearman")),
               ci_lo = ci[1], ci_hi = ci[2], n_types = length(y))
  }))
  gene_rows <- dplyr::bind_rows(lapply(intersect(genes, names(wide)), function(g) {
    x <- wide[[g]]
    if (sum(x > 0) < 5 || stats::sd(x) == 0) return(NULL)
    ci <- .boot_rho(x, y)
    data.frame(population = pop, measure = measure, kind = "single gene", candidate = g,
               rho = suppressWarnings(stats::cor(x, y, method = "spearman")),
               ci_lo = ci[1], ci_hi = ci[2], n_types = length(y))
  }))
  message(sprintf("  %s: %d types, %d gene sets, %d single genes", pop, length(y),
                  nrow(set_rows), nrow(gene_rows)))
  dplyr::bind_rows(set_rows, gene_rows)
}

# ---- ORN glomeruli x axonal DCV+ coverage ---------------------------------
orn_expr <- readr::read_csv("data/single_cell/orn_np_expression_by_type.csv",
                            show_col_types = FALSE) %>%
  dplyr::transmute(cell_type = glomerulus, gene, value = mean_log_expr)

# Filter on the metric the cell-DCV threshold declares (the median below still uses dcv_per_um_axon).
.GSB_MET <- tryCatch(readRDS("data/thresholds/cell_dcv_threshold.rds")$metric, error = function(e) { warning("gene_set_bakeoff.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
if (is.null(.GSB_MET)) {
  .GSB_MET <- "dcv_per_um_axon"
  warning("data/thresholds/cell_dcv_threshold.rds is unreadable -- falling back FROM the threshold's own ",
          "declared metric TO dcv_per_um_axon. If the threshold was rebuilt on a per-volume ",
          "denominator, this comparison is on the wrong scale.")
}
cov <- readr::read_csv("data/fafb/fafb_783_axonal_dcv_density.csv", show_col_types = FALSE,
                       col_types = readr::cols(id = "c", .default = readr::col_guess())) %>%
  dplyr::filter(grp == "sensory", !is.na(.data[[.GSB_MET]]))
orn_em <- fafb.meta %>%
  dplyr::filter(grepl("^ORN_", cell_type)) %>%
  dplyr::transmute(id = as.character(root_783), cell_type = sub("^ORN_", "", cell_type)) %>%
  dplyr::inner_join(cov %>% dplyr::select(id, dcv_per_um_axon), by = "id") %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(dcv = stats::median(dcv_per_um_axon), .groups = "drop")

# A plain abundance measure for ORN axons, DCV per um of cable (ASB, 2026-08-11), beside the
# axonal one, so the bake-off shows whether the ORN result depends on the measure.
agg <- readr::read_csv("data/fafb/fafb_783_cell_dcv_outside_soma.csv.gz", show_col_types = FALSE,
                       col_types = readr::cols(root_id = "c", .default = readr::col_guess()))
orn_em_density <- fafb.meta %>%
  dplyr::filter(grepl("^ORN_", cell_type), is.finite(cable_length), cable_length > 0) %>%
  dplyr::transmute(id = as.character(root_783), cell_type = sub("^ORN_", "", cell_type),
                   cable = cable_length) %>%
  dplyr::inner_join(agg %>% dplyr::transmute(id = root_id, n_total), by = "id") %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(dcv = stats::median(n_total / cable), .groups = "drop")

# ---- Allen CX type-II types x soma DCV density ----------------------------
cx_expr <- readr::read_csv("data/single_cell/allen_cx_typeII_np_expression.csv",
                           show_col_types = FALSE) %>%
  dplyr::filter(grouping == "cell_type", cell_type != "Vmat/VAChT") %>%
  dplyr::transmute(cell_type, gene, value = mean_expr)
.members <- function(l) trimws(strsplit(trimws(gsub("[*]$", "", l)), ",")[[1]])
cx_em <- dplyr::bind_rows(lapply(unique(cx_expr$cell_type), function(k) {
  v <- fafb.meta$soma_dcv_density[fafb.meta$cell_type %in% .members(k)]
  v <- v[is.finite(v) & v > 0]
  if (!length(v)) NULL else data.frame(cell_type = k, dcv = stats::median(v))
}))

out <- dplyr::bind_rows(
  .bakeoff(orn_expr, orn_em,         "ORN glomeruli", "axonal DCV per um (SWC)"),
  .bakeoff(orn_expr, orn_em_density, "ORN glomeruli (per um)", "DCV per um cable"),
  .bakeoff(cx_expr,  cx_em,          "CX cell types", "somatic DCV count"))
dir.create("data/single_cell", showWarnings = FALSE, recursive = TRUE)
readr::write_csv(out, "data/derived/single_cell/gene_set_bakeoff.csv")
message("wrote data/derived/single_cell/gene_set_bakeoff.csv (", nrow(out), " rows)")

# what replicates: candidates present in BOTH populations, ranked by the WEAKER |rho|
rep <- out %>% dplyr::select(population, candidate, rho) %>%
  tidyr::pivot_wider(names_from = population, values_from = rho) %>%
  dplyr::filter(!is.na(`ORN glomeruli`), !is.na(`CX cell types`)) %>%
  dplyr::mutate(same_sign = sign(`ORN glomeruli`) == sign(`CX cell types`),
                weaker = pmin(abs(`ORN glomeruli`), abs(`CX cell types`))) %>%
  dplyr::filter(same_sign) %>% dplyr::arrange(dplyr::desc(weaker))
message("\nREPLICATING across both populations (same sign), strongest first:")
print(utils::head(as.data.frame(rep), 12))
