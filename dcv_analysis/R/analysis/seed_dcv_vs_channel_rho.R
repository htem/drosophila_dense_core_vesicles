# Does a channel's rho in Figure 6d / 6f simply follow the DCV density of its own seed neurons?
#
# Tests whether rho with network DCV density in 6d and 6f tracks the DCV density of the afferent / efferent seed groups.
#
# Seeds are rebuilt exactly as the producers build them (R/process/sensory_modality_rank_influence.R, function_region
# grouping; R/process/efferent_class_backward_influence.R efferent_groups()), restricted to neurons in the graph.
# Seed DCV load:
#   afferents  axonal whole-cell DCVs per um^3 of axon (data/banc/banc_888_axonal_dcv_density.csv; somata lie outside
#              the CNS), median over the channel's seeds; and the share of seeds in DCV-rich afferent types
#              (data/derived/connectivity/afferent_wiring_sensory_types_banc.csv, the 6a/6c type call).
#   efferents  somatic DCV density (banc.dcv, banc_soma_dcv_density, as Figure 5), median over seeds; and the share of
#              seeds in DCV-rich cell types (type median > the BANC cut).
# Readout: Spearman over channels / classes of rho_type (and rho_type_spec) against seed load, plus whether the
# internal-vs-external (d) and neurosecretory-vs-motor (f) contrasts survive a rank regression on seed load.
#   source("R/startup/load_light.R"); source("R/analysis/seed_dcv_vs_channel_rho.R"); seed_dcv_vs_channel_rho()
# Writes data/derived/seed_dcv_vs_channel_rho_{sensory,efferent,stats}.csv.

if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
seed_dcv_vs_channel_rho <- function() {
  calc_ids <- as.character(readRDS(pinned_input("data/banc/banc_influence_calculator.rds"))$index_to_id)
  ann <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather") %>% dplyr::mutate(root_id = as.character(.data$root_id))
  .rc <- dcv_rich_cut("banc"); thr <- .rc$cut   # cut on soma NP-DCV density; type_rich reads soma_np

  # ---- sensory channels (as the producer, function_region) ----
  reg <- utils::read.csv("data/reference/sensory_body_region.csv", stringsAsFactors = FALSE) %>% dplyr::rename(body_region = "region")
  lab <- ann %>% dplyr::filter(grepl("sensory", .data$super_class), .data$root_id %in% calc_ids,
                               !is.na(.data$cell_function), .data$cell_function != "") %>%
    dplyr::inner_join(reg, by = "body_part_sensory") %>% dplyr::filter(.data$cell_function != "unknown_sensory") %>%
    dplyr::mutate(modality = paste0(.data$cell_function, " | ", .data$body_region, " | ", ifelse(.data$internal, "internal", "external")))
  ax <- utils::read.csv("data/banc/banc_888_axonal_dcv_density.csv", colClasses = c(id = "character"), stringsAsFactors = FALSE) %>%
    dplyr::select(root_id = "id", ax = "dcv_per_um3_axon")
  aty <- utils::read.csv("data/derived/connectivity/afferent_wiring_sensory_types_banc.csv", stringsAsFactors = FALSE) %>% dplyr::select("cell_type", type_rich = "dcv_rich")
  ss <- utils::read.csv("data/derived/influence/sensory_rank_dcv_region_summary.csv", stringsAsFactors = FALSE) %>% dplyr::filter(!is.na(.data$rho_type))
  sd <- lab %>% dplyr::left_join(ax, by = "root_id") %>% dplyr::left_join(aty, by = "cell_type") %>%
    dplyr::group_by(.data$modality) %>%
    dplyr::summarise(n_seed = dplyr::n(), n_ax = sum(!is.na(.data$ax)), seed_dcv = stats::median(.data$ax, na.rm = TRUE),
                     seed_rich_frac = mean(.data$type_rich %in% TRUE), .groups = "drop") %>%
    dplyr::inner_join(ss %>% dplyr::select("modality", "label", "site", "rho_type", "rho_type_spec", n_seed_summary = "n_seed"), by = "modality")
  stopifnot(nrow(sd) == nrow(ss), all(sd$n_seed == sd$n_seed_summary))

  # ---- efferent classes (as the producer) ----
  e <- new.env(); sys.source("R/process/efferent_class_backward_influence.R", envir = e, toplevel.env = globalenv())
  ef <- e$efferent_groups(ann %>% dplyr::select("root_id", "flow", "super_class", "cell_class", "cell_sub_class"), calc_ids) %>%
    dplyr::filter(.data$in_graph)
  so <- banc.dcv %>% dplyr::transmute(root_id = as.character(.data$root_id), cell_type = .data$cell_type, soma = .data$banc_soma_dcv_density,
                                soma_np = .data[[.rc$col]])
  tmed <- so %>% dplyr::filter(!is.na(.data$cell_type), !is.na(.data$soma_np)) %>% dplyr::group_by(.data$cell_type) %>%
    dplyr::summarise(type_rich = stats::median(.data$soma_np) > thr, .groups = "drop")
  es <- utils::read.csv("data/derived/influence/efferent_rank_dcv_summary.csv", stringsAsFactors = FALSE) %>% dplyr::filter(!is.na(.data$rho_type))
  ed <- ef %>% dplyr::left_join(so, by = "root_id") %>% dplyr::left_join(tmed, by = "cell_type") %>%
    dplyr::group_by(.data$efferent_class) %>%
    dplyr::summarise(n_seed = dplyr::n(), n_soma = sum(!is.na(.data$soma)), seed_dcv = stats::median(.data$soma, na.rm = TRUE),
                     seed_rich_frac = mean(.data$type_rich %in% TRUE), .groups = "drop") %>%
    dplyr::inner_join(es %>% dplyr::select("efferent_class", "label", "family", "rho_type", "rho_type_spec", n_seed_summary = "n_seed"), by = "efferent_class")
  stopifnot(nrow(ed) == nrow(es), all(ed$n_seed == ed$n_seed_summary))

  # ---- tests ----
  sp <- function(x, y) { ok <- is.finite(x) & is.finite(y); ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok)) }
  # does the group contrast survive seed load? rank regression: rank(rho) ~ group + rank(seed load); permutation of group
  contrast <- function(d, g, y, nperm = 10000) {
    d <- d[is.finite(d[[y]]) & is.finite(d$seed_dcv), ]; ry <- rank(d[[y]]); rx <- rank(d$seed_dcv); gg <- d[[g]]
    b <- function(gv) unname(stats::coef(stats::lm(ry ~ gv + rx))[2])
    obs <- b(gg); set.seed(1); null <- replicate(nperm, b(sample(gg)))
    c(coef_group_rank = obs, p_perm = (1 + sum(abs(null) >= abs(obs))) / (nperm + 1), n = nrow(d))
  }
  sd$internal <- sd$site == "internal"
  ed2 <- ed %>% dplyr::filter(.data$family %in% c("neurosecretory", "skeletal motor")) %>% dplyr::mutate(nsc = .data$family == "neurosecretory")
  st <- dplyr::bind_rows(
    data.frame(set = "6d sensory channels", y = "rho_type",      x = "seed axonal DCV density", t(sp(sd$seed_dcv, sd$rho_type))),
    data.frame(set = "6d sensory channels", y = "rho_type_spec", x = "seed axonal DCV density", t(sp(sd$seed_dcv, sd$rho_type_spec))),
    data.frame(set = "6d sensory channels", y = "rho_type",      x = "seed share in DCV-rich types", t(sp(sd$seed_rich_frac, sd$rho_type))),
    data.frame(set = "6d sensory channels (>= 4 seeds)", y = "rho_type", x = "seed axonal DCV density",
               t(sp(sd$seed_dcv[sd$n_seed >= 4], sd$rho_type[sd$n_seed >= 4]))),
    data.frame(set = "6f efferent classes", y = "rho_type",      x = "seed soma DCV density", t(sp(ed$seed_dcv, ed$rho_type))),
    data.frame(set = "6f efferent classes", y = "rho_type_spec", x = "seed soma DCV density", t(sp(ed$seed_dcv, ed$rho_type_spec))),
    data.frame(set = "6f efferent classes", y = "rho_type",      x = "seed share in DCV-rich types", t(sp(ed$seed_rich_frac, ed$rho_type))),
    data.frame(set = "6f efferent classes (>= 4 seeds)", y = "rho_type", x = "seed soma DCV density",
               t(sp(ed$seed_dcv[ed$n_seed >= 4], ed$rho_type[ed$n_seed >= 4]))))
  ct <- dplyr::bind_rows(
    data.frame(set = "6d internal vs external, adjusting seed DCV", y = "rho_type",      t(contrast(sd, "internal", "rho_type"))),
    data.frame(set = "6d internal vs external, adjusting seed DCV", y = "rho_type_spec", t(contrast(sd, "internal", "rho_type_spec"))),
    data.frame(set = "6f NSC vs skeletal motor, adjusting seed DCV", y = "rho_type",      t(contrast(ed2, "nsc", "rho_type"))),
    data.frame(set = "6f NSC vs skeletal motor, adjusting seed DCV", y = "rho_type_spec", t(contrast(ed2, "nsc", "rho_type_spec"))))
  utils::write.csv(sd %>% dplyr::select(-"n_seed_summary"), "data/derived/influence/seed_dcv_vs_channel_rho_sensory.csv", row.names = FALSE)
  utils::write.csv(ed %>% dplyr::select(-"n_seed_summary"), "data/derived/influence/seed_dcv_vs_channel_rho_efferent.csv", row.names = FALSE)
  utils::write.csv(dplyr::bind_rows(st, ct), "data/derived/influence/seed_dcv_vs_channel_rho_stats.csv", row.names = FALSE)
  invisible(list(sd = sd, ed = ed, st = st, ct = ct))
}
