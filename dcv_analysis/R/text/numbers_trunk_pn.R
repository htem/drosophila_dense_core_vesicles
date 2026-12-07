# --- Figure 3 row 2: NP-DCVs on the PRIMARY NEURITE -----------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row). Computed from the tables, not the sidecars.
# Primary neurite = main path from the soma edge to the first branch point beyond the soma zone whose side subtree holds
# >= X_pn = 0.03 of total cable (python/presynapse/neurite_trunk.py; data/derived/neurite_trunk/pn_x_choice.csv). Cohort: primary neurite
# >= 30 um with >= 30 NP-DCVs, soma root. NP-DCVs only. Static EM: positions, never motion.
# Inputs (data/derived/neurite_trunk/): trunk_waves_pn_{fafb,banc}.csv (R/analysis/neurite_trunk_waves.R), pn_groups_stability_
# {fafb,banc}.csv (R/analysis/primary_neurite_groups.R), pn_packet_stats.csv (R/analysis/primary_neurite_stats.R), ipc_packets_summary.csv
# (R/analysis/neurite_trunk_ipc_packets.R), pn_x_choice.csv, trunk_xscan_summary_pn_banc.csv.
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  D <- "data/derived/neurite_trunk"
  need <- file.path(D, c("trunk_waves_pn_fafb.csv", "trunk_waves_pn_banc.csv", "pn_groups_stability_fafb.csv",
                         "pn_groups_stability_banc.csv", "pn_packet_stats.csv", "ipc_packets_summary.csv", "pn_x_choice.csv",
                         "trunk_xscan_summary_pn_banc.csv"))
  if (!all(file.exists(need))) {
    warning("numbers_trunk_pn: input ABSENT (", paste(need[!file.exists(need)], collapse = ", "), ") -- primary-neurite rows SKIPPED", call. = FALSE)
    return(invisible(NULL))
  }
  big <- function(v) format(v, big.mark = ",", trim = TRUE)
  pct <- function(x) paste0(trimws(formatC(signif(100 * x, 2), format = "fg", digits = 2)), "%")
  f2 <- function(x) gsub("-", "\u2212", trimws(formatC(signif(as.numeric(x), 2), format = "fg", digits = 2)))
  pv <- function(p) { p <- as.numeric(p); if (p < 0.001) gsub("-", "\u2212", formatC(p, format = "e", digits = 0)) else formatC(signif(p, 1), format = "fg", digits = 1) }
  W <- list(fafb = utils::read.csv(file.path(D, "trunk_waves_pn_fafb.csv"), colClasses = c(id = "character")),
            banc = utils::read.csv(file.path(D, "trunk_waves_pn_banc.csv"), colClasses = c(id = "character")))
  G <- lapply(c(fafb = "fafb", banc = "banc"), function(ds) utils::read.csv(file.path(D, sprintf("pn_groups_stability_%s.csv", ds)), stringsAsFactors = FALSE))
  S <- utils::read.csv(file.path(D, "pn_packet_stats.csv"), stringsAsFactors = FALSE)
  I <- utils::read.csv(file.path(D, "ipc_packets_summary.csv"), stringsAsFactors = FALSE)
  X <- utils::read.csv(file.path(D, "pn_x_choice.csv"), stringsAsFactors = FALSE)
  s_ <- function(item, sec = NULL) { k <- S$item == item & (is.null(sec) | S$section %in% sec); v <- S$value[k]
    if (length(v) != 1) stop("numbers_trunk_pn: pn_packet_stats item ", item, " found ", length(v), " times"); v }
  src <- "data/derived/neurite_trunk (R/analysis/neurite_trunk_waves.R, primary_neurite_groups.R, primary_neurite_stats.R)."

  # ---- definition and cohort
  put("primary_neurite_end_rule_share", X$X_pn[1], "Share of a neuron's total skeleton cable that defines the end of the primary neurite: the first branch point beyond the soma zone whose side subtree holds at least this share; chosen on FAFB as the value that best matched the annotated primary-neurite end of the skeletons. Methods.")
  for (ds in c("fafb", "banc")) {
    w <- W[[ds]]; up <- toupper(ds)
    put(sprintf("f3pn_neurons_%s", ds), big(nrow(w)), sprintf("%s neurons in the primary-neurite cohort: primary neurite at least 30 um long, at least 30 whole-cell NP-DCVs, skeleton rooted at the soma. Methods.", up))
    put(sprintf("f3pn_types_%s", ds), big(length(unique(w$cell_type[!is.na(w$cell_type) & w$cell_type != ""]))), sprintf("%s cell types in that cohort. %s", up, src))
    put(sprintf("f3pn_length_median_%s", ds), f2(stats::median(w$L)), sprintf("%s median primary-neurite length (um). %s", up, src))
    q <- stats::p.adjust(w$p_clump, "BH")
    put(sprintf("f3pn_clumped_%s", ds), pct(mean(q < 0.05)), sprintf("%s neurons whose primary-neurite NP-DCVs are clumped beyond uniform placement (pairs within 0.5 um, BH q < 0.05). %s Results.", up, src))
    put(sprintf("f3pn_packet_share_%s", ds), pct(stats::median(w$share_in_packets)), sprintf("%s median share of primary-neurite NP-DCVs in packets (KDE SD 0.5 um, peak >= 3x neurite mean, >= 5 NP-DCVs). %s Results.", up, src))
    put(sprintf("f3pn_packet_extent_%s", ds), f2(stats::median(w$packet_extent_median_um, na.rm = TRUE)), sprintf("%s median packet extent (um). %s", up, src))
    put(sprintf("f3pn_regular_%s", ds), pct(mean(w$p_cv2 < 0.05, na.rm = TRUE)), sprintf("%s neurons (of %s with >= 3 local-trend packets) whose successive packet spacings are more regular than a hard-core uniform null (CV2, p < 0.05; 5%% by chance). %s Results.", up, big(sum(is.finite(w$p_cv2))), src))
    put(sprintf("f3pn_periodic_%s", ds), pct(mean(w$p_periodic_pptrend < 0.05, na.rm = TRUE)), sprintf("%s neurons with periodicity (wavelength < 12 um) beyond packets and the 25-um trend (p < 0.05; 5%% by chance). %s Results.", up, src))
  }
  # ---- transit load
  for (ds in c("fafb", "banc")) { up <- toupper(ds)
    put(sprintf("f3pn_turnover_median_%s", ds), f2(s_(sprintf("%s_median_turnover", ds))), sprintf("%s median over neurons of primary-neurite NP-DCV density / arbour NP-DCV density (relative transit load; a static count is flux x residence time). pn_packet_stats.csv. Results.", up))
    put(sprintf("f3pn_rho_pn_arbor_%s", ds), f2(s_(sprintf("%s_rho_types_pn_arbor", ds))), sprintf("%s Spearman across cell types (>= 3 neurons) of primary-neurite vs arbour NP-DCV density. pn_packet_stats.csv.", up))
    put(sprintf("f3pn_rho_turnover_npre_%s", ds), f2(s_(sprintf("%s_rho_types_turnover_npre", ds))), sprintf("%s Spearman across cell types of turnover vs own presynapse count (synapse demand). pn_packet_stats.csv.", up))
    put(sprintf("f3pn_rho_lr_turnover_%s", ds), f2(s_(sprintf("%s_rho_lr_turnover", ds))), sprintf("%s: Spearman rho, across cell types with neurons in both hemispheres, between left and right medians of turnover (primary-neurite NP-DCV density divided by arbor NP-DCV density).", up)) }
  # two significant figures with the trailing zero kept (0.70, beside the left-right 0.88 and 0.86 in the same sentence)
  put("primary_neurite_rho_fafb_banc_turnover", sub("\\.$", "", formatC(signif(as.numeric(s_("fafb_banc_rho_turnover")), 2), format = "fg", digits = 2, flag = "#")), "Spearman rho, to two significant figures, across cell types present in both FAFB and BANC (BANC matched by FAFB cell type), between the two datasets' median turnover (primary-neurite NP-DCV density divided by arbor NP-DCV density).")
  # ---- organisation: continuum
  # ---- packet origin
  for (ds in c("fafb", "banc")) { up <- toupper(ds)
    put(sprintf("f3pn_rho_extent_distance_%s", ds), f2(s_(sprintf("%s_rho_extent_median", ds))), sprintf("%s median within-neuron Spearman of packet extent with distance from the soma edge (neurons with >= 4 packets). pn_packet_stats.csv. Results.", up))
    put(sprintf("f3pn_rho_spacing_distance_%s", ds), f2(s_(sprintf("%s_rho_spacing_median", ds))), sprintf("%s median within-neuron Spearman of successive packet spacing with distance. pn_packet_stats.csv. Results.", up))
    for (f in c("presyn", "mito", "mito_calibre_matched", "branch"))
      put(sprintf("f3pn_oe_%s_%s", f, ds), sub(" .*", "", trimws(s_(sprintf("%s_%s", ds, f)))), sprintf("%s packets at %s: observed share / share for the same spans shifted +-10 um (calibre-matched: shifts within the packet's radius tercile). pn_packet_stats.csv.", up, f))
    put(sprintf("f3pn_app_log_ratio_%s", ds), f2(s_(sprintf("%s_median_log_ratio", ds))), sprintf("%s median log(between / within adjacent-packet mean |dz| of size and darkness): ~0 = NP-DCVs in a packet look no more alike than those of the next packet. pn_packet_stats.csv. Results.", up)) }
  # ---- mitochondria QC (FAFB mitochondrion table)
  put("primary_neurite_mito_spot_fafb", s_("fafb_spot_mito_yes"), "FAFB: mitochondrion boxes on primary-neurite cable confirmed as mitochondria in a blind EM spot check of 40 boxes mixed with 20 decoys, given as count of 40. Methods.")
  put("primary_neurite_mito_shift_drop_fafb", f2(s_("fafb_flag_drop_2um")), "FAFB: ratio of the share of primary-neurite pieces flagged as holding a mitochondrion with the mitochondrion boxes in place to the share with the boxes shifted 2 um in x or y, a registration check. Methods.")
  put("primary_neurite_mito_rho_fafb_banc", f2(s_("fafb_banc_rho_mito_per_100um")), "Spearman rho, across cell types shared by FAFB and BANC, between the two datasets' medians of a neuron's own mitochondria per 100 um of cable (primary-neurite cohort). Methods.")
  # ---- IPC (insulin-producing cells, m_NSC_DILP), trunk level (X 0.17)
  for (ds in c("fafb", "banc")) { r <- I[I$dataset == ds & I$level == "trunk" & I$type == "m_NSC_DILP", ]; up <- toupper(ds)
    if (nrow(r) != 1) next
    put(sprintf("f3pn_ipc_spacing_%s", ds), f2(r$spacing_median_um), sprintf("%s insulin-producing cells: median spacing (um) of local-trend packets along the trunk (X 0.17). ipc_packets_summary.csv (R/analysis/neurite_trunk_ipc_packets.R). Results.", up))
    put(sprintf("f3pn_ipc_cv2_%s", ds), f2(r$cv2_median), sprintf("%s IPC median CV2 of successive packet spacings (null: hard-core uniform %s, gradient-keeping trend null %s). ipc_packets_summary.csv.", up, f2(r$cv2_hc_null_median), f2(r$cv2_trend_null_median)))
    put(sprintf("f3pn_ipc_k_regular_%s", ds), sprintf("%d of %d", r$k_below_hc, r$n_ge3_packets), sprintf("%s IPCs with CV2 below the hard-core null median (one-sided sign p %s); against the trend null %d of %d (p %s). ipc_packets_summary.csv.", up, pv(r$p_sign_hc), r$k_below_trend, r$n_trend, pv(r$p_sign_trend))) }
})
