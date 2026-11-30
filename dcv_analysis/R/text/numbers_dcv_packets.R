# --- Figure 3 on packets (ASB 2026-11-08, "Rebuild on packets") ----------------------------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row). Computed from the tables, not the sidecars.
# A packet: a stretch of cable (geodesic ball, 0.5-4 um path radius) holding >= 5 off-synapse NP-DCVs and significantly
# more than uniform placement on the neuron's eligible cable predicts (python/presynapse/dcv_packets.py). Replaces the 5 um voxel
# cluster rows (offsyn_cluster_share_*, f3f_cluster_share_types, f3f_excess_median_type, f3f_types_above_chance,
# f3f_neurons_above_chance, offsyn_cluster_ratio, f3f_cluster_share_np_types, f3e_offsyn_*, f3e_above_null_*,
# s12d_cluster_cargo_*, f3x_*_cluster_share/_null_share, s12k_*, s12l_*, s12b_cluster_cable_neurons, s13b_input_dist_*),
# all retired the same day. Inputs: data/derived/presynapse/packet_shares_{per_neuron,by_type}.csv
# (R/process/build_packet_shares.R), data/derived/presynapse/dcv_packets_summary.csv, data/derived/dcv_packets_exemplar_*.
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  big <- function(v) format(v, big.mark = ",", trim = TRUE)
  pct <- function(x) paste0(trimws(formatC(signif(100 * x, 2), format = "fg", digits = 2)), "%")   # two significant figures
  fN <- "data/derived/presynapse/packet_shares_per_neuron.csv"; fT <- "data/derived/presynapse/packet_shares_by_type.csv"
  fS <- "data/derived/presynapse/dcv_packets_summary.csv"
  if (!all(file.exists(c(fN, fT, fS)))) {
    warning("numbers_dcv_packets: an input is ABSENT (", fN, ", ", fT, ", ", fS, ") -- packet rows SKIPPED", call. = FALSE)
    return(invisible(NULL))
  }
  N <- utils::read.csv(fN, colClasses = c(root_783 = "character"), stringsAsFactors = FALSE)
  tab <- utils::read.csv(fT, stringsAsFactors = FALSE)
  S <- utils::read.csv(fS, stringsAsFactors = FALSE)
  src <- "data/derived/presynapse/packet_shares_per_neuron.csv (R/process/build_packet_shares.R, from python/presynapse/dcv_packets.py)."

  # ---- cohort and headline (Results, Discussion, Methods) ----
  put("packet_cohort_neurons", big(nrow(N)), "FAFB neurons in the whole-cell NP-DCV packet analysis.")
  put("packet_cohort_types", big(length(unique(N$cell_type[!is.na(N$super_class) & N$super_class != ""]))), "FAFB cell types (with a super class) with at least one neuron in the whole-cell NP-DCV packet analysis.")
  gs <- function(k) { v <- S$value[S$section == "packet_off" & S$key == k]; if (length(v) != 1) NA_real_ else as.numeric(v) }

  # ---- count dependence and the fixed-N arm (scientific review 2026-11-08) ----
  n2 <- N[!is.na(N$share_n200), ]
  lr <- n2[n2$side %in% c("left", "right") & !is.na(n2$cell_type), ]
  lr <- stats::aggregate(share_n200 ~ cell_type + side, lr, median); lr <- reshape(lr, idvar = "cell_type", timevar = "side", direction = "wide")
  lr <- lr[stats::complete.cases(lr), ]

  # ---- figure 3(g): the type ranking ----
  R <- tab[!(tab$truncation_risk %in% c(TRUE, "TRUE", "True")), ]
  pep <- R$known_peptidergic %in% c(TRUE, "TRUE", "True")
  rk <- rank(-R$share, ties.method = "min")
  # 3(g) ranks by PAIR CORRELATION g0 (ASB 2026-11-08 "Yes, fix"): the packet share rises with DCV count.
  G <- R[!is.na(R$g0), ]
  two <- function(x) trimws(formatC(x, format = "f", digits = 2))
     # 7.0 not 7; 14 not 14.
  lrg <- stats::aggregate(g0 ~ cell_type + side, N, median)
  lrg <- merge(lrg[lrg$side == "left", c("cell_type", "g0")], lrg[lrg$side == "right", c("cell_type", "g0")], by = "cell_type", suffixes = c(".l", ".r"))

  # ---- figure 3(f): named cell types (connectivity types pooled) ----
  # f3f_packet_llnv / _epg, f3g_packet_np_*, f3g_packet_types_above_chance, f3_packet_extent_um retired the same day after the
  # scientific review: type shares rise with DCV count, so the type contrast and the neuropeptide test were count effects.

  # ---- figure 3(d, e) and S11(k): the exemplar neurons ----
  ex <- utils::read.csv("data/derived/presynapse/dcv_packets_exemplar_rows.csv", colClasses = c(root_783 = "character"))
  one <- function(id) {
    r <- N[N$root_783 == id, ]
    if (nrow(r)) return(r)
    e <- ex[ex$root_783 == id & ex$pool == "off" & ex$status == "ok", ]; z <- function(x) ifelse(is.na(x), 0, x)
    data.frame(share = sum(z(e$uni_share) * e$n) / sum(e$n), share_cal = sum(z(e$cal_share) * e$n) / sum(e$n), n_off = sum(e$n))
  }
  for (x in list(c("pn", "720575940626682682", "3d", "VP1m+VP2_lvPN1, asset cell_dcv_cluster_exemplar_pn_fafb"),
                 c("e", "720575940629229586", "3e", "FB1A, asset cell_dcv_cluster_exemplar_fb1a_fafb"),
                 c("s12k", "720575940628199802", "S11k", "m_NSC_DILP, asset cell_dcv_cluster_exemplar_ipc_fafb; not in the cohort (dendrite labels only)"))) {
    r <- one(x[[2]])
    nm <- if (x[[1]] == "s12k") "s12k_packet" else paste0("f3x_", x[[1]], "_packet")
    put(paste0(nm, "_share"), pct(r$share), sprintf("Figure %s exemplar (%s, root %s): share of its %s off-synapse NP-DCVs in packets. Figure %s legend.", x[[3]], x[[4]], x[[2]], big(r$n_off), x[[3]]))
    put(paste0(nm, "_cal"), pct(r$share_cal), sprintf("The same with the caliber-dependent expectation. Figure %s legend.", x[[3]]))
  }
  # S11(k): packets at the soma edge (the voxel call's soma pile), distances from the voxel run's table of the same NP-DCVs
  fa <- "data/derived/presynapse/offsyn_cluster_example_720575940628199802_dcv.csv.gz"
  if (file.exists(fa)) {
    d <- utils::read.csv(gzfile("data/derived/presynapse/dcv_packets_exemplar_dcv.csv.gz"), colClasses = c(root_783 = "character"))
    d <- d[d$root_783 == "720575940628199802" & as.logical(d$off), ]
    a5 <- utils::read.csv(gzfile(fa)); key <- function(z) paste(round(z$x), round(z$y), round(z$z))
    d$soma_um <- a5$soma_um[match(key(d), key(a5))]
  } else warning("numbers_dcv_packets: ", fa, " ABSENT -- ipc_exemplar_packet_far_share SKIPPED", call. = FALSE)
})
