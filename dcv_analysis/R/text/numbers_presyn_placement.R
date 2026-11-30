# --- Figure 3 / S12 Doc rewrite: rows the rewritten legends and Methods link to ---
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row). Every value is READ from the panel sidecar or the
# table it names; a missing input or an unmatched line leaves the row NA (red in the Doc) with a warning, never a typed value.
local({
  put  <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  big  <- function(v) format(as.numeric(v), big.mark = ",", trim = TRUE, scientific = FALSE)
  s2   <- function(x) sub("\\.$", "", trimws(formatC(signif(as.numeric(x), 2), format = "fg", digits = 2, flag = "#")))
  rd   <- function(f) { if (!file.exists(f)) { warning("numbers_presyn_placement: ", f, " missing -- its rows left NA"); return(character()) }
                        readLines(f, warn = FALSE) }
  grab <- function(txt, pat, i = 1) {           # i-th capture group of the first line matching pat, else NA (with a warning)
    m <- regmatches(txt, regexec(pat, txt)); m <- m[lengths(m) > 0]
    if (!length(m)) { warning("numbers_presyn_placement: no line matches ", pat); return(NA_character_) }
    m[[1]][i + 1]
  }
  L <- "figures/figure_3/links/"

  # 3c: NP-DCVs mapped by compartment (drawn arm)
  cs <- rd(paste0(L, "cell_dcv_v4_compartment_shares_combined_stats.txt"))
  for (ds in c("FAFB", "BANC"))
    put(paste0("f3comp_np_n_", tolower(ds)), grab(cs, sprintf("^%s: soma .*\\(n = ([0-9,]+) NP-DCVs", ds)),
        sprintf("%s NP-DCVs mapped to a compartment in figure 3c (pooled shares, arm main; cell_dcv_v4_compartment_shares_combined). cell_dcv_v4_compartment_shares_combined legend.", ds))

  # 3d: axon NP-DCV and cable shares at presynapse-bearing nodes
  dc <- rd(paste0(L, "cell_dcv_enrichment_decay_fafb_stats.txt"))
  pat <- "^At a presynapse-bearing node: axon ([0-9.]+)% of its NP-DCVs on ([0-9.]+)% of its cable"
  v <- c(grab(dc, pat, 1), grab(dc, pat, 2))
  put("axon_node_np_pct", if (is.na(v[1])) NA else paste0(round(as.numeric(v[1])), "%"),
      "FAFB: share of axonal NP-DCVs at presynapse-bearing skeleton nodes (distance 0 from an own presynapse), pooled over neurons (cell_dcv_enrichment_decay_fafb). cell_dcv_enrichment_decay_fafb legend.")
  put("axon_node_cable_pct", if (is.na(v[2])) NA else paste0(round(as.numeric(v[2])), "%"),
      "FAFB: share of axonal cable at presynapse-bearing skeleton nodes (distance 0 from the neuron's own presynapse), pooled over neurons. cell_dcv_enrichment_decay_fafb legend.")

  # 3g: cell types in the primary-neurite vs arbour panel; neurosecretory ratio
  tr <- rd(paste0(L, "cell_dcv_v4_pn_transit_combined_stats.txt"))
  for (ds in c("fafb", "banc"))
    put(paste0("f3pn_transit_types_", ds), big(grab(tr, sprintf("^%s_n_types = ([0-9]+)", ds))),
        sprintf("%s cell types (>= 3 neurons) in the primary-neurite vs arbour NP-DCV density panel (cell_dcv_v4_pn_transit_combined). cell_dcv_v4_pn_transit_combined legend.", toupper(ds)))
  ft <- "data/derived/neurite_trunk/pn_transit_by_type.csv"
  if (file.exists(ft)) {
    tt <- utils::read.csv(ft, stringsAsFactors = FALSE)
    for (ds in c("fafb", "banc")) {
      x <- tt[tt$dataset == ds & grepl("NSC", tt$type), ]
      put(paste0("f3pn_turnover_nsc_", ds), if (nrow(x)) s2(stats::median(x$turnover)) else NA,
          sprintf("%s: median over neurosecretory cell types (type name contains NSC; %d types) of primary-neurite over arbour NP-DCV density. PROVISIONAL in BANC (NSC detection gap: BANC and FAFB NP-DCV densities on neurosecretory primary neurites differ 5-14x). %s. cell_dcv_v4_pn_transit_combined legend.", toupper(ds), nrow(x), ft))
    }
  } else warning("numbers_presyn_placement: ", ft, " missing -- NSC rows left NA")

  # 3h: packets and flow-splitting branch points
  pf <- rd(paste0(L, "cell_dcv_v4_pn_packet_features_combined_stats.txt"))
  for (ds in c("fafb", "banc")) {
    put(paste0("f3pn_packets_n_", ds), big(grab(pf, sprintf("^%s \\| primary neurite \\| all packets \\| presyn: .*; ([0-9]+) packets", ds))),
        sprintf("%s primary-neurite packets in figure 3h. cell_dcv_v4_pn_packet_features_combined legend.", toupper(ds)))
    put(paste0("f3pn_arbor_packets_n_", ds), big(grab(pf, sprintf("^%s whole arbour: [0-9]+ neurons, ([0-9]+) packets", ds))),
        sprintf("%s whole-arbour packets in figure 3h. cell_dcv_v4_pn_packet_features_combined legend.", toupper(ds)))
    put(paste0("f3pn_flow_split_unfilt_", ds), big(grab(pf, sprintf("^%s PN branch points: .*; ([0-9]+) split the flow unfiltered", ds))),
        sprintf("%s primary-neurite branch points that split the flow to own presynapses, before the spur filter. cell_dcv_v4_pn_packet_features_combined legend.", toupper(ds)))
    put(paste0("f3pn_flow_split_qual_", ds), big(grab(pf, sprintf("^%s PN branch points: .*-> ([0-9]+) qualifying", ds))),
        sprintf("%s flow-splitting branch points left after the spur filter (both children >= 5 um of cable and proximal radius >= the neuron's 25th percentile). cell_dcv_v4_pn_packet_features_combined legend.", toupper(ds)))
  }

  # S12e: neurons in the packet-geometry panel
  pg <- rd(paste0(L, "cell_dcv_v4_pn_packet_geometry_combined_stats.txt"))
  for (ds in c("fafb", "banc"))
    put(paste0("f3pn_geom_neurons_", ds), big(grab(pg, sprintf("^%s_rho_extent_median = .*, ([0-9]+) neurons with >= 4 packets", ds))),
        sprintf("%s neurons with >= 4 primary-neurite packets in the packet-geometry panel (cell_dcv_v4_pn_packet_geometry_combined).", toupper(ds)))

  # 3i: robust-fit slope
  tp <- rd(paste0(L, "cell_dcv_v3_two_pools_by_type_fafb_stats.txt"))
  put("two_pools_slope_fafb", { x <- grab(tp, "^robust MM fit .*slope ([0-9.]+)"); if (is.na(x)) NA else s2(x) },
      "FAFB: slope of the robust MM fit of log10 extrasynaptic on log10 presynaptic NP-DCV load across core cell types (cell_dcv_v3_two_pools_by_type_fafb). cell_dcv_v3_two_pools_by_type_fafb legend.")

  # 3j: core cell types in the band panel

  # S12i: PNs in the PN-agreement ladder
  fs <- "data/derived/al_glom_lr/type/al_glom_lr_pn_scores.csv"
  if (file.exists(fs)) {
    sc <- utils::read.csv(fs, stringsAsFactors = FALSE)
    for (ds in c("fafb", "banc"))
      put(paste0("f3glr_pair_n_pn_", ds), big(sum(sc$dataset == ds)),
          sprintf("%s uniglomerular PNs (>= 5 RN and >= 5 other T-bars) in the PN-agreement ladder. %s.", toupper(ds), fs))
  } else warning("numbers_presyn_placement: ", fs, " missing -- PN counts left NA")

  # S12k: glomerulus agreement of the unnormalised (capped) load per RN T-bar
  fu <- "data/derived/al_glom_lr/unnorm/al_glom_lr_unnorm_rho.csv"
  if (file.exists(fu)) {
    u <- utils::read.csv(fu, stringsAsFactors = FALSE); u <- u[u$quantity == "rn_load_w", ]
    g <- function(cm) { x <- u$rho[u$comparison == cm]; if (length(x) == 1) sprintf("%.2f", x) else NA }
  } else warning("numbers_presyn_placement: ", fu, " missing -- rows left NA")

  # --- Row 2 numbers after the scientific review (added 2026-11-11) ---
  pct1 <- function(x) if (is.na(x)) NA else paste0(x, "%")
  pct0 <- function(x) if (is.na(x)) NA else paste0(round(100 * as.numeric(x)), "%")
  ord  <- function(x) { if (is.na(x)) return(NA); n <- as.numeric(x); i <- round(n) %% 100; j <- floor(n) %% 10
                        sfx <- if (n != floor(n)) { k <- round(10 * n) %% 10; c("th","st","nd","rd")[ifelse(k %in% 1:3, k + 1, 1)] }
                               else if (i %in% 11:13) "th" else c("th","st","nd","rd")[ifelse(j %in% 1:3, j + 1, 1)]
                        paste0(x, sfx) }

  # 3e: primary-neurite NP-DCV coverage of DCV-rich neurons (exemplar strips sidecar)
  sp <- rd(paste0(L, "cell_dcv_v4_pn_strips_fafb_stats.txt"))
  sp1 <- paste(sp, collapse = " ")
  pat <- "of ([0-9,]+) FAFB DCV-rich neurons with a measured +primary neurite >= 30 um and a soma root, ([0-9.]+)% carry >= 1 NP-DCV on it, ([0-9.]+)% >= 10"
  put("pn_cov_neurons_fafb", grab(sp1, pat, 1), "FAFB DCV-rich neurons with a measured primary neurite >= 30 um and a soma root (cell_dcv_v4_pn_strips_fafb). cell_dcv_v4_pn_strips_fafb legend.")
  put("pn_cov_any_fafb", pct1(grab(sp1, pat, 2)), "FAFB: percentage of DCV-rich neurons with a measured primary neurite of at least 30 um and a soma root that have at least 1 NP-DCV on the primary neurite. cell_dcv_v4_pn_strips_fafb legend.")

  # 3f: position-based survey (held-out order, soma-pile contrast, caliber null)
  sv <- rd(paste0(L, "cell_dcv_v4_pn_survey_fafb_stats.txt"))
  for (ds in c("fafb", "banc")) {
    D <- toupper(ds)
    put(paste0("f3f_types_", ds), big(grab(sv, sprintf("^%s: held-out order: .* = [0-9.]+ over ([0-9]+) types", ds))),
        sprintf("%s DCV-rich cell types with included neurons on both sides in the primary-neurite survey (cell_dcv_v4_pn_survey_fafb). cell_dcv_v4_pn_survey_fafb legend.", D))
    put(paste0("f3f_lr_rho_", ds), grab(sv, sprintf("^%s: held-out order: Spearman\\(left soma-pile score, right soma-pile score\\) = ([0-9.]+)", ds)),
        sprintf("%s Spearman across types of the left and right neurons' soma-pile scores (held-out order). cell_dcv_v4_pn_survey_fafb legend.", D))
    cp <- sprintf("^%s: soma-pile contrast .*: data median ([0-9.]+) \\(types > 0: ([0-9.]+)\\); first 2 um dropped ([0-9.]+) \\(([0-9.]+)\\); caliber-weighted null ([0-9.]+)", ds)
    put(paste0("f3f_pile_med_", ds), grab(sv, cp, 1), sprintf("%s median over types of log2(NP-DCV density in the first / last 20%% of the primary neurite), right neurons. cell_dcv_v4_pn_survey_fafb legend.", D))
    put(paste0("f3f_pile_pos_", ds), pct0(grab(sv, cp, 2)), sprintf("%s share of types with a soma-pile contrast above 0. cell_dcv_v4_pn_survey_fafb legend.", D))
    put(paste0("f3f_pile_drop2_", ds), grab(sv, cp, 3), sprintf("%s median soma-pile contrast with the first 2 um of the neurite dropped (soma-edge check). cell_dcv_v4_pn_survey_fafb legend.", D))
    put(paste0("f3f_pile_null_", ds), grab(sv, cp, 5), sprintf("%s median soma-pile contrast after shuffling NP-DCVs within the neurite by caliber (pi r^2 x length). cell_dcv_v4_pn_survey_fafb legend.", D))
  }

  # 3g: matched neurosecretory types, percentile of the type ratio
  tr1 <- paste(tr, collapse = " ")
  put("primary_neurite_nsc_matched_n", grab(tr1, "Matched types present in both +datasets \\(([0-9]+):"),
      "Neurosecretory cell types present in both connectomes (cell_dcv_v4_pn_transit_combined). cell_dcv_v4_pn_survey_fafb legend.")
  pp <- "the matched median sits at the ([0-9.]+)[a-z]{2} \\(FAFB\\) / ([0-9.]+)[a-z]{2} \\(BANC\\) percentile"

  # 3h: caliber-matched presynapse row; caliber-weighted and uniform shuffle call rates
  fr <- "data/derived/neurite_trunk/pn_packet_stats_pk2.csv"
  if (file.exists(fr)) {
    rs <- utils::read.csv(fr, stringsAsFactors = FALSE, header = FALSE)
    for (ds in c("fafb", "banc")) {
      x <- rs[rs[[1]] == "features" & rs[[2]] == paste0(ds, "_presyn_calibre_matched"), 3]
      put(paste0("f3h_presyn_samecal_", ds), if (length(x) == 1) trimws(sub("\\[.*", "", x)) else NA,
          sprintf("%s primary-neurite packets at an own presynapse over chance positions in the same caliber tercile (%s). cell_dcv_v4_pn_survey_fafb legend.", toupper(ds), fr))
    }
  } else warning("numbers_presyn_placement: ", fr, " missing -- 3h rows left NA")
  sr <- "uniform ([0-9.]+)% \\(FAFB\\) / ([0-9.]+)% \\(BANC\\); caliber-weighted ([0-9.]+)% / ([0-9.]+)%"

  # 3i: BANC residual percentiles of the neurosecretory and SIFa types
  fp <- "data/derived/presynapse/presyn_pools_by_type.csv"
  if (file.exists(fp)) {
    po <- utils::read.csv(fp, stringsAsFactors = FALSE)
    x  <- po$resid_pct[po$dataset == "banc" & po$x_metric == "pre_um" & grepl("NSC|^DNc0[12]$", po$cell_type)]
  } else warning("numbers_presyn_placement: ", fp, " missing -- 3i BANC rows left NA")

  # Results (row 4, antennal lobe sentence): "about 1.3-fold in both connectomes" = the two pooled folds, both rounded down
  # to one decimal (FAFB 1.30, BANC 1.37); NA unless they agree at one decimal.
  az <- rd(paste0(L, "cell_dcv_al_rn_az_robustness_combined_stats.txt"))
  fz <- sapply(c("FAFB", "BANC"), function(D) as.numeric(grab(az, sprintf("^ *1 %s, all PNs, pooled: ([0-9.]+) \\[", D))))

  # --- Final Figure 3 layout (page c292800a2, 2026-11-11): cytoneme score, pile clump, trace embedding, AZ robustness ---
  # 3d: per-neuron soma-process score, share beyond the null's 99th percentile
  cz <- rd(paste0(L, "cell_dcv_v4_cytoneme_score_combined_stats.txt"))
  # 3e: mesh check, rejected types
  # 3g: trace embedding
  te <- rd(paste0(L, "cell_dcv_v4_pn_trace_embedding_fafb_stats.txt"))
  pe <- "and >= 10 NP-DCVs on it: n = ([0-9]+) in ([0-9]+) types"
  # 3j whole-cell packets (np_in_packets_*, bouton_swell_banc): retired 2026-11-24; the recalibrated packet
  # rows (packet_*) are computed in numbers.R from data/derived/neurite_trunk/wc_summary.csv and data/derived/packet_calibration/.

  # --- Final pages 7250526ae (Doc sync 2026-11-14): soma pile x clumping, two pools (cell_dcv_v3_two_pools_by_type_fafb), T-bar bands (cell_dcv_v4_band_oe_by_type_fafb), S-cyt soma contacts ---
  pcl <- rd(paste0(L, "cell_dcv_v4_pn_pile_clump_fafb_stats.txt"))
  pc1 <- "^FAFB: ([0-9,]+) DCV-rich neurons with >= 10 primary-neurite NP-DCVs; .* ([0-9,]+) types drawn"
  i0 <- grep("^FAFB: ", pcl)[1]; 

  tp2 <- rd(paste0(L, "cell_dcv_v3_two_pools_by_type_fafb_stats.txt"))
  put("axon_dend_pools_types_fafb", big(grab(tp2, "^core types plotted: ([0-9]+);")), "FAFB brain-intrinsic DCV-rich cell types in the two-pools panel (every type; cell_dcv_v3_two_pools_by_type_fafb). cell_dcv_v3_two_pools_by_type_fafb legend.")
  put("axon_dend_pools_slope_fafb", { x <- grab(tp2, "^robust MM fit .*slope ([0-9.]+)"); if (is.na(x)) NA else sprintf("%.2f", as.numeric(x)) },
      "FAFB: slope of the neuron-weighted robust MM fit, log10 extrasynaptic on log10 presynaptic NP-DCV load. cell_dcv_v3_two_pools_by_type_fafb legend.")
  put("axon_dend_pools_candidates_fafb", grab(tp2, "^candidates above the line .*: ([0-9]+) \\("), "FAFB brain-intrinsic DCV-rich cell types above the robust fit of log10 extrasynaptic on log10 presynaptic NP-DCV load (residual 95% CI above 0, top decile of residuals). cell_dcv_v3_two_pools_by_type_fafb legend.")
  put("axon_dend_pools_banc_fafb", grab(tp2, "also in BANC top quartile of residuals: ([0-9]+)"), "FAFB brain-intrinsic DCV-rich cell types above the robust fit of log10 extrasynaptic on log10 presynaptic NP-DCV load (residual 95% CI above 0, top decile) that are also in BANC's top quartile of residuals. cell_dcv_v3_two_pools_by_type_fafb legend.")

  bo2 <- rd(paste0(L, "cell_dcv_v4_band_oe_by_type_fafb_stats.txt"))
  put("band_panel_types_fafb", big(grab(bo2, "^FAFB arbour, ([0-9]+) core cell types")), "FAFB cell types in the three-band panel (every type with >= 1 scored neuron). cell_dcv_v4_band_oe_by_type_fafb legend.")

  ft <- "data/derived/cytoneme_contacts/tests_fafb.json"
  if (file.exists(ft)) {
    tj <- jsonlite::fromJSON(gsub("\\bNaN\\b|-?Infinity", "null", paste(readLines(ft, warn = FALSE), collapse = "\n")), simplifyVector = TRUE)$distance_control
    mh <- tj$dcv_mh_rate_ratio_within_bins
    put("cyt_contact_dcv_rr", sprintf("%.1f", mh$rr), "FAFB: Mantel-Haenszel rate ratio of NP-DCVs per um on soma-process stretches within 100 nm of another soma vs stretches that are not, stratified by distance-from-soma bins. Cytoneme supplementary figure legend.")
    put("cyt_contact_dcv_rr_ci", sprintf("%.1f-%.1f", mh$ci95[1], mh$ci95[2]), "FAFB: 95% bootstrap CI over soma processes of the Mantel-Haenszel rate ratio of NP-DCVs per um on soma-process stretches within 100 nm of another soma vs not. Cytoneme supplementary figure legend.")
    put("cyt_contact_n_proc", big(mh$n_processes), "FAFB: mesh-confirmed soma processes in the analysis of NP-DCV rate at contacts with other somata. Cytoneme supplementary figure legend.")
    pp <- tj$std_share_paired_cyt_vs_pn_own
  } else warning("numbers_presyn_placement: ", ft, " missing -- contact rows left NA")
  am <- rd(paste0(L, "cell_dcv_s11_cytoneme_apposition_matrix_fafb_stats.txt"))
  pam <- "^Cells above the null: ([0-9]+) of ([0-9]+);"
  put("cyt_app_cells_above", grab(am, pam, 1), "FAFB: cell-type pairs in the soma-process apposition matrix whose apposition exceeds a local-soma permutation null at BH q < 0.1. Cytoneme supplementary figure, panel b legend.")
  put("cyt_app_cells_n", grab(am, pam, 2), "FAFB: cell-type pairs in the full soma-process apposition matrix. Cytoneme supplementary figure, panel b legend.")

  # S12d (transit, every type; the old 3g numbers rows read the pre-floor sidecar text)
  tr2 <- rd(paste0(L, "cell_dcv_v4_pn_transit_combined_stats.txt")); tr2c <- paste(tr2, collapse = " ")
  for (ds in c("fafb", "banc"))
    put(paste0("s12d_transit_types_", ds), big(grab(tr2, sprintf("^%s_n_types = ([0-9]+) ", ds))),
        sprintf("%s cell types (every type) in the primary-neurite vs arbor panel (cell_dcv_v4_pn_transit_combined).", toupper(ds)))
  ps <- "The 7 previously matched types: median turnover .*? at the ([0-9.]+)[a-z]{2} \\(FAFB\\) / ([0-9.]+)[a-z]{2} +\\(BANC\\) percentile"
  put("pn_arbor_nsc_pctl_fafb", ord(grab(tr2c, ps, 1)), "FAFB percentile among all cell types of the median primary-neurite / arbor ratio of the 7 neurosecretory types matched in both connectomes.")
  put("pn_arbor_nsc_pctl_banc", ord(grab(tr2c, ps, 2)), "BANC percentile, among all cell types, of the median primary-neurite / arbor NP-DCV density ratio of the neurosecretory cell types matched in both connectomes.")

  # 3g: median ratio of near-presynapse to primary-neurite NP-DCV density over brain-intrinsic types (review 2026-11-20, 2.4)
  fg <- "data/derived/neurite_trunk/pn_presyn_density_types.csv"
  if (file.exists(fg)) {
    G <- utils::read.csv(fg, stringsAsFactors = FALSE)
    for (ds in c("banc", "fafb")) {
      g <- G[G$dataset == ds & G$group == "core", ]
      put(paste0("f3g_median_ratio_", ds), sprintf("%.1f", stats::median(g$y / g$x)),
          sprintf("Median, over %s brain-intrinsic cell types, of the ratio of NP-DCVs per um of cable near the neuron's own presynapses to NP-DCVs per um of primary neurite, efferent neurons excluded. cell_dcv_v4_pn_transit_combined legend.", toupper(ds)))
    }
  } else warning("numbers_presyn_placement: ", fg, " missing -- f3g_median_ratio rows SKIPPED")

  # S10a: cargo-matched odds ratio of an NP-DCV-carrying soma process, DCV-rich vs reference (review 2026-11-20, 2.1)
  cs <- paste(rd(paste0(L, "cell_dcv_s11_cytoneme_survey_rank_combined_stats.txt")), collapse = " ")
  for (ds in c("FAFB", "BANC")) {
    pat <- sprintf("%s [0-9,]+ neurons \\([^)]*\\): raw OR ([0-9.]+); adjusted OR ([0-9.]+ \\[[0-9.]+, [0-9.]+\\])", ds)
    put(sprintf("cyt_census_or_adj_%s", tolower(ds)), grab(cs, pat, 2),
        sprintf("%s: odds of a cytoneme (soma process carrying >= cyt_min_np NP-DCVs), DCV-rich vs DCV-poor reference, among neurons with >= 1 process, adjusted for soma-window NP-DCVs and process length (logistic; 95%% CI). Census sidecar.", ds))
    put(sprintf("cyt_census_or_raw_%s", tolower(ds)), grab(cs, pat, 1), sprintf("%s: the same odds ratio unadjusted. Census sidecar.", ds))
    # cargo-matched expectation (round 2026-11-20c): rich-type neurons observed vs expected from soma NP-DCVs; named types
    pe <- sprintf("%s cargo-matched expectation: rich-type neurons observed ([0-9]+%%) positive vs expected ([0-9]+%%) \\(([0-9,]+) neurons\\)", ds)
    put(sprintf("cyt_exp_rich_obs_%s", tolower(ds)), grab(cs, pe, 1), sprintf("%s: share of DCV-rich-type neurons with a cytoneme (soma process carrying >= cyt_min_np NP-DCVs; observed). cell_dcv_v4_cytoneme_score_combined and cell_dcv_s11_cytoneme_survey_rank_combined legends. Census sidecar.", ds))
    put(sprintf("cyt_exp_rich_exp_%s", tolower(ds)), grab(cs, pe, 2), sprintf("%s: percentage of neurons of DCV-rich cell types expected to have an NP-DCV-carrying soma process, expected from each neuron's NP-DCV count in the soma window and its soma process length, by a logistic fit on DCV-poor reference neurons. cell_dcv_v4_cytoneme_score_combined and cell_dcv_s11_cytoneme_survey_rank_combined legends.", ds))
    for (ty in c("s-LNv", "SIFa", "OCC02b", "Dm20", "DN1pA", "EPG")) {
      pn <- sprintf("%s named \\(observed vs expected, n\\):.*?[ ;:]%s ([0-9]+%% vs [0-9]+%%) \\(", ds, gsub("-", "\\\\-", ty))
      put(sprintf("cyt_exp_%s_%s", tolower(gsub("-", "", ty)), tolower(ds)), grab(cs, pn, 1),
          sprintf("%s: %s neurons with a cytoneme (soma process carrying >= the cytoneme cut of NP-DCVs, cyt_min_np), observed vs expected from soma NP-DCVs. Census sidecar.", ds, ty))
      # robustness line (ASB 2026-11-29): the same at the stricter cut (cyt_robust_np NP-DCVs), expectation refitted at that cut
      pr <- sprintf("%s \\[robustness, >= [0-9]+ NP-DCVs\\] named \\(observed vs expected, n\\):.*?[ ;:]%s ([0-9]+%% vs [0-9]+%%) \\(", ds, gsub("-", "\\\\-", ty))
      put(sprintf("cyt_k10_exp_%s_%s", tolower(gsub("-", "", ty)), tolower(ds)), grab(cs, pr, 1),
          sprintf("%s: %s neurons with >= 1 soma process carrying >= cyt_robust_np NP-DCVs (robustness line), observed vs expected from soma NP-DCVs (model refitted at that cut). Methods. Census sidecar.", ds, ty))
    }
  }
  # Front matter (Highlights): the highlight's "96% newly reported"
  sd1 <- "data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv"
  if (file.exists(sd1)) {
    cz <- utils::read.csv(sd1, stringsAsFactors = FALSE)
    rich <- cz$fafb_rich %in% c(TRUE, "TRUE") | cz$banc_rich %in% c(TRUE, "TRUE")
    put("discovery_types_pct_of_rich", paste0(floor(100 * sum(rich & cz$tier != "known") / sum(rich)), "%"),
        "Percentage of DCV-rich cell types (DCV-rich in FAFB or BANC) with no neuropeptide annotation in the literature, rounded down to a whole percentage. Supplemental Data 1; Highlights.")
  } else warning("numbers_presyn_placement: ", sd1, " missing -- discovery_types_pct_of_rich left out")
})
