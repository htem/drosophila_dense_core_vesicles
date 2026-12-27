# --- Figure 3 / S12: rows the legends and Methods link to ---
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

  # 3d: axon NP-DCV and cable shares at presynapse-bearing nodes, from the table the panel draws (the sidecar prints one
  # decimal, and rounding that a second time gave 54% where the panel's subtitle wrote 55%)
  fd <- "data/derived/presynapse/arbour_enrichment_decay.csv"
  if (file.exists(fd)) {
    dc <- utils::read.csv(fd, stringsAsFactors = FALSE, colClasses = c(band = "character"))
    a0 <- dc[dc$comp == "axon" & dc$band == "0", ]
    if (nrow(a0) != 1) stop("numbers_presyn_placement: ", fd, " holds ", nrow(a0), " axon rows for band 0 (the presynapse-bearing node); expected 1")
    put("axon_node_np_pct", sprintf("%.0f%%", 100 * a0$obs_pooled),
        paste0("FAFB: share of axonal NP-DCVs at presynapse-bearing skeleton nodes (distance 0 from the neuron's own presynapse), pooled over neurons. ", fd, ", obs_pooled; cell_dcv_enrichment_decay_fafb."))
    put("axon_node_cable_pct", sprintf("%.0f%%", 100 * a0$cab_pooled),
        paste0("FAFB: share of axonal cable at presynapse-bearing skeleton nodes (distance 0 from the neuron's own presynapse), pooled over neurons. ", fd, ", cab_pooled; cell_dcv_enrichment_decay_fafb."))
  } else warning("numbers_presyn_placement: ", fd, " missing -- axon_node_* rows left out", call. = FALSE)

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

  # --- Row 2 numbers ---
  pct1 <- function(x) if (is.na(x)) NA else paste0(x, "%")
  pct0 <- function(x) if (is.na(x)) NA else paste0(round(100 * as.numeric(x)), "%")
  ord  <- function(x) { if (is.na(x)) return(NA); n <- as.numeric(x); i <- round(n) %% 100; j <- floor(n) %% 10
                        sfx <- if (n != floor(n)) { k <- round(10 * n) %% 10; c("th","st","nd","rd")[ifelse(k %in% 1:3, k + 1, 1)] }
                               else if (i %in% 11:13) "th" else c("th","st","nd","rd")[ifelse(j %in% 1:3, j + 1, 1)]
                        paste0(x, sfx) }

  # 3e: primary-neurite NP-DCV coverage of DCV-rich neurons, computed from the tables. (The exemplar-strips sidecar carried
  # these two values as typed text until the sidecar was rebuilt from the drawn tables; they then read NA.)
  # DCV-rich neuron: a FAFB neuron of a soma DCV-rich cell type (presyn_pools_cohort_candidates.csv, dcv_rich_type; the rich
  # call is on soma density, so no NP-DCV count floor selects the neurons). Measured primary neurite: status ok and >= 30 um
  # in the primary-neurite pass. Soma root: the skeleton root is not outside the volume (root_is_soma verified, or no soma record).
  ftn <- "data/derived/neurite_trunk/trunk_neurons_all_pn_fafb.csv.gz"; fcc <- "data/derived/presynapse/presyn_pools_cohort_candidates.csv"
  if (all(file.exists(c(ftn, fcc)))) {
    tn <- utils::read.csv(gzfile(ftn), colClasses = c(id = "character"), stringsAsFactors = FALSE)
    cc <- utils::read.csv(fcc, colClasses = c(id = "character"), stringsAsFactors = FALSE)
    rich <- cc$id[cc$dataset == "fafb" & as.logical(cc$dcv_rich_type) %in% TRUE]
    if (anyNA(tn$root_is_soma) || !any(grepl("outside volume", tn$root_is_soma)))
      stop("numbers_presyn_placement: root_is_soma of ", ftn, " has NA or no 'soma outside volume' level; the soma-root rule below would keep every neuron")
    x <- tn[tn$id %in% rich & tn$status == "ok" & !is.na(tn$trunk_len_um) & tn$trunk_len_um >= 30 & !grepl("outside volume", tn$root_is_soma), ]
    if (nrow(x) < 1000) stop("numbers_presyn_placement: only ", nrow(x), " DCV-rich FAFB neurons with a measured primary neurite in ", ftn, " -- the ids of ", fcc, " do not join it")
    src <- sprintf("%s (n_np_trunk, trunk_len_um, status, root_is_soma) joined to the DCV-rich cell types of %s; cell_dcv_v4_pn_strips_fafb legend.", ftn, fcc)
    put("pn_cov_neurons_fafb", big(nrow(x)), paste("FAFB neurons of DCV-rich cell types with a measured primary neurite of at least 30 um and a skeleton rooted at a soma inside the volume.", src))
    put("pn_cov_any_fafb", sprintf("%.1f%%", 100 * mean(x$n_np_trunk >= 1)), paste("FAFB: percentage of the pn_cov_neurons_fafb neurons with at least 1 NP-DCV on the primary neurite.", src))
  } else warning("numbers_presyn_placement: ", paste(c(ftn, fcc)[!file.exists(c(ftn, fcc))], collapse = ", "), " missing -- pn_cov_* rows left out", call. = FALSE)

  # 3g: matched neurosecretory types, percentile of the type ratio
  ftr <- "data/derived/neurite_trunk/pn_transit_by_type.csv"
  # Computed from the table the transit panel draws, by the rule of its sidecar (R/figures/panels_primary_neurite.R,
  # panel_pn_transit): types whose name holds _NSC_ and that have a row in both datasets; the percentile is the share of
  # the dataset's type ratios at or below the median ratio of those types.
  if (file.exists(ftr)) {
    tt <- utils::read.csv(ftr, stringsAsFactors = FALSE)
    ns <- merge(tt[tt$dataset == "fafb" & grepl("_NSC_", tt$type), c("type", "turnover")],
                tt[tt$dataset == "banc" & grepl("_NSC_", tt$type), c("type", "turnover")], by = "type", suffixes = c("_fafb", "_banc"))
    if (!nrow(ns)) stop("numbers_presyn_placement: no neurosecretory type is in both datasets of ", ftr)
    put("primary_neurite_nsc_matched_n", as.character(nrow(ns)),
        paste0("Neurosecretory cell types (name holds _NSC_) with a primary-neurite over arbor NP-DCV density ratio in both connectomes, no floor on neurons per type. ", ftr, "; cell_dcv_v4_pn_transit_combined."))
    for (ds in c("fafb", "banc")) {
      med <- stats::median(ns[[paste0("turnover_", ds)]])
      put(paste0("pn_arbor_nsc_pctl_", ds), ord(sprintf("%.0f", 100 * mean(tt$turnover[tt$dataset == ds] <= med))),
          sprintf("%s: percentile, rounded to a whole number, among the primary-neurite over arbor NP-DCV density ratios of all cell types, of the median ratio of the neurosecretory cell types present in both connectomes (their number is primary_neurite_nsc_matched_n). %s; cell_dcv_v4_pn_transit_combined.", toupper(ds), ftr))
    }
  } else warning("numbers_presyn_placement: ", ftr, " missing -- primary_neurite_nsc_matched_n and pn_arbor_nsc_pctl_* left out", call. = FALSE)

  # two pools (cell_dcv_v3_two_pools_by_type_fafb)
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
    put("cyt_contact_dcv_rr", sprintf("%.1f", mh$rr), "FAFB: Mantel-Haenszel rate ratio of NP-DCVs per um on stretches of cell body processes within 100 nm of another cell body vs stretches that are not, stratified by bins of distance from the cell body. Processes: mesh-confirmed cell body processes that pass the paper's process rule (settings/cytoneme_definition.csv: mesh process at least min_length_um long with equivalent radius at least min_radius_um). Cytoneme supplementary figure legend.")
    put("cyt_contact_dcv_rr_ci", sprintf("%.1f-%.1f", mh$ci95[1], mh$ci95[2]), "FAFB: 95% bootstrap CI over cell body processes of the Mantel-Haenszel rate ratio of NP-DCVs per um on stretches of cell body processes within 100 nm of another cell body vs not. Processes: mesh-confirmed cell body processes that pass the paper's process rule (settings/cytoneme_definition.csv: mesh process at least min_length_um long with equivalent radius at least min_radius_um). Cytoneme supplementary figure legend.")
    put("cyt_contact_n_proc", big(mh$n_processes), "FAFB: cell body processes in the analysis of NP-DCV rate at contacts with other cell bodies. Processes: mesh-confirmed cell body processes that pass the paper's process rule (settings/cytoneme_definition.csv: mesh process at least min_length_um long with equivalent radius at least min_radius_um). Cytoneme supplementary figure legend.")
    pp <- tj$std_share_paired_cyt_vs_pn_own
  } else warning("numbers_presyn_placement: ", ft, " missing -- contact rows left NA")
  am <- rd(paste0(L, "cell_dcv_s11_cytoneme_apposition_matrix_fafb_stats.txt"))
  pam <- "^Cells above the null: ([0-9]+) of ([0-9]+);"
  put("cyt_app_cells_above", grab(am, pam, 1), "FAFB: cell-type pairs in the cell body process apposition matrix whose apposition exceeds a local cell body permutation null at BH q < 0.1. Processes: mesh-confirmed cell body processes that pass the paper's process rule (settings/cytoneme_definition.csv: mesh process at least min_length_um long with equivalent radius at least min_radius_um). Cytoneme supplementary figure, apposition matrix legend.")
  put("cyt_app_cells_n", grab(am, pam, 2), "FAFB: cell-type pairs in the full cell body process apposition matrix. Processes: mesh-confirmed cell body processes that pass the paper's process rule (settings/cytoneme_definition.csv: mesh process at least min_length_um long with equivalent radius at least min_radius_um). Cytoneme supplementary figure, apposition matrix legend.")

  # S12d (transit, every type)
  tr2 <- rd(paste0(L, "cell_dcv_v4_pn_transit_combined_stats.txt"))
  for (ds in c("fafb", "banc"))
    put(paste0("s12d_transit_types_", ds), big(grab(tr2, sprintf("^%s_n_types = ([0-9]+) ", ds))),
        sprintf("%s cell types (every type) in the primary-neurite vs arbor panel (cell_dcv_v4_pn_transit_combined).", toupper(ds)))

  # 3g: median ratio of near-presynapse to primary-neurite NP-DCV density over brain-intrinsic types
  fg <- "data/derived/neurite_trunk/pn_presyn_density_types.csv"
  if (file.exists(fg)) {
    G <- utils::read.csv(fg, stringsAsFactors = FALSE)
    for (ds in c("banc", "fafb")) {
      g <- G[G$dataset == ds & G$group == "core", ]
      put(paste0("f3g_median_ratio_", ds), sprintf("%.1f", stats::median(g$y / g$x)),
          sprintf("Median, over %s brain-intrinsic cell types, of the ratio of NP-DCVs per um of cable near the neuron's own presynapses to NP-DCVs per um of primary neurite, efferent neurons excluded. cell_dcv_v4_pn_transit_combined legend.", toupper(ds)))
    }
  } else warning("numbers_presyn_placement: ", fg, " missing -- f3g_median_ratio rows SKIPPED")

  # Front matter (Highlights): the highlight's "96% newly reported"
  sd1 <- "manuscript/supplemental_data/table_s3_cell_type_census.csv"   # Table S3, the table the Results cite
  if (file.exists(sd1)) {
    cz <- utils::read.csv(sd1, stringsAsFactors = FALSE)
    rich <- cz$fafb_rich %in% c(TRUE, "TRUE") | cz$banc_rich %in% c(TRUE, "TRUE")
    put("discovery_types_pct_of_rich", paste0(floor(100 * sum(rich & cz$tier != "known") / sum(rich)), "%"),
        "Percentage of DCV-rich cell types (DCV-rich in FAFB or BANC) with no neuropeptide annotation in the literature, rounded down to a whole percentage. Table S3; Highlights.")
  } else warning("numbers_presyn_placement: ", sd1, " missing -- discovery_types_pct_of_rich left out")

  # --- Results (Figure 3i, the share beyond 1 um) and Methods (skeletons, neurons left out), from the tables the run wrote ---
  pc2 <- function(x) paste0(s2(100 * x), "%")
  # 3i: share of brain-intrinsic cell types denser near their own presynaptic sites than on their primary neurite
  fg <- "data/derived/neurite_trunk/pn_presyn_density_types.csv"
  if (file.exists(fg)) {
    G <- utils::read.csv(fg, stringsAsFactors = FALSE)
    for (ds in c("banc", "fafb")) {
      g <- G[G$dataset == ds & G$group == "core", ]
      put(sprintf("pn_vs_presyn_types_above_equal_pct_%s", ds), pc2(mean(g$y / g$x >= 1)),
          sprintf("%s: share of brain-intrinsic cell types (%s, group core, efferent neurons excluded) whose NP-DCVs per um of cable within 1 um of their own presynaptic sites are at least their NP-DCVs per um of primary neurite (ratio >= 1). %s (R/figures/panels_primary_neurite_vs_presyn.R). Results.",
                  toupper(ds), big(nrow(g)), fg))
    }
  } else warning("numbers_presyn_placement: ", fg, " missing -- pn_vs_presyn_types_above_equal_pct rows left out")
  # share of a neuron's arbour NP-DCVs (outside the cell body) more than 1 um from its own presynaptic sites, median over neurons
  fpn <- "data/derived/presynapse/presyn_pools_per_neuron.csv.gz"
  if (file.exists(fpn)) {
    P <- utils::read.csv(fpn, colClasses = c(id = "character"), stringsAsFactors = FALSE)
    P <- P[P$comp == "arbour", ]
    for (ds in c("banc", "fafb")) {
      p <- P[P$dataset == ds & !(P$efferent %in% c(TRUE, "TRUE")), ]
      put(sprintf("np_dcv_share_beyond_1um_median_%s", ds), pc2(stats::median(p$n_off / (p$n_off + p$n_syn), na.rm = TRUE)),
          sprintf("%s: median over the %s Figure 3 cohort neurons (efferent neurons excluded) of the share of the neuron's arbour NP-DCVs (outside the cell body) more than 1 um from its own nearest presynaptic site, n_off / (n_off + n_syn). %s (R/process/presyn_pools_measure.R). Results.",
                  toupper(ds), big(nrow(p)), fpn))
    }
    b <- P[P$dataset == "banc", ]
    put("synapse_to_node_median_nm_banc", s2(stats::median(b$pre_piece_med_nm, na.rm = TRUE)),
        sprintf("BANC: distance in nm from a presynaptic site to the skeleton piece that gives its compartment label, median over the %s Figure 3 cohort neurons of each neuron's median (pre_piece_med_nm). %s (R/process/presyn_pools_measure.R). Methods.", big(sum(!is.na(b$pre_piece_med_nm))), fpn))
  } else warning("numbers_presyn_placement: ", fpn, " missing -- share-beyond-1-um and synapse-to-node rows left out")
  # BANC presynaptic labels: nearest-skeleton label against the label published with the synapse table
  fla <- "data/derived/connection_load/banc_syn_label_agreement.csv"
  if (file.exists(fla)) {
    A <- utils::read.csv(fla, stringsAsFactors = FALSE)
    ad <- A[A$published %in% c("axon", "dendrite") & A$new %in% c("axon", "dendrite"), ]
    un <- A[A$published == "unknown", ]
    put("synapse_label_agreement_axon_dendrite_pct_banc", pc2(sum(ad$Freq[ad$published == ad$new]) / sum(ad$Freq)),
        sprintf("BANC: share of presynaptic rows called axon or dendrite by both the published label and the nearest-skeleton label that carry the same label (%s rows; all cohort presynaptic rows %s). %s (R/process/cns_partner_load_measure.R). Methods.",
                big(sum(ad$Freq)), big(sum(A$Freq)), fla))
    put("synapse_label_unknown_resolved_pct_banc", pc2(sum(un$Freq[un$new %in% c("axon", "dendrite")]) / sum(un$Freq)),
        sprintf("BANC: share of presynaptic rows whose published label is 'unknown' that the nearest-skeleton label calls axon or dendrite (of %s rows). %s. Methods.", big(sum(un$Freq)), fla))
  } else warning("numbers_presyn_placement: ", fla, " missing -- synapse label rows left out")
  # skeleton resolution in the Figure 3 cohort (BANC skeletor tree, FAFB published skeletons; twigs < 0.5 um pruned)
  frs <- "data/derived/skeleton_resolution/skeleton_resolution_per_neuron.csv.gz"
  if (file.exists(frs)) {
    R <- utils::read.csv(frs, colClasses = c(id = "character"), stringsAsFactors = FALSE)
    R <- R[R$status == "ok", ]
    for (ds in c("banc", "fafb")) {
      r <- R[R$tree == c(banc = "banc_new", fafb = "fafb")[[ds]], ]
      put(sprintf("skeleton_node_spacing_um_%s", ds), s2(stats::median(r$edge_med_um)),
          sprintf("%s: distance in um between neighbouring skeleton nodes, median over %s Figure 3 cohort neurons of each skeleton's median edge length, twigs < 0.5 um pruned. %s (O2 script skeletor_only/resdiag.py). Methods.", toupper(ds), big(nrow(r)), frs))
      put(sprintf("skeleton_tips_per_um_%s", ds), s2(stats::median(r$tips_per_um)),
          sprintf("%s: branch tips per um of skeleton cable, median over %s Figure 3 cohort neurons, twigs < 0.5 um pruned. %s (O2 script skeletor_only/resdiag.py). Methods.", toupper(ds), big(nrow(r)), frs))
    }
  } else warning("numbers_presyn_placement: ", frs, " missing -- skeleton resolution rows left out")
  # BANC neurons with no split skeleton, left out of every placement measure (skeleton table of the run)
  fsk <- "data/banc/banc_888_skeleton_source.csv.gz"
  if (file.exists(fsk)) {
    S <- utils::read.csv(fsk, colClasses = c(id = "character"), stringsAsFactors = FALSE)
    X <- S[S$source == "none", ]
    put("skeleton_candidate_neurons_banc", big(nrow(S)), sprintf("BANC segments in the skeleton table of the run, one row per segment considered for a split skeleton. %s (O2 script npdcv/collect.sh). Methods.", fsk))
    put("skeleton_excluded_neurons_banc", big(nrow(X)), sprintf("BANC segments with no split skeleton (source none), left out of every placement measure. %s. Methods.", fsk))
    grp <- list(unannotated = "unannotated_fragment", non_neuronal = "glia_or_not_neuron", failed_validation = grep("^flagged_", unique(X$reason), value = TRUE),
                no_split = "no_split_produced", no_synapses = "no_synapses", not_skeletonized = c("mesh_or_skeleton_not_run", "no_mesh_no_skeleton", "never_finished"))
    what <- c(unannotated = "unannotated fragments", non_neuronal = "glia or other non-neuronal segments",
              failed_validation = "neurons whose skeleton failed validation (every 'flagged_*' reason: incomplete, lost cell body or not skeletor)",
              no_split = "neurons with no split produced", no_synapses = "neurons with no synapses",
              not_skeletonized = "segments with no mesh or finished skeleton (mesh or skeleton not run, no mesh and no skeleton, never finished)")
    for (k in names(grp)) put(sprintf("skeleton_excluded_%s_banc", k), big(sum(X$reason %in% grp[[k]])),
                              sprintf("BANC segments with no split skeleton: %s (reason column). %s. Methods.", what[[k]], fsk))
    put("skeleton_excluded_unexplained_banc", big(sum(!X$reason %in% unlist(grp))),
        sprintf("BANC segments with no split skeleton whose reason falls in none of the groups above. %s. Methods.", fsk))
    fsd <- "data/derived/supplemental_data/supplemental_data_np_banc.csv.gz"
    if (file.exists(fsd)) {
      sd <- utils::read.csv(fsd, colClasses = c(root_id = "character"))
      m <- match(X$id, sd$root_id)
      put("skeleton_excluded_np_dcv_pct_banc", pc2(sum(sd$np_dcv_count[m], na.rm = TRUE) / sum(sd$np_dcv_count)),
          sprintf("BANC: share of all BANC NP-DCVs (whole-cell, %s per-neuron table) held by the segments with no split skeleton (%s of %s matched by id). Methods.",
                  fsd, big(sum(!is.na(m))), big(nrow(X))))
    } else warning("numbers_presyn_placement: ", fsd, " missing -- skeleton_excluded_np_dcv_pct_banc left out")
    fco <- "data/derived/presynapse/presyn_pools_cohort.csv"
    if (file.exists(fco)) {
      co <- utils::read.csv(fco, colClasses = c(id = "character"), stringsAsFactors = FALSE); co <- co[co$dataset == "banc", ]
      put("placement_cohort_neurons_banc", big(nrow(co)), sprintf("BANC neurons in the Figure 3 cohort. %s (R/process/presyn_pools_measure.R). Methods.", fco))
      put("placement_cohort_no_skeleton_banc", big(sum(co$id %in% X$id)), sprintf("BANC Figure 3 cohort neurons with no split skeleton (%s, source none). Methods.", fsk))
    } else warning("numbers_presyn_placement: ", fco, " missing -- placement cohort rows left out")
  } else warning("numbers_presyn_placement: ", fsk, " missing -- skeleton exclusion rows left out")
  # cytoneme census: BANC neurons left out for want of a skeleton (the primary neurite is removed along the skeleton)
  fcn <- "data/derived/cytoneme_census/census_neurons_banc.csv.gz"
  if (file.exists(fcn)) {
    cn <- utils::read.csv(fcn, colClasses = c(id = "character"), stringsAsFactors = FALSE)
    put("cyt_census_no_skeleton_banc", big(sum(cn$status == "no_swc")),
        sprintf("BANC census cohort neurons left out of the cytoneme census for want of a skeleton (status no_swc; %s measured). %s (python/cytonemes/cytoneme_census_summary.py). Methods.", big(sum(cn$status == "ok")), fcn))
  } else warning("numbers_presyn_placement: ", fcn, " missing -- cyt_census_no_skeleton_banc left out")
})
