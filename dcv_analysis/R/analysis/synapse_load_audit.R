#!/usr/bin/env Rscript
########################################################################
#### synapse_load_audit.R -- FAFB/BANC parity of "a DCV loads this synapse" ####
########################################################################
# Track synapse_load. The antennal-lobe PN -> receptor-neuron
# result (figure 3i,j) replicates pooled (FAFB 1.93x, BANC 1.48x, measured on
# the O2-port tables data/derived/al/al_pn_rn_dcv_synapse_{fafb,banc}.csv) but not by cell type or per neuron. Those
# tables use ALL detections, a 200 nm binary call, FAFB's row point and BANC's presyn point. This script asks
# whether the two datasets measure the same thing, using ONE code path (R/process/synapse_dcv_load.R).
#
# POPULATION: every AL neuron of both datasets -- receptor neurons (RN = ORN + HRN + TRN), PNs, LNs (cell_class,
# as R/analysis/al_dcv_questions.R). Synapse metrics on AL presynapses (neuropil == "AL").
# DETECTIONS: the 10-27 per-section pins reduced to one row per group_id (root from is_rep, position from the
# largest section; also the area-weighted centroid), NP = the triage NP-DCV call (np_dcv_flags). O2 only.
# PER SYNAPSE (AL presynapses of every AL neuron): for each point kind (FAFB: row; BANC: pre, post, row) and
# each detection set (np = NP, largest section; npc = NP, centroid; all = every detection, largest section;
# np_thin = NP thinned to 50% at random, seed 1): d_nn_nm, load_250, loaded_200.
#
# STAGES
#   --stage compute --dataset fafb|banc --out DIR     (on O2: source O2 script r_env.sh; ~1 CPU, 64 GB)
#       DIR/synapse_load_audit_<ds>_neurons.csv           one row per AL neuron
#       DIR/synapse_load_audit_<ds>_pn_al_synapses.csv.gz one row per PN AL presynapse x point kind
#       DIR/synapse_load_audit_<ds>_dnn_quantiles.csv     per class x point x detection set: d_nn quantiles, base rate
#   --stage merge --in data/derived/synapse_load --out data/derived/synapse_load [--pn-dir data/cache/synapse_load]
#       (local; the compute outputs are copied to --in, the per-synapse files (FAFB 18 MB, BANC 203 MB) to the
#       gitignored --pn-dir)
#       synapse_load_parity.csv               the FAFB/BANC parity table
#       synapse_load_al_fold_variants.csv     pooled PN->RN fold under each definition, 95% CI over PNs
#       synapse_load_al_type_repro.csv        type-level connection fold: left-right and FAFB-BANC rho
#   --stage local_vintage                   (local) data/derived/synapse_load/synapse_load_local_np_vintage.csv
suppressMessages({ library(dplyr); library(arrow) })
source("R/process/synapse_dcv_load.R")

args <- commandArgs(trailingOnly = TRUE)
.arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
STAGE <- .arg("stage", "compute"); DS <- .arg("dataset", "fafb"); OUT <- .arg("out", "data/derived"); IN <- .arg("in", OUT)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
AL_CLASSES <- c(ORN = "olfactory_receptor_neuron", HRN = "hygrosensory_receptor_neuron",
                TRN = "thermosensory_receptor_neuron", PN = "antennal_lobe_projection_neuron",
                LN = "antennal_lobe_local_neuron")
RN <- c("ORN", "HRN", "TRN")
MIN_SYN <- 30L          # SEG_MIN_SYN: PN needs >= 30 AL presynapses (as al_dcv_questions.R and the O2 port)
N_BOOT <- 2000L
.cls <- function(cc) { k <- names(AL_CLASSES)[match(cc, AL_CLASSES)]; ifelse(k %in% RN, "RN", k) }

if (STAGE == "compute") {
  t0 <- Sys.time(); .t <- function() round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  p <- f3r_paths(DS)
  meta <- arrow::read_feather(p$meta, as_data_frame = FALSE) %>%
    dplyr::transmute(id = as.character(.data[[p$meta_id]]), cell_class, cell_type, side) %>% dplyr::collect() %>%
    dplyr::distinct(id, .keep_all = TRUE)
  meta$class <- .cls(meta$cell_class)
  al <- meta %>% dplyr::filter(class %in% c("RN", "PN", "LN"))
  message(DS, ": AL neurons ", paste(names(table(al$class)), table(al$class), collapse = ", "))
  cab <- utils::read.csv("data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz", colClasses = "character")
  cab <- cab[cab$dataset %in% c(DS, toupper(DS)), ]
  message("np_dcv_count_cable_per_neuron columns: ", paste(names(cab), collapse = ", "), "; ", nrow(cab), " rows")

  CACHE <- .arg("cache", OUT)       # scratch cache of the two expensive reads, so a failed later step resumes
  fc <- file.path(CACHE, sprintf("synapse_load_audit_%s_det.rds", DS))
  if (file.exists(fc)) det <- readRDS(fc) else { det <- f3r_read_detections(DS, al$id, np = FALSE); saveRDS(det, fc) }
  message(.t(), " min: ", nrow(det), " detections, ", sum(det$is_np), " NP")
  set.seed(1)
  det_np <- det[det$is_np, ]; det_thin <- det_np[stats::runif(nrow(det_np)) < 0.5, ]
  pts <- if (DS == "banc") c("pre", "post", "row") else "pre"
  canon <- if (DS == "banc") "pre" else "row"     # the point each dataset's figure-3 tables used (FAFB has one)
  fs <- file.path(CACHE, sprintf("synapse_load_audit_%s_syn.rds", DS))
  if (file.exists(fs)) syn <- readRDS(fs) else {
    syn <- dplyr::bind_rows(lapply(pts, function(k) f3r_read_synapses(DS, al$id, point = k))); saveRDS(syn, fs) }
  message(.t(), " min: ", nrow(syn), " synapse rows (all point kinds), ", dplyr::n_distinct(syn$pre), " pre neurons")
  syn$post_class <- meta$class[match(syn$post, meta$id)]
  syn$post_class[is.na(syn$post_class)] <- "other"
  syn$al <- syn$neuropil %in% "AL"
  sa <- syn[syn$al, ]
  SETS <- list(np = list(d = det_np, xyz = c("x", "y", "z")), npc = list(d = det_np, xyz = c("xc", "yc", "zc")),
               all = list(d = det, xyz = c("x", "y", "z")), np_thin = list(d = det_thin, xyz = c("x", "y", "z")))
  for (s in names(SETS)) {
    lam <- if (s == "np") c(100, 250, 500) else 250
    r <- synapse_dcv_load(sa, SETS[[s]]$d, det_xyz = SETS[[s]]$xyz, lambda_nm = lam)
    sa[[paste0("dnn_", s)]] <- r$d_nn_nm; sa[[paste0("load_", s)]] <- r$load_250; sa[[paste0("l200_", s)]] <- r$loaded_200
    sa[[paste0("b1_", s)]] <- r$n_band1; sa[[paste0("b2_", s)]] <- r$n_band2
    if (s == "np") { sa$trunc_np <- r$trunc_nm; sa$load100_np <- r$load_100; sa$load500_np <- r$load_500
      sa$n100_np <- r$n_within_100; sa$n300_np <- r$n_within_300; sa$btrunc_np <- r$band_truncated }
    message(.t(), " min: scored set ", s)
  }
  sa$class <- al$class[match(sa$pre, al$id)]

  # --- per neuron
  nd <- det %>% dplyr::group_by(root) %>% dplyr::summarise(n_det_all = dplyr::n(), n_det_np = sum(is_np),
        med_sec = stats::median(n_sec), med_shift_nm = stats::median(sqrt((x - xc)^2 + (y - yc)^2 + (z - zc)^2)), .groups = "drop")
  ns <- syn %>% dplyr::filter(point == canon) %>% dplyr::group_by(pre) %>%
    dplyr::summarise(n_presyn = dplyr::n(), n_presyn_al = sum(al), .groups = "drop")
  nm <- sa %>% dplyr::filter(point == canon) %>% dplyr::group_by(pre) %>% dplyr::summarise(
    med_dnn_np = stats::median(dnn_np), rate200_np = mean(l200_np), mean_load_np = mean(load_np),
    rate200_all = mean(l200_all), .groups = "drop")
  neu <- al %>% dplyr::select(id, class, cell_type, side) %>%
    dplyr::left_join(nd, by = c(id = "root")) %>% dplyr::left_join(ns, by = c(id = "pre")) %>% dplyr::left_join(nm, by = c(id = "pre")) %>%
    dplyr::mutate(dataset = DS, n_det_all = dplyr::coalesce(n_det_all, 0L), n_det_np = dplyr::coalesce(n_det_np, 0L))
  idc <- intersect(c("id", "root_id", "root"), names(cab))[1]
  neu$cable_um <- suppressWarnings(as.numeric(cab$cable_um[match(neu$id, cab[[idc]])]))
  ncol_ref <- intersect(c("n_np", "n_dcv_np", "np_dcv", "n_np_dcv"), names(cab))[1]
  neu$n_np_ref <- if (is.na(ncol_ref)) NA_real_ else suppressWarnings(as.numeric(cab[[ncol_ref]][match(neu$id, cab[[idc]])]))
  utils::write.csv(neu, file.path(OUT, sprintf("synapse_load_audit_%s_neurons.csv", DS)), row.names = FALSE)

  # --- distance quantiles per class x point x set (AL presynapses)
  qs <- c(.05, .1, .25, .5, .75, .9)
  dq <- dplyr::bind_rows(lapply(names(SETS), function(s) sa %>% dplyr::group_by(class, point) %>% dplyr::group_modify(function(g, k) {
    d <- g[[paste0("dnn_", s)]]; data.frame(set = s, n_syn = nrow(g), n_neurons = dplyr::n_distinct(g$pre),
      share_no_own_dcv = mean(!is.finite(d)), rate200 = mean(d <= 200), mean_load250 = mean(g[[paste0("load_", s)]]),
      band1_occupancy = mean(g[[paste0("b1_", s)]] >= 1), band1_mean = mean(g[[paste0("b1_", s)]]),
      band2_occupancy = mean(g[[paste0("b2_", s)]] >= 1), band2_mean = mean(g[[paste0("b2_", s)]]),
      t(stats::setNames(stats::quantile(d, qs, names = FALSE), paste0("q", qs * 100))))
  }))) %>% dplyr::mutate(dataset = DS)
  utils::write.csv(dq, file.path(OUT, sprintf("synapse_load_audit_%s_dnn_quantiles.csv", DS)), row.names = FALSE)

  # --- PN AL presynapses, per synapse
  pn <- sa %>% dplyr::filter(class == "PN") %>%
    dplyr::select(pre, post, post_class, point, x, y, z, dplyr::starts_with("dnn_"), dplyr::starts_with("load_"),
                  dplyr::starts_with("l200_"), dplyr::starts_with("b1_"), dplyr::starts_with("b2_"),
                  dplyr::any_of(c("load100_np", "load500_np", "n100_np", "n300_np", "btrunc_np")), trunc_np) %>% dplyr::mutate(dataset = DS)
  readr::write_csv(pn, file.path(OUT, sprintf("synapse_load_audit_%s_pn_al_synapses.csv.gz", DS)))
  message(.t(), " min: done; ", nrow(pn), " PN AL presynapse rows; median distance of the k-th (256th) own NP-DCV ",
          round(stats::median(pn$trunc_np[is.finite(pn$trunc_np)])), " nm")
}

if (STAGE == "merge") {
  PN_DIR <- .arg("pn-dir", "data/cache/synapse_load")
  rd <- function(f) utils::read.csv(file.path(IN, f), colClasses = c(id = "character"))
  neu <- dplyr::bind_rows(lapply(c("fafb", "banc"), function(d) rd(sprintf("synapse_load_audit_%s_neurons.csv", d))))
  pn  <- dplyr::bind_rows(lapply(c("fafb", "banc"), function(d) readr::read_csv(file.path(PN_DIR, sprintf("synapse_load_audit_%s_pn_al_synapses.csv.gz", d)),
                                  col_types = readr::cols(pre = "c", post = "c", point = "c", dataset = "c", post_class = "c", btrunc_np = "l", l200_np = "l", l200_npc = "l", l200_all = "l", l200_np_thin = "l", .default = "d"))))
  pn$canon <- (pn$dataset == "fafb") | (pn$point == "pre")      # FAFB's one (presynaptic) point; BANC presyn point
  # ---- along-cable results joined onto the canonical rows (same pre, post, x, y, z)
  geo <- dplyr::bind_rows(lapply(c("fafb", "banc"), function(d) { f <- file.path(PN_DIR, sprintf("synapse_load_audit_%s_pn_geo.csv.gz", d))
    if (!file.exists(f)) return(NULL)
    readr::read_csv(f, col_types = readr::cols(pre = "c", post = "c", .default = "d")) %>% dplyr::mutate(dataset = d) }))
  if (nrow(geo)) {
    geo <- geo %>% dplyr::distinct(dataset, pre, post, x, y, z, .keep_all = TRUE)
    pn <- pn %>% dplyr::left_join(geo %>% dplyr::select(dataset, pre, post, x, y, z, dgeo_np, gb1_np, gb2_np, hb1_np, eb1_np),
                                  by = c("dataset", "pre", "post", "x", "y", "z"))
  }

  # ---- FAFB/BANC parity table
  .q <- function(v) sprintf("%.3g [%.3g-%.3g]", stats::median(v, na.rm = TRUE), stats::quantile(v, .25, na.rm = TRUE), stats::quantile(v, .75, na.rm = TRUE))
  par <- neu %>% dplyr::filter(is.finite(cable_um), cable_um > 0) %>% dplyr::group_by(dataset, class) %>% dplyr::summarise(
    n_neurons = dplyr::n(), n_types = dplyr::n_distinct(cell_type),
    np_share_of_detections = sum(n_det_np) / sum(n_det_all),
    np_dcv_per_um = .q(n_det_np / cable_um), all_dcv_per_um = .q(n_det_all / cable_um),
    presyn_rows_per_um = .q(n_presyn / cable_um),
    np_count_over_reference = sum(n_det_np, na.rm = TRUE) / sum(n_np_ref, na.rm = TRUE),
    largest_vs_centroid_shift_nm = .q(med_shift_nm), sections_per_detection = .q(med_sec), .groups = "drop")
  # matched cell types: BANC/FAFB ratio of type-median densities (types with >= 2 neurons in each dataset)
  mt <- neu %>% dplyr::filter(is.finite(cable_um), cable_um > 0, !is.na(cell_type)) %>% dplyr::group_by(dataset, class, cell_type) %>%
    dplyr::summarise(n = dplyr::n(), syn_um = stats::median(n_presyn / cable_um, na.rm = TRUE), np_um = stats::median(n_det_np / cable_um), .groups = "drop") %>%
    dplyr::filter(n >= 2) %>% tidyr::pivot_wider(id_cols = c(class, cell_type), names_from = dataset, values_from = c(syn_um, np_um)) %>% stats::na.omit()
  mts <- mt %>% dplyr::group_by(class) %>% dplyr::summarise(matched_types = dplyr::n(),
    banc_over_fafb_presyn_rows_per_um = stats::median(syn_um_banc / syn_um_fafb), banc_over_fafb_np_dcv_per_um = stats::median(np_um_banc / np_um_fafb), .groups = "drop")
  par <- par %>% dplyr::left_join(mts, by = "class")
  utils::write.csv(par, file.path(OUT, "synapse_load_parity.csv"), row.names = FALSE)
  print(as.data.frame(par))

  # ---- PN AL presynapse rows by partner class: BANC rows onto partners with no annotation ("other": unproofread
  # fragments) inflate its per-um presynapse density; FAFB's table holds almost none. Matched-type ratio of rows per um
  # onto IDENTIFIED partners (any annotated neuron) beside the all-row ratio.
  comp <- pn %>% dplyr::filter(canon) %>% dplyr::group_by(dataset, post_class) %>% dplyr::summarise(rows = dplyr::n(),
            distinct_posts = dplyr::n_distinct(post), .groups = "drop") %>% dplyr::group_by(dataset) %>% dplyr::mutate(share = rows / sum(rows)) %>% dplyr::ungroup()
  idp <- pn %>% dplyr::filter(canon) %>% dplyr::group_by(dataset, pre) %>% dplyr::summarise(rows = dplyr::n(), rows_identified = sum(post_class != "other"), .groups = "drop") %>%
    dplyr::left_join(neu %>% dplyr::select(dataset, pre = id, cell_type, cable_um), by = c("dataset", "pre")) %>% dplyr::filter(is.finite(cable_um), cable_um > 0) %>%
    dplyr::group_by(dataset, cell_type) %>% dplyr::summarise(n = dplyr::n(), all_um = stats::median(rows / cable_um), id_um = stats::median(rows_identified / cable_um), .groups = "drop") %>%
    dplyr::filter(n >= 2) %>% tidyr::pivot_wider(id_cols = cell_type, names_from = dataset, values_from = c(all_um, id_um)) %>% stats::na.omit()
  comp <- dplyr::bind_rows(comp, data.frame(dataset = "banc/fafb", post_class = c("matched PN types: AL rows per um, all partners", "matched PN types: AL rows per um, identified partners"),
    rows = NA, distinct_posts = nrow(idp), share = c(stats::median(idp$all_um_banc / idp$all_um_fafb), stats::median(idp$id_um_banc / idp$id_um_fafb))))
  utils::write.csv(comp, file.path(OUT, "synapse_load_pn_partner_composition.csv"), row.names = FALSE)
  print(as.data.frame(comp))

  # ---- PN population: >= MIN_SYN AL presynapses (as 3j); partners RN vs PN + LN
  ok_pn <- pn %>% dplyr::filter(canon) %>% dplyr::count(dataset, pre) %>% dplyr::filter(n >= MIN_SYN)
  pn <- pn %>% dplyr::semi_join(ok_pn, by = c("dataset", "pre"))
  .okc <- pn$canon & pn$post_class %in% c("RN", "PN", "LN")
  fa_rate <- mean(pn$dnn_np[.okc & pn$dataset == "fafb"] <= 200)
  r_banc <- f3r_calibrate_radius(pn$dnn_np[.okc & pn$dataset == "banc"], fa_rate)

  # ---- T-bar sites on the canonical point (complete linkage <= 200 nm; 300 nm sensitivity), polyady
  cn <- as.data.frame(pn[pn$canon, ])
  cn <- dplyr::bind_rows(lapply(split(cn, cn$dataset), al_tbar_sites, cut_nm = 200))
  s3 <- dplyr::bind_rows(lapply(split(cn[, c("dataset", "pre", "post", "x", "y", "z")], cn$dataset), al_tbar_sites, cut_nm = 300))
  cn$tbar300 <- s3$tbar_id[match(paste(cn$dataset, cn$pre, cn$post, cn$x, cn$y, cn$z), paste(s3$dataset, s3$pre, s3$post, s3$x, s3$y, s3$z))]
  utils::write.csv(cn %>% dplyr::filter(!duplicated(paste(dataset, tbar_id))) %>% dplyr::group_by(dataset) %>% dplyr::summarise(
      n_pairs = sum(tbar_n_rows), n_sites = dplyr::n(), mean_partners = mean(tbar_n_partners), median_partners = stats::median(tbar_n_partners),
      share_single_partner = mean(tbar_n_partners == 1), .groups = "drop") %>%
      dplyr::left_join(cn %>% dplyr::group_by(dataset) %>% dplyr::summarise(n_sites_300 = dplyr::n_distinct(tbar300), .groups = "drop"), by = "dataset"),
    file.path(OUT, "synapse_load_tbar_sites.csv"), row.names = FALSE)

  # ---- definitions (pair unit). Bands: 1 active zone <= 200 nm; 2 perisynaptic 200-1000 nm
  .v <- function(g, col) if (col %in% names(g)) g[[col]] else rep(NA_real_, nrow(g))
  defs <- list(
    b1_occupancy = function(g) .v(g, "b1_np") >= 1,            b1_mean = function(g) .v(g, "b1_np"),
    b1_occupancy_100 = function(g) .v(g, "n100_np") >= 1,      b1_mean_100 = function(g) .v(g, "n100_np"),
    b1_occupancy_300 = function(g) .v(g, "n300_np") >= 1,      b1_mean_300 = function(g) .v(g, "n300_np"),
    b2_occupancy = function(g) .v(g, "b2_np") >= 1,            b2_mean = function(g) .v(g, "b2_np"),
    b1_occupancy_thin50 = function(g) .v(g, "b1_np_thin") >= 1, b1_mean_thin50 = function(g) .v(g, "b1_np_thin"),
    b1_occupancy_alldet = function(g) .v(g, "b1_all") >= 1,    b1_mean_alldet = function(g) .v(g, "b1_all"),
    b1_occupancy_centroid = function(g) .v(g, "b1_npc") >= 1,
    b1_occupancy_ratematched = function(g) g$dnn_np <= ifelse(g$dataset == "banc", r_banc, 200),
    load250 = function(g) g$load_np, load100 = function(g) .v(g, "load100_np"), load500 = function(g) .v(g, "load500_np"),
    load250_thin50 = function(g) g$load_np_thin,
    geo_b1_occupancy = function(g) .v(g, "gb1_np") >= 1,       geo_b1_mean = function(g) .v(g, "gb1_np"),
    geo_b2_mean = function(g) .v(g, "gb2_np"),                 geo_and_3d_b1_mean = function(g) .v(g, "hb1_np"))
  set.seed(42)
  .fold <- function(sc, a, grp) {   # pooled ratio of means, a vs !a; 95% CI resampling PNs (grp)
    ok <- !is.na(sc); sc <- sc[ok]; a <- a[ok]; grp <- grp[ok]; if (!length(sc) || !any(a) || !any(!a)) return(NULL)
    ix <- split(seq_along(sc), grp)
    S <- t(vapply(ix, function(i) c(sum(sc[i][a[i]]), sum(a[i]), sum(sc[i][!a[i]]), sum(!a[i])), numeric(4)))
    f <- function(r) (sum(S[r, 1]) / sum(S[r, 2])) / (sum(S[r, 3]) / sum(S[r, 4]))
    b <- replicate(N_BOOT, f(sample.int(nrow(S), replace = TRUE)))
    data.frame(n_pn = nrow(S), n_units = length(sc), n_units_onto_rn = sum(a), mean_rn = mean(sc[a]), mean_other = mean(sc[!a]),
               fold = f(seq_len(nrow(S))), lo = stats::quantile(b, .025, names = FALSE), hi = stats::quantile(b, .975, names = FALSE))
  }
  g0 <- pn[pn$post_class %in% c("RN", "PN", "LN"), ]
  fv <- dplyr::bind_rows(lapply(split(g0, list(g0$dataset, g0$point), drop = TRUE), function(g)
    dplyr::bind_rows(lapply(names(defs), function(dn) { r <- .fold(as.numeric(defs[[dn]](g)), g$post_class == "RN", g$pre)
      if (is.null(r)) NULL else data.frame(dataset = g$dataset[1], point = g$point[1], unit = "pre-post pair", definition = dn, r) }))))
  # ---- site (T-bar) unit: a site is onto RN if any of its partners is a receptor neuron; site score = mean over its pairs
  cs <- cn[cn$post_class %in% c("RN", "PN", "LN"), ]
  site <- function(cs, key) cs %>% dplyr::group_by(dataset, pre, site = .data[[key]]) %>% dplyr::summarise(
    rn = any(post_class == "RN"), mixed = any(post_class == "RN") & any(post_class != "RN"), partners = dplyr::n_distinct(post),
    b1_mean = mean(b1_np), b1_occ = mean(b1_np >= 1) >= 0.5, b2_mean = mean(b2_np), load250 = mean(load_np), .groups = "drop")
  for (key in c("tbar_id", "tbar300")) {
    st <- site(cs, key); u <- if (key == "tbar_id") "T-bar site (200 nm)" else "T-bar site (300 nm)"
    for (ds in unique(st$dataset)) for (dn in c(b1_occupancy = "b1_occ", b1_mean = "b1_mean", b2_mean = "b2_mean", load250 = "load250")) {
      g <- st[st$dataset == ds, ]; r <- .fold(as.numeric(g[[dn]]), g$rn, g$pre)
      fv <- dplyr::bind_rows(fv, data.frame(dataset = ds, point = if (ds == "fafb") "row" else "pre", unit = u,
                                            definition = names(which(c(b1_occupancy = "b1_occ", b1_mean = "b1_mean", b2_mean = "b2_mean", load250 = "load250") == dn)), r))
    }
    if (key == "tbar_id") {
      # polyady: does it differ by partner class, and does loading track it? Then the fold within polyady strata.
      po <- st %>% dplyr::mutate(pstr = cut(partners, c(0, 1, 2, Inf), c("1", "2", "3+"))) %>% dplyr::group_by(dataset, rn) %>%
        dplyr::summarise(n_sites = dplyr::n(), mean_partners = mean(partners), share_mixed = mean(mixed), .groups = "drop")
      pl <- st %>% dplyr::mutate(pstr = cut(partners, c(0, 1, 2, Inf), c("1", "2", "3+"))) %>% dplyr::group_by(dataset, pstr) %>%
        dplyr::summarise(n_sites = dplyr::n(), share_onto_rn = mean(rn), b1_occupancy = mean(b1_occ), b1_mean = mean(b1_mean), b2_mean = mean(b2_mean), .groups = "drop")
      strat <- dplyr::bind_rows(lapply(split(st, list(st$dataset, cut(st$partners, c(0, 1, 2, Inf), c("1", "2", "3+"))), drop = TRUE), function(g) {
        r <- .fold(g$b1_mean, g$rn, g$pre); if (is.null(r)) NULL else data.frame(dataset = g$dataset[1], polyady = as.character(cut(g$partners[1], c(0, 1, 2, Inf), c("1", "2", "3+"))), r) }))
      utils::write.csv(po, file.path(OUT, "synapse_load_polyady_by_class.csv"), row.names = FALSE)
      utils::write.csv(pl, file.path(OUT, "synapse_load_polyady_loading.csv"), row.names = FALSE)
      utils::write.csv(strat, file.path(OUT, "synapse_load_al_fold_by_polyady.csv"), row.names = FALSE)
      print(as.data.frame(po)); print(as.data.frame(pl)); print(as.data.frame(strat))
    }
  }
  fv <- fv %>% dplyr::mutate(r_banc_ratematched_nm = r_banc, fafb_np_b1_occupancy = fa_rate)
  utils::write.csv(fv, file.path(OUT, "synapse_load_al_fold_variants.csv"), row.names = FALSE)
  print(as.data.frame(fv %>% dplyr::filter(point %in% c("row", "pre")) %>% dplyr::select(dataset, unit, definition, n_units, mean_rn, mean_other, fold, lo, hi)))

  # ---- type-level connection fold (quick check only; the full re-assessment is Phase 2)
  ty <- neu %>% dplyr::select(dataset, id, cell_type, side)
  rho <- function(a, b) suppressWarnings(stats::cor(a, b, method = "spearman", use = "complete.obs"))
  rr <- dplyr::bind_rows(lapply(c("b1_occupancy", "b1_mean", "b2_mean", "load250"), function(dn) {
    g <- pn %>% dplyr::filter(canon, post_class %in% c("RN", "PN", "LN")); g$sc <- as.numeric(defs[[dn]](g))
    g <- g %>% dplyr::left_join(ty, by = c("dataset", pre = "id")) %>%
      dplyr::group_by(dataset, cell_type, side) %>% dplyr::summarise(n_rn = sum(post_class == "RN"),
        m_rn = mean(sc[post_class == "RN"]), m_oth = mean(sc[post_class != "RN"]), .groups = "drop") %>%
      dplyr::filter(n_rn >= 20, m_oth > 0, m_rn > 0) %>% dplyr::mutate(log2_fold = log2(m_rn / m_oth))
    lr <- lapply(c("fafb", "banc"), function(d) { w <- tidyr::pivot_wider(g[g$dataset == d, c("cell_type", "side", "log2_fold")], names_from = side, values_from = log2_fold)
      w <- w[stats::complete.cases(w[, intersect(c("left", "right"), names(w))]), ]; c(n = nrow(w), rho = rho(w$left, w$right)) })
    tmd <- g %>% dplyr::group_by(dataset, cell_type) %>% dplyr::summarise(f = mean(log2_fold), .groups = "drop")
    tm <- tmd %>% tidyr::pivot_wider(names_from = dataset, values_from = f) %>% stats::na.omit()
    data.frame(definition = dn, fafb_lr_types = lr[[1]][["n"]], fafb_lr_rho = lr[[1]][["rho"]],
               banc_lr_types = lr[[2]][["n"]], banc_lr_rho = lr[[2]][["rho"]], fafb_banc_types = nrow(tm), fafb_banc_rho = rho(tm$fafb, tm$banc),
               fafb_types_above1 = sum(tmd$f[tmd$dataset == "fafb"] > 0), fafb_types = sum(tmd$dataset == "fafb"),
               banc_types_above1 = sum(tmd$f[tmd$dataset == "banc"] > 0), banc_types = sum(tmd$dataset == "banc"))
  }))
  utils::write.csv(rr, file.path(OUT, "synapse_load_al_type_repro.csv"), row.names = FALSE)
  print(rr)
}

if (STAGE == "local_vintage") {
  # Local only. Is the local FAFB per-detection table (data/fafb/fafb_783_cell_dcv_v2_detections.parquet, the
  # 10-21 NP carve-out) close enough to the figure-3 cut033 NP call to stand in for it? Compares per-neuron counts
  # with data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz (O2 script np_count_cable_per_neuron.py, cut033).
  #   --stage local_vintage  -> data/derived/synapse_load/synapse_load_local_np_vintage.csv
  cnt <- arrow::open_dataset(f3r_paths("fafb")$local) %>% dplyr::count(root_783) %>% dplyr::collect()
  ref <- utils::read.csv("data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz", colClasses = "character")
  ref <- ref[toupper(ref$dataset) == "FAFB", ]
  m <- arrow::read_feather(f3r_paths("fafb")$meta, as_data_frame = FALSE) %>%
    dplyr::transmute(id = as.character(fafb_783_id), cell_class) %>% dplyr::collect()
  v <- data.frame(id = ref$id, n_ref = as.numeric(ref$n_np), cable_um = as.numeric(ref$cable_um))
  v$n_local <- as.numeric(cnt$n[match(v$id, cnt$root_783)]); v$n_local[is.na(v$n_local)] <- 0
  v$class <- .cls(m$cell_class[match(v$id, m$id)])
  v$grp <- ifelse(v$class %in% c("RN", "PN", "LN"), v$class, "all_other")
  sm <- dplyr::bind_rows(v %>% dplyr::mutate(grp = "all"), v) %>% dplyr::filter(n_ref > 0) %>% dplyr::group_by(grp) %>% dplyr::summarise(
    n_neurons = dplyr::n(), total_local = sum(n_local), total_ref = sum(n_ref), ratio_total = sum(n_local) / sum(n_ref),
    median_ratio = stats::median(n_local / n_ref), q05_ratio = stats::quantile(n_local / n_ref, .05), q95_ratio = stats::quantile(n_local / n_ref, .95),
    rho = stats::cor(n_local, n_ref, method = "spearman"), .groups = "drop")
  utils::write.csv(sm, "data/derived/synapse_load/synapse_load_local_np_vintage.csv", row.names = FALSE)
  print(as.data.frame(sm))
}

if (STAGE == "geo") {
  # ALONG-CABLE loading (O2). After the mitochondria-placement convention (Science, doi 10.1126/science.ads6674):
  # objects are placed continuously on the presynaptic neuron's OWN skeleton, not at the nearest node, and distance is
  # measured along the cable. Each PN's skeleton edges are densified to <= GEO_STEP nm (so a point's projection is
  # within GEO_STEP/2 of its continuous position on the edge); every AL presynapse (canonical point) and every own
  # NP-DCV is placed at its nearest densified point; geodesic distances are path lengths in that tree. Only cable within
  # GEO_CUT nm (Euclidean) of the PN's AL presynapses is kept: a path no longer than GEO_CUT never leaves that ball, so
  # every geodesic distance <= GEO_CUT is exact, and longer ones (exp(-3000/250) < 1e-5) do not matter.
  #   --stage geo --dataset fafb|banc --cache <compute-stage cache dir> --out DIR --swc-dirs d1,d2
  #   -> DIR/synapse_load_audit_<ds>_pn_geo.csv.gz: pre, post, x, y, z, dgeo_np, loadgeo_np, gb1_np / gb2_np (own NP-DCVs
  #      within 200 nm / 200-1000 nm ALONG THE CABLE), hb1_np (within 200 nm along the cable AND in 3D: the active zone on
  #      the same stretch of cable), eb1_np (3D band 1 on the same DCV set, a check against the compute stage),
  #      off_syn_nm (distance of the synapse point to its placed skeleton point); and a per-PN log of the skeleton used.
  if (!requireNamespace("igraph", quietly = TRUE)) stop("geo stage needs the igraph package")
  GEO_STEP <- 50; GEO_CUT <- 3000
  SWC_DIRS <- strsplit(.arg("swc-dirs", ""), ",")[[1]]
  CACHE <- .arg("cache", OUT); canon <- if (DS == "banc") "pre" else "row"
  det <- readRDS(file.path(CACHE, sprintf("synapse_load_audit_%s_det.rds", DS))); det <- det[det$is_np, ]
  syn <- readRDS(file.path(CACHE, sprintf("synapse_load_audit_%s_syn.rds", DS)))
  p <- f3r_paths(DS)
  meta <- arrow::read_feather(p$meta, as_data_frame = FALSE) %>%
    dplyr::transmute(id = as.character(.data[[p$meta_id]]), cell_class) %>% dplyr::collect()
  pn_ids <- unique(meta$id[meta$cell_class %in% "antennal_lobe_projection_neuron"])
  sa <- syn[syn$point == canon & syn$neuropil %in% "AL" & syn$pre %in% pn_ids, ]
  keep <- names(which(table(sa$pre) >= MIN_SYN)); sa <- sa[sa$pre %in% keep, ]
  swc_of <- function(id) { f <- as.vector(outer(SWC_DIRS, paste0(id, c(".swc", "_split.swc")), file.path)); f[file.exists(f)][1] }
  skel_graph <- function(s, step = GEO_STEP) {
    N <- nrow(s); par <- match(s$p, s$n); ch <- which(!is.na(par))
    A <- as.matrix(s[ch, c("x", "y", "z")]); B <- as.matrix(s[par[ch], c("x", "y", "z")])
    L <- sqrt(rowSums((B - A)^2)); k <- pmax(1L, as.integer(ceiling(L / step))); ni <- k - 1L
    e <- rep(seq_along(ch), ni); tt <- sequence(ni) / k[e]
    P <- A[e, , drop = FALSE] + tt * (B[e, , drop = FALSE] - A[e, , drop = FALSE])
    first <- N + c(0L, cumsum(ni))[seq_along(ch)] + 1L
    se <- rep(seq_along(ch), k); pos <- sequence(k)
    from <- ifelse(pos == 1L, ch[se], first[se] + pos - 2L)
    to <- ifelse(pos == k[se], par[ch][se], first[se] + pos - 1L)
    list(xyz = rbind(as.matrix(s[, c("x", "y", "z")]), P), from = from, to = to, w = pmax(L[se] / k[se], 1e-6))
  }
  out <- list(); log <- list(); t0 <- Sys.time()
  for (id in keep) {
    f <- swc_of(id); s <- sa[sa$pre == id, ]
    if (is.na(f)) { log[[id]] <- data.frame(pre = id, swc = NA, n_syn = nrow(s)); next }
    source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM
    sk <- skel_graph(swc_prune_table(utils::read.table(f, comment.char = "#", col.names = c("n", "lab", "x", "y", "z", "r", "p")), cols = c("n", "x", "y", "z", "p")))
    S <- as.matrix(s[, c("x", "y", "z")])
    near <- nabor::knn(S, sk$xyz, k = 1)$nn.dists[, 1] <= GEO_CUT            # cable within GEO_CUT of an AL presynapse
    ids <- which(near); m <- match(seq_len(nrow(sk$xyz)), ids)
    ok <- !is.na(m[sk$from]) & !is.na(m[sk$to])
    g <- igraph::graph_from_edgelist(cbind(m[sk$from][ok], m[sk$to][ok]), directed = FALSE)
    g <- igraph::add_vertices(g, max(0, length(ids) - igraph::vcount(g)))
    igraph::E(g)$weight <- sk$w[ok]
    X <- sk$xyz[ids, , drop = FALSE]
    ps <- nabor::knn(X, S, k = 1); sn <- ps$nn.idx[, 1]
    d <- det[det$root == id, ]
    dg <- rep(Inf, nrow(s)); lg <- rep(0, nrow(s)); gb1 <- gb2 <- hb1 <- eb1 <- rep(0, nrow(s))
    if (nrow(d)) {
      D <- as.matrix(d[, c("x", "y", "z")])
      dd <- nabor::knn(S, D, k = 1)$nn.dists[, 1]; D <- D[dd <= GEO_CUT, , drop = FALSE]
      if (nrow(D)) {
        dn <- nabor::knn(X, D, k = 1)$nn.idx[, 1]; un <- unique(dn); cu <- match(dn, un)
        us <- unique(sn); D2 <- rowSums(D^2)
        for (ch in split(us, ceiling(seq_along(us) / 300))) {
          M <- igraph::distances(g, v = ch, to = un, weights = igraph::E(g)$weight)
          r <- match(sn, ch); h <- which(!is.na(r))
          Mx <- M[r[h], cu, drop = FALSE]                                     # synapse x DCV, along the cable
          E <- sqrt(pmax(outer(rowSums(S[h, , drop = FALSE]^2), D2, "+") - 2 * S[h, , drop = FALSE] %*% t(D), 0))   # Euclidean
          dg[h] <- apply(Mx, 1, min); lg[h] <- rowSums(exp(-Mx / F3R_LAMBDA_NM))
          gb1[h] <- rowSums(Mx <= F3R_AZ_NM); gb2[h] <- rowSums(Mx > F3R_AZ_NM & Mx <= F3R_PERI_NM)
          hb1[h] <- rowSums(Mx <= F3R_AZ_NM & E <= F3R_AZ_NM)                # active zone AND same stretch of cable
          eb1[h] <- rowSums(E <= F3R_AZ_NM)                                   # Euclidean band 1 on the same DCV set (check)
        }
      }
    }
    out[[id]] <- data.frame(pre = s$pre, post = s$post, x = s$x, y = s$y, z = s$z, dgeo_np = dg, loadgeo_np = lg,
                            gb1_np = gb1, gb2_np = gb2, hb1_np = hb1, eb1_np = eb1, off_syn_nm = ps$nn.dists[, 1])
    log[[id]] <- data.frame(pre = id, swc = f, n_syn = nrow(s))
  }
  res <- dplyr::bind_rows(out); lg <- dplyr::bind_rows(log)
  readr::write_csv(res, file.path(OUT, sprintf("synapse_load_audit_%s_pn_geo.csv.gz", DS)))
  utils::write.csv(lg, file.path(OUT, sprintf("synapse_load_audit_%s_pn_geo_log.csv", DS)), row.names = FALSE)
  message(sprintf("geo %s: %d of %d PNs with a skeleton, %d synapses; median synapse-to-skeleton offset %.0f nm; %.1f min",
                  DS, sum(!is.na(lg$swc)), nrow(lg), nrow(res), stats::median(res$off_syn_nm),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
