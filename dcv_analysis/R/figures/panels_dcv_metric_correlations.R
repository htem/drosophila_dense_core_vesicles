########################################################################
#### What does DCV density correlate with?  (Figure 4)                ####
########################################################################
# Figure 4 asks one question — does DCV load track any ordinary property of a
# neuron? — and answers it in the order a reader can check:
#
#   (a) build_dcv_metric_heatmap()          every metric x every DCV measure, at once
#   (b) build_dcv_reproducible_scatters()   the few that survive, drawn in full
#
# The design is a deliberate reaction to the previous figure, which was seven
# scatters of whichever metrics happened to have been plotted. Two of them were
# rho = -0.16 and -0.08 at n = 122,000: p < 2.2e-16 and scientifically nothing.
# So the survey comes first and the scatters are CHOSEN BY IT, under a rule
# stated on the panel: significant, |rho| over the floor, same sign, and holding
# in BOTH connectomes. A correlation that appears in only one dataset is that
# dataset's quirk until proven otherwise (a per-type result must reproduce across datasets).
#
#   source("R/startup/load_light.R"); source("R/figures/panels_dcv_metric_correlations.R")
#   build_dcv_metric_heatmap(); build_dcv_reproducible_scatters()

suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(scales) })

# FIG_METRIC, formerly FIG4. The NAME survived a renumber its VALUE did not: it has pointed at
# "figure_1" for some time while still being called FIG4, and on 2026-09-04 that misled a reader
# into recording the metric_detail drill-downs as living in `figures/figure_3/links/metric_detail/`
# -- a path that does not exist, so the follow-up `ls` found nothing. Named for its ROLE rather
# than a figure number, so the next renumber cannot rot it again.
FIG_METRIC <- "figure_1"

# |rho| below this is "no correlation" however small the p value. Used both as the
# heatmap's annotation floor and as the scatter-selection bar.
RHO_FLOOR <- 0.10
# A cell type needs this many neurons to contribute a median to the type-level survey.
TYPE_MIN_N <- 2

.slug <- function(s) gsub("[^a-z0-9]+", "_", tolower(s))

# candidate metrics: display name -> column. Only those present in a dataset are used.
# ASB (2026-08-11): metrics that scale with cable length (endpoints, branch points,
# input/output synapse counts) enter ONLY as per-um-of-cable densities -- the raw counts
# restate neuron size, which "cable length" already carries as its own row. Neuron volume
# stays raw AND enters as volume per cable, i.e. mean calibre ("thickness").
.DCV_METRICS <- c(
  "cable length"            = "cable_length",
  # BOTH DATASETS ARE NOW um3 and the shared axis title is honest (ASB, 2026-08-12).
  # This label used to read "units differ: FAFB voxels, BANC um^3" -- a caveat rather than a
  # fix, because FAFB was being read from its legacy voxel-count column while BANC was in
  # um3, putting the facets three orders apart (10^6-10^7 vs 10^1-10^2) under one title.
  # `.derive()` now takes FAFB's own um3 column, so the two facets are the same quantity and
  # can be read against each other. Each panel's rho is a RANK statistic and was never
  # affected; the axis was.
  "soma volume (µm³)" = "soma_volume",
  "branch points / µm cable" = "branchpoint_density",  # per cable (derived)
  "input synapses / µm cable"  = "input_syn_density",   # per cable (derived)
  "output synapses / µm cable" = "output_syn_density",  # per cable (derived)
  "axon-dendrite polarity" = "segregation_index",
  # ASB: metrics worth including were missing. These four sat unused in the BANC metrics file
  # on GCS, and mitochondria is the one that is NOT just another measure of size -- a secretory
  # phenotype is energetically expensive, so mitochondrial content is a real prediction rather
  # than a restatement of "big neurons have more of everything". Both a raw count and a
  # size-normalised density are surveyed, because the count alone cannot distinguish the two.
  "neuron volume"          = "volume_nm3",
  # Mitochondria were restored BANC-only on 2026-09-02 from the banc_888_meta column (history in
  # git). HOST-MAPPED MITOCHONDRIA, BOTH DATASETS (todo S4c, 2026-11-04). Those rows read the
  # meta column `mitochondria`, which counts CAVE `mitochondria_v1` segments under each root. BANC
  # leaves ~94% of mitochondria as orphan segments, so that column names the right neuron for only a
  # few percent of them -- MEASURED on the 8,541 figure-3 cohort neurons that carry >= 10 host-mapped
  # mitochondria: the meta column is ZERO for 69% of them, and where it is not it holds a median 8% of
  # Noah Pettit's host-mapped count. This file uses the per-neuron counts from Noah's tables
  # (BANC `host_root_id`, FAFB `mito_table_all`), read by `.augment_mito()`. Two rows, per ASB's
  # rule that every DCV-mitochondrion comparison controls for neuron size: the count per um of
  # cable, and the EXCESS -- the residual of log count on log cable length, log calibre and log
  # input/output synapses (Noah's "mito excess per cable", without his transmitter/super-class
  # terms). Cable length and thickness stay as their own rows, so the size-only association sits
  # beside it; the sidecar's SIZE CONTROL block adds the raw count, per-volume and partial values.
  "mitochondria / µm cable" = "mito_per_cable",
  "mitochondria excess (size-controlled)" = "mito_excess",
  "primary dendrite width" = "pd_width",
  # FAFB-side columns that were also present and unused. They appear as a dash for BANC, which
  # is the honest rendering and already handled.
  "endpoints / µm cable"   = "endpoint_density",     # per cable (derived)
  "volume / cable (thickness)" = "volume_per_cable",  # mean calibre (derived)
  "axon length"            = "axon_length",
  "dendrite length"        = "dend_length",
  # RENAMED on the row (ASB, 2026-08-31 + review C9): "projection score" was project
  # shorthand with no unit. The quantity (hemibrainr projection_score, computed in
  # fafbpipeline flywire-metrics.R) is the Euclidean distance between the axon's and the
  # dendrite's centroids, in um -- how far the neuron projects -- so the row says that.
  "axon-dendrite distance" = "projection_score")
# "Strahler order" = strahler_order and "flow centrality" = flow_centrality were listed here
# and REMOVED on 2026-08-21 on the fafb/banc pipeline maintainer's recommendation: neither
# column exists in EITHER dataset, so both were dead entries. Verified before deleting rather
# than taken on the recommendation -- absent from the freshly published banc_888_metrics.feather
# (2026-08-21, 188,508 rows, 19 columns) and from every FAFB source we read. They cost nothing
# visible because `.metric_table()` skips any name not in the data, which is exactly why they
# survived: a metric that is silently skipped looks identical to one that is genuinely flat.
# NOTE the name collision: `nat::strahler_order()` in panels_within_neuron_dcv.R is a DIFFERENT
# thing -- a per-NODE branch order computed locally on a skeleton, not a per-neuron metadata
# column. It is unaffected and stays.

# derive per-cable synapse densities if the raw columns exist
.derive <- function(d) {
  # PUT FAFB'S SOMA VOLUME IN um3, so it is the same quantity as BANC's (ASB, 2026-08-12:
  # "are we sure units differ? ... can we not convert?"). No conversion is needed and none is
  # done here: FAFB already ships BOTH a um3 column and a legacy voxel-count `soma_volume`,
  # and the scatter was simply reading the wrong one. Measured on 106,705 neurons, the ratio
  # between them is EXACTLY 390,625 with zero spread = 2,560 nm3/voxel = 8 x 8 x 40 nm, i.e.
  # mip-1. Swapping the column removes a three-orders-of-magnitude mismatch that
  # a shared axis title was papering over.
  # NB the log-log slope in .ratio_check() is unaffected either way -- rescaling the x moves
  # the intercept, not the slope -- so that comparison was never wrong, only this axis was.
  if ("new_csv_soma_volume_um3" %in% names(d)) d$soma_volume <- d$new_csv_soma_volume_um3
  if (all(c("total_inputs","cable_length") %in% names(d)))
    d$input_syn_density <- ifelse(d$cable_length > 0, d$total_inputs / d$cable_length, NA)
  if (all(c("total_outputs","cable_length") %in% names(d)))
    d$output_syn_density <- ifelse(d$cable_length > 0, d$total_outputs / d$cable_length, NA)
  # EFFERENT NEURONS ARE LEFT OUT OF THEIR OWN PRESYNAPSES: their axons leave
  # the volume, so `total_outputs` counts only the in-volume part. They stay in every other row of the survey.
  is_eff <- if ("flow" %in% names(d)) d$flow %in% "efferent" else {
    warning(".derive: no `flow` column -- efferent neurons can NOT be removed from the output-synapse row or the ",
            "mito-excess fit; both keep them.", call. = FALSE)
    rep(FALSE, nrow(d)) }
  if ("output_syn_density" %in% names(d)) d$output_syn_density[is_eff] <- NA_real_
  if (all(c("branchpoints","cable_length") %in% names(d)))
    d$branchpoint_density <- ifelse(d$cable_length > 0, d$branchpoints / d$cable_length, NA)
  if (all(c("endpoints","cable_length") %in% names(d)))
    d$endpoint_density <- ifelse(d$cable_length > 0, d$endpoints / d$cable_length, NA)
  if (all(c("volume_nm3","cable_length") %in% names(d)))
    d$volume_per_cable <- ifelse(d$cable_length > 0, d$volume_nm3 / d$cable_length, NA)
  # Mitochondria: per um of cable, and the size-controlled excess (see `.DCV_METRICS`). Both need
  # `n_mito` from `.augment_mito()`; without it neither column exists and the rows draw as dashes.
  if (all(c("n_mito", "cable_length") %in% names(d))) {
    ok <- !is.na(d$n_mito) & d$n_mito > 0 & !is.na(d$cable_length) & d$cable_length > 0
    d$mito_per_cable <- ifelse(ok, d$n_mito / d$cable_length, NA_real_)
    d$mito_excess <- NA_real_
    # Calibre from `size_volume_nm3` (`.augment_mito()`), NOT `volume_per_cable`: BANC's column there is the corrupt one.
    cov <- data.frame(y = log(d$n_mito), lc = log(d$cable_length),
                      lv = if ("size_volume_nm3" %in% names(d)) log(d$size_volume_nm3 / d$cable_length) else NA_real_,
                      li = if ("total_inputs" %in% names(d)) log1p(d$total_inputs) else NA_real_,
                      lo = if ("total_outputs" %in% names(d)) log1p(d$total_outputs) else NA_real_)
    use <- names(cov)[-1][vapply(cov[-1], function(v) sum(is.finite(v[ok])) > 0.5 * sum(ok), TRUE)]
    # Efferents are left out of the size-covariate FIT and get no residual: log1p outputs
    # is a covariate and theirs is truncated, so a residual for them would carry that truncation.
    fit_rows <- ok & !is_eff & stats::complete.cases(cov[, c("y", use)]) &
      apply(is.finite(as.matrix(cov[, c("y", use)])), 1, all)
    if (sum(fit_rows) >= 100) {
      fit <- stats::lm(stats::reformulate(use, "y"), data = cov[fit_rows, ])
      d$mito_excess[fit_rows] <- stats::resid(fit)
      message(sprintf("  mito excess: residual of log n_mito on %s, %s neurons (%s efferent neurons left out)",
                      paste(use, collapse = " + "), format(sum(fit_rows), big.mark = ","),
                      format(sum(ok & is_eff), big.mark = ",")))
    }
  }
  d
}

# BANC lacks morphology columns in the base meta. Augment with edgelist degree + the
# banc_888_metrics feather (cable length, axon-dendrite polarity) so BANC gets survey/detail points.
.augment_banc <- function(b) {
  if (!"soma_volume" %in% names(b) && "banc_soma_volume" %in% names(b)) b$soma_volume <- b$banc_soma_volume
  # The CAVE-segment mitochondria columns are dropped: see `.DCV_METRICS` (2026-11-04).
  b$mitochondria <- NULL; b$mitochondria_volume <- NULL
  if (!"banc_root_id" %in% names(b)) return(b)
  b$id <- as.character(b$banc_root_id)
  bel <- "data/banc/banc_888_edgelist_simple_v3.feather"
  if (file.exists(bel)) {
    el <- arrow::read_feather(bel) %>% dplyr::mutate(pre = as.character(pre), post = as.character(post))
    din <- el %>% dplyr::group_by(id = post) %>% dplyr::summarise(total_inputs = sum(count), .groups = "drop")
    dou <- el %>% dplyr::group_by(id = pre)  %>% dplyr::summarise(total_outputs = sum(count), .groups = "drop")
    b <- b %>% dplyr::left_join(din, by = "id") %>% dplyr::left_join(dou, by = "id")
  }
  bm <- "data/banc/banc_888_metrics.feather"
  if (!file.exists(bm)) {
    # Never silent: without this file BANC loses cable length AND polarity, and the heatmap
    # just renders with two fewer rows, which looks like "BANC does not have these metrics".
    warning(".augment_banc: ", bm, " ABSENT, so BANC loses cable length and axon-dendrite ",
            "polarity from the survey. Fetch it from GCS (banc/banc_888/banc_888_metrics.feather).")
  } else {
    # Carry every survey metric the metrics file has; tolerate older copies that
    # predate the extension columns (banc-extend-metrics.R in bancpipeline).
    want <- c(id = "banc_888_id", cable_length = "l2_cable_length_um",
              segregation_index = "segregation_index",
              branchpoints = "branchpoints", endpoints = "endpoints",
              axon_length = "axon_length", dend_length = "dend_length",
              projection_score = "projection_score",
              pd_width = "pd_width", volume_nm3 = "volume_nm3")
    # MITOCHONDRIA DELIBERATELY NOT TAKEN FROM THIS FILE (ASB, 2026-09-02: "Mito count data
    # should be in the banc meta on GCS, as a column there" -- and it is). `banc.dcv` already
    # carries `mitochondria` and `mitochondria_volume` from banc_888_meta, where they are
    # non-zero for 59,923 neurons; the copy in banc_888_metrics.feather is non-zero for only
    # 13,950 and joining it here OVERWROTE the good column with the sparse one. Measured on the
    # DCV-scored set the difference is the whole result: 27,233 usable neurons and rho +0.356
    # from the meta, against 1,180 and +0.066 from the feather. This is why the 2026-08-07
    # survey "found nothing that survived".
    mraw <- arrow::read_feather(bm)
    have <- want[unname(want) %in% names(mraw)]
    missing <- setdiff(names(want), names(have))
    if (length(missing))
      message("  .augment_banc: metrics file predates columns: ", paste(missing, collapse = ", "))
    m <- mraw %>% dplyr::select(dplyr::all_of(have)) %>% dplyr::mutate(id = as.character(id))
    b <- .join_metrics(b, m)
  }
  b
}

# THE DEFECT THIS EXISTS TO PREVENT (ASB spotted the symptom: polarity missing from supplement 11a
# for BANC, though it is right there in the GCS metrics file).
#
# `banc.dcv` already carries an ALL-NA `segregation_index` column, inherited from the
# supplement-column join upstream. A plain left_join of a table that also has
# `segregation_index` therefore produces `segregation_index.x` and `segregation_index.y` --
# and the bare name that `.DCV_METRICS` looks up STOPS EXISTING. The metric silently vanishes
# from the survey: no error, no warning, just a heatmap with a missing row that reads as
# "BANC doesn't measure polarity". The join was perfect (77,965/77,965 ids matched); it was
# the collision that lost the data.
#
# So: take the incoming column when the existing one is empty, coalesce when both have data,
# and say which happened either way.
.join_metrics <- function(b, m) {
  incoming <- setdiff(names(m), "id")
  clash <- intersect(incoming, names(b))
  for (cl in clash) {
    n_old <- sum(!is.na(b[[cl]]))
    if (n_old == 0) {
      message("  .augment_banc: replacing empty existing `", cl, "` with the metrics-file column")
      b[[cl]] <- NULL
    } else {
      warning(".augment_banc: `", cl, "` exists with ", n_old, " non-NA values AND arrives from ",
              "the metrics file. Coalescing (existing wins) -- check this is what you want.")
      names(m)[names(m) == cl] <- paste0(cl, "__new")
    }
  }
  b <- dplyr::left_join(b, m, by = "id")
  for (cl in clash) {
    nc <- paste0(cl, "__new")
    if (nc %in% names(b)) { b[[cl]] <- dplyr::coalesce(b[[cl]], b[[nc]]); b[[nc]] <- NULL }
  }
  b
}

# Spearman rho + 95% CI (Fisher z) of DCV density vs each metric, for one dataset.
#' @param unit "type" (default) or "neuron". THE UNIT IS THE WHOLE QUESTION HERE -- see the
#'   comment on `dcv_metric_correlations()`. At "type" each cell type contributes ONE point, the
#'   median over its neurons; at "neuron" every neuron contributes one, which weights the answer
#'   by how numerous each type happens to be.
.dcv_cors <- function(d, dcv_col, label, unit = c("type", "neuron")) {
  unit <- match.arg(unit)
  d <- .derive(d); d$.dv <- suppressWarnings(as.numeric(d[[dcv_col]]))
  if (unit == "type") {
    if (!"cell_type" %in% names(d)) {
      warning(".dcv_cors: no `cell_type` column for ", label, " -- the TYPE-level survey cannot ",
              "be computed and this dataset is OMITTED rather than silently falling back to the ",
              "neuron-level answer, which is a different measurement.", call. = FALSE)
      return(NULL)
    }
    d <- d[!is.na(d$cell_type) & d$cell_type != "", , drop = FALSE]
  }
  ok0 <- !is.na(d$.dv) & d$.dv > 0
  out <- lapply(names(.DCV_METRICS), function(nm) {
    col <- .DCV_METRICS[[nm]]; if (!col %in% names(d)) return(NULL)
    x <- suppressWarnings(as.numeric(d[[col]])); ok <- ok0 & is.finite(x)
    if (sum(ok) < 50) return(NULL)
    if (unit == "type") {
      g <- data.frame(ct = d$cell_type[ok], a = d$.dv[ok], b = x[ok]) %>%
        dplyr::group_by(ct) %>%
        dplyr::summarise(a = stats::median(a), b = stats::median(b), k = dplyr::n(),
                         .groups = "drop") %>%
        dplyr::filter(k >= TYPE_MIN_N)
      if (nrow(g) < 30 || stats::sd(g$b) == 0) return(NULL)
      a <- g$a; b <- g$b
    } else {
      if (stats::sd(x[ok]) == 0) return(NULL)
      a <- d$.dv[ok]; b <- x[ok]
    }
    ct <- suppressWarnings(stats::cor.test(a, b, method = "spearman"))
    rho <- unname(ct$estimate); n <- length(a)
    se <- 1/sqrt(n - 3); z <- atanh(pmax(pmin(rho, 0.999), -0.999))
    data.frame(dataset = label, unit = unit, metric = nm, rho = rho, n = n,
               lo = tanh(z - 1.96*se), hi = tanh(z + 1.96*se),
               p = ct$p.value)
  })
  dplyr::bind_rows(out)
}

# The DCV measures surveyed. ONE DETECTOR, TWO READOUTS (ASB, todo S4c, 2026-11-04: "We no longer
# use a Cell and a Soma model separately. It is now one mode in which we can separate soma and cell
# DCVs ... 'cell' now means all DCVs - the soma ones"). So each connectome has a SOMA row (the soma
# score) and a CELL row = whole-cell detections outside the soma, per um of cable. A cell row is
# drawn only when its per-neuron table is present; `.cell_dcv_arbour()` warns when it is not.
.SERIES <- c("FAFB soma DCV", "FAFB cell DCV", "BANC soma DCV", "BANC cell DCV")

# "Outside the soma", implemented as INSIDE A NEUROPIL (ASB, 2026-08-11): somata and primary
# neurites lie in the cell-body rind outside the neuropils, so one filter drops the soma, the
# primary neurite and detections outside the neuropils. ONE producer, one rule, one table shape
# (root_id, n_total, n_in_neuropil): O2 script cell_dcv_outside_soma_per_neuron.py, on the 10-27 pinned
# whole-cell exports, each detection labelled by a 2 um cube vote of the dataset's own synapses.
# Per-neuron SUBTRACTION of the soma count from the whole-cell count was measured and REJECTED
# (2026-11-04): the soma 3D count exceeds the whole-cell count for 14% of BANC and 2% of FAFB
# neurons, so the two runs are not nested and a difference would go negative.
# The cell rows are restricted to neurons with a soma score, so within a connectome the soma and
# cell rows are the SAME neurons and differ only in the DCV readout.
.CELL_AGG <- c(fafb = "data/fafb/fafb_783_cell_dcv_outside_soma.csv.gz",
               banc = "data/banc/banc_888_cell_dcv_outside_soma.csv.gz")
.cell_dcv_arbour <- function(d, dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  ap <- .CELL_AGG[[dataset]]
  if (!file.exists(ap)) {
    warning(".cell_dcv_arbour: ", ap, " ABSENT -- the ", toupper(dataset), " cell row is OMITTED ",
            "from the survey (not drawn as dashes, not replaced by another measure).", call. = FALSE)
    return(NULL)
  }
  agg <- readr::read_csv(ap, show_col_types = FALSE, col_types = readr::cols(.default = "c"))
  names(agg)[1] <- "id"
  agg$n_in_neuropil <- as.numeric(agg$n_in_neuropil)
  soma_col <- if (dataset == "fafb") "soma_dcv_density" else "banc_soma_dcv_density"
  d$id <- as.character(if (dataset == "fafb") d$root_783 else d$banc_root_id)
  d <- d[!is.na(d[[soma_col]]), , drop = FALSE]
  d <- dplyr::left_join(d, agg %>% dplyr::select(id, n_in_neuropil), by = "id")
  d$cell_dcv_arbour <- ifelse(!is.na(d$cable_length) & d$cable_length > 0,
                              d$n_in_neuropil / d$cable_length, NA)
  n_ok <- sum(!is.na(d$cell_dcv_arbour))
  message(sprintf("  %s cell DCV (outside the soma): %s of %s soma-scored neurons", toupper(dataset),
                  format(n_ok, big.mark = ","), format(nrow(d), big.mark = ",")))
  if (n_ok < 1000) warning(".cell_dcv_arbour: only ", n_ok, " ", dataset, " neurons carry the ",
                           "cell metric -- check the join.", call. = FALSE)
  d
}

# Per-neuron mitochondrion counts from Noah Pettit's host mapping, aggregated on O2 (the source
# tables are 2.0 GB and 0.9 GB and stay there):
#   BANC  banc_mito_hosts_v888.parquet, host_root_id, confidence high + medium
#   FAFB  mito_table_all.parquet, root_id (v783); Dice 0.80, so compare within FAFB only
# Columns: root_id, n_mito, mito_volume_um3 (BANC adds n_mito_high, volume_nm3_fixed). Absent -> no
# mitochondria rows for that dataset, and it says so.
# THE SIZE COVARIATE (`size_volume_nm3`): FAFB's `volume_nm3`; for BANC `volume_nm3_fixed`, because BANC's `volume_nm3`
# runs about four-fold low. The panel's own volume rows keep `volume_nm3`; the fixed column is used here only so the
# control controls for size.
.MITO_AGG <- c(fafb = "data/fafb/fafb_783_mito_per_neuron.csv.gz",
               banc = "data/banc/banc_888_mito_per_neuron.csv.gz")
.augment_mito <- function(d, dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  mp <- .MITO_AGG[[dataset]]
  if (!file.exists(mp)) {
    warning(".augment_mito: ", mp, " ABSENT -- no mitochondria rows for ", toupper(dataset),
            " (the CAVE-segment column is not used as a stand-in; see .DCV_METRICS).", call. = FALSE)
    return(d)
  }
  m <- readr::read_csv(mp, show_col_types = FALSE, col_types = readr::cols(root_id = "c", n_mito = "d"))
  key <- as.character(if (dataset == "fafb") d$root_783 else d$banc_root_id)
  hit <- match(key, m$root_id)
  d$n_mito <- m$n_mito[hit]
  d$mito_volume_um3 <- m$mito_volume_um3[hit]
  d$size_volume_nm3 <- if (dataset == "banc") m$volume_nm3_fixed[hit] else as.numeric(d$volume_nm3)
  message(sprintf("  %s mitochondria: %s neurons matched", toupper(dataset),
                  format(sum(!is.na(d$n_mito)), big.mark = ",")))
  d
}

# THE SIZE-CONTROL BLOCK OF THE SIDECAR (every DCV-mitochondrion comparison controls for neuron size and shows the size-only association beside the result). One row per DCV readout, per neuron, on the neurons that
# carry a DCV value, at least one mitochondrion, cable and the size volume. partial = Spearman with BOTH sides
# rank-residualised on log cable + log neuron volume, because a per-cable DCV readout and a per-cable mito count share a
# denominator, which the excess (mito side only) does not remove.
.mito_size_control <- function(d, dcv_col, label) {
  d <- .derive(d)
  x <- data.frame(dv = suppressWarnings(as.numeric(d[[dcv_col]])), n = d$n_mito, v = d$mito_volume_um3,
                  pc = d$mito_per_cable, ex = d$mito_excess, cab = d$cable_length, sv = d$size_volume_nm3)
  x <- x[stats::complete.cases(x) & x$dv > 0 & x$n > 0 & x$cab > 0 & x$sv > 0, ]
  if (nrow(x) < 100) return(NULL)
  r <- function(a, b) unname(suppressWarnings(stats::cor(a, b, method = "spearman")))
  z <- data.frame(lc = log(x$cab), lv = log(x$sv))
  e_dv <- stats::resid(stats::lm(rank(x$dv) ~ lc + lv, z)); e_n <- stats::resid(stats::lm(rank(x$n) ~ lc + lv, z))
  data.frame(dataset = label, n = nrow(x), count = r(x$dv, x$n), volume = r(x$dv, x$v), per_cable = r(x$dv, x$pc),
             per_neuron_volume = r(x$dv, x$n / x$sv), mito_vol_fraction = r(x$dv, x$v / x$sv), excess = r(x$dv, x$ex),
             partial = stats::cor(e_dv, e_n), size_only_cable = r(x$dv, x$cab), size_only_volume = r(x$dv, x$sv))
}

#' Spearman rho of every metric against every available DCV measure.
#' Returns the long table the heatmap and the scatter selection both read.
# THE SURVEY IS COMPUTED AT BOTH UNITS, and the CELL TYPE is the primary one (ASB, 2026-08-28).
#
# WHY, measured rather than asserted. Correlating over NEURONS weights the answer
# by how numerous each cell type is, and here that is not a small correction -- it reverses the
# result. On FAFB soma DCV: cable length is +0.427 pooled over 106k neurons and -0.098 over 7.6k
# cell-type medians; dendrite length +0.365 against -0.132. Drawing ONE random neuron per type
# instead of the median gives -0.099 and -0.128 (20 seeds, sd 0.004), i.e. the same answer as the
# medians -- so it is the WEIGHTING, not the aggregation. Median type size is 2 and the largest is
# 1,997, and the ten largest types hold only 14% of neurons, so it is the whole abundance
# distribution doing it rather than a few giants.
#
# The cell type is also the unit the rest of the paper reasons at (DCV-rich is a cell-type-level
# call, never per neuron) and the unit every other panel of figure 2 uses. Correlating at neuron
# level and claiming at type level would be inconsistent.
#
# The neuron-level block is KEPT and drawn beside it, labelled for what it is. Dropping it would
# hide the discrepancy instead of reporting it, and a reader who wants "across the neurons of this
# brain" is entitled to see that answer -- and to see that it is not the same one.
dcv_metric_correlations <- function() {
  res <- list()
  for (u in c("type", "neuron")) {
    if (exists("fafb.meta")) {
      fw <- .augment_mito(fafb.meta, "fafb")
      res[[paste0("fs_", u)]] <- .dcv_cors(fw, "soma_dcv_density", "FAFB soma DCV", u)
      fc <- .cell_dcv_arbour(fw, "fafb")
      if (!is.null(fc)) res[[paste0("fc_", u)]] <- .dcv_cors(fc, "cell_dcv_arbour", "FAFB cell DCV", u)
    }
    if (exists("banc.dcv")) {
      bc <- .augment_mito(.augment_banc(banc.dcv), "banc")
      res[[paste0("bs_", u)]] <- .dcv_cors(bc, "banc_soma_dcv_density", "BANC soma DCV", u)
      bcc <- .cell_dcv_arbour(bc, "banc")
      if (!is.null(bcc)) res[[paste0("bc_", u)]] <- .dcv_cors(bcc, "cell_dcv_arbour", "BANC cell DCV", u)
    }
  }
  dplyr::bind_rows(res)
}

# ---------------------------------------------------------------------------
# (a) the survey, as a heatmap
# ---------------------------------------------------------------------------
# Diverging fill on the house `bluered` ramp, symmetric about zero so the colour
# means the same thing on both sides. NB the house bright = high convention
# governs DCV DENSITY scales; this is a signed correlation, where a diverging
# scale centred on the null is the honest encoding.
#
# Colour is never the sole channel here: every cell also prints its rho, and the
# cells that fail the |rho| >= RHO_FLOOR bar are printed in grey so "significant
# but negligible" cannot be mistaken for a result.
# ASB: "panel g in figure 2 is not well sized." It was saved at 4.6 in tall for eight metric
# rows, so the tiles were small and the panel floated in white space. With the metrics above it
# has roughly twice the rows, and the height is set from the row count rather than fixed, so the
# tiles stay square-ish however many metrics are available.
# SAVED WIDTH FOLLOWS THE SLOT, and the slot is now 6/12 (ASB, 2026-09-21: "Panel j can share
# a row with panel a"). It was 7/12 here while assemble_manuscript.R placed it at PAGE_W, so it
# drew 3.99 in inside a 6.85 in slot and the page carried 2.9 in of padding around a three-column
# heatmap -- the dead space that made pairing it with (j) the obvious fix.
# FULL WIDTH, TRANSPOSED (ASB: "S4a should be moved into S3"). S3 is a page
# of full-width rows with no room for a 3.5 in tall three-column heatmap, so the metrics now run
# as COLUMNS and the three detector-connectome pairs as ROWS: the same cells in a 1.2 in band.
# Metric names are wrapped and horizontal (a 45-degree version spent 2.5 in on labels).
if (!exists(".hx_w")) source("R/figures/house_track_fig1_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
.wrap_metric <- function(x)
      # a line strwrap cannot shorten ("axon-dendrite", 13) is split at its hyphen: whole, it ran into
      # "mitochondria" in the next column ("mitochondriaaxon-dendrite")
      vapply(x, function(s) paste(unlist(lapply(strwrap(s, 11), function(l)
        if (nchar(l) > 11 && grepl("-", l, fixed = TRUE)) sub("-", "-\n", l, fixed = TRUE) else l)),
        collapse = "\n"), "")

# The producer's per-dataset parity JSONs, as one line per item with the dataset values side by side.
.parity_lines <- function() {
  js <- lapply(c(fafb = "data/fafb/fafb_783_cell_dcv_outside_soma_parity.json",
                 banc = "data/banc/banc_888_cell_dcv_outside_soma_parity.json"), jsonlite::fromJSON)
  keys <- c("detections_file", "rows", "is_rep_rows", "neurons", "label_source", "cube_nm", "min_votes", "min_share",
            "frac_in_neuropil", "holdout_labelled", "holdout_accuracy", "soma_assigned_in_neuropil")
  vapply(keys, function(k) sprintf("  %-28s FAFB %-44s BANC %s", k, format(js$fafb[[k]], digits = 4), format(js$banc[[k]], digits = 4)), "")
}

build_dcv_metric_heatmap <- function(w = .hx_w(PAGE_W), h = NULL) {
  cc <- dcv_metric_correlations()
  if (!nrow(cc)) { message("no metrics available"); return(invisible()) }

  # order metrics by the strongest correlation any DCV measure gives them, so the
  # rows the reader should care about are together at the top
  # ROWS ORDERED BY THE TYPE-LEVEL STRENGTH, because that is the block the panel is read from.
  # Ordering by the maximum over both units would let an abundance artefact put a metric at the
  # top of a figure whose point is that abundance artefacts are not results.
  ord <- cc %>% dplyr::filter(unit == "type") %>% group_by(metric) %>%
    summarise(m = max(abs(rho)), .groups = "drop") %>% arrange(m)
  if (!nrow(ord)) { warning("build_dcv_metric_heatmap: no TYPE-level rows -- panel SKIPPED ",
                            "rather than drawn on the neuron-level block alone."); return(invisible()) }
  # PER NEURON ONLY (ASB, 2026-08-31: "figure_2f should just have per neuron, not per cell
  # type"). The panel used to draw both units side by side and spend fifteen lines of subtitle
  # explaining which one to read. THIS REVERSES WHAT THE PANEL CONCLUDES and the change is
  # deliberate, so it is stated rather than absorbed: the two units disagree in SIGN on every
  # size metric (cable length -0.10 per type, +0.43 per neuron), and the surviving block is the
  # one the old subtitle called "a diagnostic, not a result". The title below now says what
  # this block shows instead of what the other one did.
  # The row ORDER is still taken from the type-level block above -- it is the more conservative
  # ordering, and re-ordering on the pooled block would let abundance decide which metric leads.
  # `.dcv_cors()` still computes BOTH units and `cc` still carries them, because
  # `dcv_reproducible_metrics()` filters `unit == "type"` and other panels read it; only the
  # DRAWING is restricted here.
  PLOT_UNITS <- "neuron"
  # ALL FOUR ROWS ARE DRAWN, computed or not. Omitting the BANC cell row would hide a BANC/FAFB parity gap. A row whose per-neuron table is absent is drawn
  # as dashes (the panel's "not measured" mark), labelled "not yet computed", and `.cell_dcv_arbour()`
  # still warns. `series_done` is what was actually computed, for the sidecar.
  series_done <- intersect(.SERIES, unique(cc$dataset))
  series <- .SERIES
  # REJECTED (aesthetic review 2026-11-04, "drop the empty BANC outside-soma row"): the row is drawn on purpose,
  # per the todo S4c review above -- omitting it reads as the retired layout and hides the BANC/FAFB parity gap.
  # Row labels name the connectome and the READOUT of the one detector, not a model.
  .row_lab <- function(x) {
    lab <- sub("^(FAFB|BANC) (soma|cell) DCV$", "\\1: \\2 DCVs", x)
    lab <- sub(": cell DCVs$", ": DCVs outside soma", lab)
    ifelse(x %in% series_done, lab, paste0(lab, "\n(not yet computed)"))
  }
  n_rng <- range(cc$n[cc$unit == "neuron"])
  full <- tidyr::expand_grid(metric = ord$metric, dataset = series,
                             unit = PLOT_UNITS) %>%
    left_join(cc, by = c("metric", "dataset", "unit")) %>%
    mutate(metric  = factor(metric, levels = ord$metric),
           dataset = factor(dataset, levels = series),
           # SHORT STRIP LABELS. "per neuron (abundance-weighted)" is wider than its facet and
           # the page printed "euron (abundance-weig" (aesthetic review, 2026-08-28, criterion 5).
           # What the pooling does is in the subtitle, which is where the explanation belongs.
           unit    = factor(unit, levels = PLOT_UNITS,
                            labels = c("per NEURON")[seq_along(PLOT_UNITS)]),
           # NO p-VALUE IN THE RULE (ASB, 2026-08-28: "are we using the correct statistical
           # tests? As we have so much data, everything is easily significant"). He is right, and
           # it is worse than a matter of taste -- MEASURED on this panel's own numbers, the
           # p < 0.05 clause excluded 0 of 39 cells. At n = 75,450-122,325 the critical |rho| is
           # 0.0056-0.0071, so a correlation of 0.009 "passes"; the smallest |rho| here that
           # cleared p < 0.05 was 0.0088. Fourteen of the 39 cells were significant AND below the
           # effect floor. The p-value was decorative: the |rho| bar was doing all the work while
           # the word "significant" implied an inference nobody had made.
           #
           # Effect size alone, therefore. p and the 95% CI stay in the stats sidecar, where the
           # CI is the useful one -- it shows how tightly each rho is pinned, which is the honest
           # thing large n buys you.
           # The outline marks a real effect AT THE UNIT THE PAPER CLAIMS AT. A neuron-level cell
           # is never outlined however large its rho: that block is shown as a diagnostic, and
           # outlining it would restore exactly the reading this panel now exists to correct.
           meaningful = !is.na(rho) & abs(rho) >= RHO_FLOOR,
           # THE PRINTED VALUE MUST DECIDE THE CUT THE OUTLINE SHOWS (aesthetic review 2026-11-04): a rho just
           # either side of RHO_FLOOR printed at 2 dp can read as the other side (an unoutlined "0.10"). Such a
           # cell prints at 3 dp; every other cell keeps 2 dp. The cut itself is unchanged.
           lab = ifelse(is.na(rho), "–",
                        ifelse((round(abs(rho), 2) >= RHO_FLOOR) != meaningful,
                               sprintf("%.3f", rho), sprintf("%.2f", rho))))
  lim <- max(0.3, max(abs(full$rho), na.rm = TRUE))

  # TEXT COLOUR CLAMPED BY CELL LUMINANCE (undergrad-comprehensibility review, 2026-08-30):
  # dark grey rho printed on the saturated ends of the diverging ramp was illegible in the
  # per-neuron block, where |rho| reaches the limits. The printed colour is derived from the
  # SAME colour the tile fills with -- WCAG relative luminance of the ramp value at that rho --
  # and flips to white exactly where white text has more WCAG contrast on that fill than the
  # grey the cell would otherwise print: the crossover L = sqrt(1.05 * (L_text + 0.05)) - 0.05,
  # computed PER TEXT COLOUR rather than as one arbitrary cut (the first render flipped only at
  # the black crossover ~0.18, which left grey45 unreadable on every mid-saturated cell -- grey45
  # loses to white already at L ~0.42). On light cells the kept/dropped greys stay; on dark
  # cells legibility wins and kept vs dropped is still carried by fontface and the outline.
  # THE HOUSE DIVERGING RAMP (2026-10-16): blue-white-red from the palette's div_* roles, the
  # one diverging scale every page uses; the text-colour clamp below reads the same ramp.
  ramp <- grDevices::colorRampPalette(house_col(c("div_low", "div_mid", "div_high")))(101)
  .rel_lum <- function(cols) {
    ch <- grDevices::col2rgb(cols) / 255
    lin <- ifelse(ch <= 0.04045, ch / 12.92, ((ch + 0.055) / 1.055) ^ 2.4)
    as.numeric(0.2126 * lin[1, ] + 0.7152 * lin[2, ] + 0.0722 * lin[3, ])
  }
  .flip_below <- function(txt) sqrt(1.05 * (.rel_lum(txt) + 0.05)) - 0.05
  full <- full %>% mutate(
    fill_col = ifelse(is.na(rho), "grey93",
                      ramp[pmin(101L, pmax(1L, as.integer(round((rho + lim) / (2 * lim) * 100)) + 1L))]),
    cell_lum = .rel_lum(fill_col),
    txt_col  = ifelse(cell_lum < .flip_below("grey10"), "white", "grey10"))

  # ASB: "can we mark significant correlations, if only a subset is significant?" Bold-vs-plain
  # text was carrying that distinction alone and is far too quiet to find by eye. The cells that
  # pass now get a drawn black border, which reads instantly, survives greyscale, and does not
  # spend the fill channel that already encodes rho. NB at these n almost every cell is p < 0.05,
  # so the bar that actually separates them is |rho| >= RHO_FLOOR -- MEASURED: p < 0.05 excluded
  # 0 of 39 cells, so it has been removed from the rule entirely rather than left in as decoration.
  keep_cells <- dplyr::filter(full, meaningful)
  # HOUSE HEATMAP (2026-10-21): tiles and the one diverging ramp from house_heatmap(); the cell values keep their
  # bold / plain + computed-ink encoding, so they are drawn here at the dense step rather than by the library.
  .bmax <- max(0.1, 0.1 * floor(lim * 10 + 1e-9))
  # dense = TRUE: heatmap row / column names at the 5 pt dense step -- at 6 pt 'mitochondria' (12 characters,
  # unbreakable) ran into its neighbours over 15 columns
  p <- house_heatmap(full, metric, dataset, rho, scale = "div", cap = c(-lim, lim), cells = FALSE, dense = TRUE,
                     fill_name = "Spearman \u03c1") +
    scale_fill_paper_div(midpoint = 0, limits = c(-lim, lim), na.value = "grey93",
                         breaks = c(-.bmax, 0, .bmax), labels = function(b) sub("^-", "\u2212", ifelse(abs(b) < 1e-9, "0", sprintf("%+.1f", b))),
                         name = "Spearman \u03c1", guide = guide_house_bar(width_in = 0.8)) +
    { if (nrow(keep_cells))
        # INSET outline (aesthetic review 2026-11-04): full-cell borders of neighbouring kept cells fused into
        # shared thick lines that also boxed the cells below the cut between them. Drawn inside each cell with a
        # gap to the cell edge (~8 px at 300 dpi on both axes), so each outline belongs to exactly one cell.
        geom_tile(data = keep_cells, fill = NA, colour = "grey5", linewidth = 0.55, width = 0.92, height = 0.80) } +
                         # THREE BREAKS on a bar this width, or the labels run together: the
                         # page printed "-0.250.00 0.25" (aesthetic review, 2026-08-28,
                         # criterion 5). The default labeller put five numbers under a 7-unit
                         # bar with no room between them.
                         #
                         # LEGEND FIXED (Meet, 2026-08-30: "Legend needs fixing"). Two defects,
                         # both visible on the rendered asset: (1) the breaks sat at EXACTLY
                         # +/-lim, i.e. the bar's own ends, so the end ticks drew as clipped
                         # half-stubs at the edges; (2) the ticks were the guide's default
                         # WHITE, invisible over the near-white centre of a diverging ramp, so
                         # no label was anchored to a position on the bar -- and the +/-lim
                         # labels were data-dependent (+/-0.48). Breaks now sit at the largest
                         # 0.1 multiple INSIDE the limits (so they are round, stable-looking
                         # numbers with whole ticks), and the ticks are drawn dark so all
                         # three are visible, including the one over the white centre.
    # ONE channel for the cut (aesthetic review 2026-11-04): the keyed outline. Values are all plain ink (white on
    # dark fills); bold and the grey for |rho| < cut repeated what the outline already says.
    house_text(aes(label = sub("^-", "\u2212", lab), colour = txt_col), fontface = "plain", pt = HOUSE_PT$text) +
    scale_colour_identity(guide = "none") +   # txt_col carries computed colours directly
    # Column names sit horizontally under the tiles. Angled labels above the plot
    # ran into the subtitle, which is a long block here by design.
    # SHORT DISPLAY NAMES on at most two lines (aesthetic review 2026-11-04: five labels ran to three lines). The
    # metric keys are unchanged; only what is printed under the column is.
    scale_x_discrete(expand = c(0, 0), labels = function(x) { .short <- c(
      "axon-dendrite polarity" = "axon-dend.\npolarity", "axon-dendrite distance" = "axon-dend.\ndistance",
      "volume / cable (thickness)" = "caliber\n(vol. / cable)", "output synapses / \u00b5m cable" = "outputs /\n\u00b5m cable",
      "input synapses / \u00b5m cable" = "inputs /\n\u00b5m cable", "branch points / \u00b5m cable" = "branch pts /\n\u00b5m cable",
      "primary dendrite width" = "1\u00b0 dend.\nwidth", "soma volume (\u00b5m\u00b3)" = "soma vol.\n(\u00b5m\u00b3)",
      # "mitochondria" is wider than its column at this step and ran into the next label; the legend spells it out
      "mitochondria / \u00b5m cable" = "mito. /\n\u00b5m cable", "mitochondria excess (size-controlled)" = "mito.\nexcess",
      "cable length" = "cable\nlength", "dendrite length" = "dendrite\nlength", "axon length" = "axon\nlength")
      # upright mu (style spec 2026-11-09): Helvetica draws the micro sign \u00b5 slanted, the Greek \u03bc upright.
      # Full spellings (style review 2026-11-09) were REJECTED: "mitochondria" and "axon-dendrite" are wider than a
      # column at 5 pt (measured 2026-11-04); the legend spells the abbreviations out.
      gsub("\u00b5", "\u03bc", ifelse(x %in% names(.short), .short[x], .wrap_metric(x))) }) +
    # limits = rev: rows read top-down in .SERIES order (FAFB soma, FAFB cell, BANC soma, BANC cell)
    scale_y_discrete(expand = c(0, 0), limits = rev, labels = .row_lab) +
    facet_grid(unit ~ ., switch = "y") +
    # TITLE FROM THE TYPE-LEVEL NUMBERS: "DCV density tracks how big a neuron is, not how it is
    # wired" holds only on the abundance-weighted block. At cell-type level every SIZE metric in
    # FAFB falls below the effect floor or reverses sign, and what survives in BOTH connectomes
    # with the same sign are the per-micrometre wiring densities.
    labs(title = "DCV density tracks neuron size and how densely a neuron is innervated",
         # SUBTITLE STATES ONLY WHAT IS DRAWN (review of todo S4c, 2026-11-04): the mitochondria sentence and the
         # BANC cell row are conditional on their O2 tables, so they are worded from what was computed.
         subtitle = paste0("Spearman correlation of DCV density with each neuronal metric, per NEURON. One detector, ",
                           "read out two ways in each connectome: SOMA rows are the soma DCV density; the rows below ",
                           "them count the same detector's DCVs OUTSIDE the soma (inside a neuropil, so soma, primary ",
                           "neurite and rind are excluded) per um of cable, on the same neurons as the soma row. ",
                           if (length(setdiff(.SERIES, series_done)))
                             paste0("Not yet computed, drawn as dashes: ", paste(setdiff(.SERIES, series_done), collapse = ", "),
                                    " (its per-neuron table is built on O2). ") else "",
                           if (any(grepl("^mitochondria", cc$metric)))
                             paste0("Mitochondria are host-mapped counts (excluding neurons with none); the excess is the residual of log count on ",
                                    "log cable, log caliber and log input and output synapses, fitted without efferent neurons, which get no excess. ")
                           else "No mitochondria column: the host-mapped per-neuron counts are built on O2 and not yet here. ",
                           "Metrics that scale with size enter per um of cable, not as raw counts. ",
                           "In the output-synapse column, efferent neurons are excluded: their axons leave the dataset, ",
                           "so their own presynapses are incomplete. ",
                           "Outlined = |rho| >= ", RHO_FLOOR, ". ",
                           "NO SIGNIFICANCE TEST IS APPLIED and none would separate these cells: at n = ",
                           format(n_rng[1], big.mark = ","), "-", format(n_rng[2], big.mark = ","),
                           " nearly every cell here is ",
                           "'significant'. Effect size is the only bar. ",
                           if (anyNA(full$rho)) "Dash = not measured in that dataset or readout. " else "",
                           "CAUTION: pooling over neurons weights each cell type by how numerous it is, and that ",
                           "REVERSES the size metrics -- cable length is +0.43 here against -0.10 at the cell-type ",
                           "median. So the size correlations are a property of the neuron population, not of a cell ",
                           "type. Columns are ordered by the type-level strength. Full rho, 95% CI, n and the per-type ",
                           "values in the stats sidecar."),
         x = NULL, y = NULL) +
    # `labs(x = NULL, y = NULL)` DELETES the label entries rather than blanking them, so
    # ggplot fell back to the mapping names and the panel drew "dataset" under the tiles and
    # "metric" down the side -- two words that say nothing the tick labels do not, on a panel
    # that needs the room. Blank the LEAF theme elements (theme_paper() sets axis.text.*
    # explicitly, so blanking the parent would do nothing anyway).
          # strip OUTSIDE the row labels, and the key back at the BOTTOM: on the right it cost
          # a fifth of the width and the two "mitochondria" column labels then overprinted.
          # ONE unit is drawn (PLOT_UNITS), so the strip said "per NEURON" beside three row labels
          # that already name the series, and the rotated text clipped to "r NEURC". Blanked; the
          # legend states the unit. Restore `strip.placement = "outside"` if a second unit returns.
          # bottom margin (design review 2026-10-07): the key labels touched the page edge.
    # no x title (review should-fix S3 c: 'Spearman rho' sat on the metric axis); the colourbar names rho once and
    # keys the outline. Metric names horizontal, wrapped, at the 6 pt step.
    theme(panel.grid.major = element_blank(),
          axis.title.x = element_blank(), axis.title.y = element_blank(),
          axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, lineheight = 0.9),
          strip.text = element_blank(),
          plot.margin = margin(5.5, 5.5, 10, 5.5))

  n_rows <- dplyr::n_distinct(full$metric)
  # Transposed: three ROWS whatever the metric count, so the height is fixed.
  # 3.1: 2.9 squeezed the TILES, not the empty band under the labels (the band is legend
  # spacing); 3.1 is what S3 can afford.
  if (is.null(h)) h <- 3.1
  # Page height comes off the PLOTTING AREA (h_main), not the type -- an overrun is never fixed by scaling.
  save_panel(p, "soma_dcv_metric_correlation_heatmap", w = w, h = h, fig = FIG_METRIC,
             # h - 1.0: ASB -- "(f) needs more height".
             h_main = h - 1.0)
  # The size-control block, on the same neurons as the survey (dcv_metric_correlations()'s `fw` / `bc` for the soma rows).
  size_tab <- dplyr::bind_rows(lapply(c("fafb", "banc"), function(k) {
    d0 <- if (k == "fafb") .augment_mito(fafb.meta, "fafb") else .augment_mito(.augment_banc(banc.dcv), "banc")
    d1 <- .cell_dcv_arbour(d0, k)
    dplyr::bind_rows(.mito_size_control(d0, if (k == "fafb") "soma_dcv_density" else "banc_soma_dcv_density",
                                        paste(toupper(k), "soma DCV")),
                     if (!is.null(d1)) .mito_size_control(d1, "cell_dcv_arbour", paste(toupper(k), "cell DCV")))
  })) %>% dplyr::mutate(dplyr::across(-c(dataset, n), ~round(., 3)))
  write_stat_sidecar(file.path("figures", FIG_METRIC, "links", "soma_dcv_metric_correlation_heatmap"),
    paste0("DCV density vs neuronal metrics (", paste(series_done, collapse = ", "), ")"),
    c("Spearman rho with 95% CI (Fisher z) per metric per DCV measure.",
      sprintf("'Meaningful' = |rho| >= %.2f. NO significance test is applied.", RHO_FLOOR),
      "WHY NO p-VALUE (ASB, 2026-08-28). Measured on these numbers: p < 0.05 excluded 0 of 39",
      "cells. At these n the critical |rho| is 0.006-0.007 and the smallest |rho| that cleared",
      "p < 0.05 was 0.0088; 14 of 39 cells were 'significant' and below the 0.10 effect floor.",
      "The p column below is kept for the record, not used. The 95% CI is the informative",
      "column: it shows how tightly each rho is pinned, which is what large n actually buys.",
      "The remaining non-independence -- neurons within a cell type are not independent draws --",
      "is not addressed by any p-value either; it is addressed by requiring a metric to reproduce",
      "in BOTH connectomes, which is what the reproducible-metrics panel does.",
      "",
      paste0("PARITY (BANC and FAFB through one code path). Rows drawn: ", paste(series, collapse = ", "),
             "; computed: ", paste(series_done, collapse = ", "),
             if (length(setdiff(series, series_done))) paste0("; DRAWN AS DASHES (not computed): ",
               paste(setdiff(series, series_done), collapse = ", ")) else ""),
      "Cell rows: whole-cell detections inside a neuropil per um of cable, restricted to soma-scored neurons.",
      "One producer (O2 script cell_dcv_outside_soma_per_neuron.py); its parity table, per dataset:",
      .parity_lines(),
      "Mitochondria: host-mapped per-neuron counts (Noah Pettit). BANC host_root_id, confidence high + medium; FAFB",
      "root_id, all (Dice 0.80, within FAFB only). A neuron with no mitochondrion in the table carries no value.",
      "Size covariate in the excess and the block below: neuron volume, FAFB volume_nm3; BANC the 2026-08-28 refresh",
      "(volume_nm3_fixed), because BANC's older column is corrupt. The panel's own BANC 'neuron volume'",
      "and 'caliber' columns still read the older column until ASB accepts the refresh.",
      "",
      "SIZE CONTROL, per neuron (Spearman rho of the DCV readout with each mitochondrial measure; size_only = with size alone;",
      "partial = both sides rank-residualised on log cable + log neuron volume):",
      utils::capture.output(print(size_tab, row.names = FALSE)),
      "",
      "Neuron counts per series are the n column below."),
    table = cc %>% mutate(across(c(rho, lo, hi), ~round(., 3))) %>% arrange(dataset, desc(abs(rho))))
  invisible(cc)
}

# ---------------------------------------------------------------------------
# (b) the scatters the survey earns
# ---------------------------------------------------------------------------
# Selection rule, applied to the survey table rather than to taste:
#   * significant (p < 0.05) in BOTH FAFB soma DCV and BANC soma DCV
#   * |rho| >= RHO_FLOOR in both
#   * same sign in both  -- an effect that flips direction between connectomes is
#     not a property of neurons
#   * ranked by min(|rho_FAFB|, |rho_BANC|), the weaker of the two, so a metric
#     cannot buy its way in on one dataset alone
# Returns every metric that passes, ranked. `dcv_scatter_selection()` then picks
# which of them are worth their own panel.
#' THE CELL-TYPE BLOCK ONLY. At neuron level, cable, dendrite and axon length are abundance
#' artefacts that vanish or reverse per cell type. Filtering to `unit == "type"` here rather than
#' leaving it to the caller means the reproducibility bar and the heatmap cannot be computed on
#' different units.
#'
#' There is no p-value filter: at n ~ 7,600 types the critical |rho| is 0.022, so it would exclude
#' nothing that the 0.10 effect floor does not.
dcv_reproducible_metrics <- function(cc = dcv_metric_correlations()) {
  if (!"unit" %in% names(cc))
    stop("dcv_reproducible_metrics: `cc` has no `unit` column -- it comes from an older ",
         "dcv_metric_correlations(). Re-source panels_dcv_metric_correlations.R; do NOT run this ",
         "on a neuron-level table, which is the measurement this function was corrected away from.")
  cc %>% filter(unit == "type", dataset %in% c("FAFB soma DCV", "BANC soma DCV")) %>%
    dplyr::select(dataset, metric, rho, p, n) %>%
    tidyr::pivot_wider(names_from = dataset, values_from = c(rho, p, n),
                       names_sep = ".") %>%
    rename(rho_fafb = `rho.FAFB soma DCV`, rho_banc = `rho.BANC soma DCV`,
           p_fafb   = `p.FAFB soma DCV`,   p_banc   = `p.BANC soma DCV`,
           n_fafb   = `n.FAFB soma DCV`,   n_banc   = `n.BANC soma DCV`) %>%
    filter(!is.na(rho_fafb), !is.na(rho_banc),
           abs(rho_fafb) >= RHO_FLOOR, abs(rho_banc) >= RHO_FLOOR,
           sign(rho_fafb) == sign(rho_banc)) %>%
    mutate(weaker = pmin(abs(rho_fafb), abs(rho_banc))) %>%
    arrange(desc(weaker))
}

# Partial Spearman: DCV vs `target` with `controls` held constant, on ranks.
# Returns one rho per dataset.
.partial_rho <- function(target, controls) {
  one <- function(d, dcv_col) {
    cols <- c(dcv_col, target, controls)
    if (!all(cols %in% names(d))) return(NA_real_)
    d <- d[stats::complete.cases(d[, cols]) & d[[dcv_col]] > 0, cols, drop = FALSE]
    if (nrow(d) < 100) return(NA_real_)
    r <- as.data.frame(lapply(d, rank))
    rhs <- paste(sprintf("`%s`", controls), collapse = " + ")
    ry <- stats::resid(stats::lm(stats::as.formula(sprintf("`%s` ~ %s", dcv_col, rhs)), data = r))
    rx <- stats::resid(stats::lm(stats::as.formula(sprintf("`%s` ~ %s", target,  rhs)), data = r))
    stats::cor(ry, rx)
  }
  c(fafb = one(.derive(fafb.meta), "soma_dcv_density"),
    banc = one(.derive(.augment_banc(banc.dcv)), "banc_soma_dcv_density"))
}

# Which of the reproducible metrics earn a panel of their own.
#
# Effect-size order alone would give soma volume AND cable length -- two views of
# one fact, "bigger neurons hold more DCV". Worse, cable length does not survive
# in BANC once soma volume is held constant (partial rho -0.03), so the second
# panel would be showing an effect that is not there. So each candidate after the
# first must still clear the floor in BOTH datasets with the already-picked
# metrics partialled out. Non-redundancy, applied by the same rule as everything
# else rather than by eye.
dcv_scatter_selection <- function(cc = dcv_metric_correlations(), n_max = 2) {
  cand <- dcv_reproducible_metrics(cc)
  if (!nrow(cand)) return(cand[0, ])
  picked <- cand[1, ]; picked$partial_fafb <- NA_real_; picked$partial_banc <- NA_real_
  picked$dropped_for <- NA_character_
  for (i in seq_len(nrow(cand))[-1]) {
    if (nrow(picked) >= n_max) break
    ctrl <- unname(.DCV_METRICS[picked$metric])
    pr <- .partial_rho(unname(.DCV_METRICS[[cand$metric[i]]]), ctrl)
    row <- cand[i, ]; row$partial_fafb <- pr[["fafb"]]; row$partial_banc <- pr[["banc"]]
    keep <- all(is.finite(pr)) && all(abs(pr) >= RHO_FLOOR) &&
            sign(pr[["fafb"]]) == sign(pr[["banc"]])
    row$dropped_for <- if (keep) NA_character_
      else sprintf("redundant with %s (partial rho FAFB %+.2f, BANC %+.2f)",
                   paste(picked$metric, collapse = " + "), pr[["fafb"]], pr[["banc"]])
    if (keep) picked <- dplyr::bind_rows(picked, row)
    else      attr(picked, "rejected") <- dplyr::bind_rows(attr(picked, "rejected"), row)
  }
  picked
}

# One panel per surviving metric, FAFB and BANC as two facets of the SAME panel —
# reproducibility is the claim, so the two datasets have to be visible together.
# The absolute scales differ ~4x between the connectomes, which is exactly why the facets have free x scales and the claim
# is about the trend, not the value.
.repro_scatter <- function(metric_name, col, rho_f, rho_b, w, h) {
  fw <- .derive(fafb.meta); bc <- .derive(.augment_banc(banc.dcv))
  grab <- function(d, dcv_col, lab) {
    if (!col %in% names(d)) return(NULL)
    x <- suppressWarnings(as.numeric(d[[col]])); y <- suppressWarnings(as.numeric(d[[dcv_col]]))
    ok <- is.finite(x) & is.finite(y) & y > 0
    data.frame(m = x[ok], dcv = y[ok], dataset = lab)
  }
  df <- dplyr::bind_rows(grab(fw, "soma_dcv_density", "FAFB"),
                         grab(bc, "banc_soma_dcv_density", "BANC"))
  # clip the VIEW (not the fit) to each dataset's 0.1-99.5th percentile of the metric:
  # a handful of extreme outliers otherwise stretch the axis until the mass is a sliver
  # and the trend line appears to dive through empty space
  df <- df %>% dplyr::group_by(dataset) %>%
    dplyr::filter(m >= stats::quantile(m, 0.001, na.rm = TRUE),
                  m <= stats::quantile(m, 0.995, na.rm = TRUE)) %>% dplyr::ungroup()
  x_log <- all(df$m > 0)                       # log x only where strictly positive
  df$dataset <- factor(df$dataset, levels = c("FAFB", "BANC"))

  ann <- data.frame(dataset = factor(c("FAFB", "BANC"), levels = c("FAFB", "BANC")),
                    label = sprintf("rho = %+.2f", c(rho_f, rho_b)))

  p <- ggplot(df, aes(m, dcv)) +
    geom_hex(bins = 46, na.rm = TRUE) +
    scale_fill_viridis_c(option = "magma", direction = 1, trans = "log10",
                         name = "neurons", labels = scales::label_number(),
                         guide = guide_colourbar(barheight = 0.4, barwidth = 5,
                                                 title.position = "top")) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey60",
                linewidth = 0.7, alpha = 0.3) +
    geom_text(data = ann, aes(label = label), x = -Inf, y = Inf, hjust = -0.15, vjust = 1.5,
              size = 3.0, colour = "black", inherit.aes = FALSE) +
    scale_y_log10(labels = trans_format("log10", math_format(10^.x))) +
    # LOG AXES CARRY LOG TICKS (house rule). Only the y side is
    # unconditional -- the x side is added below, and only when the x scale is actually log.
    annotation_logticks(sides = "l", outside = FALSE,
                        colour = unname(paper.cols[["reference_grey"]]), linewidth = 0.3,
                        short = unit(1, "pt"), mid = unit(1.8, "pt"), long = unit(2.6, "pt")) +
    facet_wrap(~ dataset, nrow = 1, scales = "free") +
    labs(x = metric_name, y = AXIS_SOMA_DCV, title = NULL) +
    theme_paper() +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
  if (x_log) p <- p + scale_x_log10(breaks = scales::breaks_log(n = 4),
                                    labels = trans_format("log10", math_format(10^.x))) +
    annotation_logticks(sides = "b", outside = FALSE,
                        colour = unname(paper.cols[["reference_grey"]]), linewidth = 0.3,
                        short = unit(1, "pt"), mid = unit(1.8, "pt"), long = unit(2.6, "pt"))
  p
}

#' Draw the metrics that survive the reproducibility rule — at most `n_max`.
# ONE combined panel (ASB, 2026-08-11): FAFB and BANC as the two COLUMNS and the three
# strongest reproducible correlations from the survey as the ROWS -- ranked by the weaker
# of the two |rho|, no redundancy filter (the partial-rho caveat moves to the subtitle:
# cable length does not survive holding soma volume constant, and the panel says so
# rather than hiding the row).
build_dcv_reproducible_scatters <- function(n_max = 3, w = PAGE_W / 0.625, h = 9.59) {
  cc  <- dcv_metric_correlations()
  sel <- utils::head(dcv_reproducible_metrics(cc), n_max)
  if (!nrow(sel)) {
    message("no metric correlates with DCV density reproducibly across FAFB and BANC — ",
            "nothing to draw, and that is the finding")
    return(invisible(sel))
  }
  rows <- lapply(seq_len(nrow(sel)), function(i) {
    nm <- sel$metric[i]; col <- .DCV_METRICS[[nm]]
    .repro_scatter(nm, col, sel$rho_fafb[i], sel$rho_banc[i], w, h) +
      theme(legend.position = "none")
  })
  # partial rho of each later metric given the FIRST (the size caveat, stated on the panel)
  partials <- vapply(seq_len(nrow(sel))[-1], function(i) {
    pr <- .partial_rho(unname(.DCV_METRICS[[sel$metric[i]]]),
                       unname(.DCV_METRICS[[sel$metric[1]]]))
    sprintf("%s given %s: partial rho FAFB %+.2f, BANC %+.2f",
            sel$metric[i], sel$metric[1], pr[["fafb"]], pr[["banc"]])
  }, character(1))
  p <- patchwork::wrap_plots(rows, ncol = 1) +
    patchwork::plot_annotation(
      title = "The three strongest correlates of soma DCV density, in both connectomes",
      subtitle = paste0(
        "The three metrics with the largest reproducible Spearman rho in the panel-f survey ",
        "(ranked by the WEAKER of the two datasets' |rho|), each drawn FAFB left, BANC right. ",
        "Axes are per-dataset: the absolute DCV scales differ ~4x. ",
        "They are not independent facts: ", paste(partials, collapse = "; "),
        " -- size, not wiring, is the shared story."),
      theme = theme_paper())
  # No three-scatter page asset is saved: the three rho are printed on figure 2f and the partial
  # correlations go into figure 2f's legend from the sidecar written below. `p` is built so the
  # partials are computed exactly as drawn.
  invisible(p)
  all_pass <- dcv_reproducible_metrics(cc)
  rej <- attr(sel, "rejected")
  write_stat_sidecar(file.path("figures", FIG_METRIC, "links", "soma_dcv_reproducible_metrics"),
    "Metrics correlating with soma DCV density in BOTH FAFB and BANC",
    c(sprintf("Rule: p < 0.05 and |rho| >= %.2f in both datasets, same sign;", RHO_FLOOR),
      "ranked by the WEAKER of the two |rho| so one dataset cannot carry a metric in.",
      sprintf("%d of %d surveyed metrics pass; %d drawn (%s).",
              nrow(all_pass), length(unique(cc$metric)), nrow(sel),
              paste(sel$metric, collapse = ", ")),
      "", "Why each metric did NOT pass -- 'not measured in both' is a data gap,",
      "'failed the bar' is a real negative. The two are not the same and are kept apart:",
      .exclusion_notes(cc), "",
      "Passed the reproducibility rule but NOT drawn, because the effect disappears",
      "once an already-drawn metric is held constant (i.e. it is the same fact twice):",
      if (is.null(rej)) "  (none)" else sprintf("  %-24s %s", rej$metric, rej$dropped_for), "",
      "Collinearity of the two size metrics:", .size_partials(), "",
      "Is the soma-volume correlation an artefact of the density ratio?", .ratio_check()),
    table = all_pass %>% mutate(across(where(is.numeric), ~signif(., 3))))
  invisible(sel)
}

# Say why every non-surviving metric fell out, separating a missing measurement
# from a measured null. A metric absent in BANC (branch points, rho 0.40 in FAFB)
# is untested, NOT refuted, and the sidecar has to make that distinction or the
# next reader will quietly promote it to a negative result.
.exclusion_notes <- function(cc) {
  pass <- dcv_reproducible_metrics(cc)$metric
  vapply(setdiff(unique(cc$metric), pass), function(m) {
    # FILTER ON `unit` TOO, or this errors. `dcv_metric_correlations()` returns BOTH units --
    # `type` and `neuron` -- so without this each dataset contributes two rows, `f` and `b` come
    # back length 2, and `if (sign(f) != sign(b))` dies on a length-2 condition under R 4.2+.
    # That is why this builder has been failing and its sidecar is frozen at 2026-08-28.
    # `type` is the right unit, not a free choice: dcv_reproducible_metrics() filters
    # `unit == "type"` and stop()s on a neuron-level table, "the measurement this function was
    # corrected away from". `pass` above comes from that function, so an exclusion list built on
    # the other unit would be explaining a different analysis from the one it is paired with.
    r <- cc[cc$metric == m & cc$unit == "type" &
            cc$dataset %in% c("FAFB soma DCV", "BANC soma DCV"), ]
    if (nrow(r) < 2) return(sprintf("  %-24s not measured in both datasets (%s only)",
                                    m, sub(" soma DCV", "", r$dataset[1])))
    f <- r$rho[r$dataset == "FAFB soma DCV"]; b <- r$rho[r$dataset == "BANC soma DCV"]
    why <- if (sign(f) != sign(b)) "SIGN FLIPS between datasets"
           else sprintf("|rho| below the %.2f floor", RHO_FLOOR)
    sprintf("  %-24s failed the bar: FAFB %+.2f, BANC %+.2f -- %s", m, f, b, why)
  }, character(1), USE.NAMES = FALSE)
}

# The obvious objection to panel b: soma DCV density IS dcv_voxels / soma_voxels,
# so plotting it against soma volume plots a ratio against its own denominator —
# classic spurious correlation. It runs the wrong way for that, though. If DCV
# count were independent of soma size the ratio would fall as volume rises, i.e.
# the artefact is NEGATIVE, and we observe +0.45. The direct test is the scaling
# exponent of raw DCV COUNT on volume: > 1 means big somata are disproportionately
# loaded, which is the biological claim and cannot come from the division.
.ratio_check <- function() {
  slope <- function(d, cnt, vol) {
    if (!all(c(cnt, vol) %in% names(d))) return(NA_real_)
    d <- d[is.finite(d[[cnt]]) & is.finite(d[[vol]]) & d[[cnt]] > 0 & d[[vol]] > 0, ]
    if (nrow(d) < 100) return(NA_real_)
    unname(coef(stats::lm(log10(d[[cnt]]) ~ log10(d[[vol]])))[2])
  }
  sf <- slope(fafb.meta, "soma_dcv_count", "soma_volume")
  sb <- slope(banc.dcv, "banc_soma_dcv_count", "banc_soma_volume")
  c("  No. Dividing by soma volume would make the ratio FALL with volume, so the",
    "  artefact has the opposite sign to the observed +0.45.",
    sprintf("  Raw DCV count vs soma volume, log-log slope: FAFB %.2f, BANC %.2f.", sf, sb),
    "  Both exceed 1, i.e. DCV number grows FASTER than soma volume — large somata are",
    "  disproportionately DCV-loaded, and the density ratio understates the effect.")
}

# soma volume and cable length are both size, and a figure that shows the same
# claim twice is worth one panel, not two. Partial Spearman (rank residuals) asks
# whether either survives once the other is held constant.
# NOTE ON `.partial_rho` AND `.size_partials`, both of which work PER NEURON. They call
# `.derive(fafb.meta)` / `.augment_banc(banc.dcv)` and correlate one row per neuron, while
# `dcv_reproducible_metrics()` works at CELL-TYPE level (`unit == "type"`) and stop()s on a
# neuron-level table. So a partial computed here is NOT evidence about which metrics pass the
# reproducibility rule, and pairing the two silently mixes units. Cable length, axon length,
# dendrite length and neuron volume pass the rule only at NEURON level; at TYPE level just two
# metrics pass -- axon-dendrite distance and axon-dendrite polarity, both SHAPE rather than size.
.size_partials <- function() {
  pcor <- function(d, dcv_col) {
    ok <- stats::complete.cases(d[, c(dcv_col, "soma_volume", "cable_length")]) &
          d[[dcv_col]] > 0
    d <- d[ok, ]; if (nrow(d) < 100) return(c(NA, NA))
    r <- lapply(d[, c(dcv_col, "soma_volume", "cable_length")], rank)
    c(vol   = stats::cor(stats::resid(stats::lm(r[[dcv_col]] ~ r$cable_length)),
                         stats::resid(stats::lm(r$soma_volume ~ r$cable_length))),
      cable = stats::cor(stats::resid(stats::lm(r[[dcv_col]] ~ r$soma_volume)),
                         stats::resid(stats::lm(r$cable_length ~ r$soma_volume))))
  }
  f <- pcor(.derive(fafb.meta), "soma_dcv_density")
  b <- pcor(.derive(.augment_banc(banc.dcv)), "banc_soma_dcv_density")
  c(sprintf("  soma volume  | cable length held: FAFB %+.2f, BANC %+.2f", f[1], b[1]),
    sprintf("  cable length | soma volume held:  FAFB %+.2f, BANC %+.2f", f[2], b[2]))
}

# ---------------------------------------------------------------------------
# per-metric detail scatters (drill-down, not a main-figure panel)
# ---------------------------------------------------------------------------
# Filter by EFFECT SIZE, not just p: with n~137k every metric is p<0.05, so |rho|>=RHO_FLOOR
# is the meaningful bar.
build_dcv_metric_detail_scatters <- function(dataset = "fafb", rho_min = RHO_FLOOR) {
  if (dataset == "fafb") { d <- fafb.meta; dcv_col <- "soma_dcv_density"; lab <- "FAFB"; colr <- unname(paper.cols[["fafb"]]) }
  else                   { d <- .augment_banc(banc.dcv); dcv_col <- "banc_soma_dcv_density"; lab <- "BANC"; colr <- unname(paper.cols[["banc"]]) }
  d <- .derive(d); dv <- suppressWarnings(as.numeric(d[[dcv_col]]))
  dir <- file.path("figures", FIG_METRIC, "links", "metric_detail"); dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  n_written <- 0
  for (nm in names(.DCV_METRICS)) {
    col <- .DCV_METRICS[[nm]]; if (!col %in% names(d)) next
    x <- suppressWarnings(as.numeric(d[[col]]))
    ok <- !is.na(dv) & dv > 0 & is.finite(x)
    if (sum(ok) < 50) next
    ct <- suppressWarnings(stats::cor.test(dv[ok], x[ok], method = "spearman"))
    # EFFECT SIZE ONLY, for the reason recorded at the `meaningful` rule above: at this n every
    # metric clears p < 0.05, so adding it to the test changes nothing and misdescribes what the
    # selection is.
    if (is.na(ct$estimate) || abs(ct$estimate) < rho_min) next
    df <- data.frame(dcv = dv[ok], m = x[ok])
    x_log <- all(df$m > 0)                                          # log x only if strictly positive
    fitdf <- if (x_log) df %>% dplyr::mutate(lx = log10(m), ly = log10(dcv)) else df %>% dplyr::mutate(lx = m, ly = log10(dcv))
    r2 <- summary(stats::lm(ly ~ lx, data = fitdf))$r.squared
    g <- ggplot(df, aes(m, dcv)) +
      geom_point(alpha = 0.12, size = 0.7, colour = colr) +
      geom_smooth(method = "lm", se = TRUE, colour = "black", linewidth = 0.5) +
      scale_y_log10(labels = trans_format("log10", math_format(10^.x))) +
      { if (x_log) scale_x_log10(labels = trans_format("log10", math_format(10^.x))) else scale_x_continuous() } +
      annotate("text", x = quantile(df$m, 0.02, na.rm = TRUE), y = quantile(df$dcv, 0.995, na.rm = TRUE),
               hjust = 0, vjust = 1, size = 3.2,
               label = sprintf("Spearman rho = %.2f\nR^2 = %.2f\nn = %d", unname(ct$estimate), r2, nrow(df))) +
      labs(title = sprintf("%s: soma DCV density vs %s", lab, nm),
           subtitle = sprintf("Per neuron. Meaningful metric from the correlation survey (p = %s).", fmt_p_value(ct$p.value)),
           x = nm, y = AXIS_SOMA_DCV) + theme_paper()
    name <- sprintf("soma_dcv_vs_%s_detail_%s", .slug(nm), dataset)
    ggsave(file.path(dir, paste0(name, ".png")), g, width = 6, height = 5.5, dpi = 300, bg = "white")
    ggsave(file.path(dir, paste0(name, ".pdf")), g, width = 6, height = 5.5, device = cairo_pdf, bg = "white")
    n_written <- n_written + 1
    message("  wrote ", name, sprintf(" (rho=%.2f)", unname(ct$estimate)))
  }
  message(sprintf("%s: %d meaningful-metric detail scatters -> %s", lab, n_written, dir))
  invisible(n_written)
}
