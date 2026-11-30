# =============================================================================
# numbers.R  --  compile the manuscript's in-text statistics (DCV paper)
# -----------------------------------------------------------------------------
# Same formula as BANC-project: build a tidy frame (variable_name, value, type,
# description) of every number quoted in the paper, write it to numbers.csv, and
# push it to the manuscript variable Google Sheet. In the Google Doc each number
# is a hyperlink whose URL is `var/<variable_name>`; the bound Apps Script
# (manuscript/preprint/updateHyperlinkVariables.gs) swaps the visible text for the
# sheet value. `type` is auto (computed here) / hardcoded (manuscript-stable,
# from an expensive analysis) / manual (authored directly in the sheet, preserved).
#
#   Reproduce:  Rscript R/text/numbers.R
#   Writes:     manuscript/preprint/numbers.csv  (+ updates the Sheet if the key is set)
#   Key:        data/private/keys.csv  (name,value)  ->  gsheet_dcv_variables_id
# =============================================================================
suppressMessages({ library(jsonlite); source("R/startup/load_light.R"); library(dplyr); library(readr) })

# EVERY CSV READ IN THIS FILE GOES THROUGH .rd_csv = read_csv_robust() (R/startup/theme.R,
# 2026-09-04): readr on O2 dies on the CRLF-terminated and gzipped CSVs this file reads; the
# helper reads eagerly, warns and falls back to base R, keeping character collectors. One home.
options(readr.read_lazy = FALSE)
.rd_csv <- read_csv_robust

# --- helper: one row per number ----------------------------------------------
# A GUARDED SIDECAR NUMBER READER, added 2026-10-02. The pattern "grep one line out of a panel's
# stats sidecar, pull the Nth numeral out of it" appears about a dozen times in this file as an
# inline `local({...})` block of 11 near-identical lines. The five rows added in 2026-10-02 use this
# helper instead; THE EXISTING COPIES ARE DELIBERATELY LEFT ALONE, because each carries its own
# comment explaining what that sidecar's format is and why, and rewriting a dozen working parsers to
# save lines is churn in a file both sessions touch. Prefer this for new rows.
# Every failure path WARNS and returns NA rather than falling back to anything, per the project's
# "a graceful fallback must warn loudly": a row that silently carries a stale number is worse than
# a row that is absent, because the Doc's var/ link then renders a plausible value in blue.
.eat_side_num <- function(path, line_rx, which = 1L) {
  if (!file.exists(path)) { warning("numbers.R: ", path, " ABSENT -- row SKIPPED."); return(NA_character_) }
  ln <- grep(line_rx, readLines(path, warn = FALSE), value = TRUE)[1]
  if (is.na(ln)) {
    warning("numbers.R: ", path, " has no line matching ", line_rx,
            " -- the sidecar format drifted; row SKIPPED.")
    return(NA_character_)
  }
  n <- regmatches(ln, gregexpr("[0-9]+[.]?[0-9]*(e[-+]?[0-9]+)?", ln))[[1]]
  if (length(n) < which) {
    warning("numbers.R: ", path, " line parsed ", length(n), " number(s), wanted at least ",
            which, "; row SKIPPED.")
    return(NA_character_)
  }
  n[which]
}

# DESCRIPTIVE NAMES (ASB 2026-11-20): variables are named for what they measure, never by figure or panel letter, because
# letters move. data/derived/manuscript/number_variable_renames.csv maps the old figure-coded names (f3g_*, s12e_*, fig6_*) to the new
# ones; python/manuscript/rename_number_variables.py built it and renamed every literal name in this code. Names still BUILT from an old
# prefix (paste0("s5i_birthtime_...", x)) are translated here, so every row reaches numbers.csv, the Sheet and the Doc under
# its new name. Write new rows with a descriptive name; a figure-coded name not in the map warns.
.rename_map <- local({
  m <- utils::read.csv("data/derived/manuscript/number_variable_renames.csv", colClasses = "character")
  stats::setNames(m$new_name, m$old_name)
})
.rename_desc <- function(desc) {   # old names quoted inside a description, e.g. "the n behind pn_vs_presyn_types_banc"
  if (!length(desc) || is.na(desc) || !grepl("(fig|f|s)[0-9]", desc)) return(desc)
  # whole names only, never a file stem (the variable dcv_poor_types_banc, now dcv_poor_types_banc, is also a .csv)
  for (o in regmatches(desc, gregexpr("(?<![A-Za-z0-9_/.-])(fig|f|s)[0-9]+[a-z]*_[A-Za-z0-9_]+(?![A-Za-z0-9_-])(?![.][A-Za-z0-9])", desc, perl = TRUE))[[1]])
    if (!is.na(.rename_map[o])) desc <- gsub(paste0("(?<![A-Za-z0-9_/.-])", o, "(?![A-Za-z0-9_-])(?![.][A-Za-z0-9])"), .rename_map[[o]], desc, perl = TRUE)
  desc
}
add_row <- function(df, name, val, type = "auto", desc = "") {
  stopifnot(grepl("^[A-Za-z0-9_]+$", name))
  if (!is.na(.rename_map[name])) name <- .rename_map[[name]]
  else if (grepl("^(fig|f|s)[0-9]+[a-z]*_", name))
    warning("numbers.R: new row ", name, " is named by figure; name it for what it measures (see .rename_map)", call. = FALSE)
  desc <- .rename_desc(desc)
  dplyr::bind_rows(df, data.frame(variable_name = name, value = as.character(val),
                                  type = type, description = desc, stringsAsFactors = FALSE))
}
# Row count of a committed detection table, metadata only -- never reads the data.
# Defined here and not inside the pipe chain: R's |> requires a function CALL as its RHS,
# so a `<- function` between two add_row() steps is a parse error, not a scoping problem.
# English ordinal suffix. 11-13 are the exception every naive implementation gets wrong (11th,
# 12th, 13th -- not 11st/12nd/13rd), which is the whole reason this is a function and not an
# inline lookup on the last digit.
.soma_map_v2 <- function(ds) {
  f <- "data/derived/dcv_appearance/soma_dcv_map.json"
  if (!file.exists(f)) {
    warning("numbers.R: ", f, " ABSENT -- ", ds, "_soma_dcv_map_detections left NA", call. = FALSE)
    return(NA_character_)
  }
  format(jsonlite::fromJSON(f)[[ds]]$rows_vesicles, big.mark = ",")
}

# Total whole-cell DCV detections across BOTH connectomes, in millions, summed from the two
# rows already in the table so the Summary's headline cannot drift from them. Warns and returns
# NA if either is missing, rather than quoting one connectome as the total.
.dcv_total_m <- function(df) {
  nm <- c("fafb_cell_dcv_map_detections", "banc_cell_dcv_detections")
  v <- suppressWarnings(as.numeric(gsub(",", "", df$value[match(nm, df$variable_name)])))
  if (anyNA(v)) {
    warning("numbers.R: dcv_total_detections_millions NA -- missing ",
            paste(nm[is.na(v)], collapse = ", "), call. = FALSE)
    return(NA_character_)
  }
  as.character(round(sum(v) / 1e6))
}

#' One statistic out of figure 3(k)'s per-compartment stats sidecar.
#'
#' The panel was split into axon and dendrite on 2026-10-06 (ASB), and its sidecar lines became
#'   axon      rho -0.307  P = 1.7e-88  (n = 4,029 neurons)
#' This replaces two parsers that read `^neurons N with` and `^ *all neurons +rho`, neither of
#' which the new sidecar contains -- they would have returned NA and the rows gone red. One
#' function rather than four copies, because `arm` and `what` are the only things that vary.
#'
#' Every failure path WARNS AND NAMES THE LINE it could not read: a `sub()` that does not match
#' returns the whole line, which `as.numeric()` turns into NA and `sprintf()` into "NA" -- a
#' degraded branch otherwise indistinguishable from the intended one in numbers.csv.
.k_arm_stat <- function(arm, what = c("rho", "n")) {
  what <- match.arg(what)
  p <- "figures/figure_3/links/cell_dcv_demand_scaling_fafb_stats.txt"
  if (!file.exists(p)) {
    warning("numbers.R: ", p, " ABSENT -- figure 3(k) row SKIPPED.", call. = FALSE)
    return(NA_character_)
  }
  ln <- grep(sprintf("^ *%s +rho ", arm), readLines(p, warn = FALSE), value = TRUE)[1]
  if (is.na(ln)) {
    warning("numbers.R: no '", arm, " rho' line in ", p,
            " -- has the panel's sidecar format changed again?", call. = FALSE)
    return(NA_character_)
  }
  if (what == "rho") {
    v <- sub("^ *[a-z]+ +rho ([+-][0-9.]+).*$", "\\1", ln)
    n <- suppressWarnings(as.numeric(v))
    if (is.na(n)) {
      warning("numbers.R: could not read the partial rho from: ", ln, call. = FALSE)
      return(NA_character_)
    }
    sprintf("%+.3f", n)
  } else {
    v <- sub("^.*\\(n = ([0-9,]+) neurons\\)$", "\\1", ln)
    if (identical(v, ln)) {
      warning("numbers.R: could not read n from: ", ln, call. = FALSE)
      return(NA_character_)
    }
    v
  }
}

df <- data.frame(variable_name = character(), value = character(),
                 type = character(), description = character(), stringsAsFactors = FALSE)
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a)) b else a

# --- Dataset spine -----------------------------------------------------------
# "How many neurons did we MEASURE" is a dataset-wide question, so it is answered on
# `banc.dcv.all` (every DCV-scored neuron) and NOT on `banc.dcv` (the cell-type-annotated
# subset). Using the annotated subset made BANC report ~78k against FAFB's ~107k, i.e. it
# implied we measured FEWER neurons in the larger volume, when in fact the ~39k difference
# is neurons we scored but have not typed. Cell-type-keyed numbers still come from
# banc.dcv; only counts of measurement come from banc.dcv.all. (project rule, "banc.dcv vs
# banc.dcv.all".)
n_fafb_soma <- sum(!is.na(fafb.meta$soma_dcv_density) & fafb.meta$soma_dcv_density > 0)
if (!exists("banc.dcv.all")) {
  warning("numbers.R: banc.dcv.all is ABSENT -- falling back from the dataset-wide DCV-scored ",
          "count to the ANNOTATED subset banc.dcv. banc_soma_dcv_scored will UNDERCOUNT by ",
          "the unannotated-but-scored neurons. Fix banc_load_meta.R rather than quoting this.")
  banc_scored <- banc.dcv
} else {
  banc_scored <- banc.dcv.all
}
n_banc_soma <- sum(!is.na(banc_scored$banc_soma_dcv_density) & banc_scored$banc_soma_dcv_density > 0)
df <- df |>
  add_row("fafb_soma_dcv_scored", n_fafb_soma, "auto", "Number of FAFB neurons with a usable somatic DCV density (DCV detections per unit soma volume), after excluding afferent and ascending neurons and cells without FAFB annotation. Results.") |>
  add_row("banc_soma_dcv_scored", n_banc_soma, "auto", "Number of BANC neurons with a usable somatic DCV density, counted over all scored neurons including those without a cell-type annotation. Results.")

# --- DCV-rich threshold + fraction of cell types (per dataset) ---------------
thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
# The density the DCV-rich cut is fitted on (soma NP-DCV density since 2026-11-28). Every type or neuron
# call against thr$threshold / thr$banc_threshold uses THESE columns, never the all-DCV soma_dcv_density.
FD <- dcv_rich_density_col("fafb", thr); BD <- dcv_rich_density_col("banc", thr)
if (!FD %in% names(fafb.meta) || !BD %in% names(banc.dcv))
  stop("numbers.R: the loaders carry no ", FD, " / ", BD, " (NP-DCV soma density); load them through load_meta.R")
ct_rich_frac <- function(d, dens, thresh) {
  x <- d[[dens]]
  m <- d %>% dplyr::filter(!is.na(.data[[dens]]), .data[[dens]] > 0, !is.na(cell_type), cell_type != "") %>%
    dplyr::group_by(cell_type) %>% dplyr::summarise(md = median(.data[[dens]]), .groups = "drop")
  # `rich` (the NAMES) is returned alongside the counts so that anything wanting to break
  # the DCV-rich types down further uses THIS rule rather than reimplementing the median
  # test beside it -- two copies of a threshold rule is how the two drift apart.
  list(n_rich = sum(m$md > thresh), n_tot = nrow(m), frac = mean(m$md > thresh),
       rich = m$cell_type[m$md > thresh])
}
fr_f <- ct_rich_frac(fafb.meta, FD, thr$threshold)
fr_b <- ct_rich_frac(banc.dcv, BD, thr$banc_threshold)
# Where the (cell-type-calibrated) threshold falls in each distribution the figures draw.
# These four numbers reconcile a reading ASB flagged (2026-08-11): the threshold line sits
# near the 90th percentile gridline of the per-NEURON panels, yet only ~4/7% of intrinsic
# neurons are DCV-rich -- which agree exactly (100 - 96 = 4; 100 - 92 = 8), while the
# 14-15% DCV-rich figure is the fraction of cell TYPES, whose median distribution puts the
# same threshold at only the ~86th percentile.
df <- df |>
  add_row("fafb_dcv_rich_threshold", signif(thr$threshold, 3), "auto", "FAFB DCV-rich threshold on soma NP-DCV density: the cut that maximizes Cohen's kappa between FAFB and BANC cell-type DCV-rich calls over cell types present in both datasets, with BANC as the reference. Results; Methods.") |>
  add_row("banc_dcv_rich_threshold", signif(thr$banc_threshold, 3), "auto", "BANC DCV-rich threshold on soma NP-DCV density, from a cell-type ROC with protein-level peptidergic cell types of brain and nerve cord as positives: the most inclusive cut whose Youden's J is within 1 bootstrap standard error of the maximum. Results; Methods.") |>
  add_row("banc_dcv_rich_threshold_cv_sens", round(thr$banc_cv_sens %||% NA, 2), "auto", "Cross-validated sensitivity of the BANC DCV-rich threshold: fraction of protein-level peptidergic BANC cell types whose median somatic DCV density is above the cut.") |>
  add_row("banc_dcv_rich_threshold_auc", round(thr$banc_auc %||% NA, 3), "auto", "Area under the ROC curve of BANC cell-type median soma NP-DCV density for separating brain cell types with protein-level neuropeptide evidence from other cell types, the classifier behind the BANC DCV-rich threshold.") |>
  add_row("fafb_dcv_rich_celltypes", fr_f$n_rich, "auto", "FAFB cell types with median soma DCV above threshold (DCV-rich).") |>
  # THESE TWO FRACTIONS WERE NOT INDEPENDENT, AND THE CAUTION HAS NOW INVERTED (2026-09-16).
  # It read: both are 24.2%, which looks like striking cross-dataset agreement and is largely
  # built in, because BANC's threshold was SPECIFICITY-MATCHED to FAFB's operating point --
  # matching a RATE, so matching rich fractions is close to what the calibration asked for.
  # True until 2026-09-15, when the BANC cut was recalibrated to maximise Cohen's kappa against
  # FAFB's own DCV-rich CALLS over the 7,232 shared types. Nothing forces the rates to agree any
  # more: they came out 24.2% and 24.5% then, and 23.5% and 19.5% on the v2 soma scores (2026-10-26),
  # which is why no rate is written into the descriptions below -- it went stale once already.
  # A CAUTION THAT HAS INVERTED IS WORSE THAN NO CAUTION, because a description is what travels
  # with the number into the Sheet and the Doc -- this one would now tell a reader to discount an
  # agreement that has become a consequence. What must STILL not be quoted as replication is the
  # CONCORDANCE, the objective the new cut maximises; the independent cross-dataset quantity is
  # `dcv_celltype_cross_dataset_spearman` (0.795 over 7,381 types), which no threshold touches.
  add_row("fafb_dcv_rich_celltypes_frac", fr_f$frac, "auto", "Percentage of FAFB cell types with a somatic DCV score that are DCV-rich (median somatic DCV density above the FAFB DCV-rich threshold).") |>
  add_row("banc_dcv_rich_celltypes", fr_b$n_rich, "auto", "BANC cell types with median soma DCV above threshold (DCV-rich).") |>
  add_row("banc_dcv_rich_celltypes_frac", fr_b$frac, "auto", "Percentage of BANC cell types with a somatic DCV score that are DCV-rich (median somatic DCV density above the BANC DCV-rich threshold).") 

# --- Known-peptidergic validation --------------------------------------------

# --- Results paragraph: known-peptidergic cell types and where they sit -------
# The Results and Methods both say "we assigned XXX cell types ... to a wet-lab result"
# and "typically lie above the XXXth percentile". Percentile is computed over CELL-TYPE
# medians, not neurons, because DCV-rich is a cell-type-level call; the
# reported figure is the median percentile of the known-peptidergic types.

# Figure 2(a)'s population, as ONE source of truth (ASB, 2026-08-31: "These should all be
# calculated in numbers.R and kept in sync"). The Doc's legend carried two stale vintages of
# the same two quantities ("54 of the 65" and "85%", i.e. n_rich and its fraction) that had
# drifted apart; both now come from here, computed by the PANEL's own rule
# (panels_soma_dcv_validation.R panel_known_peptides: protein-level evidence, KCs excluded,
# DCV-rich = type MEDIAN above the banc threshold).
kp2a <- local({
  thr <- readRDS("data/thresholds/peptidergic_threshold.rds")$banc_threshold
  # The filter is kept SEPARATE from the group_by so the NEURON count is available too. S21(c)
  # quoted a neuron count (273, stale; the panel's own output says 311) and nothing computed it
  # into numbers.csv, so the number could only ever be typed and re-rot (636bc). Now both the
  # type count and the neuron count come from this one filter.
  cells <- banc.dcv %>%
    dplyr::filter(known_peptides_evidence %in% "protein_expression",
                  !grepl("^KC", cell_type), !is.na(cell_type), cell_type != "",
                  !is.na(.data[[BD]]), .data[[BD]] > 0)
  m <- cells %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(md = median(.data[[BD]]), .groups = "drop")
  list(n = nrow(m), n_neurons = nrow(cells), rich = sum(m$md > thr),
       frac = paste0(round(100 * sum(m$md > thr) / nrow(m)), "%"))
})
df <- df |>
  add_row("known_pep_protein_types_banc", kp2a$n, "auto", "Number of BANC cell types with protein-level neuropeptide evidence in the literature and a somatic DCV score, excluding Kenyon cells.") |>
  add_row("known_pep_protein_types_rich_banc", kp2a$rich, "auto", "Number of BANC cell types with protein-level neuropeptide evidence and a somatic DCV score (Kenyon cells excluded) whose median somatic DCV density, over the neurons with protein evidence, is above the BANC DCV-rich threshold.")

# --- Ground-truth set sizes ---------------------------------------------------
# banc_soma_gt_somata was sitting in the Sheet as a BLANK `manual` row owned by
# Yervand/Stephan -- but the ground-truth table is in this repo, so the count is ours to
# compute and there is no reason to leave it as a hole. Computing it also surfaces the fact
# the Methods currently cannot state: the BANC ground truth is NOT brain-only. 16 of the 44
# somata are in the nerve cord (7 motor, 9 visceral/circulatory), which is why Figure S1
# drawing only the brain misrepresents the training set.
#
# Region comes from the RAW annotation cache, NOT banc.dcv/.all: those are already filtered
# on annotation, so joining ground truth to them is circular and silently drops 13 of 44.
gt_banc_counts <- function() {
  p <- "data/ground_truth/ground_truth_banc_cv_folds.csv"   # v2: the 46 cross-validated cutouts (ASB 2026-11-01)
  raw_p <- "data/banc/banc_888_annotations_cache.feather"
  if (!file.exists(p)) {
    warning("numbers.R: ", p, " ABSENT -- banc_soma_gt_somata SKIPPED, not guessed.")
    return(NULL)
  }
  g <- suppressWarnings(.rd_csv(p, col_types = readr::cols(root_id = "c", .default = "?")))
  g <- g[!is.na(g$root_id) & nzchar(g$root_id), , drop = FALSE]
  # `first_pass` records who a soma was ASSIGNED to, not that they annotated it -- it is
  # filled for all 44 while the annotation itself (webknossos_link, qualitative call, second
  # pass) exists for exactly 42. Reading assignment as completion is what produced the wrong
  # reconciliation prose Meet Zandawala corrected on 2026-08-31: bancdcvsoma039 and 043 were
  # assigned to Diego and LEFT UNANNOTATED, not merely unreviewed. Count the evidence.
  n_assigned <- nrow(g)
  g <- g[nzchar(trimws(ifelse(is.na(g$webknossos_link), "", g$webknossos_link))), , drop = FALSE]
  if (nrow(g) < n_assigned)
    message(sprintf("  BANC ground truth: %d of %d assigned somata carry an annotation; %d ",
                    nrow(g), n_assigned, n_assigned - nrow(g)),
            "assigned-but-unannotated dropped from every count.")
  out <- list(n = nrow(g), n_assigned = n_assigned, n_vnc = NA_integer_,
              n_brain = NA_integer_, vnc_split = integer(0))
  if (!file.exists(raw_p)) {
    warning("numbers.R: ", raw_p, " ABSENT -- reporting the BANC ground-truth TOTAL only, ",
            "with NO regional split. Do not state the set is brain-only on this basis.")
    return(out)
  }
  raw <- arrow::read_feather(raw_p, col_select = c("root_id", "region", "super_class"))
  raw$rid <- as.character(raw$root_id)
  j <- dplyr::left_join(g["root_id"], raw[c("rid", "region", "super_class")],
                        by = c("root_id" = "rid"))
  out$n_vnc <- sum(j$region %in% "ventral_nerve_cord")
  out$n_brain <- sum(j$region %in% c("central_brain", "optic_lobe"))
  sc <- j$super_class[j$region %in% "ventral_nerve_cord"]
  out$vnc_split <- sort(table(sc[!is.na(sc) & nzchar(sc)]), decreasing = TRUE)
  out
}
# FAFB ground truth: the table is in this repo too, so the count is computed rather than left
# to disagree with itself. The Doc says 410, the Methods say 415 selected / 410 final, and
# the ground-truth page (Figure S1) drew 406 -- three numbers for one quantity. 410 is what data/ground_truth/ground_truth.csv
# holds; 406 is how many carry a soma coordinate and could be plotted. Both are recorded, so a
# panel can never again present the drawable subset as the set. ASB: numbers.csv is authoritative.
gt_fafb_counts <- function() {
  p <- "data/ground_truth/ground_truth_fafb_cv_folds.csv"   # v2: the 46 cross-validated cutouts (ASB 2026-11-01)
  if (!file.exists(p)) {
    warning("numbers.R: ", p, " ABSENT -- fafb_soma_gt_somata SKIPPED, not guessed.")
    return(NULL)
  }
  g <- suppressWarnings(.rd_csv(p, col_types = readr::cols(root_783 = "c", .default = "?")))
  g <- g[!is.na(g$root_783) & nzchar(g$root_783), , drop = FALSE]
  list(n = nrow(g))
}
gtf <- gt_fafb_counts()
if (!is.null(gtf)) {
  df <- df |>
    add_row("fafb_soma_gt_somata", gtf$n, "auto", "Number of annotated neuronal cell bodies (EM cutouts) in the FAFB somatic DCV ground truth, used to train and evaluate the somatic detector by 5-fold cross-validation. Results: detection.")
}

gtb <- gt_banc_counts()
if (!is.null(gtb)) {
  df <- df |>
    add_row("banc_soma_gt_somata", gtb$n, "auto", "Number of annotated neuronal cell bodies (EM cutouts, from brain and ventral nerve cord) in the BANC somatic DCV ground truth, used to train and evaluate the somatic detector by 5-fold cross-validation. Results: detection.") |>
    add_row("banc_soma_gt_somata_vnc", gtb$n_vnc, "auto", "Number of annotated BANC somatic DCV ground-truth cell bodies located in the ventral nerve cord.")
}
# BANC ground-truth somata with a position, as drawn in the ground-truth location map: read from the panel's own
# subtitle, written by R/figures/panels_ground_truth.R (n_placed), "(45 drawn; 1 has no position in the annotation)".
local({
  f <- "figures/figure_1/links/gt_soma_locations_banc.labs.tsv"
  tx <- if (file.exists(f)) paste(readLines(f, warn = FALSE), collapse = " ") else NA_character_
  m <- if (is.na(tx)) character(0) else regmatches(tx, regexec("\\(([0-9,]+) drawn;", tx))[[1]]
  if (length(m) < 2) { warning("numbers.R: no '(N drawn;' in ", f, " -- banc_soma_gt_somata_placed NOT written.", call. = FALSE); return(invisible()) }
  df <<- add_row(df, "banc_soma_gt_somata_placed", m[2], "auto",
    "Number of annotated BANC somatic DCV ground-truth cell bodies with a recorded position, drawn on the ground-truth location map.")
})

# banc_soma_gt_annotated (42) and banc_soma_gt_assigned (44) were RETIRED 2026-11-19: they counted the
# old 44-soma pool, not the 46 cross-validated cutouts the detector is scored on (banc_soma_gt_somata above), and no var/
# link in the live Doc used them. The 42-vs-44 history is in git (git log -S banc_soma_gt_annotated).

# --- Hemisphere reproducibility, computed the same way Fig 2A/2B draws it -----
# Identical recipe to panel_lr_correlation_combined(): per cell type, MEDIAN density of its left
# members against its right, R^2 from lm on log2. Computed here rather than read off the
# panel so the sentence and the figure cannot drift apart.
lr_r2 <- function(d, dens) {
  if (!"side" %in% colnames(d)) return(list(r2 = NA_real_, n = 0L))
  lr <- d %>%
    dplyr::filter(!is.na(.data[[dens]]), .data[[dens]] > 0, side %in% c("left", "right"),
                  !is.na(cell_type), cell_type != "") %>%
    dplyr::group_by(cell_type, side) %>%
    dplyr::summarise(m = median(.data[[dens]]), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = side, values_from = m) %>%
    dplyr::filter(!is.na(left), !is.na(right))
  if (nrow(lr) < 3) return(list(r2 = NA_real_, n = nrow(lr)))
  list(r2 = round(summary(lm(log2(right) ~ log2(left), data = lr))$r.squared, 2), n = nrow(lr))
}
# On the density the DCV-rich threshold is fitted on (soma NP-DCV density since 2026-11-28), as Figure 1h draws it.
if (is.null(thr$density_col_fafb) || is.null(thr$density_col_banc))
  stop("numbers.R: data/thresholds/peptidergic_threshold.rds names no density_col_fafb/_banc; refit with R/process/compute_threshold.R")
lr_f <- lr_r2(fafb.meta, thr$density_col_fafb)
lr_b <- lr_r2(banc.dcv, thr$density_col_banc)
df <- df |>
  add_row("fafb_lr_r2", lr_f$r2, "auto", sprintf("Left-right cell-type soma NP-DCV density R-squared (FAFB), per-type medians, lm on log2, %d cell types with both hemispheres. Asset soma_dcv_lr_hemisphere_combined.", lr_f$n)) |>
  add_row("banc_lr_r2", lr_b$r2, "auto", sprintf("Left-right cell-type soma NP-DCV density R-squared (BANC), per-type medians, lm on log2, %d cell types with both hemispheres. Asset soma_dcv_lr_hemisphere_combined.", lr_b$n)) |>
  # The n behind each R-squared, from the same lr_r2() call, so the count and the R-squared cannot disagree.
  add_row("fafb_lr_types", format(lr_f$n, big.mark = ","), "auto",
          "Number of FAFB cell types with soma NP-DCV density measured in neurons of both hemispheres, the cell types in the left-right comparison.") |>
  add_row("banc_lr_types", format(lr_b$n, big.mark = ","), "auto",
          "Number of BANC cell types with soma NP-DCV density measured in neurons of both hemispheres, the cell types in the left-right comparison.")

# --- Cross-dataset cell-type coverage ----------------------------------------
# "XXX% of FAFB cell types could be found in BANC". Join on fafb_cell_type, which agrees
# with the per-neuron fafb_match ground truth 100% of the time; BANC's own cell_type only
# agrees 91.3%, so joining on that would inflate this number.

# --- How many neurons are DCV-rich -------------------------------------------
# DCV-rich is a CELL-TYPE call (median above threshold); the neuron count is then every
# neuron belonging to such a type, NOT every neuron individually above threshold.
rich_neurons <- function(d, dens, thresh) {
  m <- d %>%
    dplyr::filter(!is.na(.data[[dens]]), .data[[dens]] > 0, !is.na(cell_type), cell_type != "") %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(md = median(.data[[dens]]), n = dplyr::n(), .groups = "drop")
  list(n = sum(m$n[m$md > thresh]), frac = sum(m$n[m$md > thresh]) / sum(m$n))
}
rn_f <- rich_neurons(fafb.meta, FD, thr$threshold)
df <- df |>
  add_row("dcv_rich_cells_frac", rn_f$frac, "auto", "Fraction of DCV-scored FAFB neurons that belong to a DCV-rich cell type. Results: DCV-rich estimate.")

# --- Single-cell transcriptomics ---------------------------------------------
# Added 2026-08-03, when this work moved into our scope. Every number here reads a
# summary CSV written by R/analysis/{motor_neuron_peptides.py,allen_brain_peptides.R};
# if a summary is absent the rows are skipped rather than faked, so the Doc shows red
# (nobody has supplied this) instead of a stale value.
#
# ALWAYS THE DEPTH-MATCHED COLUMN. Detection rate rises with library size however counts
# are normalised, and the groups being compared differ in depth -- motor neurons are
# sequenced ~45% deeper than other neurons in the Cachero atlas, which was enough to
# reverse the Nplp1 result entirely. The `_ds` columns are binomially downsampled to a
# common depth; the raw ones are not quotable.
read_if <- function(p) if (file.exists(p)) suppressMessages(.rd_csv(p, show_col_types = FALSE)) else NULL

mn_vnc <- read_if(dcv_ext("cachero_et_al_2026", "motor_neuron_summary_cachero.csv"))
if (!is.null(mn_vnc) && nrow(mn_vnc)) {
  r <- mn_vnc[mn_vnc$subset == "48h_APF", ][1, ]
  df <- df |>
    add_row("mn_vnc_n", r$n_motor_neurons, "auto", "Motor neurons identified in the Cachero et al. 2026 nerve-cord atlas at 48 h APF (rhea+futsch+twit all detected, Nguyen et al. 2024). Results: motor neurons.")
}

# Helpers computing numbers that used to be PARSED from the stats sidecars of panels on no page
# (2026-10-25, ASB: dynamic Doc numbers are computed in numbers.R). Defines functions only.
source("R/text/numbers_orphan_panels.R", local = TRUE)

# Cells the soma model was RUN on, read from the v2 per-soma exports (one row per nucleus). FAFB
# counts distinct fafb_783_id, because 1,513 FAFB roots carry more than one nucleus (112,610 somata
# over 111,097 cells) and the sentence says "cells"; BANC is one nucleus per banc_888_id. These two
# rows were typed from KMD's v1 figures (110,085 / 152,273) until 2026-10-26.
.soma_attempted <- local({
  rd <- function(ds, file, id) {
    f <- file.path(local_data_root, ds, file)
    if (!file.exists(f)) f <- file.path("data", ds, file)
    if (!file.exists(f)) { warning("soma_dcv_attempted: ", file, " not found; row is NA"); return(NA_integer_) }
    ids <- arrow::open_dataset(f) %>%
      dplyr::transmute(id = cast(cast(.data[[id]], arrow::int64()), arrow::utf8())) %>%
      dplyr::collect()
    length(unique(ids$id))
  }
  c(fafb = rd("fafb", "fafb_783_soma_dcv_density_scores_reannot_v2.parquet", "fafb_783_id"),
    banc = rd("banc", "banc_888_soma_dcv_density_scores_v2.parquet", "banc_888_id"))
})
# Where the soma export's cells go between *_soma_dcv_attempted and *_soma_dcv_scored (2026-11-24, Methods: DCV detection).
# BANC: the loader drops glia/trachea/not_a_neuron nuclei, and unannotated nuclei that fail its neuron screen (a predicted
# transmitter AND >= 1 synapse), before banc.dcv.all. FAFB: cells with no fafb.meta row, then the loader's afferent/ascending
# NA-out, then other NA or zero densities. Ids cast to text inside arrow (uint64).
.soma_excluded <- local({
  out <- c(banc_nonneuronal = NA_real_, banc_unscreened = NA_real_, fafb_unannotated = NA_real_,
           fafb_afferent_ascending = NA_real_, fafb_other = NA_real_, banc_afferent = NA_real_, banc_other = NA_real_)
  ids_of <- function(ds, file, id) {
    f <- file.path(local_data_root, ds, file)
    if (!file.exists(f)) f <- file.path("data", ds, file)
    if (!file.exists(f)) { warning("numbers.R: soma exclusions: ", file, " not found; rows NA", call. = FALSE); return(NULL) }
    arrow::open_dataset(f) %>% dplyr::transmute(id = cast(cast(.data[[id]], arrow::int64()), arrow::utf8())) %>%
      dplyr::collect() %>% dplyr::pull(id)
  }
  b <- ids_of("banc", "banc_888_soma_dcv_density_scores_v2.parquet", "nucleus_id")
  if (!is.null(b) && exists("banc.meta.all") && exists("banc.dcv.all")) {
    m <- banc.meta.all %>% dplyr::mutate(nucleus_id = as.character(nucleus_id)) %>%
      dplyr::filter(!is.na(nucleus_id), nucleus_id != "") %>% dplyr::distinct(nucleus_id, .keep_all = TRUE)
    nonneur <- m$super_class[match(b, m$nucleus_id)] %in% c("glia", "trachea", "not_a_neuron")
    dropped <- !b %in% as.character(banc.dcv.all$banc_id)
    if (any(nonneur & !dropped)) warning("numbers.R: ", sum(nonneur & !dropped), " glia/trachea/not_a_neuron nuclei are IN banc.dcv.all", call. = FALSE)
    out[["banc_nonneuronal"]] <- sum(nonneur)
    out[["banc_unscreened"]] <- sum(dropped) - sum(nonneur & dropped)
    # Inside banc.dcv.all: the loader NA-outs afferent somata (out of volume); the rest are NA or zero scores.
    d <- banc.dcv.all$banc_soma_dcv_density
    if ("flow" %in% names(banc.dcv.all)) {
      out[["banc_afferent"]] <- sum(is.na(d) & banc.dcv.all$flow %in% "afferent")
      out[["banc_other"]] <- sum(is.na(d)) - out[["banc_afferent"]] + sum(d %in% 0)
    } else warning("numbers.R: soma exclusions: banc.dcv.all has no flow column -- BANC afferent/other rows NA", call. = FALSE)
  } else warning("numbers.R: soma exclusions: banc.meta.all / banc.dcv.all ABSENT -- BANC exclusion rows NA", call. = FALSE)
  f <- ids_of("fafb", "fafb_783_soma_dcv_density_scores_reannot_v2.parquet", "fafb_783_id")
  if (!is.null(f) && exists("fafb.meta")) {
    f <- unique(f)
    fm <- fafb.meta[as.character(fafb.meta$root_783) %in% f, ]
    na <- is.na(fm$soma_dcv_density)
    out[["fafb_unannotated"]] <- sum(!f %in% as.character(fafb.meta$root_783))
    out[["fafb_afferent_ascending"]] <- sum(na & (fm$flow %in% "afferent" | fm$super_class %in% "ascending"))
    out[["fafb_other"]] <- sum(na) - out[["fafb_afferent_ascending"]] + sum(fm$soma_dcv_density %in% 0)
  } else warning("numbers.R: soma exclusions: fafb.meta ABSENT -- FAFB exclusion rows NA", call. = FALSE)
  out
})

# BANC glia against everything else, on the CURRENT (v2) soma scores. Glia are dropped before
# `banc.dcv`, so both glia rows below read the raw score parquet joined to banc.meta on nucleus_id.
# This read named the v1 file until 2026-10-26, which kept "50%" in the Results
# after every other BANC soma number had moved to v2; on v2 the ratio is 40%. v2 ids are uint64,
# so the id is cast to text INSIDE arrow (18-digit ids lose precision as doubles).
.banc_glia <- local({
  f <- file.path(local_data_root, "banc", "banc_888_soma_dcv_density_scores_v2.parquet")
  if (!file.exists(f)) f <- "data/banc/banc_888_soma_dcv_density_scores_v2.parquet"
  if (!file.exists(f)) {
    warning("numbers.R: the BANC glia rows are SKIPPED -- ", f, " absent.", call. = FALSE)
    NULL
  } else {
    p <- arrow::open_dataset(f) %>%
      dplyr::transmute(nucleus_id = cast(cast(nucleus_id, arrow::int64()), arrow::utf8()),
                       dens = dcv_density_score) %>% dplyr::collect()
    m <- banc.meta %>% dplyr::mutate(nucleus_id = as.character(nucleus_id)) %>%
      dplyr::distinct(nucleus_id, .keep_all = TRUE) %>% dplyr::select(nucleus_id, super_class)
    dplyr::inner_join(p, m, by = "nucleus_id") %>% dplyr::filter(is.finite(dens))
  }
})

# Proctolin enrichment in motor neurons, both atlases, read from the table the motor-enrichment panel draws
# (data/derived/single_cell/proctolin_motor_enrichment.csv, python/connectivity/proctolin_motor_enrichment.py; asset np_proc_motor_enrichment_combined).
# These rows used to read the atlas summaries above, which disagree with the panel: allen_gene_summary_brain.csv holds an
# older thinning draw (5.5x against 6.1x), and the cord row took the 48 h APF subset (3.3x) where the panel pools all stages (3.5x).
local({
  f <- "data/derived/single_cell/proctolin_motor_enrichment.csv"
  if (!file.exists(f)) { warning("numbers.R: ", f, " ABSENT -- mn_vnc_proc_enrichment and mn_brain_proc_enrichment NOT written.", call. = FALSE); return(invisible()) }
  t <- utils::read.csv(f, stringsAsFactors = FALSE)
  proc_ds <- function(reg) {
    v <- t$enrichment_ds[t$region == reg & t$gene == "Proc"]
    if (length(v) != 1 || !is.finite(v)) { warning("numbers.R: no depth-matched Proc row for region ", reg, " in ", f, " -- row NOT written.", call. = FALSE); return(NA_character_) }
    format(signif(v, 2), scientific = FALSE, trim = TRUE)   # 2 s.f. without "1.5e+02"
  }
  v <- proc_ds("nerve cord"); b <- proc_ds("brain")
  # detection rule and common library size, read from the table so the descriptions cannot drift from it
  mr <- unique(t$min_reads); if (length(mr) != 1) stop("numbers.R: ", f, " carries more than one min_reads")
  umi <- function(reg) format(round(unique(t$ds_depth_umi[t$region == reg])), big.mark = ",")
  rule <- function(reg) sprintf("after binomial thinning of all cells to a common library size of %s UMI; a gene counts as detected in a cell with at least %d read%s after thinning, and cells shallower than the common size are left out. Motor neurons are cells with at least 1 read each of rhea, futsch and twit.", umi(reg), mr, if (mr == 1) "" else "s")
  if (!is.na(v)) df <<- add_row(df, "mn_vnc_proc_enrichment", v, "auto", paste0("Fold enrichment of proctolin detection in nerve-cord motor neurons over all other neurons in the Cachero et al. 2026 pupal nerve-cord atlas (mature neurons, all stages pooled), ", rule("nerve cord"), " Results: motor neurons."))
  if (!is.na(b)) df <<- add_row(df, "mn_brain_proc_enrichment", b, "auto", paste0("Fold enrichment of proctolin detection in adult central-brain motor neurons over all other neurons in the Allen et al. 2026 atlas, ", rule("brain"), " Results: motor neurons."))
})
{
  df <- df |>
    add_row("glia_scored_banc", if (is.null(.banc_glia)) NA_character_ else format(sum(.banc_glia$super_class %in% "glia" & .banc_glia$dens > 0), big.mark = ","), "auto", "Number of BANC glia whose nuclei have a non-zero somatic DCV score, the glia over which the glial median somatic DCV density is taken. Results.") |>
    # THE RATIO BEHIND THE WORD "half" (closing a 2026-09-18 item). The Doc reads
    # "The [11,581](var/glia_scored_banc) scored glial nuclei average at half the neuronal median"
    # -- the COUNT is linked and refreshable while "half" is spelt out with nothing behind it, in
    # the same sentence. `updateHyperlinkVariables` cannot touch a word and `check_doc_vs_figures`
    # cannot see one, so nothing would catch it drifting. This is the same shape as the "sixteen
    # kinds" defect. AUTO, not hardcoded, because that is the whole point.
    # THE THREE DETECTION TOTALS THE MAP LEGENDS QUOTE AS PLAIN TEXT (closing).
    # figure 1's three maps each name a detection count -- 21,139,909 / 51,456,929 /
    # 142,454,767 when this was written (2026-09-21; the maps were then (e), (f), (g) and are
    # (d), (c), (e) since the 2026-10 re-cut; BANC and FAFB-cell counts have since moved to
    # 41,542,120 and 149,698,710 -- read them from the rows below) -- and none was a variable, so nothing would catch them drifting when a
    # detector is re-run. All three are ROW COUNTS of a committed table, so they cost metadata
    # only: `open_dataset()$num_rows` never reads the data. Verified 2026-09-21 that each equals
    # the number the legend already carries, so these PROTECT today's values rather than change
    # them. NB deliberately NOT named `*_dcv_detections` -- fafb_soma_dcv_detections already
    # exists and is a DIFFERENT quantity (DCVs in FAFB BRAIN somata, 23,515,574); these are
    # whole-table totals for the maps.
    # THIS ROW COUNTED THE WRONG MODEL, 2026-09-23. It hardcoded v1's feather (142,454,767 rows)
    # while the panel it feeds -- then figure 1(g), now 1(e), cell_dcv_vesicle_map_fafb -- is drawn
    # from v2, and said so in its own subtitle (then 200,000,250 rows; 149,698,710 on 2026-10-23): "Every one of the 200,000,250 detections in
    # fafb_783_cell_dcv_v2_detections.parquet". `R/startup/cell_dcv_source.R` was written on
    # 2026-09-10 to be the ONE place that resolves this path, precisely so the model could be
    # switched without editing sixteen files; numbers.R was missed, so the legend's linked count
    # stayed on the old model with nothing to say so. It goes through the resolver now, and
    # therefore follows DCV_CELL_MODEL like everything else.
    # 2026-11-19: the row count of cell_dcv_path() is NOT figure 1(e)'s count. On a laptop that still holds the
    # 10-23 table it read 149,698,710 and pulled dcv_total_detections_millions to 375; figure 1(e) is drawn from the 10-27
    # export's is_rep rows (211,439,033, its own subtitle). Read the same tracked totals file as the BANC row below.
    add_row("fafb_cell_dcv_map_detections", {
      .map_totals_fafb <- read_csv_robust("data/derived/maps/cell_dcv_map_totals.csv")
      format(.map_totals_fafb$n_detections[.map_totals_fafb$dataset == "fafb"], big.mark = ",", trim = TRUE)
    }, "auto",
            "Number of whole-cell DCV detections in FAFB, all DCV kinds, counted once per vesicle, drawn on the FAFB whole-cell DCV map.") |>
    # Both soma map counts read the TRACKED summary the O2 producer writes beside the (gitignored,
    # 240-330 MB) map tables, so the laptop can quote them without holding the tables.
    add_row("fafb_soma_dcv_map_detections", .soma_map_v2("fafb"), "auto",
            "Number of somatic DCV detections in FAFB, all DCV kinds, one per vesicle, drawn on the FAFB soma DCV maps.") |>
    add_row("banc_soma_dcv_map_detections", .soma_map_v2("banc"), "auto",
            "Number of somatic DCV detections in BANC, all DCV kinds, one per vesicle, drawn on the BANC soma DCV maps.") |>
    # Figure 1(c)'s own count, binned from the export's is_rep rows; the same detections as banc_cell_dcv_detections.
    add_row("banc_cell_dcv_map_detections", {
      .map_totals <- read_csv_robust("data/derived/maps/cell_dcv_map_totals.csv")
      format(.map_totals$n_detections[.map_totals$dataset == "banc"], big.mark = ",", trim = TRUE)
    }, "auto",
            "Number of whole-cell DCV detections in BANC, all DCV kinds, counted once per vesicle, drawn on the BANC whole-cell DCV map.") |>
    add_row("banc_cell_dcv_map_detections_million", {
      .map_totals_m <- read_csv_robust("data/derived/maps/cell_dcv_map_totals.csv")
      format(signif(.map_totals_m$n_detections[.map_totals_m$dataset == "banc"] / 1e6, 3), trim = TRUE)
    }, "auto",
            "BANC whole-cell DCV detections, all DCV kinds, counted once per vesicle, in millions to 3 significant figures (the Doc reads \"X million\"). Highlights; Summary.") |>
    add_row("glia_neuron_dcv_ratio", {
      # THE LOADERS CANNOT SUPPLY THIS: glia carry a DCV score but are DROPPED before
      # `banc.dcv`/`banc.dcv.all`, so the ratio comes from `.banc_glia` (defined above).
      if (is.null(.banc_glia)) NA_character_ else {
        j <- dplyr::filter(.banc_glia, dens > 0)
        g <- j$dens[j$super_class %in% "glia"]; n <- j$dens[!j$super_class %in% "glia"]
        if (length(g) < 100 || length(n) < 100) {
          warning("numbers.R: glia_neuron_dcv_ratio SKIPPED -- ", length(g), " glia and ",
                  length(n), " non-glia after the join, so the medians are not stable.",
                  call. = FALSE)
          NA_character_
        # PER CENT, not a bare ratio: the Doc sentence reads "averaged 50% of the neuronal median".
        } else sprintf("%.0f%%", 100 * median(g) / median(n))
      } },
      "auto", "Median somatic DCV density of BANC glia (non-zero scores) as a percentage of the median somatic DCV density of all other scored BANC cells. Results.") |>
    add_row("pep_prevalence_fafb_brain", {
      v <- fafb.meta[[FD]]; v <- v[is.finite(v) & v > 0]
      sprintf("%.1f%%", 100 * mean(v > thr$threshold)) },
      "auto", "Per-NEURON fraction of scored FAFB neurons above the DCV-rich threshold. The brain headline: converges with the Allen single-cell estimates (strict rule 2.8%, broad depth-matched 4.1%) from an independent modality. Results: how many peptidergic neurons.") |>
    add_row("pep_prevalence_banc_brain", {
      v <- banc.dcv %>% dplyr::filter(!banc_region %in% "ventral_nerve_cord",
                                      is.finite(.data[[BD]]), .data[[BD]] > 0)
      sprintf("%.1f%%", 100 * mean(v[[BD]] > thr$banc_threshold)) },
      "auto", "Per-NEURON fraction of scored BANC BRAIN neurons whose OWN density is above the BANC threshold -- NOT the share of neurons belonging to a DCV-rich type, which is banc_brain_dcv_rich_type_neurons_frac (2026-10-15: the Results sentence 'DCV-rich types tend to be small, so they make up ...' means type membership and must link that row). Threshold: the specificity-matched cut (option 2: same false-positive price on ground truth as FAFB; the matched and Youden sensitivities are banc_dcv_rich_threshold_matched_sens and _cv_sens, not restated here). NB this stays ~2x FAFB's brain figure at matched specificity -- the gap is NOT an operating-point artefact and reads as a real detector/scale difference between connectomes; quote the FAFB<->single-cell convergence as the brain headline and this as the caveat. Results: how many peptidergic neurons.") |>
    add_row("pep_prevalence_banc_vnc", {
      v <- banc.dcv %>% dplyr::filter(banc_region %in% "ventral_nerve_cord",
                                      is.finite(.data[[BD]]), .data[[BD]] > 0)
      sprintf("%.1f%%", 100 * mean(v[[BD]] > thr$banc_threshold)) },
      "auto", "Percentage of BANC ventral nerve cord neurons with a somatic DCV score whose own somatic DCV density is above the BANC DCV-rich threshold (a per-neuron call, not cell-type membership). Results: how many peptidergic neurons.") |>
    # THREE PANELS WERE ALL BEING CALLED "the gene panel" and only one had a variable, so the
    # Results sentence "at least one of the 52 neuropeptide precursor genes" was hyperlinked to
    # np_genes_candidate (52). The Apps Script would have replaced a correct 31 with 52 and
    # made the sentence false -- the failure mode this pipeline exists to prevent, arriving
    # through a mislinked identity rather than a stale value (review, 2026-08-20).
    add_row("np_genes_census_panel", {
      cp <- tryCatch(dcv_ext("allen_et_al_2026", "allen_np_gene_census.csv"), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NA_character_", call. = FALSE); NA_character_ })
      if (is.na(cp) || !file.exists(cp)) {
        warning("numbers.R: allen_np_gene_census.csv ABSENT -- np_genes_census_panel is SKIPPED ",
                "rather than typed, since its whole point is to be counted from the file.")
        NA_integer_
      } else {
        g <- .rd_csv(cp, show_col_types = FALSE)$gene
        length(setdiff(g, "Arc1"))   # the same NOT_PEPTIDES drop python/single_cell/build_single_cell_np_tables.py makes
      }},
      "auto", "Genes in the CENSUS peptide panel (NOT data/reference/np_gene_panel.csv) that dcv_group_peptide_lists.R runs: the allen_np_gene_census.csv rows, minus Arc1 if present (it is not, so the count is the full 52 -- the drop is kept to mirror python/single_cell/build_single_cell_np_tables.py rather than because it fires). COUNTED from the file: supplement-25's panel called it a '51-gene panel', which was wrong by one. DISTINCT from the ORN/PN panels' 51, which is a different list again (GSE162121's 58 genes minus 7 machinery genes) and is correct as drawn. Supp 15; Supp 13.") |>
    # The np_metric_peptide_* family (KMD's single-label classifier + our grouped-fold
    # panel) was RETIRED 2026-09-03: figure 6(a) is now the plane-choice
    # panel and no page draws the peptide classifier. The rows are in the git history.
    # `prt`, NOT `pr`: a `{}` block passed as an argument is a promise evaluated in the
    # CALLING frame, so assigning `pr` here clobbers the outer `pr` (the Allen Proc row)
    # that mn_brain_proc_frac reads three rows below -- which is exactly what it did.
    # COMPUTED HERE (2026-10-25), no longer parsed from the panel's sidecar: .cx_np_rho()
    # (R/text/numbers_orphan_panels.R) re-runs build_allen_cx_np_panel()'s join and its drawn
    # statistic, on median soma DCV DENSITY (ASB 2026-10-25; the panel drew COUNT); the panel and
    # its producer file retired 2026-10-25 (git history), so this is now the only implementation. A missing
    # input warns and the row is SKIPPED (carried forward), never estimated.
    (\(d) { v <- .cx_np_rho()
      if (is.na(v)) return(d)
      add_row(d, "cx_np_expr_dcv_rho", v, "auto", "Spearman correlation between neuropeptide-gene detection (Allen type-II atlas: the fraction of a type's cells with >= 1 read of >= 1 curated neuropeptide gene) and median somatic DCV DENSITY across central-complex cell types named identically in both. Density, not count (ASB 2026-10-25): cp10k is a concentration, so it is paired with a concentration. Over 12 matched cell types. THE P-VALUE IS DELIBERATELY NOT QUOTED HERE: the number that used to sit here (P = 0.956) matched no statistic the panel computed -- the nearest, 0.939, belonged to the SUPERSEDED census-mean x, so the prose was quoting a test the panel had stopped drawing. Computed in numbers.R from the panel's inputs (.cx_np_rho), not read from its sidecar.") })() |>
    # FIGURE 3(c): the per-gene hemilineage ranking. Every value is PARSED FROM THE PANEL'S
    # SIDECAR TABLE, never recomputed here -- the panel owns the permutation bar and the gene set,
    # and a second implementation is how the Doc and the figure come to disagree. The sidecar
    # prints a markdown table of every gene that is not "n.s.", so the four clearing genes and the
    # chance level all come from the same parse.
    add_row("hemi_gene_rho", {
      # REPOINTED 2026-09-01 to the analysis's own CSV. It used to parse a markdown table out of
      # the panel sidecar, which had already cost one silently-red var/ (the header row parsed as
      # a data row and gave as.numeric("chance") = NA). The three-region analysis writes
      # data/derived/single_cell/gene_dcv_rho_by_dataset.csv, so the numbers can be READ rather than
      # scraped. The variable's meaning is unchanged: it is still the NERVE-CORD hemilineage arm,
      # the same 32 units and the same permutation bar the old cord-only panel used.
      hp <- "data/derived/single_cell/gene_dcv_rho_by_dataset.csv"
      if (!file.exists(hp))
        stop("numbers.R: ", hp, " ABSENT -- the figure 2(f) numbers cannot be read. Rebuild with ",
             "Rscript R/analysis/gene_dcv_rho_three_datasets.R rather than typing rho values here.")
      gd <- .rd_csv(hp, show_col_types = FALSE)
      gd <- gd[gd$dataset == "nerve cord" & gd$family %in% c("machinery", "neuropeptide"), ]
      if (!nrow(gd)) stop("numbers.R: no nerve-cord rows in ", hp)
      hg <- stats::setNames(gd$rho, ifelse(gd$gene == "IA.2", "IA-2", gd$gene))
      want <- c("Pal2", "amon", "7B2")
      if (!all(want %in% names(hg)))
        stop("numbers.R: ", paste(setdiff(want, names(hg)), collapse = ", "),
             " missing from the 3(c) table -- the clearing gene set changed, so the Doc sentence ",
             "naming them needs rewriting before these rows are trusted.")
      assign(".hemi_chance", as.numeric(gd$fw_bar[1]), envir = .GlobalEnv)
      assign(".hemi_rho", hg, envir = .GlobalEnv)
      round(unname(hg["Pal2"]), 3)
    }, "auto", paste("Spearman correlation of Pal2 expression with BANC median somatic DCV density",
                     "across 32 nerve-cord hemilineages -- the strongest of 43 curated peptide and",
                     "machinery genes. Read from the panel sidecar.")) |>
    add_row("hemi_rho_best_peptide", {
      # The best INDIVIDUAL peptide. It did NOT clear on count (0.380, pre-pin); on the pin, on
      # density, Nplp1 DOES clear (0.646 against a bar of 0.581, 2026-11-03), so do not
      # write "not one peptide" from this row. Recomputed from the panel's inputs because the sidecar table prints only the
      # genes that clear or are flagged, and by construction no peptide is on it.
      # READ WHAT THE PANEL ACTUALLY TESTED, do not re-derive it. This block used to recompute
      # the correlations here from cachero_hemilineage_gene_expression.csv filtered on
      # `family == "neuropeptide"` -- and that column is from the OLD 33-gene panel (written  # panel-count-ok
      # 2026-08-30, one day before the panel grew to 52), so this row was computed over 33 genes
      # while figure 2(f) tested 52. An analysis and the number describing it must not be able to
      # disagree, which is exactly what a second derivation guarantees they can.
      # gene_dcv_rho_by_dataset.csv is what the panel wrote, with the corrected classification.
      z <- .rd_csv("data/derived/single_cell/gene_dcv_rho_by_dataset.csv", show_col_types = FALSE)
      z <- z[z$dataset == "nerve cord" & z$family == "neuropeptide", ]
      round(max(z$rho, na.rm = TRUE), 3)
    }, "auto", paste("The strongest correlation any INDIVIDUAL neuropeptide reaches against median",
                     "somatic DCV density across the 32 nerve-cord hemilineages (Nplp1). Compare with",
                     "the family-wise bar hemi_rho_fwer: on the 10-27 pin Nplp1 clears it (0.646 against a bar of 0.581),",
                     "so this row no longer supports a 'no peptide clears' claim.")) |>
    add_row("hemi_n_genes", {
      z <- .rd_csv("data/derived/single_cell/gene_dcv_rho_by_dataset.csv", show_col_types = FALSE)
      length(unique(z$gene[z$dataset == "nerve cord" &
                             z$family %in% c("neuropeptide", "machinery")]))
    }, "auto", "Curated peptide and machinery genes tested in figure 3b. Sets the family-wise bar. Counted from what the panel wrote, not re-derived from the cord table's stale `family` column.") |>
    add_row("hemi_n_peptides", {
      z <- .rd_csv("data/derived/single_cell/gene_dcv_rho_by_dataset.csv", show_col_types = FALSE)
      length(unique(z$gene[z$dataset == "nerve cord" & z$family == "neuropeptide"]))
    }, "auto", "Individual neuropeptides among them; the strongest, Nplp1, does NOT clear the family-wise bar. Counted from the analysis output, so it cannot drift from what was tested.") |>
    add_row("procr_cardiomyocyte_frac", {
      mm <- .rd_csv("data/single_cell/fca_muscle_npr_expression.csv", show_col_types = FALSE)
      prt <- mm[mm$gene == "Proc-R" & mm$annotation != "leg muscle motor neuron", ]
      round(max(prt$frac_pos), 3)      # a _frac row stores the FRACTION; fmt() adds the %
    }, "auto", "Highest Proc-R detection fraction across FCA muscle populations (GSE218661 body+head): cardiomyocytes. Proctolin receptor is a HEART receptor first (94% cardiomyocytes, 71% alary, 57% heart ventral longitudinal), head skeletal muscle 46%. Supports the motor-neuron/proctolin analysis. Asset `fca_muscle_npr_expression_singlecell`.") |>
    add_row("procr_head_muscle_frac", {
      mmh <- .rd_csv("data/single_cell/fca_muscle_npr_expression.csv", show_col_types = FALSE)
      round(mmh$frac_pos[mmh$gene == "Proc-R" & mmh$annotation == "skeletal muscle of head"][1], 3)
    }, "auto", "Proc-R detection fraction in FCA head skeletal muscle (covers antennal muscles): single-cell support for proctolin signaling at antennal muscles. Asset `fca_muscle_npr_expression_singlecell` (built by R/figures/panels_fca_muscle_npr.R).")
}

# --- The aminergic over-call, COMPUTED ("so the caveat is quotable rather than
# --- re-derived") -------------------------------------------------------------------------
# Every one of these was `hardcoded` with its counts typed into the description, which is how
# `nt_da_overcall_factor`'s description came to say "5,898 CENTRAL-BRAIN dopaminergic" when
# 5,898 is the DATASET-WIDE count. The predicted counts and the recall/precision pair are now
# measured; only the published aminergic census stays a constant, because it is literature.
#
# WHAT THE MEASUREMENT SAYS, AND IT QUALIFIES THE EARLIER CONCLUSION, which read
# "octopamine survives and should carry the claim" on the strength of 205 predicted against
# ~106 described. Its precision is 15%, and 51% of the 205 are PHOTORECEPTORS (R1-6/R7/R8).
# A 2x over-call is far better than dopamine's 28x, but a class that is 85% not-octopaminergic
# and half photoreceptor is still not something to quote a mean DCV density for. Octopamine is
# the least contaminated aminergic class, not a clean one.
NT_CENSUS <- c(dopamine = 208, serotonin = 33, octopamine = 106)  # the Doc's central-brain census
NT_KNOWN  <- c(dopamine = "^(PAM|PPL|PPM)", serotonin = "^(5-HT|CSD$|DPM$)", octopamine = "^OA-")
# The ABBREVIATIONS ARE FIXED, not derived: `nt_da_overcall_factor` and `nt_oa_predicted` are
# the names that already exist (and may already be linked in the Doc), so a substr() scheme
# that produced nt_do_* would silently orphan every one of those links.
NT_ABB    <- c(dopamine = "da", serotonin = "sert", octopamine = "oa")
if (exists("fafb.meta") && all(c("top_nt", "cell_type") %in% names(fafb.meta))) {
  .n <- fafb.meta[!is.na(fafb.meta$top_nt) &
                  !is.na(fafb.meta$cell_type) & nzchar(fafb.meta$cell_type), , drop = FALSE]
  for (.nt in names(NT_CENSUS)) {
    .pred <- .n$top_nt %in% .nt
    .known <- grepl(NT_KNOWN[[.nt]], .n$cell_type)
    if (!sum(.known)) {
      warning("numbers.R: no cell type matches the known-", .nt, " pattern '",
              NT_KNOWN[[.nt]], "' -- recall/precision for ", .nt, " SKIPPED, not guessed. ",
              "The type vocabulary has changed; find the current names before quoting either.",
              call. = FALSE)
      next
    }
    df <- df |>
      add_row(paste0("nt_", NT_ABB[[.nt]], "_predicted"), sum(.pred), "auto", sprintf(
        paste0("FAFB neurons the transmitter predictor calls %s, against ~%d described in the ",
               "published central-brain census -- a %.0fx over-call. Recall on known %s types ",
               "(%s) is %.1f%%, precision %.1f%%: the predictor's problem is PRECISION, not ",
               "recall, which is the expected failure mode for a rare class in a six-way ",
               "classifier. Quotable caveat for asset soma_dcv_vs_neurotransmitter_concordant_banc."),
        .nt, NT_CENSUS[[.nt]], sum(.pred) / NT_CENSUS[[.nt]], .nt, NT_KNOWN[[.nt]],
        100 * mean(.pred[.known]), 100 * mean(.known[.pred]))) |>
      add_row(paste0("nt_", NT_ABB[[.nt]], "_overcall_factor"),
              round(sum(.pred) / NT_CENSUS[[.nt]]), "auto", sprintf(
        paste0("Fold over-call of the PREDICTED %s class against the published census (%d ",
               "predicted / ~%d described). The class is ~%.0f%% not %s, so it must NEVER be ",
               "presented as a population -- no mean DCV density, no rank against the other ",
               "transmitters. Asset soma_dcv_vs_neurotransmitter_concordant_banc."),
        .nt, sum(.pred), NT_CENSUS[[.nt]], 100 * (1 - mean(.known[.pred])), .nt)) |>
      # PRECISION AS ITS OWN ROW. It was computed here already but only ever embedded in the
      # sentence above, so anything wanting to quote it had to re-derive it or type it -- and a
      # panel subtitle did exactly that, carrying "~65x" where this computes 64x. A number that
      # is quoted needs to be a variable.
      # THE CENSUS ITSELF NEEDS A ROW, and had none until 2026-09-16. `NT_CENSUS` is
      # quoted inside three DESCRIPTIONS above ("~106 described", "~208", "~33") and nowhere as
      # a value, so nothing in the Doc could link it -- a drafted Doc sentence
      # is blocked on exactly this, on `var/nt_oa_census`. It is the same defect as the Methods'
      # plain-text "10 nerve-cord positive types": a number the manuscript states, living only
      # in another variable's prose, where no `var/` link can reach it and nothing updates it.
      # `hardcoded` because it is a LITERATURE count, not something this repo measures.
      # SOURCE (2026-11-19): literature counts ('Mao & Davis 2009 et al.');
      # the full reference list for 208 / 33 / 106 was never assembled.
      add_row(paste0("nt_", NT_ABB[[.nt]], "_census"), NT_CENSUS[[.nt]], "hardcoded", sprintf(
        paste0("Published central-brain census of %s neurons, the denominator of ",
               "nt_%s_overcall_factor. A literature figure, NOT measured here -- name the source ",
               "when you quote it. Quote it WITH nt_%s_precision (%.1f%%): matching the census ",
               "SIZE is not the same as calling the right neurons, which is octopamine's case."),
        .nt, NT_ABB[[.nt]], NT_ABB[[.nt]], 100 * mean(.known[.pred]))) |>
      add_row(paste0("nt_", NT_ABB[[.nt]], "_precision"),
              sprintf("%.1f%%", 100 * mean(.known[.pred])), "auto", sprintf(
        paste0("Precision of the predicted-%s class: the share of neurons called %s that belong ",
               "to a KNOWN %s cell type. Recall is %.1f%%, so the failure mode is precision, not ",
               "recall. Quote it WITH nt_%s_overcall_factor -- a class can be near the right SIZE ",
               "and still be mostly the wrong neurons, which is octopamine's case exactly. ",
               "This precision is why the predicted aminergic groups are read as diagnostic only."),
        .nt, .nt, .nt, 100 * mean(.pred[.known]), NT_ABB[[.nt]]))
  }
} else {
  warning("numbers.R: fafb.meta lacks top_nt/cell_type -- the aminergic over-call rows are ",
          "SKIPPED, not carried over from a previous hardcoded value.", call. = FALSE)
}


# --- the OTHER half of the same Doc sentence: how broadly the machinery genes are expressed ---
# "Across three atlases the processing (XXX%) and release genes (XXX%) are expressed broadly,
# while dimm marks only 0.38% ... and CrebA, only 3.5% (Figure S4e)." The dimm and CrebA halves
# have had rows since August; the processing and release halves were still XXX placeholders.
#
# READ FROM THE PANEL'S OWN SIDECAR, which is the only record of what S4(e) draws -- the same
# reason that sidecar was written at all (its header says so). The panel's `kind` column IS the
# processing / release / fate grouping the sentence uses, so no gene list is retyped here; a
# regrouping in panels_np_machinery_landscape.R travels to these rows on the next run.
#
# THE VALUE IS A RANGE, DELIBERATELY, AND IT MUST NOT BE COLLAPSED TO ONE FIGURE. The panel's own
# caption says these three atlases "are NOT comparable BETWEEN" one another (median library sizes
# differ ~8.7-fold), so a single pooled percentage would be a statistic the panel refuses to draw.
# The range spans genes AND atlases; the per-atlas medians are in the description so a reader can
# see which denominator each end comes from.
.mpv <- "figures/figure_1/links/np_machinery_prevalence_combined_stats.txt"
if (!file.exists(.mpv)) {
  warning("numbers.R: ", .mpv, " ABSENT -- np_processing_gene_prevalence and ",
          "np_release_gene_prevalence are SKIPPED, not guessed. Rebuild with ",
          "build_np_machinery_panels() in R/figures/panels_np_machinery_landscape.R.",
          call. = FALSE)
} else {
  .mpv_rows <- grep("^[|][^:-]", readLines(.mpv, warn = FALSE), value = TRUE)
  .mpv_f <- strsplit(sub("^[|]", "", sub("[|][[:space:]]*$", "", .mpv_rows)), "[|]")
  .mpv_tab <- data.frame(
    gene    = trimws(vapply(.mpv_f, function(x) x[[2]], character(1))),
    region  = trimws(vapply(.mpv_f, function(x) x[[3]], character(1))),
    percent = suppressWarnings(as.numeric(trimws(vapply(.mpv_f, function(x) x[[4]], character(1))))),
    kind    = trimws(vapply(.mpv_f, function(x) x[[5]], character(1))),
    stringsAsFactors = FALSE)
  .mpv_tab <- .mpv_tab[!is.na(.mpv_tab$percent), ]
  .n_atlas <- length(unique(.mpv_tab$region))
  if (!nrow(.mpv_tab) || !all(c("processing", "release") %in% .mpv_tab$kind)) {
    warning("numbers.R: ", .mpv, " parsed to ", nrow(.mpv_tab), " usable rows with kinds '",
            paste(unique(.mpv_tab$kind), collapse = "/"), "' -- the sidecar table format has ",
            "DRIFTED, so np_processing_gene_prevalence and np_release_gene_prevalence are ",
            "SKIPPED rather than computed from a misread table.", call. = FALSE)
  } else {
    if (.n_atlas != 3)
      warning("numbers.R: ", .mpv, " carries ", .n_atlas, " atlases, not the 3 the Doc sentence ",
              "says ('Across three atlases') -- the prevalence rows are still written, but their ",
              "descriptions name the atlases present and the sentence needs re-reading.",
              call. = FALSE)
  }
}

# --- how many connectome cell types have a DIRECT transcriptomic mapping (Figure S5) ----------
# The Doc: "Only a small number of cell types, approx XXX (Figure S5), have been directly mapped
# to transcriptomic [types]". S6 IS that set drawn out: one row per cell type that carries BOTH a
# named transcriptomic mapping and an EM DCV measure, in five atlas arms.
#
# NOT census_types_known (136), which counts types with a curated LITERATURE peptide annotation --
# a different population with a different warrant, and reusing it here would have been wrong in a
# way no check would catch. (This comment used to call those 136 "PROTEIN-level"; measured
# 2026-10-07, only 65 carry immunohistochemical evidence -- see census_types_known_immuno.)
#
# Counted from the panel's own sidecar rather than from the five atlas tables, because the panel
# DROPS atlas types with no EM measure (its sidecar names every one) and it is the drawn set the
# sentence points the reader at.
.s6 <- "figures/figure_1/links/np_gene_dcv_correlation_combined_stats.txt"
if (!file.exists(.s6)) {
  warning("numbers.R: ", .s6, " ABSENT -- transcriptome_mapped_celltypes is SKIPPED, not ",
          "guessed. Rebuild the S8 panel (np_gene_dcv_correlation_combined).", call. = FALSE)
} else {
  .s6_rows <- grep("^[|][^:-]", readLines(.s6, warn = FALSE), value = TRUE)
  .s6_f <- strsplit(sub("^[|]", "", sub("[|][[:space:]]*$", "", .s6_rows)), "[|]")
  .s6_tab <- data.frame(
    arm     = trimws(vapply(.s6_f, function(x) x[[1]], character(1))),
    n_types = suppressWarnings(as.integer(trimws(vapply(.s6_f, function(x) x[[5]], character(1))))),
    stringsAsFactors = FALSE)
  .s6_tab <- unique(.s6_tab[!is.na(.s6_tab$n_types), c("arm", "n_types")])
  if (!nrow(.s6_tab) || anyDuplicated(.s6_tab$arm)) {
    warning("numbers.R: ", .s6, " gave ", nrow(.s6_tab), " arm/n_types pairs",
            if (nrow(.s6_tab)) paste0(" with a DUPLICATED arm (", paste(.s6_tab$arm, collapse = "/"),
            ")") else "", " -- the sidecar's `n_types` column has moved, so ",
            "transcriptome_mapped_celltypes is SKIPPED rather than summed from a misread table.",
            call. = FALSE)
  } else {
    df <- add_row(df, "transcriptome_mapped_celltypes", sum(.s6_tab$n_types), "auto", "Number of connectome cell types with a direct mapping to a named cell type in a single-cell transcriptomic atlas and an EM somatic DCV measure, summed over 6 atlas comparisons (central complex, mushroom body, optic lobe, olfactory receptor neurons, pars intercerebralis, projection neurons). Results: comparing connectome and transcriptome.")
  }
}

# Figure S6 NSC block: cells per class, one cluster of the Allen et al. 2026 neuroendocrine object each
# (R/process/allen_endo_nsc_clusters.R -> python/single_cell/np_expression_vs_atlas.py arm_pi -> pi_nsc_allen_selection.csv).
.nsc_sel <- "data/derived/single_cell/pi_nsc_allen_selection.csv"
if (!file.exists(.nsc_sel)) {
  warning("numbers.R: ", .nsc_sel, " ABSENT -- the s6_nsc_cells_* rows are SKIPPED. Run ",
          "python3 python/single_cell/np_expression_vs_atlas.py --arms PI.", call. = FALSE)
} else {
  .nsc <- read.csv(.nsc_sel, stringsAsFactors = FALSE)
  .nsc_keys <- c(m_NSC_DILP = "dilp", m_NSC_DMS = "dms", l_NSC_ITP = "itp", m_NSC_DH44 = "dh44")
  for (.ct in names(.nsc_keys)) {
    .k <- .nsc_keys[[.ct]]
    .r <- .nsc[.nsc$cell_type == .ct, , drop = FALSE]
    if (nrow(.r) != 1 || !"endo_cluster" %in% names(.r)) {
      warning("numbers.R: no single cluster row for ", .ct, " in ", .nsc_sel, " -- s6_nsc_cells_", .k, " SKIPPED.", call. = FALSE)
      next
    }
    df <- add_row(df, paste0("s6_nsc_cells_", .k), format(.r$n_cells, big.mark = ","), "auto", sprintf(paste(
      "Atlas cells taken as %s: all cells of cluster %s of the Allen et al. 2026 neuroendocrine",
      "object (GSE296540_endo.rds), the cluster-based NSC identification of McKim et al. 2025. Methods."), .ct, .r$endo_cluster))
  }
}


DOC_RULE <- "manuscript rule: >=1 processing gene + Cadps + (dimm or CrebA)"   # the Doc's rule BEFORE 2026-08-21; now the NEUROENDOCRINE rule. The manuscript rule is np_rich_manuscript_* (amon & svr & Cadps & >= 1 peptide).

# --- The same rule across development: embryo -> pupal nerve cord -> adult brain ---
# Written by R/analysis/np_rich_developmental_trajectory.R. The point of these rows is
# that ONE rule returns different values at each stage and region, so any number quoted from
# it has to carry its rule AND its stage. Every description says which.
cach_np <- read_if(dcv_ext("cachero_et_al_2026", "cachero_np_rich_by_stage.csv"))
if (!is.null(cach_np) && nrow(cach_np)) {
  doc <- cach_np[cach_np$rule == DOC_RULE, ]
  pooled <- doc[doc$stage == "all", ][1, ]
  by_stage <- doc[doc$stage != "all", ]
  by_stage <- by_stage[order(as.numeric(by_stage$stage)), ]
  for (i in seq_len(nrow(by_stage))) {
    df <- add_row(df, paste0("np_rich_pupal_", by_stage$stage[i], "h_frac"),
      round(by_stage$frac_np_rich[i], 3), "auto",
      sprintf("Fraction of pupal nerve-cord cells that are NP-rich at %s h APF under the manuscript's rule (n = %d; %.3f depth-matched). One of four stages; the series runs UP, not down. Seven-gene rule, not the figure S6h series (np_rich_vnc_*_frac). Results.",
              by_stage$stage[i], by_stage$n_cells[i], by_stage$frac_np_rich_ds[i]))
  }
}

# --- BROAD peptidergic panel vs the STRICT (neuroendocrine) one --------------
# manuscript/peptidergic_gene_panel_review.md: the rule above is the DIMM regulon -- every
# one of amon/svr/Pal2/Phm/CrebA is a direct DIMM ChIP target (Hadzic et al. 2015), and DIMM
# marks the neuroendocrine subset, not peptidergic neurons generally (Park et al. 2008). So
# it answers "how many NEUROENDOCRINE cells", and the paper needs a second number, under a
# second stated rule, for "how many PEPTIDERGIC neurons". Broad rule = amon AND svr AND
# Cadps: the complete dedicated convertase set (the fly has no PC1/3 orthologue and the
# furins are general-secretory) plus DCV-general release support, with no amidation gate and
# no fate genes. Every row here says which of the two rules it is.
BROAD_RULE <- "broad peptidergic panel: amon & svr & Cadps"
if (!is.null(cach_np) && BROAD_RULE %in% cach_np$rule) {
  bv <- cach_np[cach_np$rule == BROAD_RULE & cach_np$stage == "all", ][1, ]
  df <- df |>
    add_row("sc_cachero_n_cells", bv$n_cells, "auto",
      "Cells in the Cachero et al. 2026 pupal nerve-cord atlas used throughout: mature, hemilineage-annotated cells pooled over 6/24/36/48 h APF. This is the denominator for every Cachero fraction in the paper. Methods: scRNA-seq.")
}

# --- The OPTIC LOBE under the same rules (Kurmangaliyev et al. 2020, GSE156455) ----------
# Written by python/single_cell/optic_lobe_np_rich.py, which mirrors allen_brain_peptides.R's recipe
# (>=1 read; binomial thinning to the atlas's own 10th-percentile nUMI) and ADDS a second
# thinning to Allen's own target depth (1,071 UMI), because the optic-lobe atlas is deeper
# (10th percentile 2,759 UMI) and "each thinned to its own 10th percentile" is not
# like-for-like. Cohort: class N (neurons), all pupal stages pooled; the atlas has no adult.
ol_np <- read_if("data/derived/optic_lobe/kurmangaliyev_np_rich.csv")
if (!is.null(ol_np) && nrow(ol_np)) {
  ol <- ol_np[ol_np$cohort == "neurons (class N)" & ol_np$stage == "all", ]
  ob <- ol[ol$rule == BROAD_RULE, ][1, ]
  df <- df |>
    add_row("sc_kurmangaliyev_n_neurons", ob$n_cells, "auto",
      "Optic-lobe NEURONS (class N) in the Kurmangaliyev et al. 2020 atlas as analysed here (193,727 cells in total: 162,709 neurons, 15,689 glia, 3,975 photoreceptors, 11,354 unannotated). Denominator for every optic-lobe prevalence. Methods: scRNA-seq.")
}

# --- THE MANUSCRIPT RULE (ASB, 2026-08-21): amon & svr & Cadps & >= 1 curated neuropeptide ------
# Written by python/single_cell/np_rich_rule_prevalence.py from the three PRIMARY per-cell sources with one
# detection/thinning logic and ONE peptide list, read from data/reference/np_gene_panel.csv at run time
# (52 genes today; this comment said 33, the size of the hand list that file replaced -- Arc1
# excluded; the Cachero per-cell cache
# still counts Arc1 and is NOT used for this). Rows are RAW per atlas -- the main-text set -- plus
# two thinnings kept for the Methods table only: thinning to a common 1,071 UMI REVERSES the
# tissue ordering (cord 0.09%, brain 2.7%) because UMI-matching is not sensitivity-matching across
# atlases of different depth and platform, so no cross-atlas claim rests on a thinned value.
mr <- read_if("data/derived/single_cell/np_rich_manuscript_rule.csv")
# ---- RETIRED RULE, 2026-09-09 (ASB: "the manuscript rule is an outdated thing ... Retire
# completely from everywhere"). The np_rich_manuscript_* rows below are KEPT so the Doc's
# existing var/ links keep resolving rather than turning red mid-edit, but they are no longer
# the paper's rule and figure 2(e) no longer draws them. The replacement is the calibrated
# rule -- cell_rule_* -- and the Doc sentences quoting the old numbers are to be aligned
# with it. Delete these rows once those sentences are rewritten.
# ---- The calibrated per-cell rule, three regions ---------------------------------
# The alignment figure 2(c)/(f) rests on: how well a globally-thresholded expression score
# reproduces each population's connectome DCV-rich fraction. Read from the producer's CSV, never
# retyped -- the cord number is quoted in the figure 2 legend as var/cell_rule_cord_rho.
.cal_f <- "data/derived/single_cell/three_region_rule_calibration.csv"
if (file.exists(.cal_f)) {
  .cal <- read_csv_robust(.cal_f)
  # DEGENERATE ROWS ARE EXCLUDED, because the panel refuses to draw them and a number the
  # figure will not show must not be quoted in the text either. Without this, `which.max` picks
  # the optic lobe's +0.22 -- noise off a near-constant prediction, which figure 2(e) blanks
  # deliberately -- and the manuscript would carry it as a measurement.
  .best <- function(reg) {
    x <- .cal[.cal$region == reg, ]
    x <- x[!as.logical(x$degenerate), , drop = FALSE]
    if (!nrow(x)) return(NULL)
    x[which.max(x$rho_pred_vs_observed), ]
  }
  .bc <- .best("nerve cord"); .bo <- .best("optic lobe")
  if (!is.null(.bc)) df <- df |>
    add_row("cell_rule_cord_populations", .bc$n_populations, "auto",
            "Number of ventral nerve cord hemilineages used to calibrate the single-cell peptidergic rule, comparing each hemilineage's predicted peptidergic fraction in the nerve-cord transcriptome with its observed DCV-rich fraction in BANC.")
  # the connectome side of figure 2(e): the pooled DCV-rich rate the rule is judged against
  .obs_f <- "data/derived/single_cell/population_dcv_rich_fraction.csv"
  if (file.exists(.obs_f)) {
    .obs <- read_csv_robust(.obs_f)
    .pool <- function(reg) {
      x <- .obs[.obs$region == reg, ]
      if (!nrow(x)) return(NULL)
      round(100 * stats::weighted.mean(x$frac_rich, x$n), 1)
    }
    # THESE ARE NOT THE RATES THE CALIBRATION PANEL MATCHES TO, and the three numbers are close
    # enough to be mistaken for each other (checked 2026-09-18). This pools `frac_rich` over the
    # hemilineages/cell types in `.obs`; the rule calibration pools over its OWN 32/20/40
    # population units and writes the result as `observed_frac_pooled` in
    # data/derived/single_cell/three_region_rule_calibration.csv. Measured, same day:
    #   cord    pooled here 16.6   calibration 18.081   <- the Doc quotes 18.1%, correctly
    #   optic   pooled here  6.1   calibration  9.191   <- the Doc quotes 9.2%, correctly
    # A reader who "corrects" the Doc towards these variables breaks two right numbers. The
    # sidecar's rounded "18%" is the calibration figure, not this one.
    .pc <- .pool("nerve cord"); .pb <- .pool("central brain"); 
    # THE ONE RATE PER REGION, which is what figure 2(a) draws and what the rule's rank
    # agreement is computed against (ASB, 2026-09-21: choose ONE optic rate and propagate it).
    # Read from the file that owns the definition; never re-derived here.
    .rr_f <- "data/derived/single_cell/dcv_rich_region_rates.csv"
    if (file.exists(.rr_f)) {
      .rr <- read_csv_robust(.rr_f)
      for (.k in c(optic = "optic_lobe", brain = "central_brain", cord = "ventral_nerve_cord")) {
        .r <- .rr[.rr$dataset == "BANC" & .rr$region == .k, ]
        if (!nrow(.r)) next
        .nm <- names(which(c(optic = "optic_lobe", brain = "central_brain",
                             cord = "ventral_nerve_cord") == .k))[1]
        df <- df |>
          add_row(paste0(.nm, "_dcv_rich_region"), round(100 * as.numeric(.r$frac_rich[1]), 1),
                  "auto",
                  sprintf(paste("Percentage of BANC %s neurons with a scored soma whose own somatic DCV density is above",
                                "the BANC DCV-rich threshold."), gsub("_", " ", .k)))
      }
    }
  }

  # NO OPTIC rho ROW WHEN EVERY GENE IS DEGENERATE, which is the measured state: at a 1.5%
  # DCV-rich rate the error-minimising threshold calls almost nobody, so every optic rho is a
  # correlation off a near-constant vector. `cell_rule_optic_rho` used to carry that noise and
  # the Doc could hyperlink it as if it were a result. It is now written only if some gene is
  # genuinely scorable there; if none is, the identity is absent and shows red in the Doc, which
  # is the correct display for a number nobody can supply.
  if (!is.null(.bo)) {
  } else {
    message("numbers.R: no NON-degenerate optic score in ", .cal_f,
            " -- cell_rule_optic_rho is OMITTED rather than filled with a rho the panel refuses ",
            "to draw. Figure 2(e) says the same thing on its face.")
  }
}

# ---- figure S5h: the developmental series, under the rule the panel draws ------------------
# Since 2026-11-12 (ASB) S5h uses the S5d / S5i rule: >= 1 Nplp1 read after thinning to 2,817 UMI,
# cells below that depth excluded. One row per drawn point, read from the file the panel plots
# (R/analysis/np_rich_developmental_trajectory.R <- python/single_cell/np_rich_nplp1_trajectory.py). Two
# significant figures. The embryo rows replaced a 19% quoted from Lewis et al. 2025.
.traj_f <- "data/derived/single_cell/np_rich_trajectory.csv"
.tj <- read_if(.traj_f)
if (is.null(.tj)) warning("numbers.R: ", .traj_f, " MISSING -- no figure S6h rows; run ",
                          "Rscript R/analysis/np_rich_developmental_trajectory.R", call. = FALSE)
if (!is.null(.tj)) {
  .s5h <- list(
    list("np_rich_embryo_stage12_frac", "whole embryo (elav+)", "embryo stage 12", "elav+ cells of whole stage-12 embryos (Seroka et al. 2022, GEO GSE202987)"),
    list("np_rich_embryo_stage14_frac", "whole embryo (elav+)", "embryo stage 14", "elav+ cells of whole stage-14 embryos (Seroka et al. 2022, GEO GSE202987)"),
    list("np_rich_embryo_stage16_frac", "whole embryo (elav+)", "embryo stage 16", "elav+ cells of whole stage-16 embryos (Seroka et al. 2022, GEO GSE202987; the figure S6d embryo bar)"),
    list("np_rich_vnc_6h_frac", "ventral nerve cord", "6 h APF", "mature hemilineage-annotated nerve-cord cells at 6 h APF (Cachero et al. 2026)"),
    list("np_rich_vnc_24h_frac", "ventral nerve cord", "24 h APF", "mature hemilineage-annotated nerve-cord cells at 24 h APF (Cachero et al. 2026)"),
    list("np_rich_vnc_36h_frac", "ventral nerve cord", "36 h APF", "mature hemilineage-annotated nerve-cord cells at 36 h APF (Cachero et al. 2026)"),
    list("np_rich_vnc_48h_frac", "ventral nerve cord", "48 h APF", "mature hemilineage-annotated nerve-cord cells at 48 h APF (Cachero et al. 2026)"),
    list("np_rich_optic_24h_frac", "optic lobe", "24 h APF", "optic-lobe cells at 24 h APF (Kurmangaliyev et al. 2020, W1118 and DGRP samples pooled; stage from the GSE156455 metadata)"),
    list("np_rich_optic_36h_frac", "optic lobe", "36 h APF", "optic-lobe cells at 36 h APF (Kurmangaliyev et al. 2020, W1118 and DGRP samples pooled; stage from the GSE156455 metadata)"),
    list("np_rich_optic_48h_frac", "optic lobe", "48 h APF", "optic-lobe cells at 48 h APF (Kurmangaliyev et al. 2020, W1118 and DGRP samples pooled; stage from the GSE156455 metadata)"),
    list("np_rich_optic_60h_frac", "optic lobe", "60 h APF", "optic-lobe cells at 60 h APF (Kurmangaliyev et al. 2020, W1118 and DGRP samples pooled; stage from the GSE156455 metadata)"),
    list("np_rich_optic_72h_frac", "optic lobe", "72 h APF", "optic-lobe cells at 72 h APF (Kurmangaliyev et al. 2020, W1118 and DGRP samples pooled; stage from the GSE156455 metadata)"),
    list("np_rich_optic_84h_frac", "optic lobe", "84 h APF", "optic-lobe cells at 84 h APF (Kurmangaliyev et al. 2020, W1118 and DGRP samples pooled; stage from the GSE156455 metadata)"),
    list("np_rich_optic_96h_frac", "optic lobe", "96 h APF", "optic-lobe cells at 96 h APF (Kurmangaliyev et al. 2020, W1118 and DGRP samples pooled; stage from the GSE156455 metadata)"),
    list("np_rich_brain_adult_frac", "central brain", "adult", "adult central-brain cells (Allen et al. 2026)"))
  for (.r in .s5h) {
    .x <- .tj[.tj$region == .r[[2]] & .tj$point == .r[[3]], ]
    if (nrow(.x) != 1) {
      warning("numbers.R: ", .traj_f, " has no unique row for ", .r[[2]], " / ", .r[[3]], "; ",
              .r[[1]], " SKIPPED", call. = FALSE)
      next
    }
    df <- add_row(df, .r[[1]], signif(as.numeric(.x$frac_np_rich), 2), "auto",
      sprintf(paste("Fraction of %s that are NP-rich under the figure S6d/S6h/S6i rule: >= 1 Nplp1 read after",
                    "binomial thinning to %s UMI, cells below that depth excluded (%s of %s cells kept; n = %s scored).",
                    "One point of figure S6h. Methods: developmental change."),
              .r[[4]], sub(".* at ([0-9]+) UMI$", "\\1", .x$rule), format(.x$n_cells_kept, big.mark = ","),
              format(.x$n_cells_total, big.mark = ","), format(.x$n_cells, big.mark = ",")))
  }
}

# ---- figure 2(b): THE RULE, fitted on the cord and transferred -----------------------------
# ASB, 2026-09-09: "calibrate the rule on cord alone, and apply to other datasets". The legend
# quotes the threshold and all three called fractions, so they belong here rather than as typed
# prose -- the panel and the text then move together.
.tr_f <- "data/derived/single_cell/cord_rule_transfer.csv"
if (file.exists(.tr_f)) {
  .tr <- read_csv_robust(.tr_f)
  .tr <- .tr[as.logical(.tr$transferable), , drop = FALSE]
  # THE RULE CHANGED 2026-09-21: amon alone -> the processing trio (amon + Pal2 + 7B2), applied
  # as depth-matched detection of at least two of the three. The transfer table now carries the
  # old single-gene rows beside the new ones, flagged by `chosen`, so these identities must
  # SELECT rather than take the first row -- untouched, they would have silently switched from
  # amon to the trio's raw-cp10k variant, which is not the form any panel draws.
  .ch <- if ("chosen" %in% names(.tr)) .tr[as.logical(.tr$chosen), , drop = FALSE] else .tr
  .ds <- .ch[grepl("thinned", .ch$normalisation), , drop = FALSE]
  if (nrow(.tr)) {
    .call <- function(reg) {
      x <- .ds[.ds$apply_region == reg, ]
      if (!nrow(x)) return(NULL)
      # `predicted_frac_cellweighted`, the fraction of CELLS called -- what the bar draws. The
      # population-unweighted mean is a different number and lives in the same row.
      round(100 * as.numeric(x$predicted_frac_cellweighted[1]), 1)
    }
    for (.rg in c("nerve cord", "central brain", "optic lobe")) {
      .v <- .call(.rg)
      if (is.null(.v)) next
      .key <- c("nerve cord" = "cord", "central brain" = "brain", "optic lobe" = "optic")[[.rg]]
      df <- df |>
        add_row(paste0("cord_rule_calls_", .key), .v, "auto",
                paste0("Percentage of ", gsub(" ", "-", .rg), " single-cell transcriptome cells (cell-weighted) called ",
                       "peptidergic by the peptidergic rule fitted on the nerve cord."))
    }
  }
}

if (!is.null(mr) && nrow(mr)) {
  g <- function(t, st) mr[mr$tissue == t & mr$stage == st, ][1, ]
  mo <- g("optic lobe", "all")
  # developmental series under the rule (the stage panel still draws the old neuroendocrine rule)
  for (st in c("6", "24", "36", "48")) {
    r <- g("nerve cord", st)
    df <- add_row(df, sprintf("np_rich_manuscript_vnc_%sh_frac", st), round(r$frac_rule_raw, 3), "auto",
      sprintf("Manuscript rule, pupal nerve cord at %s h APF (n = %s cells), RAW. Results: the proportion rises across pupal development.", st, format(r$n_cells, big.mark = ",")))
  }
  for (st in c("24h", "48h", "72h", "96h")) {
    r <- g("optic lobe", st)
    df <- add_row(df, sprintf("np_rich_manuscript_optic_lobe_%s_frac", st), round(r$frac_rule_raw, 3), "auto",
      sprintf("Manuscript rule, pupal optic lobe at %s APF (n = %s neurons), RAW. Results: the proportion rises across pupal development.", st, format(r$n_cells, big.mark = ",")))
  }
}

# --- AMINERGIC neurons and the manuscript rule (ASB, 2026-09-02) --------------------------
# python/single_cell/aminergic_np_coexpression.py, scored with the SAME rule as np_rich_manuscript_*, so
# these fractions sit on that scale. The amine call in each atlas is THAT ATLAS'S OWN (Allen's
# Mono_* subclusters; Cachero's `amines` column; for the optic lobe, which annotates no amines,
# the photoreceptor class R) -- ASB: "read the source papers to see how they identify aminergic
# neurons". Each class is quoted against its OWN atlas's non-aminergic reference; the three
# atlases differ several-fold in depth and their raw fractions are not comparable with each other.
amc <- read_if("data/derived/single_cell/aminergic_np_coexpression.csv")
if (!is.null(amc)) {
  gam <- function(tis, cls) {
    r <- amc[amc$tissue == tis & amc$amine_class == cls, ]
    if (!nrow(r)) stop("numbers.R: aminergic row absent: ", tis, " / ", cls)
    r[1, ]
  }
  ab <- gam("central brain", "ALL aminergic");  bref <- gam("central brain", "non-aminergic")
  ac <- gam("nerve cord", "ALL aminergic");     cref <- gam("nerve cord", "non-aminergic")
  pam <- gam("central brain", "dopamine (PAM)")
  pr  <- gam("optic lobe", "histamine (photoreceptors)")
  df <- df |>
    add_row("aminergic_np_brain_frac", round(ab$frac_rule, 3), "auto",
      "Percentage of aminergic adult central-brain neurons in the Allen et al. 2026 atlas (the atlas's Mono_* subclusters) called peptidergic by the manuscript rule (amon, svr and Cadps detected and at least 1 read of at least 1 of 52 neuropeptide precursor genes), on raw counts. Results: aminergic co-expression.") |>
    add_row("aminergic_np_brain_ref_frac", round(bref$frac_rule, 3), "auto",
      "Percentage of non-aminergic adult central-brain neurons in the Allen et al. 2026 atlas called peptidergic by the manuscript rule (amon, svr and Cadps detected and at least 1 read of at least 1 of 52 neuropeptide precursor genes), on raw counts. Results: aminergic co-expression.") |>
    add_row("aminergic_np_cord_frac", round(ac$frac_rule, 3), "auto",
      "Percentage of aminergic cells in the Cachero et al. 2026 pupal nerve-cord atlas (the atlas's amines annotation) called peptidergic by the manuscript rule (amon, svr and Cadps detected and at least 1 read of at least 1 of 52 neuropeptide precursor genes), on raw counts. Results: aminergic co-expression.") |>
    add_row("aminergic_np_cord_ref_frac", round(cref$frac_rule, 3), "auto",
      "Percentage of non-aminergic mature cells in the Cachero et al. 2026 pupal nerve-cord atlas called peptidergic by the manuscript rule (amon, svr and Cadps detected and at least 1 read of at least 1 of 52 neuropeptide precursor genes), on raw counts. Results: aminergic co-expression.")
}


# --- Does the aminergic DCV result reproduce in FAFB? -----------------------
# R/analysis/aminergic_soma_dcv_crossdataset.R. The reproducibility rule applied to the
# aminergic result: each dataset scored against its OWN threshold and its OWN non-aminergic reference,
# because the two connectomes' soma DCV densities differ by roughly an order of magnitude. Only
# the DIRECTION of each class's departure is compared across them.

# --- Autocrine-capable neurons: peptide AND its cognate receptor in one cell ---------------
# Written by python/single_cell/autocrine_peptide_receptor.py on the Allen per-cell cache, pair table
# data/reference/peptide_receptor_pairs.csv. "Autocrine-CAPABLE" is transcript co-detection, an
# upper bound: a receptor on a peptidergic cell is equally consistent with feedback from the
# population. Every row says raw or depth-matched; the two must not be mixed.
auto_s <- read_if("data/derived/single_cell/allen_autocrine_summary.csv")
auto_p <- read_if("data/derived/single_cell/allen_autocrine_pairs.csv")
if (!is.null(auto_s) && nrow(auto_s)) {
  an <- function(q) auto_s$n[auto_s$quantity == q][1]
  if (!is.null(auto_p) && nrow(auto_p)) {
    # The pair that stands furthest above independence AFTER depth matching, with its ratio --
    # the honest headline for 'do peptide and receptor co-occur beyond chance', which for most
    # pairs they barely do (obs/exp near 1).
    ok <- auto_p[is.finite(auto_p$obs_over_exp_ds) & auto_p$n_pep_ds >= 100, ]
    top <- ok[which.max(ok$obs_over_exp_ds), ]
    df <- df |>
      # THE PANEL'S OWN FILTER (panels_autocrine_pairs.R:51): a pair is DRAWN when its raw
      # obs/exp is finite and above 0, i.e. it is co-detected at all -- 46 of the 49 scorable.
      # The Doc's "30 of 46 pairs (Figure S6b)" quotes these two; they are on RAW counts, unlike
      # autocrine_pairs_above_chance_ds, which is depth-matched and a different number.
      add_row("autocrine_pairs_drawn",
        sum(is.finite(auto_p$obs_over_exp) & auto_p$obs_over_exp > 0), "auto",
        "Number of neuropeptide/receptor gene pairs co-detected in at least one adult central-brain neuron of the Allen et al. 2026 atlas (raw counts), the pairs tested for autocrine co-expression. Results: gene expression.") |>
      add_row("autocrine_pairs_significant",
        { .ac <- auto_p[is.finite(auto_p$obs_over_exp) & auto_p$obs_over_exp > 0, ]
          sum(stats::p.adjust(.ac$p_hypergeom_enriched, "BH") < 0.05 & .ac$obs_over_exp > 1) }, "auto",
        "Number of neuropeptide/receptor gene pairs co-detected in Allen et al. 2026 adult central-brain neurons above chance, by a one-sided hypergeometric test with Benjamini-Hochberg q < 0.05 over the co-detected pairs (raw counts). Results: gene expression.")
  }
}

# The sanity check the review demands, and the most useful number in it. Park et al. 2008
# state that DIMM marks cells that "are neurosecretory cells and NOT interneurons or
# motorneurons" -- so if the strict rule is really the DIMM regulon it should discard motor
# neurons, the population behind our own best-replicated single-cell result (proctolin,
# non-amidated, DIMM-negative). Motor-neuron call is rhea & futsch & twit throughout.
mn_rule_files <- list(brain = dcv_ext("allen_et_al_2026", "allen_motor_np_rule_brain.csv"),
                      vnc = dcv_ext("cachero_et_al_2026", "cachero_motor_np_rule.csv"))
for (tag in names(mn_rule_files)) {
  mr <- read_if(mn_rule_files[[tag]])
  if (is.null(mr) || !nrow(mr)) next
  strict_row <- mr[grepl("^(strict|manuscript rule:)", mr$rule), ][1, ]
  broad_row <- mr[mr$rule == BROAD_RULE, ][1, ]
  if (is.na(strict_row$rule[1]) || is.na(broad_row$rule[1])) next
  where <- if (tag == "brain") "Allen et al. 2026 adult central-brain" else "Cachero et al. 2026 pupal nerve-cord"
  df <- df |>
    add_row(paste0("mn_", tag, "_np_rich_strict_frac"), round(strict_row$frac_motor, 3), "auto",
      sprintf("Fraction of %s MOTOR NEURONS (rhea+futsch+twit, n = %d) classified peptidergic by the manuscript's STRICT panel (>=1 of amon/svr/Pal2/Phm + Cadps + dimm|CrebA). It calls %.0f%% of them NON-peptidergic -- the population behind our own proctolin result, which is non-amidated and DIMM-negative. This is the quantitative form of the panel's central problem (manuscript/peptidergic_gene_panel_review.md). Depth-matched %.4f. Results / Methods: peptidergic definition.",
              where, strict_row$n_motor, 100 * (1 - strict_row$frac_motor), strict_row$frac_motor_ds)) |>
    add_row(paste0("mn_", tag, "_np_rich_broad_frac"), round(broad_row$frac_motor, 3), "auto",
      sprintf("Fraction of %s motor neurons classified peptidergic by the BROAD panel (amon & svr & Cadps): %.1fx the strict rule's %.3f. Motor neurons are not systematically excluded under the broad rule (non-motor neurons %.3f, depth-matched %.4f vs %.4f), which is what a peptidergic -- as opposed to neuroendocrine -- definition should do. Results / Methods: peptidergic definition.",
              where, broad_row$frac_motor / strict_row$frac_motor, strict_row$frac_motor,
              broad_row$frac_other, broad_row$frac_motor_ds, broad_row$frac_other_ds))
  # The atlas size and the motor-neuron count come from this table's own n columns rather
  # than being quoted from a session note, so they cannot drift from the fractions computed
  # beside them. The brain atlas total is the only place we state how big Allen et al. is.
  if (tag == "brain")
    df <- df |>
      add_row("mn_brain_n", strict_row$n_motor, "auto",
        "Motor neurons identified in the Allen et al. 2026 adult central-brain atlas (rhea & futsch & twit all detected, Nguyen et al. 2024). The denominator for every mn_brain_* fraction. Results: motor neurons.") |>
      add_row("sc_allen_n_cells", strict_row$n_motor + strict_row$n_other, "auto",
        "Cells in the Allen et al. 2026 adult central-brain single-cell atlas, as analysed here. This is the denominator for every Allen fraction in the paper. Methods: scRNA-seq.")
}

# --- motor neurons expressing ANY neuropeptide, both atlases, on the 52-gene panel ----------
# RE-POINTED 2026-10-15. Both rows used to count an OLD hand list: the cord value
# (97.2%) came from motor_neuron_summary_cachero.csv, built on 33 peptides + Arc1 -- and Arc1 is a
# Gag capsid gene, not a neuropeptide -- while the brain value (94.5%) was computed here over the
# 30 of a 33-gene list that resolve case-sensitively in the Allen cache (burs, Ccap, hug do not).
# The paper now names "52 precursor genes" (data/reference/np_gene_panel.csv). The producer is
# python/connectivity/motor_neuron_peptide_baseline.py -> data/derived/dcv_calls/motor_neuron_peptide_baseline_anypeptide.csv, which reproduces both
# old values exactly on the old lists (cord old34 = 97.2%, brain nr33 = 94.5%), so the change is the
# panel and nothing else: np52, >= 1 read, cord = Cachero 48 h APF, brain = Allen central brain.
# The motor populations are ASSERTED equal to mn_vnc_n / mn_brain_n; a mismatch skips the row.
local({
  p <- "data/derived/dcv_calls/motor_neuron_peptide_baseline_anypeptide.csv"
  if (!file.exists(p)) {
    warning("numbers.R: ", p, " ABSENT -- mn_vnc_any_peptide_frac / mn_brain_any_peptide_frac ",
            "NOT computed (run python/connectivity/motor_neuron_peptide_baseline.py).", call. = FALSE)
    return(invisible())
  }
  a <- .rd_csv(p, show_col_types = FALSE)
  one <- function(atlas, subset, nvar) {
    r <- a[a$atlas == atlas & a$subset == subset & a$panel == "np52" & a$rule == "ge1", ]
    if (nrow(r) != 1) { warning("numbers.R: ", p, " has ", nrow(r), " np52/ge1 rows for ", atlas,
                                " -- row SKIPPED.", call. = FALSE); return(NULL) }
    n_ref <- suppressWarnings(as.integer(gsub("[^0-9]", "", df$value[df$variable_name == nvar][1])))
    if (is.na(n_ref) || n_ref != r$n_mn) {
      warning("numbers.R: ", atlas, " motor count ", r$n_mn, " != ", nvar, " (", n_ref,
              ") -- the populations differ; any-peptide row SKIPPED.", call. = FALSE); return(NULL) }
    r
  }
  rc <- one("cord_Cachero2026", "48h_APF", "mn_vnc_n")
  if (!is.null(rc))
    df <<- add_row(df, "mn_vnc_any_peptide_frac", sprintf("%.1f%%", 100 * rc$frac_mn), "auto", "Percentage of nerve-cord motor neurons at 48 h APF in the Cachero et al. 2026 pupal nerve-cord atlas with at least 1 read of any of 52 neuropeptide precursor genes. Results: motor neurons.")
  rb <- one("brain_Allen2026", "all", "mn_brain_n")
  if (!is.null(rb))
    df <<- add_row(df, "mn_brain_any_peptide_frac", sprintf("%.1f%%", 100 * rb$frac_mn), "auto", "Percentage of adult central-brain motor neurons (rhea, futsch and twit positive) in the Allen et al. 2026 atlas with at least 1 read of any of 52 neuropeptide precursor genes. Results: motor neurons.")
})

# --- vesicle hand measurements that survive BOTH crossings (Figure S12a) --------
# RE-POINTED 2026-09-03. The old source ranked the metrics by a single
# left/right robustness score (metric_side_robustness_bilateral300v_cal.csv); today's
# S12(a) is the DUAL-robustness panel (O2 script figure5_metric_dual_robustness.py),
# which scores every enriched metric on BOTH axes -- left/right within BANC and
# FAFB-BANC across connectomes -- each against a pairing-shuffled null. Variable names
# are KEPT so the Doc's var/ links survive; the values are parsed from the panel's own
# sidecar, never typed.
.mdr <- "figures/figure_2/links/figure_2_metric_dual_robustness_stats.txt"
if (!file.exists(.mdr)) {
  warning("numbers.R: ", .mdr, " ABSENT -- vesicle_metrics_ranked/_side_robust/_side_artefact ",
          "SKIPPED, not estimated. Run O2 script figure5_metric_dual_robustness.py.",
          call. = FALSE)
}

# --- the bilateral cell types behind the distributional left/right screen (Methods) -----
# The Methods quoted "[288] bilateral cell types" in plain text (ASB 2026-10-19: into the
# pipeline). It is the RETIRED distributional screen (metric_side_robustness.py),
# not S12(a)'s side axis, which uses 15 two-sided types -- read from the producer's own json.

# --- what the DCV-rich cell types ARE: how many leave the CNS, and as what ----------

# --- Motor types by body part, and the octopaminergic efferents (Discussion; Liessem et al. 2021) --------
# O2 note REQUEST_motor_peptide_volume_index_2026-10-31.md part A: in the stick-insect leg only the common inhibitor and
# DUM neurons carry a neuropeptide (MIP). R/analysis/motor_peptide_volume_index.R applies the paper's type rule
# (median soma density > the BANC cut) per motor cell_class; the rows below read its table, never a second rule.

# --- WHICH classes and hemilineages: filling the Doc's "namely [INSERT]" --------------------
# The Doc reads "overrepresented in certain classes and developmental origins (hemilineages),
# namely [INSERT]". The gap is a prose hole, not a missing analysis -- the DCV-rich counts
# already exist -- so these rows name the groups instead of leaving a sentence nobody can
# finish. Naming them as VARIABLES rather than typing them in is what stops the list going
# stale when BANC's annotation is refreshed upstream (counts move with BANC's annotation).
#
# HOW "TOP" IS DEFINED, and why it is a fraction rather than a count. Ranking by the NUMBER of
# DCV-rich types just re-ranks the groups by how large they are: the biggest class would win in
# every dataset regardless of whether DCV-rich types are concentrated in it. "Overrepresented"
# is a rate, so the rank is the FRACTION of a group's cell types that are DCV-rich, read
# against the dataset-wide baseline (banc_dcv_rich_celltypes_frac / fafb_...). A group must
# carry at least MIN_TYPES cell types to be eligible, or a class with one type that happens to
# be DCV-rich scores 100% and tops the list on n = 1.
#
# THE RULE IS NOT REIMPLEMENTED HERE. `dcv_rich_celltypes()` (panels_dcv_rich_counts.R) is the
# median-of-the-type's-neurons call that the paper fixes as the only way DCV-rich is assigned,
# and the threshold is read from data/thresholds/peptidergic_threshold.rds, never recomputed. Sourcing
# that file for the helper is the same thing R/analysis/cns_network/01_territory_dcv.R (removed in aeac5733bf) does.
#
# BOTH DATASETS, because a single-dataset list is not a finding under the project's
# reproducibility tenet -- the FAFB rows are here so the overlap can be read off rather than
# assumed. NB the two are not expected to match exactly: FAFB is a brain volume, so any
# nerve-cord class or hemilineage can only appear in BANC.
local({
  TOP_N <- 5          # how many groups to name
  MIN_TYPES <- 5      # a group needs this many cell types to be eligible
  hp <- "R/figures/panels_dcv_rich_counts.R"
  if (!file.exists(hp)) {
    warning("numbers.R: ", hp, " missing -- the DCV-rich class/hemilineage rows are SKIPPED, ",
            "not computed with a second copy of the median rule.", call. = FALSE)
    return(invisible(NULL))
  }
  suppressMessages(source(hp, local = TRUE))
  # Rank one grouping column and return both a bare name list (for the prose gap) and a
  # detailed string (so the claim is checkable without opening the CSV).
  rank_groups <- function(ct, group) {
    if (!group %in% names(ct)) return(NULL)
    g <- ct %>% dplyr::filter(!is.na(.data[[group]]), .data[[group]] != "",
                              !.data[[group]] %in% c("TBD", "unknown", "NA")) %>%
      dplyr::group_by(grp = .data[[group]]) %>%
      dplyr::summarise(n_types = dplyr::n(), n_rich = sum(dcv_rich), .groups = "drop") %>%
      dplyr::filter(n_types >= MIN_TYPES, n_rich > 0) %>%
      dplyr::mutate(frac = n_rich / n_types) %>%
      dplyr::arrange(dplyr::desc(frac), dplyr::desc(n_rich))
    if (!nrow(g)) return(NULL)
    g <- utils::head(g, TOP_N)
    list(names = paste(g$grp, collapse = ", "),
         detail = paste(sprintf("%s (%d/%d, %.0f%%)", g$grp, g$n_rich, g$n_types,
                                100 * g$frac), collapse = "; "),
         n = nrow(g))
  }
  specs <- list(
    banc = list(d = if (exists("banc.dcv")) banc.dcv else NULL,
                dens = BD, thr = thr$banc_threshold,
                hemi = "hemilineage"),
    fafb = list(d = if (exists("fafb.meta")) fafb.meta else NULL,
                dens = FD, thr = thr$threshold,
                hemi = "ito_lee_hemilineage"))
  for (tag in names(specs)) {
    s <- specs[[tag]]
    if (is.null(s$d) || is.na(s$thr)) {
      warning("numbers.R: no data or no threshold for ", tag,
              " -- its DCV-rich class/hemilineage rows are SKIPPED.", call. = FALSE)
      next
    }
    hemi <- if (s$hemi %in% names(s$d)) s$hemi else "hemilineage"
    ct <- dcv_rich_celltypes(s$d, s$dens, s$thr, c("cell_class", hemi))
    for (kind in c("class", "hemilineage")) {
      col <- if (kind == "class") "cell_class" else hemi
      r <- rank_groups(ct, col)
      if (is.null(r)) {
        warning("numbers.R: ", tag, " has no usable ", col,
                " grouping -- dcv_rich_top_", kind, "es_", tag, " SKIPPED.", call. = FALSE)
        next
      }
      stem <- if (kind == "class") "dcv_rich_top_classes" else "dcv_rich_top_hemilineages"
      what <- if (kind == "class") "CELL CLASSES" else "HEMILINEAGES"
      df <<- df |>
        add_row(paste0(stem, "_", tag), r$names, "auto",
                sprintf(paste("The %d %s in %s with the highest FRACTION of their cell types",
                              "DCV-rich, best first. This is the list the Doc's \"overrepresented",
                              "in certain classes and developmental origins (hemilineages),",
                              "namely [INSERT]\" sentence is asking for. Ranked by rate, not by",
                              "count, so it names where DCV-rich types are CONCENTRATED rather",
                              "than simply which group is biggest; a group needs >= %d cell types",
                              "to be eligible. DCV-rich is the cell-type median rule",
                              "(dcv_rich_celltypes(), panels_dcv_rich_counts.R) against the",
                              "threshold in data/thresholds/peptidergic_threshold.rds -- never a per-neuron",
                              "call. Read against the %s baseline of %s_dcv_rich_celltypes_frac.",
                              "See %s_detail_%s for the numbers behind each name.",
                              "Results."),
                        r$n, what, toupper(tag), MIN_TYPES, toupper(tag), tag, stem, tag)) |>
        add_row(paste0(stem, "_detail_", tag), r$detail, "auto",
                sprintf(paste("The same %s %s with DCV-rich/total cell types and the percentage,",
                              "so the ranking in %s_%s can be checked without opening the census.",
                              "Results."),
                        toupper(tag), what, stem, tag))
    }
  }
})

# --- aMe4: chromatic vs achromatic photoreceptor input -------------------------------
# Fills the Doc's figure 8 optic-lobe clause, which ASB flagged
# "[CHECK THIS IDEA, IF WRONG REPLACE WITH ANOTHER]": aMe4 "closer to chromatic photoreceptor
# input than achromatic". Computed by python/connectivity/ame4_chromatic_input.py; read from its CSV.
# It is a WITHIN-NEURON comparison -- both photoreceptor classes reach the same optic lobe --
# so it needs no co-location null, and `norm` (fraction of the postsynaptic cell's input)
# already removes the threefold count advantage R1-6 has over R7/R8.
pri <- read_if("data/derived/vignettes/ame4_photoreceptor_input.csv")
if (!is.null(pri) && nrow(pri)) {
  .a <- pri[pri$target == "aMe4" & pri$hop == 2, ]
  .b <- .a[.a$side == "both", ]
  .ch <- .b$mean_input_frac[.b$seed == "chromatic"]
  .ac <- .b$mean_input_frac[.b$seed == "achromatic"]
  .sides <- vapply(c("left", "right"), function(sd) {
    x <- .a[.a$side == sd, ]
    x$mean_input_frac[x$seed == "chromatic"] / x$mean_input_frac[x$seed == "achromatic"]
  }, numeric(1))
  if (length(.ch) && length(.ac) && .ac > 0)
    df <- add_row(df, "ame4_chromatic_bias_2hop", sprintf("%.1f", .ch / .ac), "auto",
      sprintf(paste0("How much more of aMe4's input is traceable to CHROMATIC photoreceptors ",
        "(R7, R8) than to ACHROMATIC ones (R1-6) over two synapses, FAFB. Fractions of aMe4's ",
        "total input: chromatic %.2f%%, achromatic %.2f%%. At ONE synapse the contrast is ",
        "absolute -- aMe4 receives direct R7/R8 synapses and NO direct R1-6 synapse. The bias ",
        "reproduces in each hemisphere separately (%.1fx left, %.1fx right) and decays to ~2x ",
        "by three synapses, as every optic-lobe pathway converges. Results, figure 7a."),
        100 * .ch, 100 * .ac, .sides[["left"]], .sides[["right"]]))
}


# SOURCE CHANGED (review round). These rows used to loop over
# allen_transmitter_peptide_brain.csv, which encodes the RETIRED one-marker aminergic call
# (ple/Trh/Tdc2 at >=1 read) -- so after the review rebuilt the transmitter panel on the
# strict two-marker rule (Vmat AND the synthesis gene, each >=2 reads) the Sheet would have
# quoted DA 61.8 / 5-HT 67.7 / OA 70.7 against a panel printing 55.0 / 58.1 / 61.6, and OA's
# marker was no longer even Tdc2. There is deliberately NO fallback to the retired CSV.
# COMPUTED HERE since 2026-10-25, not parsed from the panel's sidecar: .tx_np_fractions()
# (R/text/numbers_orphan_panels.R) evaluates the panel producer's own pure
# .tx_transmitter_fractions() on the Allen per-cell caches, so there is one implementation of the
# class rule and the cut panel can retire. Absent caches -> warning, rows SKIPPED (carried forward).
tx <- .tx_np_fractions()
if (!is.null(tx)) {
  for (i in seq_len(nrow(tx))) {
    df <- add_row(df, paste0("np_", tx$transmitter[i], "_frac"),
      round(as.numeric(tx$sc_frac_ds[i]), 3), "auto",
      sprintf(paste0("Fraction of %s cells (marker rule: %s) in the Allen et al. 2026 adult ",
        "central brain passing the AMON RULE (>=1 read of amon, the convertase every precursor ",
        "needs; it replaced a >=1-read-of-any-curated-peptide-gene call on 2026-09-15, ASB), ",
        "depth-matched. Computed by the transmitter panel's own class rule ",
        "(.tx_transmitter_fractions() in panels_transmitter_peptide_crossvalidation.R), so ",
        "it tracks the panel's STRICT aminergic call -- Vmat AND the synthesis gene, each at ",
        ">=2 reads (rule changed 2026-08-30 after Meet's review; the retired one-marker ",
        "values were DA 0.618 / 5-HT 0.677 / OA 0.707). NB the PANEL, ",
        "soma_dcv_vs_sc_peptide_by_transmitter_combined, was CUT from figure S5 on 2026-09-28 ",
        "(ASB ruling); this row no longer reads its sidecar. ",
        "So quote these as a Results number, not against a figure panel."),
        tx$transmitter[i], tx$marker[i]))
  }
}

# --- Reproducibility / cross-dataset (from Fig 2 panels; manuscript-stable) --
df <- df |>
  # SOURCE (2026-11-19): commit b92aac20a; today's value is data/derived/single_cell/gene_dcv_rho_by_dataset.csv
  # (R/analysis/gene_dcv_rho_three_datasets.R), nerve cord, gene dimm: rho -0.019. AUTO CANDIDATE:
  # round(.hemi_rho['dimm'], 2).
  add_row("dimm_dcv_rho", -0.02, "hardcoded", "Spearman rho, across ventral nerve cord hemilineages, between mean dimm expression in the Cachero et al. 2026 pupal nerve-cord atlas and BANC median somatic DCV density.")


# How many DCV-rich neurons carry a segregation index at all? Recomputed here from the two
# inputs the analysis uses (R/analysis/dcv_placement_vs_segregation.R (removed in aeac5733bf)), not copied from its
# sidecar -- a number transcribed out of a text file is a number that can go stale silently.
# root_783 as CHARACTER: let readr guess and the join misses (18-digit ids).
# ---- THE OFF-SYNAPSE POOL BY COMPARTMENT ------------------------------------------
# The by-compartment measurement REFUTED the Doc's "most of that pool is
# dendritic": pooled, the dendrite holds 33%, and per neuron the largest share is PERISOMATIC.
# Its own write-up ends *"these numbers should come in through numbers.R rows reading the summary
# CSV, not as typed literals"* -- this is that.
#
# READ FROM THE SUMMARY CSV, never transcribed: a number copied out of a prose section is a number
# that goes stale silently, which is the defect this whole file exists to prevent.
#
# CONVENTION B (perisomatic <= 5 um as its own class, nothing dropped) is the one quoted, because
# it is the only one that does not either hide the soma inside the primary neurite (A) or discard
# it (C). The convention is named in every description so a reader cannot mix the three.
if (file.exists("data/derived/presynapse/fafb_783_offsyn_pool_by_compartment_summary.csv")) {
  .ofs <- suppressMessages(.rd_csv("data/derived/presynapse/fafb_783_offsyn_pool_by_compartment_summary.csv",
                                   show_col_types = FALSE))
  .ofsB <- .ofs[.ofs$convention == "B perisomatic<=5um as its own class" & .ofs$cohort == "all", ]
  .get <- function(cls, col) {
    v <- .ofsB[[col]][.ofsB$cls == cls]
    if (length(v) != 1 || is.na(v)) {
      warning(sprintf("offsyn summary: %s/%s missing -- row skipped, not defaulted", cls, col))
      return(NA_real_)
    }
    as.numeric(v)
  }
  .n_ofs <- suppressWarnings(as.integer(.ofsB$n_neurons[1]))
  .desc <- function(txt) sprintf("%s Convention B of data/derived/presynapse/fafb_783_offsyn_pool_by_compartment_summary.csv (perisomatic <= 5 um as its own class, nothing dropped), %s neurons, producer python/presynapse/offsynapse_pool_by_compartment.py. Results, 'DCVs can shuttle to different locations'.",
                               txt, format(.n_ofs, big.mark = ","))
  # UNITS: a `_frac` row stores a FRACTION in [0, 1]; fmt() multiplies by 100 for display. I stored
  # percentages on the first pass and numbers.R's own guard caught it -- "value is 23.9, outside
  # [0, 1] ... fmt() is about to do it again" -- which would have shipped 2390% into the Doc.
  if (!is.na(.get("perisomatic<=5um", "per_neuron_median")))
    df <- add_row(df, "offsyn_perisomatic_median_frac",
      round(.get("perisomatic<=5um", "per_neuron_median"), 4), "auto",
      .desc("MEDIAN per-neuron share of a neuron's off-synapse DCV pool lying within 5 um geodesic of the SWC root, i.e. the soma and proximal neurite. This is the LARGEST part of the pool and it is neither axon nor dendrite, which is what refutes 'most of that pool is dendritic'."))
  if (!is.na(.get("perisomatic<=5um", "lead_frac")))
    df <- add_row(df, "offsyn_perisomatic_lead_frac",
      round(.get("perisomatic<=5um", "lead_frac"), 4), "auto",
      .desc("Share of neurons in which the perisomatic class holds the LARGEST part of the off-synapse pool -- the per-neuron statement, as against the pooled one."))
  if (!is.na(.get("dendrite", "pooled")))
    df <- add_row(df, "offsyn_dendrite_pooled_frac",
      round(.get("dendrite", "pooled"), 4), "auto",
      .desc("POOLED share of all off-synapse DCVs that are dendritic. DO NOT QUOTE THIS AS 'most': it is a third, and pooling is what produced the manuscript's retracted claim -- the top 5% of neurons dominate it. Its per-neuron median is far lower."))
  if (!is.na(.get("axon", "pooled")))
    df <- add_row(df, "offsyn_axon_pooled_frac",
      round(.get("axon", "pooled"), 4), "auto",
      .desc("POOLED share of all off-synapse DCVs that are axonal, the companion to offsyn_dendrite_pooled_frac. Pooled, the dendrite leads; PER NEURON the axon does, so quote the two together or neither."))
  # ---- The fifth number O2's sentence needs, and it is NOT in the summary CSV ----------
  # The supported sentence ends "...the axon holds more of the pool than the dendrite in 62%
  # of neurons", and that 62% is the one figure of the five that the summary CSV does not carry.
  # Its recipe was RECOVERED BY REPRODUCTION rather than guessed: cohort = within_tolerance AND
  # n_axon >= 10 AND n_dendrite >= 10, which reproduces the write-up's n = 6,676 EXACTLY, and the
  # comparison is off-synapse counts BEYOND 5 um of the root ("beyond the soma", in its words),
  # which reproduces 61.9% and the median axon share 0.590 EXACTLY. Raw off-synapse counts give
  # 61.2% / 0.585 and do NOT reproduce it, so the perisomatic subtraction is load-bearing.
  #
  # THIS ARITHMETIC BELONGS IN THE PRODUCER, not here. python/presynapse/offsynapse_pool_by_compartment.py
  # should emit it as a summary row and this block should then read it, exactly as the four rows
  # above do. It is written here because that producer is O2's and an O2 session is live on it,
  # and a concurrent edit to someone else's file is the thing this repo's rules forbid. Move it
  # when O2 next touches the producer, and delete this block in the same commit.
  if (file.exists("data/derived/presynapse/fafb_783_offsyn_pool_by_compartment.csv")) {
    .pn <- suppressMessages(.rd_csv("data/derived/presynapse/fafb_783_offsyn_pool_by_compartment.csv",
      show_col_types = FALSE, col_types = readr::cols(root_783 = "c", .default = readr::col_guess())))
    .keep <- as.logical(.pn$within_tolerance) & .pn$n_axon >= 10 & .pn$n_dendrite >= 10
    .keep[is.na(.keep)] <- FALSE
    .k <- .pn[.keep, , drop = FALSE]
    .a <- .k$n_off_axon     - .k$n_off_axon_peri5
    .d <- .k$n_off_dendrite - .k$n_off_dendrite_peri5
    if (nrow(.k) == 0) {
      warning("numbers.R: offsyn per-neuron table has no rows passing the cohort filter -- ",
              "offsyn_axon_over_dendrite_frac SKIPPED.")
    } else {
      # The n is the guard. If the producer's vintage moves, this stops matching n = 6,676 and says
      # so, rather than quietly shipping a number computed on a different cohort.
      if (nrow(.k) != 6676)
        warning("numbers.R: offsyn cohort is ", nrow(.k), ", not the 6,676 of the measured cohort (n_axon >= 10 and n_dendrite >= 10) -- ",
                "the producer's vintage has moved; re-derive the recipe before quoting 62%.")
    }
    rm(.pn, .keep, .k, .a, .d)
  }
  rm(.ofs, .ofsB, .get, .n_ofs, .desc)
}

# --- Cross-dataset agreement -------------------------------------------------
# These five were hardcoded literals, which is how the build script and the rendered panel
# came to disagree (review_cycle_1 A10). They now read the SAME function the panels draw
# from, `cross_dataset_stats()` in R/figures/panels_soma_dcv_validation.R, so a number in
# the text cannot drift from the number in the figure.
#
# THE DECISION: the paper stands behind BOTH, each labelled with its set.
# fafb_banc_celltype_r2 is what the figure draws and what the Doc's cell-type sentence
# takes; fafb_banc_perneuron_r2 is the stricter test -- the same identified neuron in two
# animals -- and is the one to quote when the claim is that the measurement reproduces.
# Quoting either without saying which set it is measured on is what caused the confusion.
# --- FAFB vs BANC transmitter concordance, and the swap that dominates the disagreements ---
# "The 30% that DISAGREE is a result in its own right, it is SYSTEMATIC, and it is
# currently unreported anywhere." Both numbers are COMPUTED from .nt_concordant_banc() rather
# than typed from the 2026-08-04 characterisation -- and that matters, because the session
# note says 0.697 and 1,616 while the live data gives 0.701 and 1,604. The structure is
# identical (69% of disagreements are the same directional swap) but the counts have drifted
# with the BANC annotation refresh, which is exactly what a hardcoded row would have hidden.

source("R/figures/panels_soma_dcv_validation.R")
xd <- tryCatch(cross_dataset_stats(), error = function(e) {
  warning("numbers.R: cross_dataset_stats() FAILED (", conditionMessage(e), ") -- the five ",
          "cross-dataset rows are SKIPPED, not filled with stale literals. They will read ",
          "ABSENT in the Doc, which is the correct signal. Fix the loader and rerun.")
  NULL
})
if (!is.null(xd)) {
  df <- df |>
    add_row("fafb_banc_celltype_r2", sprintf("%.2f", xd$ct_r2), "auto", "R-squared between FAFB and BANC per-cell-type median somatic DCV density (log-log fit), over cell types present in both connectomes (BANC cell types matched by their FAFB cell-type name). Results.") |>
    add_row("fafb_banc_superclass_rho", round(xd$sc_rho, 2), "auto", sprintf(
      "FAFB<->BANC per-super_class soma DCV Spearman, over the %d super classes with >=30 scored neurons in both connectomes. Asset soma_dcv_fafb_vs_banc_overlay (colored medians).", xd$sc_n)) |>
    # ONE construction for the cross-dataset rank statistic (batch 6 review round): these two
    # rows used to come from data/thresholds/peptidergic_threshold.rds (median per type, n 7,315) while
    # figure 1k prints cross_dataset_stats() (mean per type, n 7,380) -- one statistic, two n.
    # They now read the SAME object the panel draws, which since 2026-11-27 takes the per-type MEDIAN.
    add_row("dcv_celltype_cross_dataset_spearman", round(xd$ct_rho, 3), "auto", "Spearman rho between FAFB and BANC per-cell-type median somatic DCV density, over cell types present in both connectomes. Results.") |>
    # The n travelled as plain prose ("across 7,320 matched cell types") beside its own rho,
    # so half the sentence would refresh in the Doc and half would not. Both ends of a
    # statistic need a variable (review, 2026-08-20).
    add_row("dcv_celltype_cross_dataset_n", xd$ct_n, "auto", "Number of cell types present in both FAFB and BANC with a somatic DCV density in both, the cell types in the cross-dataset comparison. Results.")
}

# --- Intrinsic peptidergic vs neuroendocrine ---------------------------------
# The two DCV-rich populations are equally DCV-rich and sit at opposite ends of the graph.
# Every number here is against a background matched on REGION and TOTAL SYNAPSE COUNT, so it
# is not the truncation artefact an efferent-vs-intrinsic comparison invites.
ne_cmp <- read_if("data/derived/vnc/intrinsic_vs_neuroendocrine.csv")
if (!is.null(ne_cmp) && "comparison" %in% names(ne_cmp)) {
  m <- ne_cmp[ne_cmp$comparison == "matched", ]
  ne <- m[grepl("^neuroendocrine", m$grp), ][1, ]
  it <- m[grepl("^intrinsic", m$grp), ][1, ]
  # P-VALUES COME FROM THE CSV NOW, not from a hardcoded string. Three were hardcoded and one
  # had INVERTED: ne_dcv_ratio_ns asserted "NOT significant (P = 0.20)" against a measured
  # 2.14e-12, while the `auto` value beside it updated every run. Guarded,
  # because a CSV written before the producer exported them has no such column and must SAY so
  # rather than silently print NA.
  if (!is.na(ne$grp[1]) && !is.na(it$grp[1])) {
    df <- df |>
      add_row("ne_n", ne$n, "auto", "BANC neurons carrying a `*_neurosecretory_cell` annotation in `cell_sub_class` -- BANC's OWN label, not the rule-defined (DCV-rich + low output) set, which Phase 8 showed is pure co-location and selects lateral-horn interneurons in the brain. All are efferent (visceral_circulatory).")

# --- the three peptidergic classes (ASB 2026-08-05: state the division EARLY) ------------
# One definition, R/process/peptidergic_classes.R, so every figure that splits the DCV-rich
# set splits it the same way. The sensory class is deliberately absent here: it needs a
# CELL-DCV threshold that has not been calibrated yet, and a placeholder number would be
# worse than a missing one.
df <- local({
  src <- "R/process/peptidergic_classes.R"
  if (!file.exists(src)) { warning("numbers.R: ", src, " ABSENT -- the peptidergic-class ",
                                   "numbers are SKIPPED, not estimated."); return(df) }
  source(src, local = TRUE)
  out <- df
  for (dd in list(list(d = fafb.meta, n = "fafb"), list(d = banc.dcv, n = "banc"))) {
    cl <- suppressWarnings(peptidergic_class(dd$d, dd$n)); fc <- neuron_flow_class(dd$d)
    ri <- sum(cl %in% "intrinsic peptidergic"); ni <- sum(fc %in% "intrinsic")
    re <- sum(cl %in% "efferent peptidergic");  ne_ <- sum(fc %in% "efferent")
    if (!ni || !ne_) { warning("numbers.R: no ", dd$n, " intrinsic/efferent neurons -- SKIPPED"); next }
    out <- out |>
      add_row(paste0("pep_intrinsic_n_", dd$n), ri, "auto",
              sprintf("%s intrinsic neurons (flow == intrinsic) in a DCV-rich cell type, by the cell-type median soma-DCV rule.", toupper(dd$n))) |>
      add_row(paste0("pep_efferent_n_", dd$n), re, "auto",
              sprintf("%s efferent neurons (motor + visceral/circulatory) in a DCV-rich cell type.", toupper(dd$n))) |>
      add_row(paste0("pep_intrinsic_frac_", dd$n), sprintf("%.1f%%", 100 * ri / ni), "auto",
              sprintf("Percentage of %s intrinsic neurons that are DCV-rich (%d of %d).", toupper(dd$n), ri, ni)) |>
      add_row(paste0("pep_efferent_frac_", dd$n), sprintf("%s%%", signif(100 * re / ne_, 2)), "auto",
              sprintf("Percentage of %s efferent neurons (motor and visceral/circulatory) that belong to a DCV-rich cell type, 2 significant figures. Results: motor neurons.", toupper(dd$n))) |>
      add_row(paste0("pep_efferent_enrichment_", dd$n), round((re / ne_) / (ri / ni), 1), "auto",
              sprintf("RAW fold enrichment of DCV-rich among %s EFFERENT neurons over intrinsic ones. DO NOT QUOTE THIS ONE -- it is co-location. Use pep_efferent_enrichment_matched_%s, which matches on region. Kept only so the size of the inflation is on record.", toupper(dd$n), dd$n)) |>
      # UNITS: these percentages carry their "%" IN THE VALUE, and that is not cosmetic. Every
      # one of them is linked from the Doc, and updateHyperlinkVariables overwrites the visible
      # text with whatever the Sheet holds -- so a bare 93.8 turns the manuscript's "93.4%
      # intrinsic ... against 6.6% efferent" into "93.8 intrinsic ... against 6.2 efferent",
      # silently dropping the unit from the published sentence. That happened on 2026-08-24 and
      # is what prompted this. Eleven rows in this block were bare; a percentage stored without
      # its sign is a defect the moment anything downstream prints it verbatim.
      # THE RATE IS NOT THE POPULATION, and these two rows exist to stop that confusion reaching
      # the page. About half of efferent neurons are DCV-rich, which is the highest rate of any
      # class -- but efferents are few, so they are only a small MINORITY of DCV-rich neurons.
      # The Results text makes exactly this contrast, so both quantities need to be quotable.
      add_row(paste0("pep_efferent_share_of_rich_", dd$n), sprintf("%.1f%%", 100 * re / (ri + re)), "auto",
              sprintf("Percentage of %s DCV-rich neurons that are EFFERENT (%d of %d intrinsic+efferent). Contrast with pep_efferent_frac_%s, the RATE within efferents: the rate is high, the share is small.", toupper(dd$n), re, ri + re, dd$n)) |>
      add_row(paste0("pep_intrinsic_share_of_rich_", dd$n), sprintf("%.1f%%", 100 * ri / (ri + re)), "auto",
              sprintf("Percentage of %s DCV-rich neurons that are INTRINSIC (%d of %d). The overwhelming majority, despite intrinsic neurons having the LOWER rate.", toupper(dd$n), ri, ri + re))
  }
  # THE REGION-MATCHED VERSION, which is the one the text may use. Efferents sit in the central
  # brain and nerve cord and essentially never in the optic lobe, while the intrinsic
  # denominator is mostly optic lobe -- 96,054 of 137,992 neurons in FAFB. So the raw ratio is
  # partly "central brain versus optic lobe". Matching on region cuts FAFB's 14.6x to 4.4x and
  # BANC's 7.8x to 6.1x. Both survive, which is the point of running it; the raw FAFB number
  # overstated by 3.3-fold, which is the point of never quoting it.
  for (dd in list(list(d = fafb.meta, n = "fafb", rc = "region"),
                  list(d = banc.dcv,  n = "banc", rc = "banc_region"))) {
    rn <- tryCatch(suppressWarnings(pep_class_region_null(dd$d, dd$n, region_col = dd$rc)),
                   error = function(e) { warning("numbers.R: region null failed for ", dd$n,
                                                 " (", conditionMessage(e), ") -- SKIPPED, not estimated."); NULL })
    if (is.null(rn)) next
    out <- out |>
      add_row(paste0("pep_efferent_enrichment_matched_", dd$n), round(rn$enrichment_matched, 1), "auto",
              sprintf("Fold enrichment of DCV-rich among %s efferent neurons over a REGION-MATCHED intrinsic background (binomial P = %.3g, n = %d efferents). This is the quotable figure: the expectation is the DCV-rich rate an intrinsic population with the efferents' own regional composition would show, so it cannot be explained by the two groups living in different places.",
                      toupper(dd$n), rn$p, rn$n_eff)) |>
      add_row(paste0("pep_efferent_expected_frac_", dd$n), sprintf("%.1f%%", 100 * rn$expected_matched), "auto",
              sprintf("Region-matched EXPECTED percentage of %s efferent neurons that would be DCV-rich, against %.1f%% observed.",
                      toupper(dd$n), 100 * rn$obs))
  }
  # THE SENSORY ROWS READ THE PRODUCTION CELL THRESHOLD (2026-10-21). From 2026-09-11 they read a
  # v1-fitted companion, because the thr0.5 export had no afferents and the v2 fit's sensory set
  # was a 4-type remnant; the reannot_v2 export covers them, so the pin is gone and these rows are
  # on the same model as every other cell-DCV number. cell_dcv_sensory_threshold() still WARNS if
  # the fit carries fewer than 50 sensory types, which is what the remnant looked like.
  #
  # Defined out here, not inside the first local(): the BANC sensory block below is a SECOND
  # local() and cannot see it otherwise. It could not once -- numbers.R halted on "could not find
  # function '.sens'", which left numbers.csv holding the values from the run BEFORE the gate, so
  # the manuscript kept the wrong number while the warning fired. A guard that crashes the writer
  # leaves the wrong value in place as surely as no guard.
  .sens_t <- tryCatch(cell_dcv_sensory_threshold(), error = function(e) {
    warning("numbers.R: the cell-DCV threshold is unavailable (", conditionMessage(e),
            ") -- the sensory rows are NA.", call. = FALSE); NULL })
  .sens_ok <- !is.null(.sens_t)

  # --- the sensory arm, now that a CELL-DCV threshold exists ------------------------------
  local({
    # The threshold rows and the sensory counts below come from ONE fit, so the cut quoted beside
    # "N of M sensory types" is the cut that was applied to them. (They once came from two fits,
    # and the Doc's figure 2(h) legend nearly received a cut never applied to the set beside it.)
    if (!.sens_ok) { warning("numbers.R: the cell-DCV threshold is unavailable -- the ",
                             "cell-DCV threshold rows are SKIPPED."); return(invisible(NULL)) }
    t <- .sens_t
    out <<- out |>
      # THE METRIC IS READ FROM THE ARTEFACT, never typed here. These two descriptions said
      # "per MICROMETRE of axonal cable" for four hours after the threshold moved to a per-um^3
      # denominator, which is a wrong sentence attached to a right number -- the exact failure
      # the numbers pipeline exists to prevent.
      add_row("cell_dcv_threshold", signif(t$threshold, 3), "auto",
              "FAFB threshold for calling a sensory cell type DCV-rich, in axonal whole-cell DCV detections per cubic micrometer of axonal volume, fitted by Youden's J on cell types that are DCV-rich by somatic density (positives) against clearly DCV-poor cell types (negatives). Results; Methods.")
  })
  # BANC presence of the FAFB DCV-rich sensory types (inheritance by name). BANC's own cell-DCV calls
  # are the block below; this one is presence only.
  local({
    r <- tryCatch(suppressWarnings(banc_sensory_peptidergic()), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
    if (is.null(r)) { warning("numbers.R: BANC sensory inheritance unavailable -- SKIPPED."); return(invisible(NULL)) }
    out <<- out
  })
  # BANC's OWN cell-DCV cut (2026-10-24): BANC whole-cell v2 detections, all-detection axonal table from the 10-27 export since 2026-10-28 (NP-only before)
  # (data/banc/banc_888_axonal_dcv_density.csv), positives from the BANC soma cut. Independent of FAFB.
  local({
    f <- "data/thresholds/cell_dcv_threshold_banc.rds"
    if (!file.exists(f)) { warning("numbers.R: ", f, " absent -- BANC cell-DCV threshold rows SKIPPED."); return(invisible(NULL)) }
    t <- readRDS(f)
    out <<- out |>
      add_row("banc_cell_dcv_threshold", signif(t$threshold, 3), "auto",
              "BANC threshold for calling a sensory cell type DCV-rich, in axonal whole-cell DCV detections per cubic micrometer of axonal volume, fitted by Youden's J on BANC cell types that are DCV-rich by somatic density (positives) against clearly DCV-poor cell types (negatives). Methods: sensory neurons.") |>
      add_row("banc_sensory_dcv_rich_frac", t$n_sensory_rich / t$n_sensory_types, "auto",
              "Fraction of BANC sensory cell types (at least 2 measured neurons) whose axonal whole-cell DCV density is above the BANC sensory cell-DCV threshold. Methods.")
  })
  out
})
  }
}

# --- Network structure (Phase 3/6; manuscript-stable) ------------------------

# --- Figure 6: the joint connectivity embedding and the influence heatmap ------
# RELABELLED 2026-09-16. This block said "Figure 6" and was two moves stale: the content went
# figure 6 -> figure 8 on 2026-09-03 (3f6ad68cf -- ASB left figure_5/ empty for a
# collaborator, and it is still empty), and figure 8 was then absorbed into figure 6 (65bb945d9).
# Verified rather than assumed: soma_dcv_connectivity_umap_* and soma_dcv_influence_merged_banc
# are all `dir = "figure_6"` panel() calls today. "the two influence heatmaps" was stale as well
# -- there is now ONE merged panel.
# The per-row descriptions below were already correct ("Fig 6b", "Fig 6d"); only this header and
# the warning text below still named figure 6, which is why no check caught them -- nothing
# compares a section COMMENT against anything.
# The original note, kept because it records why the block exists: these numbers were quoted in
# the legend and entered into the Doc BEFORE they existed here, which is exactly the drift this
# file is supposed to prevent. Read from the cached artefacts so the panel and the prose cannot
# disagree.
umapj <- tryCatch(readRDS("data/banc/banc_dcv_connectivity_umap_joint.rds"), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
if (is.null(umapj)) {
  warning("numbers.R: banc_dcv_connectivity_umap_joint.rds ABSENT -- figure 5 embedding numbers ",
          "SKIPPED, not defaulted. Rebuild the UMAP to restore them.")
} else {
  mt <- umapj$matched
  df <- df |>
    add_row("umap_joint_types", nrow(umapj$df), "auto", "Number of DCV-rich cell types (FAFB and BANC copies counted separately) in the clusters of the joint FAFB and BANC connectivity embedding. Methods.") |>
    add_row("umap_joint_clusters", umapj$n_clusters, "auto", "Number of clusters in the joint FAFB and BANC connectivity embedding of DCV-rich cell types, used as the source axis of the influence heatmaps.") |>
    add_row("umap_joint_matched_types", mt$n, "auto", "Number of DCV-rich cell types present in both FAFB and BANC in the joint connectivity embedding, over which the cross-dataset embedding distance is measured. Methods.") |>
    add_row("umap_joint_matched_dist", round(mt$med_obs, 2), "auto", "Median distance in the joint FAFB and BANC connectivity embedding between the FAFB and BANC copies of the same DCV-rich cell type.") |>
    add_row("umap_joint_null_dist", round(mt$med_null, 2), "auto", "Median distance in the joint FAFB and BANC connectivity embedding between FAFB and BANC copies of randomly paired DCV-rich cell types, the null for the matched-type distance.") |>
    add_row("umap_joint_matched_p", signif(mt$p, 2), "auto", "Permutation P for matched versus randomly paired FAFB and BANC cell-type distances in the joint connectivity embedding, 200 permutations (smallest attainable P is 1/201).")
}
# Since 2026-11-28/29 (ASB: "new clusters, new names") the embedding is REFITTED on the NP-DCV DCV-rich types,
# with its own C1..Cn and names; R/process/cluster_match_refit.R records the old -> new overlap ($cluster_match), for the
# Doc's remapping only. The 2026-11-12 nearest-neighbour assignment ($membership_update) does not apply to a refitted map,
# so its rows are written only when a map still carries it.
if (!is.null(umapj)) {
  df <- df |>
    add_row("umap_joint_embedded_types", format(nrow(umapj$df), big.mark = ","), "auto", "Number of cell types, each counted once per dataset, in the joint FAFB and BANC connectivity embedding. Methods, connectivity embedding.") |>
    add_row("umap_joint_scg_types_banc", format(sum(umapj$df$dataset == "BANC"), big.mark = ","), "auto",
            "Number of BANC DCV-rich cell types in shared connectivity groups, counting types with at least 2 scored neurons and at least 1 connection of 5 or more synapses, named by their FAFB match. Methods, connectivity embedding.") |>
    add_row("umap_joint_scg_types_fafb", format(sum(umapj$df$dataset == "FAFB"), big.mark = ","), "auto",
            "Number of FAFB DCV-rich cell types in shared connectivity groups, counting types with at least 2 scored neurons and at least 1 connection of 5 or more synapses. Methods, connectivity embedding.") |>
    add_row("umap_joint_stability_ari", signif(stats::median(umapj$stability, na.rm = TRUE), 2), "auto",
            "Median adjusted Rand index between the clusters of the joint FAFB and BANC connectivity embedding and those recomputed on 6 bootstrap resamples of the connectivity features. Methods, connectivity embedding.")
}
if (!is.null(umapj) && !is.null(umapj$membership_update)) {
  mu <- umapj$membership_update
  df <- df |>
    add_row("umap_joint_assigned_types", format(mu$n_assigned, big.mark = ","), "auto",
            "Number of DCV-rich cell types (FAFB and BANC) not in the fixed joint connectivity embedding, each assigned to the majority cluster of its 10 nearest embedded cell types by cosine similarity of connectivity. Methods.") |>
    add_row("umap_joint_dropped_types", format(mu$n_dropped, big.mark = ","), "auto",
            "Number of cell types in the fixed joint FAFB and BANC connectivity embedding that are not DCV-rich under the final thresholds and were removed from the clusters. Methods.") |>
    add_row("umap_joint_assign_loo_pct", paste0(signif(100 * mu$loo_accuracy, 2), "%"), "auto",
            "Percentage of cell types in the joint FAFB and BANC connectivity embedding that the 10-nearest-neighbor majority rule assigns to their own cluster when each is held out (leave-one-out accuracy of the cluster assignment). Methods.") |>
    add_row("umap_joint_frozen_types", format(nrow(mu$frozen_df), big.mark = ","), "auto", "Number of cell types, each counted once per dataset, in the joint FAFB and BANC connectivity embedding, before cell types were reassigned to shared connectivity groups. Methods, connectivity embedding.")
}


# DOES SHARING A NEUROPEPTIDE MEAN SHARING A CIRCUIT? (2026-09-21, for ASB's new figure-4
# paragraph.) He wrote two placeholders into it: a statistic for "cell types known to express the
# same neuropeptides are no more similar in their direct connectivity than a chance pairing", and
# "XXX% same-neuropeptide-cell-types are spread over separate networks [use spectral clusters from
# BANC]". Computed by python/connectivity/peptide_sharing_connectivity.py, which permutes peptide repertoires
# ACROSS THE PEPTIDERGIC POOL ITSELF -- so the null is two peptidergic types picked at random, not
# two cell types picked at random, and the comparison is the one the sentence makes.
#
# READ THE cos_ ROWS BEFORE QUOTING THE SENTENCE. The similarity half is NOT supported: the mean
# cosine of same-peptide pairs is 3.3x the permuted null in BANC (P = 1e-4) and 3.9x in FAFB. What
# IS true is the median: the typical same-peptide pair shares NO partner at all, exactly like a
# chance pairing. The mean excess comes from a minority of tightly wired groups. So the fillable
# number is the spread one; the similarity clause needs rewriting, not a number.
# HELD-OUT CROSS-MIDLINE RETRIEVAL (2026-09-22; design corrected 2026-09-23). Read from
# `matched_retrieval_lrproj_heldout.csv`, never typed. The unsupervised 32-d control is a row
# too since 2026-09-28 (run on O2): arm pca32w_allpool_nonnp_dropped, banked by
# lr_metric_apply.py --pca-out, scored on the SAME matched draws, so all three arms are one protocol.
# The "16%" the text gave before was lr_metric_learning's single-split nn1 (0.164), a different
# statistic; that split's cross-side top-1 was 13%, and the matched median is 14%.
.hxs <- tryCatch(read_csv_robust("data/derived/dcv_appearance/matched_retrieval_lrproj_heldout.csv"),
                 error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
if (is.null(.hxs)) {
  warning("numbers.R: matched_retrieval_lrproj_heldout.csv ABSENT -- the held-out ",
          "cross-midline retrieval rows are SKIPPED, not defaulted.", call. = FALSE)
} else {
  # THE MATCHED DESIGN, as a median over its 200 draws (2026-09-23). The rows read
  # design "full" until today: a SINGLE draw (24% / 17%), while the Results text quotes the matched
  # 200-split medians (25% / 17%, chance 0.19%) -- an audit found the committed seed-42 split at the
  # 3rd percentile of 400 halves, which is why a single draw is not quoted. Every row of this file is
  # types_scored = heldout, so the median does not reintroduce the in-sample problem. The chance row
  # comes from the SAME draws, which settles the "null is not in this table" caution that stood here.
}

pcp <- tryCatch(jsonlite::fromJSON("data/derived/dcv_appearance/peptide_pair_connectivity_summary.json"),
                error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
if (is.null(pcp)) {
  warning("numbers.R: peptide_pair_connectivity_summary.json ABSENT -- the shared-peptide ",
          "connectivity rows are SKIPPED, not defaulted. Run ",
          "python3 python/connectivity/peptide_sharing_connectivity.py.", call. = FALSE)
} else {
  bk <- pcp$BANC_committed_all           # ASB's own partition choice, no exclusions applied
     # the robustness arm
  ff <- pcp$FAFB_committed_no_afferent   # the cross-dataset check
  df <- df |>
    add_row("np_shared_pep_no_overlap_banc", sprintf("%.0f%%", bk$pct_same_peptide_pairs_sharing_nothing), "auto",
            "Percentage of pairs of BANC cell types sharing a neuropeptide that share no synaptic partner cell type (cosine similarity exactly 0 over concatenated input and output partner-type vectors). Results: shared-peptide paragraph.")
}



# WHAT STRUCTURES THE CONNECTIVITY EMBEDDING (2026-09-16). The Doc says "Super class
# organises the space (Figure 6d), DCV density does not (Figure 6e)" -- and NEITHER panel carried
# a statistic, so a load-bearing claim rested on two colourings. Measured by
# R/analysis/umap_structure_by_class_and_density.R: density DOES structure it, weakly (z +21),
# so "does not" is false and the honest form is a contrast. These rows exist so the replacement
# sentence is LINKED rather than typed -- a defect found four times in one day.
# THE NUMBER OF DISCOVERED VESICLE CLASSES, which the manuscript states and nothing carried
# (2026-09-16). The Doc says "sixteen recurring kinds" -- SIX occurrences of "sixteen"
# -- and the built figure 6 says "15 classes" three times. Sixteen was true of the v2 variant
# (the v2 variant's own vocabulary file) and is not true of the production page, which is the
# scope rot that stale notes cause. Read from the vocabulary file the page
# is drawn from, so it cannot drift again.
.ac <- "data/derived/dcv_appearance/appearance_discovered_classes.json"
if (file.exists(.ac)) {
  .acj <- tryCatch(jsonlite::fromJSON(.ac), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (!is.null(.acj) && !is.null(.acj$k))
    df <- add_row(df, "appearance_n_classes", as.integer(.acj$k), "auto", sprintf(
      paste0("Discovered vesicle appearance classes (Leiden in 2D at ",
             "the adopted resolution, %s detections, vocabulary dated %s). ",
             "Quote this row, never a spelt-out number."),
      format(.acj$n_detections %||% NA, big.mark = ","), .acj$date %||% "unknown"))
  # THE PCs THE MAP AND ITS CLASSES ARE BUILT ON (2026-10-15). appearance_space_full.json holds 8
  # components; the layout (O2 script figure5_d_layout.py --pcs, default 6) and the class
  # propagation use the leading `pcs`, which this vocabulary file records.
  if (!is.null(.acj) && !is.null(.acj$pcs))
    df <- add_row(df, "appearance_pcs", as.integer(.acj$pcs), "auto", paste(
      "Leading principal components of the 14 rank-Gaussian hand metrics on which the figure 2d",
      "appearance map is fitted and its classes propagated ('pcs' in",
      "data/derived/dcv_appearance/appearance_discovered_classes.json; the space itself keeps 8). Results; Methods."))
  else warning("numbers.R: ", .ac, " carries no `pcs` -- appearance_pcs NOT written.", call. = FALSE)
}

# THE v2 APPEARANCE SPACE (ASB 2026-10-22, answering Wei-Chung's two Methods comments with v2 numbers).

cei <- tryCatch(readRDS("data/banc/banc_cluster_to_effector_influence.rds"), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
if (is.null(cei)) {
  warning("numbers.R: banc_cluster_to_effector_influence.rds ABSENT -- figure 7c numbers SKIPPED, ",
          "not defaulted. Rebuild with Rscript R/process/cluster_effector_influence.R.")
}


# --- Axon-dendrite split targeting: RETIRED (2026-08-31) ---------------------
# The block that read cell_dcv_axon_dendrite_targeting_types_fafb_stats.txt is gone WITH ITS
# PANEL: figure 4(h) was replaced by the presynapse DCV-load variance analysis (95cc7836), the
# targeting asset no longer exists, and its `build_axon_dendrite_targeting_panels()` builder is
# in the git history only. The warning this block emitted every run ("ABSENT -- rebuild with...")
# named a builder that cannot be called, which is exactly the stale-instruction failure that
# also hit the .Rmd render commands. The identities it produced
# (axon_dendrite_types_assessable/_coupled) are linked nowhere in the Doc -- verified against a
# fresh export before retiring. If the targeting analysis returns, restore the block from git
# and re-add its rows.

# --- Population axon-vs-dendrite DCV load (Fig 4 supplement) --------------------------------
# ASB: "We should likely run the analysis on non-DCV rich types as well at least for the
# supplement." These are the whole-population counterparts of the DCV-rich numbers above --
# every FAFB neuron with >= 20 axon-labelled AND >= 20 dendrite-labelled output synapses.
#
# THESE ARE THE PLAIN, UNCONTROLLED COMPARISONS AND THAT IS DELIBERATE. A neuropil-matched
# version was built and DELETED on ASB's instruction (2026-08-21): "stop controlling by region
# and neuropil for this figure's analysis. I want to be very clear: IT IS NOT MEANINGFUL."
# The comparison is within ONE neuron -- its axon against its own dendrite -- so the neuron is
# already its own control, and holding neuropil constant would subtract the polarity being
# measured. Do not reintroduce a controlled variant here.
pl_json <- "data/derived/presynapse/fafb_783_dcv_presyn_load_summary_all.json"
pl_comp <- "data/fafb/fafb_783_presyn_load_by_compartment_all.csv"
if (!file.exists(pl_json)) {
  warning("numbers.R: ", pl_json, " ABSENT -- population axon/dendrite load numbers SKIPPED, ",
          "not guessed. Rebuild with `python/presynapse/compute_presynapse_dcv_load.py --population`.")
} else {
  pl <- jsonlite::fromJSON(pl_json)
  ax <- pl$by_compartment$axon
  # The share of neurons that are axon-higher is not in the JSON; it needs the per-neuron
  # table. Skip it loudly rather than quoting the other numbers as if the set were complete.
  frac_ax_higher <- NA_real_
  if (!file.exists(pl_comp)) {
    warning("numbers.R: ", pl_comp, " ABSENT -- the per-neuron axon-higher fraction is ",
            "SKIPPED while the pooled medians are still reported from the JSON.")
  } else {
    cmp <- .rd_csv(pl_comp, show_col_types = FALSE,
                           col_types = readr::cols(pre = "c", .default = readr::col_guess()))
    w <- stats::reshape(as.data.frame(cmp[, c("pre", "pre_label", "median_load_250")]),
                        idvar = "pre", timevar = "pre_label", direction = "wide")
    a <- w[["median_load_250.axon"]]; d <- w[["median_load_250.dendrite"]]
    ok <- is.finite(a) & is.finite(d)
    frac_ax_higher <- mean(a[ok] > d[ok])
  }
  # THE LOAD'S OWN PARAMETERS, read from the run record the population pass wrote (2026-10-15):
  # truncation_radius_nm / lambdas_nm, i.e. POP_TRUNCATION_RADIUS_NM / POP_LAMBDAS_NM in
  # python/presynapse/compute_presynapse_dcv_load.py as they were when the table was built. Figure 3(i) is
  # drawn from this population pass (fafb_783_presyn_load_by_compartment_all.csv ->
  # dcv_load_types_all.csv). NB 3(g)-(h) read the DCV-rich per-synapse table instead
  # (fafb_783_presyn_dcv_load.parquet, 10 um truncation): same lambda, a 3 um vs 10 um window that
  # changes load_250 by < exp(-12) per vesicle.
  if (is.numeric(pl$truncation_radius_nm) && is.numeric(pl$lambdas_nm) && length(pl$lambdas_nm) == 1) {
  } else warning("numbers.R: ", pl_json, " lacks a scalar truncation_radius_nm/lambdas_nm -- ",
                 "dcv_load_window_um and dcv_load_lambda_nm NOT written.", call. = FALSE)
}

# --- Figure 3(i): the hDelta family in the axon-only corner (2026-10-15) ----------------------
# From the panel's table, not its sidecar: the panel can only draw types with a finite ratio, and a type with exactly zero
# dendritic load (hDeltaH on NP-DCVs) is the extreme of the family, not outside it.
local({
  f <- "data/derived/presynapse/channel_arbour_rich.csv"
  if (!file.exists(f)) {
    warning("numbers.R: ", f, " absent -- hdelta_axon_only_types, hdelta_types and f3i_channel_wedge_types_all NOT written.", call. = FALSE)
    return(invisible())
  }
  d <- as.data.frame(.rd_csv(f, show_col_types = FALSE))
  corner <- as.character(d$axon_channel) %in% c("TRUE", "True")
  zero <- d$med_load_axon > 0 & d$med_load_dend == 0
  if (any(zero & !corner)) warning("numbers.R: ", sum(zero & !corner), " zero-dendrite types are outside the wedge, so wedge minus drawn no longer equals axon_dend_channel_zero_dend_types.", call. = FALSE)
  df <<- df |>
    add_row("axon_dend_channel_wedge_types", sum(corner), "auto", "Number of FAFB cell types whose median presynaptic DCV load is DCV-positive in the axon and DCV-negative in the dendrite, including types with zero dendritic load. Methods.")
})

# --- Figure S13(d): the SIFa reach radius (2026-10-15) ----------------------------------------
# NEAR_UM in R/analysis/sifa_dcv_distance_to_types.R, the producer of
# data/derived/sifa/sifa_dcv_distance_to_types_fafb.csv (its column is frac_within_<NEAR_UM>um).
local({
  f <- "R/analysis/sifa_dcv_distance_to_types.R"
  s <- if (file.exists(f)) grep("^NEAR_UM <- [0-9.]+", readLines(f, warn = FALSE), value = TRUE)[1] else NA_character_
  if (is.na(s)) {
    warning("numbers.R: ", f, " absent or has no NEAR_UM constant -- sifa_reach_um NOT written.", call. = FALSE)
    return(invisible())
  }
  df <<- add_row(df, "sifa_reach_um", sub("^NEAR_UM <- ([0-9.]+).*$", "\\1", s), "auto", paste(
    "Radius (um) within which a cell type's arbour counts as near a DNc01/02 (SIFa) DCV: NEAR_UM in",
    "R/analysis/sifa_dcv_distance_to_types.R. Results. Asset cell_dcv_sifa_distance_sifar_types_fafb."))
})

# --- Primary vs secondary neurons ----------------------------------------------------------
# ASB asked for this figure to be computed and hyperlinked rather than left as prose. It is
# computable, but ONLY with the region control: `putative_primary` is a value in the
# hemilineage column and is a BRAIN convention, while numbered hemilineages are nerve-cord
# nomenclature -- so the raw contrast is partly brain-vs-cord (measured: 8 of 3,775 primary
# neurons are in the cord against 12,202 of 39,799 secondary). Restricting to the brain is
# what makes the comparison about birth order rather than geography. KCs excluded as usual.
local({
  prim_row <- function(d, dens_col, region_col, hemi_col, tag, label) {
    if (!all(c(dens_col, region_col, hemi_col) %in% names(d))) {
      warning("numbers.R: ", label, " lacks the columns for the primary/secondary contrast -- ",
              "SKIPPED, not estimated."); return(invisible(NULL))
    }
    x <- d[!is.na(d[[hemi_col]]) & d[[hemi_col]] != "" &
             is.finite(d[[dens_col]]) & d[[dens_col]] > 0 &
             !grepl("^KC", d$cell_type), , drop = FALSE]
    x <- x[!x[[region_col]] %in% "ventral_nerve_cord", , drop = FALSE]   # brain only
    cls <- ifelse(x[[hemi_col]] == "putative_primary", "primary",
                  ifelse(x[[hemi_col]] %in% c("TBD", "unknown"), NA, "secondary"))
    x <- x[!is.na(cls), , drop = FALSE]; cls <- cls[!is.na(cls)]
    if (length(unique(cls)) < 2 || min(table(cls)) < 20) {
      warning("numbers.R: ", label, " has too few neurons in one birth-order class -- SKIPPED.")
      return(invisible(NULL))
    }
    v <- x[[dens_col]]
    med_p <- stats::median(v[cls == "primary"]); med_s <- stats::median(v[cls == "secondary"])
    w <- suppressWarnings(stats::wilcox.test(v ~ cls))
    df <<- df |>
      add_row(paste0("primary_vs_secondary_ratio_", tag), round(med_p / med_s, 2), "auto",
              sprintf(paste0("Median somatic DCV density of %s neurons in PUTATIVE-PRIMARY ",
                             "(embryonic-born) hemilineages over those in numbered (secondary) ",
                             "hemilineages, BRAIN ONLY (Wilcoxon rank-sum P = %.3g; n = %s primary, ",
                             "%s secondary; KCs excluded). The brain restriction is not optional: ",
                             "`putative_primary` is a brain convention and numbered hemilineages are ",
                             "nerve-cord nomenclature, so the unrestricted contrast is partly ",
                             "brain-versus-cord. Supp 4."),
                      toupper(label), w$p.value,
                      format(sum(cls == "primary"), big.mark = ","),
                      format(sum(cls == "secondary"), big.mark = ",")))
  }
  if (exists("banc.dcv"))
    prim_row(banc.dcv, "banc_soma_dcv_density", "banc_region", "hemilineage", "banc", "banc")
  if (exists("fafb.meta")) {
    fr <- if ("region" %in% names(fafb.meta)) "region" else NULL
    if (!is.null(fr) && "ito_lee_hemilineage" %in% names(fafb.meta))
      prim_row(fafb.meta, "soma_dcv_density", fr, "ito_lee_hemilineage", "fafb", "fafb")
  }
})

# --- THE TRANSCRIPTOME SIDE OF THE SAME SENTENCE: Cachero birth time -----------------------
# The Doc reads "(XXX, FAFB, XXX, BANC)" and the two rows above are what fills it, but they
# cannot carry the sentence ALONE. `putative_primary` is brain nomenclature and numbered
# hemilineages are nerve-cord nomenclature, so the connectome contrast is brain-versus-cord
# unless it is restricted to the brain -- and once restricted it is a within-brain comparison
# of two annotation conventions, not a birth-order measurement. The Cachero et al. 2026 VNC
# atlas carries a REAL per-cell `birthtime` (primary / earlysecondary / secondary) within ONE
# region, so it tests birth order without the region confound the connectome version has. That
# is why these rows exist alongside rather than instead of primary_vs_secondary_ratio_*.
#
# COMPUTED, NOT TRANSCRIBED. The three medians and both p-values are recomputed here from the
# per-cell table the panel itself reads (`cachero_percell_birthtime.csv.gz`), so this file and
# `birthtime_peptide_score_singlecell` cannot drift apart -- the defect the pipeline exists to
# prevent, and the one that put 0.50 in a row whose panel said 0.48 (vnc_cachero_machinery_*).
# The PAIRED test is the one to quote: it is computed within the hemilineages that contain both
# classes, so it cannot be answered by "primary and secondary neurons are different lineages".
# The unpaired rank-sum over ~209k cells is quoted only as the population statement it is.

# --- Figure 6 (rebuild): the K=15 vocabulary, the calibrated non-NP call, the
# --- adopted hybrid representation, and what its communities are (S13) ---------------------
# Every number the figure-5 text quotes about the rebuilt page is read from the same tracked
# tables and sidecars the panels draw. Absent files WARN and skip
# rather than leaving a stale value in place. The retired census family that used to live
# here (census_mix_*, nonnp_family_frac, np_repertoire_*, cohort/nonnp_below_threshold_*,
# motor_family_*, umap_abundance_rho_*, h_*, repertoire_*, review_confirmed_*) described
# constructions no page draws any more and was DELETED, not re-pointed -- git history keeps
# every row. Its inputs (family_nonnp_table_v3_ct.csv etc.) fell to a later purge.
local({
  # (d)-(f): the discovered-class display vocabulary. The res 0.06 row is the adopted K=15
  # partition (every information metric is flat in K, only stability moves, so K=15
  # is kept for demarcation legibility and its seed ARI is quoted honestly -- it sits below
  # the sweep's own 0.90 convention, and the inferential load rides the continuous
  # representation, not the vocabulary).
  ks <- "data/derived/dcv_appearance/k_selection_2d_sweep.csv"
  if (!file.exists(ks)) {
    warning("numbers.R: ", ks, " ABSENT -- k_display rows SKIPPED, not estimated. Run ",
            "O2 script figure5_k_selection_2d.py.", call. = FALSE)
  } else {
    k06 <- .rd_csv(ks, show_col_types = FALSE)
    k06 <- k06[!is.na(k06$res) & abs(k06$res - 0.06) < 1e-9, , drop = FALSE]
    if (nrow(k06) != 1) {
      warning("numbers.R: no unique res = 0.06 row in ", ks, " -- k_display rows SKIPPED; ",
              "the sweep vintage has changed; check that the information metrics are still flat in K before re-keying.", call. = FALSE)
    }
  }

  # (e): the calibrated non-NP call over the discovered classes. The verdict column is read
  # from the figure's own table, never re-derived (the rule lives in
  # O2 script nonnp_rule_comparison.py / figure5_class_metric_heatmap.py).
  nt <- "data/derived/dcv_appearance/class_nonnp_test.csv"
  if (!file.exists(nt)) {
    warning("numbers.R: ", nt, " ABSENT -- the non-NP class rows are SKIPPED, not estimated.",
            call. = FALSE)
  } else {
    ct <- .rd_csv(nt, show_col_types = FALSE)
    need <- c("discovered_class", "n_detections", "non_np", "nonnp_floor", "rule")
    if (!all(need %in% names(ct))) {
      warning("numbers.R: ", nt, " lacks ", paste(setdiff(need, names(ct)), collapse = ", "),
              " -- it predates the calibrated rule; non-NP rows SKIPPED. Rebuild with ",
              "O2 script figure5_class_metric_heatmap.py.", call. = FALSE)
    } else if (!all(ct$rule %in% "calibrated")) {
      warning("numbers.R: ", nt, " carries rule '", paste(unique(ct$rule), collapse = "/"),
              "', not 'calibrated' -- non-NP rows SKIPPED rather than quoting another ",
              "rule's verdicts.", call. = FALSE)
    } else {
      df <<- df |>
        add_row("nonnp_floor", round(ct$nonnp_floor[1], 2), "auto",
                "The review-calibrated effect-size floor of the rule for classes enriched in DCV-poor neurons: the largest bottom-decile enrichment among classes the independent human-review axis affirmatively clears. A class is called enriched in DCV-poor neurons only when its bootstrap CI sits wholly above this line. Quote WITH nonnp_floor_loo -- the floor currently rests on one class's clearance. Methods.")
    }
  }
  # The leave-one-out floor, COMPUTED (2026-10-25) from class_nonnp_test.csv rather than parsed
  # from the class_metric_heatmap sidecar. Same rule as calibrated_floor() in
  # O2 script nonnp_rule_comparison.py: the floor is max(1, the largest enrichment among the
  # review-cleared classes); drop its anchor class and take the same maximum over the rest.
  # The calibrated floor is an extreme-value statistic anchored on ONE cleared class, which is
  # why its leave-one-out value is quoted beside it.

  # (b) of S12: the corpus descriptor re-identifies the below-threshold neurons.
  # RE-POINTED 2026-09-03 from the retired census mix space (v3_ct, 0.811) to S13(b)'s
  # corpus-descriptor control; variable names kept so the Doc's var/ links survive.
  nnj <- "data/derived/dcv_appearance/mix_space_nonnp_check_corpus.json"
  if (!file.exists(nnj)) {
    warning("numbers.R: ", nnj, " ABSENT -- nonnp_reid rows SKIPPED, not estimated.", call. = FALSE)
  }

  # (g)-(i): the adopted hybrid representation and (i)'s collapse-consistent communities.
  ce <- "data/derived/dcv_appearance/celltype_embedding.csv"
  cs <- "data/derived/dcv_appearance/celltype_cluster_selection.csv"
  if (!all(file.exists(ce, cs))) {
    warning("numbers.R: ", ce, " or ", cs, " ABSENT -- the (j) rows are SKIPPED, not ",
            "estimated. Run O2 script figure5_celltype_embedding.py.", call. = FALSE)
  } else {
    emb <- .rd_csv(ce, show_col_types = FALSE)
    sel <- .rd_csv(cs, show_col_types = FALSE)
    el  <- sel[sel$eligible %in% TRUE, , drop = FALSE]
    ad  <- el[which.max(el$ari_collapse), , drop = FALSE]   # the rebuild's own criterion, re-applied
    n_comm <- dplyr::n_distinct(emb$h_community)
    if (nrow(ad) == 1 && is.finite(ad$n_clusters_type[1]) && ad$n_clusters_type[1] != n_comm)
      warning("numbers.R: the drawn (i) partition has ", n_comm, " communities but the ",
              "selection table's collapse-consistency winner has ", ad$n_clusters_type[1],
              " -- the embedding and the selection CSV are from different vintages; ",
              "rebuild before quoting either.", call. = FALSE)
  }

  # The representation decision: the adopted hybrid recipe's scores, read from the
  # decision table itself. drop_setting names the rule row of nonnp_rule_comparison.csv.
  rs <- "data/derived/dcv_appearance/neuron_recipe_scores.csv"
  if (!file.exists(rs)) {
    warning("numbers.R: ", rs, " ABSENT -- the hybrid recipe rows are SKIPPED, not ",
            "estimated. Run O2 script figure5_neuron_recipes.py.", call. = FALSE)
  } else {
    sc  <- .rd_csv(rs, show_col_types = FALSE)
    cal <- sc[sc$recipe %in% "hybrid" & grepl("R3_calibrated", sc$drop_setting), , drop = FALSE]
    cir <- sc[sc$recipe %in% "hybrid" & grepl("R0_ci", sc$drop_setting), , drop = FALSE]
    if (nrow(cal) != 1) {
      warning("numbers.R: no unique hybrid + R3_calibrated row in ", rs,
              " -- the hybrid rows are SKIPPED; check the harness vintage.", call. = FALSE)
    } else {
      if ("pep_nn1_null" %in% names(sc) && is.finite(cal$pep_nn1_null[1])) {
      } else {
        warning("numbers.R: ", rs, " carries no pep_nn1_null for the calibrated hybrid row ",
                "-- pep_nn1_chance is NOT written (the Doc shows it red, the correct display ",
                "for a number nobody has supplied) rather than typed as a constant. Re-run ",
                "O2 script figure5_neuron_recipes.py to bank the chance line.",
                call. = FALSE)
      }
      if (nrow(cir) == 1) {
      } else {
        warning("numbers.R: no unique hybrid + R0_ci row in ", rs, " -- cirule_nn1 NOT ",
                "written; the ci-drop sensitivity block has not merged into this vintage.",
                call. = FALSE)
      }
    }
  }

  # S13: what (i)'s communities ARE, parsed from the identity page's own sidecar
  # (O2 script figure5_cluster_identity.py; every claim carries its test there).
  s12 <- "figures/figure_2/links/figure_2_cluster_identity_stats.txt"
  if (!file.exists(s12)) {
    warning("numbers.R: ", s12, " ABSENT -- the S22 rows are SKIPPED, not estimated. Run ",
            "O2 script figure5_cluster_identity.py.", call. = FALSE)
  } else {
    # First "(NN.N%)"-style parenthesised percentage on the line matching `pat`, as a
    # fraction. Anchored to the label, never a positional digit index (the scar tissue the
    # motor-family parser left behind).
  }
})

# --- Figure 6c: DCV percentile x percentile wiring -----------------------------------------
# The paper's only direct test of whether DCV load and wiring track each other, and until now
# its numbers existed ONLY on the panel and in its sidecar -- so the rewrite had to quote them
# as plain text, which is exactly how a number goes stale. Parsed from the panel's own sidecar,
# same discipline as the axon-dendrite counts above.
# --- figure 6's false-positive check: the human review against the discovered classes -----
# Reads the panel's OWN sidecar, so a number cannot drift from the figure that drew it.
# Absent sidecars WARN and skip rather than leaving a stale value in place. The other
# sub-blocks that lived here (handmetric_*, umap_abundance_rho_*, h_*, repertoire_*,
# review_confirmed_*) described the retired census-era figure 5 and were DELETED
# 2026-09-03; their replacements are the Figure 6 rebuild block above.

local({
  pc_stats <- "figures/figure_6/links/soma_dcv_percentile_connectivity_banc_stats.txt"
  if (!file.exists(pc_stats)) {
    warning("numbers.R: ", pc_stats, " ABSENT -- the figure-6c wiring numbers are SKIPPED, ",
            "not estimated. Rebuild with build_dcv_percentile_connectivity_panel().")
    return(invisible(NULL))
  }
  txt <- readLines(pc_stats, warn = FALSE)
  corner <- grep("^Corners:", txt, value = TRUE)[1]
  syn_ln <- grep("^Synapses between scored intrinsic neurons", txt, value = TRUE)[1]
  if (is.na(corner) || is.na(syn_ln)) {
    warning("numbers.R: could not parse the percentile-wiring sidecar -- rows SKIPPED.")
    return(invisible(NULL))
  }
  # "<from> -> <to> <oe>x (q = ...)" x4, in the order the sidecar writes them.
  oe <- as.numeric(regmatches(corner, gregexpr("[0-9.]+(?=x)", corner, perl = TRUE))[[1]])
  # two decimals, as the panel prints them (Doc comment 2026-11-03: the legend read "2.1" beside a panel cell "2.10")
  oe <- sprintf("%.2f", oe)
  qs <- gsub("[()]", "", regmatches(corner, gregexpr("\\(q [^)]+\\)", corner))[[1]])
  if (length(oe) < 4 || length(qs) < 4) {
    warning("numbers.R: the percentile-wiring corner line did not yield four ratios and four ",
            "q values -- rows SKIPPED rather than partly filled.")
    return(invisible(NULL))
  }
  df <<- df |>
    add_row("dcv_pctile_wiring_synapses",
            format(as.numeric(gsub("[^0-9]", "", syn_ln)), big.mark = ","), "auto",
            "Number of BANC synapses whose presynaptic and postsynaptic neurons are both intrinsic neurons with a somatic DCV score, the total for the DCV-percentile wiring matrix.") |>
    add_row("dcv_pctile_wiring_top_oe", oe[1], "auto",
            "Observed over expected synapse count from BANC intrinsic neurons in the top 1% of somatic DCV density to neurons in the top 1%, with expectation from the source group's own neuropil footprint (two-sided Poisson test, Benjamini-Hochberg correction over 64 percentile-bracket cells).") |>
    add_row("dcv_pctile_wiring_bottom_oe", oe[2], "auto",
            "Observed over expected synapse count from BANC intrinsic neurons in the bottom 1% of somatic DCV density to neurons in the bottom 1%, with expectation from the source group's own neuropil footprint (two-sided Poisson test, Benjamini-Hochberg correction over 64 percentile-bracket cells).")
})


# --- Figure 3(c): neurons in the enrichment-decay table ----------------------
# n_neurons counts the neurons with detections and cable in that compartment (python/presynapse/arbour_enrichment_decay.py, merge).
.decay <- .rd_csv("data/derived/presynapse/arbour_enrichment_decay.csv", show_col_types = FALSE)
df <- add_row(df, "presyn_distance_cohort_neurons", format(.decay$n_neurons[.decay$comp == "axon"][1], big.mark = ","), "auto",
              "FAFB neurons with DCVs and cable in the axon, in the distance-from-presynapse analysis. Methods. data/derived/presynapse/arbour_enrichment_decay.csv.")


# --- Supplemental Data 1: the DCV-rich census -------------------------------
disc <- tryCatch(.rd_csv("data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv",
                                 show_col_types = FALSE), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
if (is.null(disc)) {
  warning("numbers.R: Supplemental Data 1 ABSENT -- rows SKIPPED. Run R/process/discovery_table.R.")
} else {
  df <- df |>
    add_row("discovery_types_total", sum(disc$tier != "known"), "auto", "Number of DCV-rich cell types in FAFB or BANC (each called by its own dataset's threshold) with no neuropeptide annotation in the curated literature map. Results: estimation; Supplemental Data 1.")
}

# --- Within-neuron DCV placement (Phase 7) -----------------------------------
extra <- tryCatch(.rd_csv("data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv", show_col_types = FALSE), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
# POOLED over DCVs (n_dcv-weighted), which is the quantity the panel prints and the
# manuscript quotes ("roughly half of all detected DCVs"). The per-neuron mean of
# frac_extra is a different denominator; the two agreed only by coincidence (52.29 vs
# 52.23) in the current cache and disagreed by 5 points in the run before it.
if (!is.null(extra)) df <- df |>
  add_row("cell_dcv_extrasynaptic_frac",
          sum(extra$frac_extra * extra$n_dcv, na.rm = TRUE) / sum(extra$n_dcv, na.rm = TRUE),
          "auto", "Fraction of all cell-DCVs >1um from the neuron's own presynapses (extrasynaptic), pooled over DCVs. [stale pointer to OLD figure 6e; today's figure 6 is the wiring page -- cite by ASSET].")


# --- SIFa volume transmission (Phase 8c) -------------------------------------
core <- tryCatch(.rd_csv("data/derived/sifa/sifa_core_targets.csv", show_col_types = FALSE), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
rel  <- tryCatch(.rd_csv("data/derived/sifa/sifa_dcv_release_sites_np.csv.gz", show_col_types = FALSE), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })   # NP-DCVs only (ASB 2026-11-07)
# sifa_dcv_total WAS hardcoded 200288 and was wrong by 3.3-fold (2026-09-23 review, FIX-3).
# `sifa_dcv_release_sites.csv.gz` -- the file panels_sifa.R:28 actually reads -- holds 661,611
# rows over the four DNc01/02 neurons (229,600 + 166,941 + 165,718 + 99,352). The 200,288 was a
# v1-detector-era count that survived the file's regeneration; meanwhile sifa_extrasynaptic_frac's
# own description in this file already said 661,611, so numbers.csv contradicted itself, and the
# 0.35% in the SAME sentence was computed on the LARGER number. It is `nrow()` of the file now,
# so it cannot go stale again.
if (!is.null(rel)) df <- df |>
  add_row("sifa_dcv_total", nrow(.rd_csv("data/derived/sifa/sifa_dcv_release_sites_np.csv.gz", show_col_types = FALSE)), "auto",
          "Number of DCVs detected in the FAFB SIFa neurons (DNc01 and DNc02), the source points of the release-reach analysis.")
if (is.null(rel)) warning("numbers.R: data/derived/sifa/sifa_dcv_release_sites_np.csv.gz ABSENT -- ",
                          "sifa_dcv_total and sifa_dcv_near_presynapse_frac SKIPPED rather than ",
                          "falling back to the retired 200288 literal.")


# --- KMD's numbers, accepted into the Doc 2026-08-21 -------------------------------------
# ASB: "KMD added some numbers to the gdoc, I have accepted his suggestions, those numbers
# need to be hard-coded into numbers.R". These are detector-side quantities we cannot compute
# from the exports we hold -- precision, recall and the raw detection total come from KMD's
# validation runs, not from anything in this repo -- so `hardcoded` is the right type and the
# Doc is the citation.
#
# TWO THINGS ABOUT THIS BATCH NEED A HUMAN DECISION, AND ARE FLAGGED RATHER THAN SMOOTHED OVER.
#
# (1) HIS TWO "SCORED" COUNTS DISAGREE WITH OURS, BECAUSE THEY COUNT DIFFERENT THINGS. KMD's
#     edit replaced the `var/fafb_soma_dcv_scored` and `var/banc_soma_dcv_scored` LINKS with
#     plain text 110,085 and 152,273. Ours compute 106,880 and 118,501. The gap is the project's
#     own documented exclusions: sensory and `flow == "afferent"` neurons are NA'd out in the
#     loaders because their somata are outside the volume, and BANC requires a non-empty
#     nucleus_id. 152,273 is close to the raw parquet row count, i.e. detector COVERAGE before
#     any of that. Both are honest numbers for different sentences.
#     They are added here under names that say which is which. The auto rows are NOT overwritten,
#     because `banc_neurons_total`'s own description does arithmetic against
#     `banc_soma_dcv_scored` ("the dataset-wide measured count is larger ... because N are not
#     yet typed") and that arithmetic only holds within one convention.
#     **ASB decides which the Results should quote.** If it is KMD's, the sentence needs to say
#     "attempted a detection on" rather than "yielded a detection for", because that is what the
#     larger number means.
#
# (2) PRECISION AND RECALL ARE IDENTICAL, WHICH IS ALMOST CERTAINLY A SLIP. The Doc now reads
#     "a precision of 76.7%/84.5% and a recall rate of 76.7%/84.5% in FAFB/BANC" -- the same two
#     figures twice. Precision and recall coinciding to three significant figures in BOTH
#     datasets is not credible; one pair was probably pasted over the other. Recorded as given,
#     with the anomaly named, so it is visible rather than laundered into the paper.
#
# BANC motor neurons by region, for the proctolin sentence's two placeholders.

# The mushroom-body arm's two quotable numbers, read from the files its own producer wrote.
# COMPUTED (2026-10-25), no longer parsed from the panel's sidecar: .mb_arm() evaluates the
# producer's pure mb_np_expression_data() (R/text/numbers_orphan_panels.R) and the rho is the
# panel's own Spearman over the drawn types. NA (with a warning) when an input is missing.

# The sparse human review, at the operating point the paper actually uses.
#
# THE RATE IS QUOTED AT THE DCV-RICH CUT, not at the top decile. Every binary call in the paper
# is made at that cut, and in this sample it sits at the 96th percentile of the score -- above
# the decile -- so the decile is both a different question and the more flattering answer
# (2.0% against 2.4%). The full curve is steep and belongs in the legend: the reviewer saw DCVs
# in 0 of 249 neurons below the 25th percentile, 4 of 250 in the 25-50th, 22 of 249 in the
# 50-75th, 71 of 151 in the 75-90th and 98 of 100 above the 90th.
#
# The join goes through manual_review_calls() (theme.R), which matches the reviewer's id against
# all three ids the sample carries. Joining on `root_783` alone drops 64 neurons whose mean score
# percentile is 58.3 against 49.5 for the rest -- a biased loss, silently.
#
# AND THE PERCENTILE IS RE-DERIVED, not read off the sample CSV (ASB, 2026-08-25). The column the
# sample carries is the one the sample was STRATIFIED on -- exactly 100 neurons per decile -- and
# it is a statement about the population as it stood when the draw was made. What figure 1(l)
# needs on its x-axis is where each neuron sits in the distribution the paper uses now, so
# manual_review_calls() recomputes it against the live fafb.meta$soma_dcv_density. It moves
# neurons by a median of 0.6 percentile points (max 1.1) and puts two of them across a bin edge,
# which is why the deciles above are no longer exactly 100 apiece. The SCORES themselves are
# unchanged -- bit-identical for all 991 neurons that still resolve -- so the rates below do not
# move; 8 neurons have been proofread out of the dataset and keep their as-drawn percentile.
# PARAMETERISED ON THE DATASET, 2026-09-23. There IS a BANC review now -- 914 somata scored by
# the same annotator, which is what figure 1(m)'s BANC facet is drawn from -- so the FAFB-only
# shape of this function had become the reason a false row survived (see banc_soma_dcv_fp_rate).
# One function called twice, not a copy (no parallel FAFB/BANC implementations).
.review_rates <- function(dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  d <- tryCatch(if (dataset == "banc") manual_review_calls_banc() else manual_review_calls(),
                error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(d) || !nrow(d)) {
    warning("numbers.R: the ", toupper(dataset), " manual review is unavailable -- its rows are ",
            "written as NA rather than guessed.", call. = FALSE)
    return(list(fp = NA_character_, fpr = NA_character_, miss = NA_character_, n = NA_integer_,
                n_at_cut = NA_integer_, k_fp = NA_integer_, fp_max_over = NA_real_))
  }
  hi_sc <- NULL
  th <- tryCatch({
    thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
    if (dataset == "banc") thr$banc_threshold else thr$threshold
  }, error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NA_real_", call. = FALSE); NA_real_ })
  if (!is.finite(th)) {
    warning("numbers.R: no DCV-rich threshold, so the review rate falls back to the top decile, ",
            "which is a DIFFERENT operating point.", call. = FALSE)
    hi <- d[d$dcv_score_percentile_100 >= 90, , drop = FALSE]
    lo <- d[d$dcv_score_percentile_100 < 90, , drop = FALSE]
  } else {
    # The LIVE soma DCV density, not the score frozen into the sample CSV. They are currently
    # bit-identical for all 991 neurons that still resolve (checked 2026-08-25), so this changes
    # no number today -- it is what stops the rate quietly describing an old scoring if the DCV
    # data is ever re-run. `manual_review_calls()` warns when the two diverge.
    # BANC: the LIVE NP-carved density (manual_review_calls_banc() re-derives it since 2026-10-23),
    # not the 2026-08-31 v1 all-kinds value frozen into the sample CSV -- that one sat against a
    # banc_threshold fitted on today's density, two vintages in one comparison.
    sc <- if (dataset == "banc") (if ("banc_soma_dcv_density_now" %in% names(d))
             ifelse(is.na(d$banc_soma_dcv_density_now), d$banc_soma_dcv_density,
                    d$banc_soma_dcv_density_now) else d$banc_soma_dcv_density)
          else if ("soma_dcv_density_now" %in% names(d))
      ifelse(is.na(d$soma_dcv_density_now), d$dcv_score, d$soma_dcv_density_now) else d$dcv_score
    if (is.null(sc) || all(is.na(sc)))
      warning("numbers.R: the ", toupper(dataset), " review carries no usable score column, so ",
              "its rates describe an empty cut.", call. = FALSE)
    # Since 2026-11-28 the cut is on soma NP-DCV density, so the reviewed neurons are scored on that
    # density, joined through the id their live density resolved through (as panels_manual_review.R does for the ROC).
    if (dataset == "banc") {
      key <- as.character(d$nucleus_id); ref_id <- as.character(banc.dcv$banc_id); ref_v <- banc.dcv[[BD]]
    } else {
      key <- as.character(if (".id_live" %in% names(d)) d$.id_live else d$root_783)
      ref_id <- as.character(fafb.meta$root_783); ref_v <- fafb.meta[[FD]]
    }
    sc_np <- ref_v[match(key, ref_id)]
    n_no_np <- sum(!is.finite(sc_np))
    if (n_no_np) warning(sprintf("numbers.R: %d of %d %s reviewed neurons have no soma NP-DCV density and leave the review rates.",
                                 n_no_np, nrow(d), toupper(dataset)), call. = FALSE)
    keep <- is.finite(sc_np); d <- d[keep, , drop = FALSE]; sc <- sc_np[keep]
    hi <- d[sc >= th, , drop = FALSE]
    lo <- d[sc < th, , drop = FALSE]
    # How far above the cut the reviewer's "No" calls sit (Doc comment on 8.1%, 2026-11-02):
    # if they hug the threshold, the false discoveries are marginal calls, not a darker-stained
    # dataset producing confident false positives.
    hi_sc <- sc[sc >= th]   # indexed exactly as hi, so the two stay row-aligned
  }
  # A rate of exactly 0 needs its sample size attached or it reads as a claim of perfection.
  # With no errors in n trials the one-sided 95% upper bound is 3/n (the rule of three), so
  # that is what is reported: "0% (< 4.3%, n = 70)" is the honest form of "0%".
  .rate <- function(x, hit) {
    if (!length(x)) return(NA_character_)
    k <- sum(x == hit)
    if (k == 0) sprintf("0%% (< %.1f%%, n = %d)", 100 * 3 / length(x), length(x))
    else sprintf("%.1f%%", 100 * k / length(x))
  }
  # fp is the share of ABOVE-cut neurons the reviewer called "No", i.e. 1 - precision (a false
  # discovery rate). fpr is the textbook false-positive rate: of the neurons the reviewer called
  # "No", the share that sit above the cut. ASB, 2026-10-24: quote them as two rows, not one.
  no <- c(hi$called, lo$called) == "No"
  list(fp   = .rate(hi$called, "No"),
       fpr  = if (any(no, na.rm = TRUE)) sprintf("%.1f%%", 100 * sum(hi$called == "No", na.rm = TRUE) /
                                                   sum(no, na.rm = TRUE)) else NA_character_,
       miss = .rate(lo$called, "Yes"),
       n = nrow(d), n_at_cut = nrow(hi),
       k_fp = sum(hi$called == "No", na.rm = TRUE),
       fp_max_over = if (!is.null(hi_sc) && any(hi$called == "No", na.rm = TRUE))
         max(hi_sc[hi$called == "No"], na.rm = TRUE) / th - 1 else NA_real_)
}
.REVIEW      <- .review_rates("fafb")
.REVIEW_BANC <- .review_rates("banc")

# BANC whole-cell DCV per-neuron table, read once for the rows beside banc_cell_dcv_precision below.
.bc <- tryCatch({
  t <- read_csv_robust("data/derived/supplemental_data/supplemental_data_np_banc.csv.gz", col_types = readr::cols(root_id = "c", .default = "d"))
  m <- match(t$root_id, as.character(banc.meta.all$root_id))
  transform(t, n_det = dcv_count, flow = banc.meta.all$flow[m], super_class = banc.meta.all$super_class[m])
}, error = function(e) { warning("numbers.R: BANC whole-cell per-neuron table unreadable (", conditionMessage(e), ") -- its rows are NA.", call. = FALSE); NULL })
.bc_ok <- !is.null(.bc)
.v <- function(x) if (.bc_ok) x else NA

# BANC v2 somatic detections by region, read once (ids cast to text INSIDE arrow: v2 ids are uint64).
.banc_v2_soma_by_region <- local({ memo <- NULL; function() {
  if (!is.null(memo)) return(memo)
  fp <- "data/banc/banc_888_soma_dcv_density_scores_v2.parquet"
  fa <- "data/banc/banc_888_annotations_cache.feather"
  if (!file.exists(fp) || !file.exists(fa)) stop("numbers.R: ", fp, " or ", fa, " absent -- BANC soma detections cannot be computed")
  d <- arrow::read_parquet(fp, col_select = c("banc_888_id", "dcv_3d_count"), as_data_frame = FALSE)
  d <- as.data.frame(dplyr::mutate(d, id = arrow::cast(banc_888_id, arrow::utf8())))
  a <- arrow::read_feather(fa, col_select = c("root_id", "region"), as_data_frame = FALSE)
  a <- as.data.frame(dplyr::mutate(a, id = arrow::cast(root_id, arrow::utf8())))
  a <- a[!duplicated(a$id), ]
  grp <- c(central_brain = "brain", optic_lobe = "brain", ventral_nerve_cord = "nerve_cord")[a$region[match(d$id, a$id)]]
  if (mean(is.na(grp)) > 0.01) warning("numbers.R: ", sum(is.na(grp)), " BANC v2 somata have no region", call. = FALSE)
  if (anyNA(d$dcv_3d_count)) warning("numbers.R: ", sum(is.na(d$dcv_3d_count)), " BANC v2 somata with NA dcv_3d_count left out", call. = FALSE)
  memo <<- tapply(d$dcv_3d_count, grp, sum, na.rm = TRUE)
  memo }})

# DCV DETECTOR COMPARISONS. Methods, "DCV ground truth and detection" (Doc suggestion 2026-11-20).
# Three tests, each read from a tracked table. Two scoring rules, never mixed in one sentence:
#   (1) KMD's CV rule (a GT DCV is detected when >= 25% of its voxels are predicted; object counts summed over cutouts):
#       cross-dataset transfer and the reverse (Hydra) test.
#   (2) one-to-one 3D IoU >= 0.5 inside the cell mask, 64 px border excluded: the VesiclePy comparison.
.dcmp_pct <- function(x) paste0(trimws(formatC(signif(100 * x, 2), format = "fg", digits = 2)), "%")
.dcmp_one <- function(d, what) { if (nrow(d) != 1) stop("numbers.R detector comparison: expected one row for ", what, ", got ", nrow(d)); d }

# (a) Cross-dataset transfer: each connectome's production soma model on all 46 painted soma cutouts of the other, threshold 0.8.
.xd <- read.csv("data/derived/cross_dataset_eval/pooled_cross_dataset.csv", stringsAsFactors = FALSE)
.xd <- .xd[abs(.xd$threshold - 0.8) < 1e-9 & grepl("^cross", .xd$comparison), ]
.xd_fb <- .dcmp_one(.xd[.xd$model == "FAFB" & .xd$ground_truth == "BANC", ], "FAFB model on BANC")
.xd_bf <- .dcmp_one(.xd[.xd$model == "BANC" & .xd$ground_truth == "FAFB", ], "BANC model on FAFB")
stopifnot(.xd_fb$n_cutouts == 46, .xd_bf$n_cutouts == 46)
df <- df |>
  add_row("xdata_fafb_model_on_banc_object_recall", .dcmp_pct(.xd_fb$object_recall), "auto",
          "Object recall (detected ground-truth DCVs as a percentage of all ground-truth DCVs) of the soma DCV detector trained on FAFB, applied to BANC on all 46 hand-painted soma ground-truth cutouts from the other connectome (none used in training), detector threshold 0.8, counts pooled over cutouts, with a ground-truth DCV counted as detected when at least 25% of its voxels are predicted. Methods (DCV ground truth and detection).") |>
  add_row("xdata_fafb_model_on_banc_object_precision", .dcmp_pct(.xd_fb$object_precision), "auto",
          "Object precision (predicted DCVs that match a ground-truth DCV as a percentage of all predicted DCVs) of the soma DCV detector trained on FAFB, applied to BANC on all 46 hand-painted soma ground-truth cutouts from the other connectome (none used in training), detector threshold 0.8, counts pooled over cutouts, with a ground-truth DCV counted as detected when at least 25% of its voxels are predicted. Methods (DCV ground truth and detection).") |>
  add_row("xdata_banc_model_on_fafb_object_recall", .dcmp_pct(.xd_bf$object_recall), "auto",
          "Object recall (detected ground-truth DCVs as a percentage of all ground-truth DCVs) of the soma DCV detector trained on BANC, applied to FAFB on all 46 hand-painted soma ground-truth cutouts from the other connectome (none used in training), detector threshold 0.8, counts pooled over cutouts, with a ground-truth DCV counted as detected when at least 25% of its voxels are predicted. Methods (DCV ground truth and detection).") |>
  add_row("xdata_banc_model_on_fafb_object_precision", .dcmp_pct(.xd_bf$object_precision), "auto",
          "Object precision (predicted DCVs that match a ground-truth DCV as a percentage of all predicted DCVs) of the soma DCV detector trained on BANC, applied to FAFB on all 46 hand-painted soma ground-truth cutouts from the other connectome (none used in training), detector threshold 0.8, counts pooled over cutouts, with a ground-truth DCV counted as detected when at least 25% of its voxels are predicted. Methods (DCV ground truth and detection).")
# The in-dataset comparison in the same sentence cites the existing rows fafb/banc_soma_dcv_cv_precision/recall
# (same scorer, same 0.8 threshold; equal to the "in-dataset 5-fold CV (KMD)" rows of pooled_cross_dataset.csv).

# (b) VesiclePy comparison on the painted soma cutouts (46 per dataset, each scored by the fold model blind to it).
# Arms: ours = our soma CV fold models at 0.8; zs = VesiclePy released weights, dense-core classifier filter, default
# watershed; ft = VesiclePy fine-tuned per fold, objects from our instancing of its foreground channel, threshold tuned
# on training-fold voxel F1 (vesiclepy_ft_kmdinst_tunedvox).
.vpy_cols <- c("dataset", "report_arm", "n_gt", "iou_precision", "iou_recall")
.vpy <- unique(rbind(read.csv("data/derived/vesiclepy_cmp/ft_pooled_metrics.csv", stringsAsFactors = FALSE)[, .vpy_cols],
                     read.csv("data/derived/vesiclepy_cmp/kmdinst_controls_pooled_metrics.csv", stringsAsFactors = FALSE)[, .vpy_cols],
                     read.csv("data/derived/vesiclepy_cmp/scratch_kmdinst_controls_pooled_metrics.csv", stringsAsFactors = FALSE)[, .vpy_cols]))
.vpy_get <- function(ds, arm, col) .dcmp_one(.vpy[.vpy$dataset == ds & .vpy$report_arm == arm, ], paste(ds, arm))[[col]]
.vpy_desc <- paste("pooled over 46 held-out hand-painted soma cutouts and scored inside the cell mask with a 64 px border excluded, a ground-truth",
                   "DCV counting as found when one predicted object overlaps it with 3D IoU of at least 0.5 (one-to-one matching).",
                   "Methods (DCV ground truth and detection).")
.vpy_arms <- c(ours = "ours", ft = "vesiclepy_ft_kmdinst_tunedvox", zs = "vesiclepy_dc_default", scratch = "vesiclepy_scratch_kmdinst_tunedvox")
.vpy_arm_text <- c(ours = "our soma DCV detector (cross-validation fold models, threshold 0.8)",
                   ft = "VesiclePy fine-tuned per cross-validation fold, with objects from our instancing step and a threshold tuned on the training folds",
                   zs = "VesiclePy with its released weights, dense-core classifier filter and default watershed",
                   scratch = "VesiclePy trained from scratch on our painted soma cutouts (random initialization, 24,000 iterations), with objects from our instancing step")
for (.vpy_ds in c("fafb", "banc")) {
  .vpy_DS <- toupper(.vpy_ds)
  .n_ours <- .vpy_get(.vpy_ds, "ours", "n_gt")
  stopifnot(all(.vpy$n_gt[.vpy$dataset == .vpy_ds] == .n_ours))
  for (.vpy_a in names(.vpy_arms)) {
    df <- add_row(df, paste0("vesiclepy_", .vpy_ds, "_", .vpy_a, "_vesicle_recall"), .dcmp_pct(.vpy_get(.vpy_ds, .vpy_arms[[.vpy_a]], "iou_recall")), "auto",
                  paste0("Per-vesicle recall (percentage of ground-truth DCVs found) on ", .vpy_DS, " of ", .vpy_arm_text[[.vpy_a]], ", ", .vpy_desc))
  }
}

# (c) Reverse test: our production FAFB and BANC soma models (dcvdetect 0.1.0) on VesiclePy's labelled Hydra volume 7-13
# (30 x 8 x 8 nm), scored inside the neuron mask against all labelled large vesicles (re-instanced), KMD's CV rule.
.rv <- read.csv("data/derived/vesiclepy_cmp/reverse_transfer_volume_7-13.csv", stringsAsFactors = FALSE)
stopifnot(length(unique(.rv$n_gt)) == 1)

df <- df |>
  # FIVE-FOLD CROSS-VALIDATED INSTANCE SCORES of the v2 soma detectors (ASB 2026-11-02, Doc comments "should be
  # dynamic number" on 72/84/83/88%). Read from KMD's committed table, htem/dcv-segmentation
  # eval/results/cv_{fafb,banc}/pooled_instance.csv, row threshold = 0.8 (the production threshold, Methods):
  # micro_p / micro_r pool the counts over the five folds, which is what the Methods' 83.4/87.6 and 72.2/83.6 are.
  (\(d) {
    cvf <- function(ds, col) {
      f <- file.path(dcv_path("dcv_segmentation", default = "../dcv-segmentation"), "eval", "results",
                     paste0("cv_", ds), "pooled_instance.csv")
      if (!file.exists(f)) { warning("numbers.R: ", f, " absent -- soma CV rows NA", call. = FALSE); return(NA) }
      x <- read.csv(f); v <- x[[col]][abs(x$threshold - 0.8) < 1e-9]
      if (length(v) != 1) { warning("numbers.R: no threshold-0.8 row in ", f, call. = FALSE); return(NA) }
      sprintf("%.1f%%", 100 * v)
    }
    for (ds in c("fafb", "banc")) for (m in c(precision = "micro_p", recall = "micro_r")) {
      nm <- names(which(c(precision = "micro_p", recall = "micro_r") == m))
      d <- add_row(d, sprintf("%s_soma_dcv_cv_%s", ds, nm), cvf(ds, m), "auto",
        sprintf(paste("Instance %s of the %s somatic DCV detector at probability threshold 0.8, from 5-fold cross-validation on the",
                      "%s soma ground-truth cutouts, pooled over folds. Results: detector paragraph; Methods: cross-validation."),
                nm, toupper(ds), toupper(ds)))
    }
    d })() |>
  # SOMA vs WHOLE-CELL (synapse-rich) VALIDATION PRECISION, voxel-wise at the production threshold 0.8 (ASB Doc
  # bracket 2026-11-02, "we should evidence this statement" on somatic detections suffering fewer clear-vesicle false
  # positives). KMD's *FINAL_{soma,syn}_val_summary.json. BANC's syn split is ONE cutout -- say so beside it.
  (\(d) {
    for (ds in c("fafb", "banc")) for (dom in c("soma", "syn")) {
      f <- file.path(dcv_path("dcv_segmentation", default = "../dcv-segmentation"), "eval", "results",
                     sprintf("%sFINAL_%s_val_summary.json", ds, dom))
      v <- if (file.exists(f)) tryCatch(jsonlite::fromJSON(f)$voxel[["0.8"]]$precision, error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NA", call. = FALSE); NA }) else NA
      if (is.null(v) || is.na(v)) warning("numbers.R: no threshold-0.8 voxel precision in ", f, call. = FALSE)
      d <- add_row(d, sprintf("%s_%s_val_voxel_precision", ds, dom), if (is.null(v) || is.na(v)) NA else sprintf("%.0f%%", 100 * v),
        "auto", sprintf(paste("Voxel precision at threshold 0.8 of the %s detector on its held-out %s validation cutouts",
                              "(htem/dcv-segmentation eval/results/%sFINAL_%s_val_summary.json; %s). Results (soma vs synapse)."),
                        toupper(ds), if (dom == "soma") "soma" else "whole-cell (synapse-rich)", ds, dom,
                        if (ds == "banc" && dom == "syn") "ONE cutout" else "several cutouts"))
    }
    d })() |>
  # WHOLE-CELL (synapse-rich) INSTANCE PRECISION AND RECALL at threshold 0.8 (2026-11-04, number-links sweep): the
  # Results' "outside the soma ... BANC achieved a precision of 73% and recall 81% and the FAFB model a precision of 83%
  # and recall of 74%" were plain text. Whole-cell has NO test split (eval/README.md), so these are its VALIDATION
  # cutouts; BANC's is ONE cutout.
  (\(d) {
    for (ds in c("fafb", "banc")) for (m in c("precision", "recall")) {
      f <- file.path(dcv_path("dcv_segmentation", default = "../dcv-segmentation"), "eval", "results",
                     sprintf("%sFINAL_syn_val_summary.json", ds))
      v <- if (file.exists(f)) tryCatch(jsonlite::fromJSON(f)$instance[["0.8"]][[m]], error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NA", call. = FALSE); NA }) else NA
      if (is.null(v) || is.na(v)) warning("numbers.R: no threshold-0.8 instance ", m, " in ", f, call. = FALSE)
      d <- add_row(d, sprintf("%s_syn_val_instance_%s", ds, m), if (is.null(v) || is.na(v)) NA else sprintf("%.0f%%", 100 * v),
        "auto", sprintf(paste("Instance %s at probability threshold 0.8 of the %s DCV detector on its whole-cell (synapse-rich)",
                              "validation cutouts, which have no separate test split. Results: detector paragraph."), m, toupper(ds)))
    }
    # the size of that validation set: cutouts and ground-truth DCVs at threshold 0.8
    for (ds in c("fafb", "banc")) {
      f <- file.path(dcv_path("dcv_segmentation", default = "../dcv-segmentation"), "eval", "results",
                     sprintf("%sFINAL_syn_val_summary.json", ds))
      j <- if (file.exists(f)) tryCatch(jsonlite::fromJSON(f), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- validation-set rows NA", call. = FALSE); NULL }) else NULL
      if (is.null(j)) warning("numbers.R: ", f, " unreadable -- ", ds, "_syn_val_cutouts and ", ds, "_syn_val_gt_dcvs NA", call. = FALSE)
      nz <- if (is.null(j) || is.null(j$n_zarrs)) NA else j$n_zarrs
      ng <- if (is.null(j) || is.null(j$instance[["0.8"]]$n_gt)) NA else j$instance[["0.8"]]$n_gt
      d <- add_row(d, sprintf("%s_syn_val_cutouts", ds), if (is.na(nz)) NA else nz, "auto",
        sprintf("Number of %s whole-cell (synapse-rich) EM validation cutouts used to measure the whole-cell DCV detector's instance precision and recall. Methods.", toupper(ds)))
      d <- add_row(d, sprintf("%s_syn_val_gt_dcvs", ds), if (is.na(ng)) NA else format(ng, big.mark = ","), "auto",
        sprintf("Number of ground-truth DCVs annotated in the %s whole-cell (synapse-rich) validation cutouts. Methods.", toupper(ds)))
    }
    d })() |>
  # BANC WHOLE-CELL DCV (KMD, 2026-10-21; O2 REQUEST_banc_cell_dcv B1, the afferent-inclusive
  # rewrite). Per-neuron table from O2, one row per root with >= 1 detection; read here so the
  # counts follow the file rather than a sentence. ALL KINDS: do not quote these beside an NP-only
  # number. The NP-only rows are banc_cell_dcv_np_* below (ASB's 2026-10-22 ruling).
  add_row("banc_cell_dcv_detections", .v(sum(.bc$n_det)), "auto",
          paste("BANC whole-cell DCV detections, all kinds, one per 3D detection (is_rep) in",
                "banc_888_cell_dcv_v2: data/derived/supplemental_data/supplemental_data_np_banc.csv.gz. Results /. Methods.")) |>
  (\(d) add_row(d, "dcv_total_detections_millions", .dcv_total_m(d), "auto",
          "Total whole-cell DCV detections in FAFB and BANC combined, all DCV kinds, one per vesicle, in millions. Summary."))() |>
  # THE SPARSE HUMAN REVIEW, which the Doc has carried as "XXX%" since it was written. A reviewer
  # was shown one image per neuron for 1,000 FAFB neurons sampled across the whole range of the
  # somatic DCV score and answered one question: does this soma contain dense core vesicles? The
  # false-positive rate is quoted AT AN OPERATING POINT, because a rate over the uniform sample
  # would be a statement about the sampling rather than about the detector: among neurons in the
  # top decile of the score, the fraction the reviewer said had none. The DCV-rich threshold
  # itself gives 2.9% (1 of 35 sampled neurons above it), which is the same answer on a smaller
  # n. THERE IS NO BANC REVIEW, so `banc_soma_dcv_fp_rate` is deliberately absent and the Doc
  # sentence has to say the review is FAFB-only rather than print a second XXX.
  # THE BANC HALF OF THE FALSE-POSITIVE SENTENCE. There is no BANC human review, so this row
  # exists to make the Doc's second `var/banc_soma_dcv_fp_rate` link say THAT rather than render
  # red as an unsupplied number -- red means "nobody has given us this yet", and the truth here
  # is different: nobody is going to, because the review was FAFB-only.
  # THE PREMISE OF THIS ROW EXPIRED, 2026-09-23. It read "no equivalent review" and its comment
  # said "nobody is going to [review BANC], because the review was FAFB-only". The annotator has
  # since scored 914 BANC somata (DCV_assessment_SC_banc.csv), which is what figure S1(d)'s BANC
  # facet is drawn from -- so the sentence this row existed to make truthful had become the
  # false one. It is computed now, on banc_threshold from the same RDS the FAFB arm uses.
  # NB BANC WAS RE-SCORED (v2, 2026-10-21), so the review's score is now the LIVE NP-carved
  # density re-read by manual_review_calls_banc() (2026-10-23), not the value frozen into the
  # sample CSV; the as-drawn value is the fallback only for a nucleus that no longer resolves.
  # SPLIT 2026-10-24 (ASB): this was one row, banc_soma_dcv_fp_rate, described as a false-positive
  # rate while computing 1 - precision. The Doc's var/banc_soma_dcv_fp_rate link must be repointed
  # to whichever of the two its sentence means; until then it renders red, which is the intent.
  add_row("banc_soma_dcv_fdr", .REVIEW_BANC$fp, "auto",
          "Percentage of reviewed BANC neurons with somatic DCV density above the DCV-rich threshold in which the human reviewer saw no DCVs (false discovery rate of the per-neuron call). Results.") |>
  add_row("banc_soma_dcv_miss_rate", .REVIEW_BANC$miss, "auto",
          "Percentage of reviewed BANC neurons with somatic DCV density below the DCV-rich threshold in which the human reviewer saw DCVs. Results.") |>
  add_row("banc_soma_dcv_reviewed", .REVIEW_BANC$n, "auto",
          "Number of BANC neurons in the sparse human review with a somatic DCV score and a Yes/No DCV call, sampled to match the FAFB review by cell type and side.") |>
  add_row("banc_soma_dcv_reviewed_at_cut", .REVIEW_BANC$n_at_cut, "auto",
          "Number of reviewed BANC neurons whose somatic DCV density is above the DCV-rich threshold.") |>
  # The 8.1% (Doc comment, Alexander/Meet, 2026-11-02): it is k of n_at_cut, every such neuron
  # sits just over the cut, and it does not differ from FAFB's rate (two-sided Fisher test).
  add_row("banc_soma_dcv_fdr_k", .REVIEW_BANC$k_fp, "auto",
          "Number of reviewed BANC neurons with somatic DCV density above the DCV-rich threshold in which the human reviewer saw no DCVs. Results.") |>
  add_row("review_fdr_fafb_vs_banc_p",
          tryCatch({
            .k <- c(.REVIEW$k_fp, .REVIEW_BANC$k_fp); .n <- c(.REVIEW$n_at_cut, .REVIEW_BANC$n_at_cut)
            sprintf("%.2f", fisher.test(cbind(.k, .n - .k))$p.value)
          }, error = function(e) { warning("numbers.R: review Fisher test failed: ",
                                           conditionMessage(e), call. = FALSE); NA_character_ }),
          "auto",
          paste("Two-sided Fisher exact P that the BANC false-discovery rate among reviewed",
                "somata above the cut (banc_soma_dcv_fdr) differs from FAFB's",
                "(fafb_soma_dcv_fp_rate). Results.")) |>
  add_row("fafb_soma_dcv_fp_rate", .REVIEW$fp, "auto",
          "Percentage of reviewed FAFB neurons with somatic DCV density above the DCV-rich threshold in which the human reviewer saw no DCVs (a per-neuron rate, not a per-detection rate). Results.") |>
  # ---- The efferents that synapse back into the CNS -----------------------
  # Handed to this session by the O2 session, which owns the rest of figure 5, and NAMED to
  # its spec: two rows, not the four I first offered. The >= 10 / >= 50 / >= 100 bands stay
  # in the panel's `_stats.txt` because they are a threshold sweep supporting the headline
  # rather than sentences the prose will quote, and a numbers.csv row with no consumer is
  # the failure mode a sweep in this repo already measured at 332 of 421 rows. Both values
  # are PARSED from that sidecar, so the page and the rows cannot drift, and both
  # descriptions carry the UNIT word: these are neurons, not cell types.
  add_row("efferent_cns_output_n_banc", {
    p <- "figures/figure_4/links/soma_dcv_efferent_cns_output_banc_stats.txt"
    if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
    else sub("^Efferent neurons total: ([0-9,]+).*$", "\\1",
             grep("^Efferent neurons total:", readLines(p, warn = FALSE), value = TRUE)[1])
  }, "auto", "Number of BANC efferent neurons (motor and visceral/circulatory, with ascending visceral/circulatory counted as visceral/circulatory) scored for synaptic output inside the CNS.") |>
  add_row("efferent_cns_output_frac_banc", {
    p <- "figures/figure_4/links/soma_dcv_efferent_cns_output_banc_stats.txt"
    if (!file.exists(p)) NA_character_
    else sub("^.*\\(([0-9.]+)%\\).*$", "\\1%",
             grep("^With >= 1 CNS output", readLines(p, warn = FALSE), value = TRUE)[1])
  }, "auto", paste(
    "Of efferent_cns_output_n_banc NEURONS, the share making at least one CNS connection of",
    sprintf("at least five synapses: %s. THE HEADLINE the body quotes; the point is that", local({
      # Read from the sidecar, not typed: the description said "205 of 1,031" while the
      # sidecar read 211 (stale description, fixed 2026-10-19).
      p <- "figures/figure_4/links/soma_dcv_efferent_cns_output_banc_stats.txt"
      L <- if (file.exists(p)) readLines(p, warn = FALSE) else character(0)
      k <- sub("^.*: ([0-9,]+) \\(.*$", "\\1", grep("^With >= 1 CNS output", L, value = TRUE)[1])
      tot <- sub("^Efferent neurons total: ([0-9,]+).*$", "\\1", grep("^Efferent neurons total", L, value = TRUE)[1])
      if (is.na(k) || is.na(tot)) { warning("numbers.R: efferent CNS-output counts not in ", p); "see sidecar" }
      else paste(k, "of", tot) })),
    "it is a minority and that the median efferent makes none. PSI, the peripherally",
    "synapsing interneuron, is recovered by name in the top band, which is the biological",
    "check that the population is real.")) |>
  # ---- the sample-size-matched null behind the brain/cord agreement claim --------------
  # THE PANEL THAT DRAWS THIS IS BEING CUT ("S18(e) efferent_nmatched_null --
  # CUT confirmed"), and the Results prose quotes the interval. Until 2026-09-23 the value
  # existed ONLY as an annotation drawn inside that panel -- no sidecar, so nothing could
  # check it (the "numbers that exist only as pixels" class). Wiring
  # `.en_write_cross_neck_stats`'s unused `nulltxt` slot put it in the sidecar; this row is
  # what makes it survive the panel's removal, which is the whole point of registering it now
  # rather than after the cut.
  # COMPUTED HERE, NOT PARSED (2026-10-25). The value is three fields of the summary json the
  # producer draws (EN_SUM in panels_efferent_neuroendocrine.R, written by
  # python/influence/efferent_influence_summary_from_table.py), so it is read from there rather than grepped
  # out of soma_dcv_efferent_brain_vs_cord_banc_stats.txt -- a panel on no page, kept built only
  # for this row. EN_SUM is taken from the producer file (sourced into its own environment;
  # constants and functions only, nothing is built), because EN_SRC and EN_SUM are ONE choice
  # there and repointing one has already put two panels on different datasets.
  add_row("efferent_nmatched_null_banc", local({
    pe <- new.env(); sys.source("R/figures/panels_efferent_neuroendocrine.R", envir = pe)
    if (!file.exists(pe$EN_SUM)) {
      warning("numbers.R: ", pe$EN_SUM, " ABSENT -- efferent_nmatched_null_banc SKIPPED.", call. = FALSE)
      NA_character_
    } else {
      sm <- jsonlite::fromJSON(pe$EN_SUM)
      v  <- c(sm$motor_nmatched_mean, sm$motor_nmatched_lo, sm$motor_nmatched_hi)
      if (length(v) != 3 || any(!is.finite(v)) || any(abs(v) > 1)) {
        warning("numbers.R: ", pe$EN_SUM, " carries no motor_nmatched_{mean,lo,hi} triple of ",
                "correlations -- efferent_nmatched_null_banc SKIPPED.", call. = FALSE)
        NA_character_
      } else sprintf("%+.3f (%+.3f to %+.3f)", v[1], v[2], v[3])
    }
  }), "auto", paste(
    "Motor neurons resampled to the endocrine class's n (202 against 783), 2,000 draws:",
    "the mean brain-vs-cord Spearman rho and its 2.5-97.5% range, against endocrine's +0.694.",
    "THE CONTROL, not the headline -- it exists because a correlation of MEANS is more stable",
    "in a larger sample, so the raw contrast is confounded by n in the direction that flatters",
    "the claim.",
    "DO NOT QUOTE THIS, OR THE +0.69/+0.06 PAIR IT CONTROLS FOR, WITHOUT THE CAVEAT (2026-09-28).",
    "Both are the K = 3, g = 0.5 TRUNCATED influence series. On the full-graph calculator ASB",
    "ruled the paper onto, the same statistic gives +0.974 endocrine against",
    "+0.951 motor -- a difference of 0.023, and the separation dies. It is not a scaling",
    "artefact: a full-graph solve reaches everywhere, so every class mean profile ends up",
    "dominated by the same global reachability term. The SURVIVING statistic is the rank gap on",
    "the agreement test, which ranks sensory sub-classes WITHIN a class first: median 2.0",
    "neuroendocrine against 4.0 motor, signed-rank P = 3.19e-06. Prefer that. (Those numbers are",
    "on SEED-NORMALISED adjusted influence -- BANC-project's influence_norm_log.",
    "The medians are UNCHANGED by that correction and P strengthens from 4.71e-05, because the",
    "same per-sub-class offset is subtracted from the brain and the cord side. The 3.0 / 4.0 /",
    "P = 0.00121 these replace were on the raw score with log1p applied downstream, and the 3.0",
    "median was already stale against the 2.0 the builder prints.)")) |>
  # ---- efferent identity: the split, and the re-labelling count (figure 5b, 5c) ---------
  # THE NUMBER ASB'S REWRITE ASKS FOR. It says "XXX neurons labeled as 'motor' in previous
  # connectome projects (MANC, maleCNS), may need to be re-labelled". These rows are that XXX and
  # the evidence for it, parsed from the panels' own sidecars rather than recomputed here.
  #
  # THE CUT IS NOT THE PAPER'S DCV-RICH THRESHOLD, and prose quoting these must not say it is
  # (ASB, 2026-09-28: "We do not need to use the paper's DCV-rich threshold for the
  # 'identification' part"). It is fitted by Youden's J on the light-microscopy-known types alone
  # and applied unchanged to the unknowns, which is what makes the count out-of-sample.
  add_row("efferent_relabel_candidate_types",
    local({ p <- "figures/figure_4/links/soma_dcv_efferent_unknown_split_banc_stats.txt"
      if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
      else {
        ln <- grep("^  of the .* are types BANC STILL CALLS MOTOR", readLines(p, warn = FALSE), value = TRUE)[1]
        if (is.na(ln)) { warning("numbers.R: ", p, " has no line matching ", "^  of the .* are types BANC STILL CALLS MOTOR",
                                 " -- the sidecar format drifted; row SKIPPED."); NA_character_ }
        else {
          n <- regmatches(ln, gregexpr("[0-9]+[.]?[0-9]*(e-?[0-9]+)?", ln))[[1]]
          if (length(n) < 2) { warning("numbers.R: ", p, " parsed ", length(n),
                                    " number(s), wanted 2; row SKIPPED."); NA_character_ }
          else n[2]
        }
      } }),
    "auto", "Number of BANC efferent cell types with a motor-neuron (MN) name in MANC or maleCNS, no light-microscopy evidence of identity, still classed as motor in BANC, and median somatic DCV density above an endocrine cut fitted by Youden's J on light-microscopy-known motor and visceral/circulatory efferent types.") |>
  # THE TWO COUNTS THE SAME SENTENCE QUOTES, added 2026-10-02 so all three can be var/ links.
  # The Doc reads "Of the 82 cell types whose MANC name begins MN ... 14 sit above the fitted cut
  # and 6 of those are types BANC still calls motor." The 6 was already linkable; the 82
  # and the 14 were plain text beside it, which is the half-linked state that lets one number in a
  # sentence drift away from the other two. All three come off the SAME sidecar line pair, so they
  # cannot disagree with each other.
  add_row("efferent_mn_named_types",
    .eat_side_num("figures/figure_4/links/soma_dcv_efferent_unknown_split_banc_stats.txt",
                  "^  MANC MN[*]-named: ", 1L),
    "auto", "Number of BANC efferent cell types with a MANC motor-neuron (MN) name in any of their neurons and no independent light-microscopy evidence of identity.") |>
  add_row("efferent_mn_above_cut_types",
    .eat_side_num("figures/figure_4/links/soma_dcv_efferent_unknown_split_banc_stats.txt",
                  "^  MANC MN[*]-named: ", 3L),
    "auto", "Number of BANC efferent cell types with a MANC motor-neuron (MN) name and no light-microscopy evidence whose median somatic DCV density is above the endocrine cut fitted by Youden's J on light-microscopy-known motor and visceral/circulatory efferent types.") |>
  # KNOWN motor types above the same fitted cut, added 2026-10-12 (ASB: CMU, the uterine motor
  # neuron of Cury & Axel 2023, is a known motor neuron and sits above the cut). The prose needs it
  # to say "above the cut" is not "endocrine". The pattern takes the FITTED-cut line, whose "(N%)"
  # is followed by " and"; the paper-threshold line above it reads "(N%) are above it".
  add_row("efferent_known_motor_above_cut_types",
    .eat_side_num("figures/figure_4/links/soma_dcv_efferent_known_split_banc_stats.txt",
                  "^  [0-9]+ of [0-9]+ known motor types \\([0-9]+%\\) and ", 1L),
    "auto", "Number of light-microscopy-known BANC motor efferent cell types whose median somatic DCV density is above the endocrine cut fitted by Youden's J on the light-microscopy-known motor and visceral/circulatory efferent types.") |>
  # ---- the agreement test: the statistic that SURVIVES the full-graph estimator ---------
  # THESE ROWS EXIST BECAUSE THE PAPER QUOTES THE WRONG STATISTIC. The Doc's figure-5 Results
  # sentence quotes "Spearman rho +0.69 against +0.06" as the headline brain-vs-cord contrast.
  # That pair is the K = 3, g = 0.5 TRUNCATED influence series: on the full-graph calculator ASB
  # ruled the paper onto the same statistic is +0.974 against +0.951 and the
  # separation dies -- which figure 5's own legend (d) already discloses. So the pair has NO live
  # producer and cannot be made an `auto` var/ link at all; linking it would mean hardcoding a
  # number the analysis has abandoned. The rank gap is the statistic that survives, and these three
  # rows make it linkable; the +0.69/+0.06 pair cannot be linked.
  add_row("efferent_agreement_gap_endocrine",
    # the sidecar prints "4.0"; the S17(d) legend says "4" (a half-integer median stays as it is)
    sub("[.]0$", "", .eat_side_num("figures/figure_4/links/soma_dcv_efferent_agreement_test_banc_stats.txt",
                                   "^  median rank gap endocrine ", 1L)),
    "auto", "For BANC neuroendocrine efferent classes, the median over sensory sub-classes of the gap between a sub-class's influence rank onto the class's brain members and onto its nerve-cord members (seed-normalized adjusted influence, silencing other sensory channels); small values mean brain and nerve-cord members are driven alike.") |>
  add_row("efferent_agreement_gap_motor",
    # the sidecar prints "4.0"; the S17(d) legend says "4" (a half-integer median stays as it is)
    sub("[.]0$", "", .eat_side_num("figures/figure_4/links/soma_dcv_efferent_agreement_test_banc_stats.txt",
                                   "^  median rank gap endocrine ", 2L)),
    "auto", "For BANC motor efferent classes, the median over sensory sub-classes of the gap between a sub-class's influence rank onto the class's brain members and onto its nerve-cord members (seed-normalized adjusted influence, silencing other sensory channels).") |>
  add_row("efferent_agreement_gap_p",
    .eat_side_num("figures/figure_4/links/soma_dcv_efferent_agreement_test_banc_stats.txt",
                  "^  Wilcoxon signed-rank P = ", 1L),
    "auto", "Wilcoxon signed-rank P comparing the brain versus nerve-cord influence rank gap of BANC neuroendocrine and motor efferent classes, paired by sensory sub-class (seed-normalized adjusted influence).") |>
  add_row("efferent_known_split_auc",
    local({ p <- "figures/figure_4/links/soma_dcv_efferent_known_split_banc_stats.txt"
      if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
      else {
        ln <- grep("^AUC = ", readLines(p, warn = FALSE), value = TRUE)[1]
        if (is.na(ln)) { warning("numbers.R: ", p, " has no line matching ", "^AUC = ",
                                 " -- the sidecar format drifted; row SKIPPED."); NA_character_ }
        else {
          n <- regmatches(ln, gregexpr("[0-9]+[.]?[0-9]*(e-?[0-9]+)?", ln))[[1]]
          if (length(n) < 1) { warning("numbers.R: ", p, " parsed ", length(n),
                                    " number(s), wanted 1; row SKIPPED."); NA_character_ }
          else n[1]
        }
      } }),
    "auto", "Area under the ROC curve separating light-microscopy-known motor from light-microscopy-known visceral/circulatory BANC efferent cell types by median somatic DCV density.") |>
  add_row("efferent_known_split_fold",
    local({ p <- "figures/figure_4/links/soma_dcv_efferent_known_split_banc_stats.txt"
      if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
      else {
        ln <- grep("^fold difference of medians", readLines(p, warn = FALSE), value = TRUE)[1]
        if (is.na(ln)) { warning("numbers.R: ", p, " has no line matching ", "^fold difference of medians",
                                 " -- the sidecar format drifted; row SKIPPED."); NA_character_ }
        else {
          n <- regmatches(ln, gregexpr("[0-9]+[.]?[0-9]*(e-?[0-9]+)?", ln))[[1]]
          if (length(n) < 1) { warning("numbers.R: ", p, " parsed ", length(n),
                                    " number(s), wanted 1; row SKIPPED."); NA_character_ }
          else n[1]
        }
      } }),
    "auto", paste(
    "Fold difference between the median somatic DCV density of known visceral/circulatory",
    sprintf("efferent cell types and known motor ones (%s). The CELL", local({
      # Medians read from the sidecar's cell-type lines; the description used to type
      # 0.00601 while the sidecar read 0.00609 (fixed 2026-10-19).
      p <- "figures/figure_4/links/soma_dcv_efferent_known_split_banc_stats.txt"
      L <- if (file.exists(p)) readLines(p, warn = FALSE) else character(0)
      md <- function(rx) sub("^.*median ([0-9.e-]+).*$", "\\1", grep(rx, L, value = TRUE)[1])
      v <- md("^known visceral/circulatory: +[0-9]+ cell types"); m <- md("^known motor: +[0-9]+ cell types")
      if (is.na(v) || is.na(m)) { warning("numbers.R: efferent known-split medians not in ", p); "see sidecar" }
      else paste(v, "against", m) })),
    "TYPE is the unit, at the median of its scored neurons.")) |>
  # ---- the sensor -> intrinsic -> effector motif (Results) -----------------------------
  # PARSED from the producer's summary. The BACKGROUND row exists because the headline does not
  # stand without it: 13.7% reads as a finding until it is set beside the 22.6% it has to beat.
  add_row("sie_paths_banc",
    local({ p <- "data/derived/influence/sensor_intrinsic_effector_summary.csv"
    if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
    else as.character(read_csv_robust(p)$paths_type_level[1]) }),
    "auto", paste(
    "Sensor -> intrinsic -> effector paths in BANC, counted as distinct CELL-TYPE triples at",
    ">= 5 synapses. A type triple, not a neuron triple: the neuron-level count is 297,335 and is",
    "dominated by the size of a few sensory populations, and the DCV-rich call this is scored",
    "against is itself a type-level call. Results.")) |>
  add_row("sie_paths_dcv_rich_frac_banc",
    paste0(local({ p <- "data/derived/influence/sensor_intrinsic_effector_summary.csv"
    if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
    else as.character(read_csv_robust(p)$pct_through_dcv_rich[1]) }), "%"),
    "auto", paste(
    "Of the sie_paths_banc triples whose intrinsic node has a DCV call, the",
    "share passing through a DCV-RICH one. DO NOT QUOTE THIS ALONE -- the background is",
    "sie_paths_background_frac_banc at 22.6%, so the enrichment is 0.60x and DCV-rich types are",
    "if anything UNDER-represented in this motif. The manuscript's three named examples are real",
    "and are examples, not an enrichment. Results.")) |>
  add_row("sie_paths_background_frac_banc",
    paste0(local({ p <- "data/derived/influence/sensor_intrinsic_effector_summary.csv"
    if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
    else as.character(read_csv_robust(p)$background_pct_dcv_rich[1]) }), "%"),
    "auto", paste(
    "The DCV-rich share of ALL BANC intrinsic cell types carrying a DCV call -- the background",
    "sie_paths_dcv_rich_frac_banc has to beat and does not. Quote the two together or neither.",
    "Results.")) |>
  add_row("sie_paths_enrichment_banc",
    local({ p <- "data/derived/influence/sensor_intrinsic_effector_summary.csv"
    if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
    else as.character(read_csv_robust(p)$enrichment[1]) }),
    "auto", paste(
    "sie_paths_dcv_rich_frac_banc over sie_paths_background_frac_banc. Below 1, so the motif is",
    "DEPLETED of DCV-rich intrinsic types relative to their share of typed intrinsic neurons.",
    "Results.")) |>
  # ---- peptide / cognate-receptor co-detection (Results, gene expression) --------------
  add_row("autocrine_pairs_above_chance_ds", local({
    p <- "data/derived/single_cell/allen_autocrine_pairs.csv"
    if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
    else as.character(sum(read_csv_robust(p)$p_hypergeom_enriched_ds < 0.05, na.rm = TRUE))
  }), "auto", paste(
    # COUNTS READ FROM THE TABLE (2026-10-12): this said "(49)" and "30 of 49" as literals, and both
    # went stale the day the pair table gained Ilp7/Lgr4, Eh/CG10738 and ITP/Gyc76C.
    local({ p <- "data/derived/single_cell/allen_autocrine_pairs.csv"
      d <- if (file.exists(p)) read_csv_robust(p) else NULL
      n <- if (is.null(d)) NA else nrow(d); r <- if (is.null(d)) NA else sum(d$p_hypergeom_enriched < 0.05, na.rm = TRUE)
      sprintf(paste("Of the %s peptide / de-orphaned-receptor pairs, how many co-occur",
        "in the same adult central-brain neuron MORE than chance at P < 0.05 after depth matching.",
        "THE ARM MATTERS AND THE SENTENCE MUST NAME IT: raw, %s of %s exceed chance, so 'most pairs"), n, r, n) }),
    "co-occur no more often than chance' is TRUE depth-matched and FALSE raw. Detection of two",
    "genes co-varies with library size, so depth-matched is the defensible arm -- but a reader",
    "cannot tell which one a bare number came from. Results: gene expression.")) |>
  # ---- The endocrine-candidate corner, figure 5(c) and (d) ---------------------
  # COMPUTED HERE, NOT PARSED (2026-10-25, ASB: "calculations for dynamic numbers of the gdoc
  # should be consolidated as far as possible into numbers.R"). These five rows grepped the
  # panel's soma_dcv_endocrine_candidates_banc_stats.txt until then, which kept two panels on no
  # page built only as a source. The corner is a DECILE OF THE PANEL'S OWN RETAINED SET, so it is
  # still not RE-DEFINED here: R/text/numbers_endocrine_candidates.R sources the panel file and
  # uses its ECAND_* constants and .ecand_* readers, so moving ECAND_LABEL_DECILE or ECAND_MIN_N
  # there moves these rows with it. Each row re-sources the helper (cheap: one 1.7 MB CSV), because
  # a `<- function` cannot sit between two add_row() steps of this pipe.
  add_row("endocrine_candidates_corner_brain_banc",
    local({ source("R/text/numbers_endocrine_candidates.R", local = TRUE); e <- .nr_ecand()
      if (is.null(e)) NA_character_ else format(e$brain$corner, big.mark = ",") }),
    "auto", paste(
    "BANC BRAIN cell types in figure 4(c) candidate corner -- DCV-rich AND in the lowest decile",
    "of output partners -- of the 5,898 types drawn. A TYPE count. THE CORNER IS NOT THE CANDIDATE",
    "SET: where that boundary goes is still open and the decile is a drawing choice, so quote this",
    "as the region the known cells occupy, never as \"we identify N candidates\".")) |>
  add_row("endocrine_candidates_corner_cord_banc",
    local({ source("R/text/numbers_endocrine_candidates.R", local = TRUE); e <- .nr_ecand()
      if (is.null(e)) NA_character_ else format(e$cord$corner, big.mark = ",") }),
    "auto", paste(
    "The same for the NERVE CORD, of the 3,079 types drawn. The two deciles are NOT the same",
    "absolute partner count -- 36 in the brain, 46 in the cord, each relative to its own ganglion",
    "-- so the two corners are not the same place and these counts are not comparable as",
    "thresholds.")) |>
  add_row("endocrine_known_in_corner_brain_banc",
    local({ source("R/text/numbers_endocrine_candidates.R", local = TRUE); e <- .nr_ecand()
      # known_n == 0 means banc.meta.all was absent (.ecand_known warned): no row, not "0 of 0".
      if (is.null(e) || e$brain$known_n == 0) NA_character_
      else sprintf("%d of %d", e$brain$known_in, e$brain$known_n) }),
    "auto", paste(
    "Known neurosecretory BRAIN cell types falling in the candidate corner, over all such types",
    "(Fisher one-sided P = 7e-13). THE CONTROL THAT MAKES THE PANEL A FINDING rather than a",
    "picture: nothing puts these cells there.")) |>
  add_row("endocrine_known_in_corner_cord_banc",
    local({ source("R/text/numbers_endocrine_candidates.R", local = TRUE); e <- .nr_ecand()
      if (is.null(e) || e$cord$known_n == 0) NA_character_
      else sprintf("%d of %d", e$cord$known_in, e$cord$known_n) }),
    "auto", paste(
    "The same for the NERVE CORD (Fisher one-sided P = 7e-20). NOT ALL OF THEM: the five that",
    "fall outside are EA06B010, EAXXX079, EFFabg46, EN00B026 and ENXXX286, named in the legend.",
    "Quote it exactly as stated -- a rule given as exhaustive is refuted by one reader finding",
    "one exception.")) |>
  add_row("endocrine_corner_conditioned_odds_cord_banc",
    local({ source("R/text/numbers_endocrine_candidates.R", local = TRUE); e <- .nr_ecand()
      # "%.3g", the precision the sidecar printed and this row quoted.
      if (is.null(e) || is.na(e$cord$odds_rich)) NA_character_ else sprintf("%.3g", e$cord$odds_rich) }),
    "auto", paste(
    "Odds ratio for a DCV-RICH nerve-cord cell type being known neurosecretory if it is ALSO in",
    "the lowest output decile (17 of 18; P = 1e-10). THIS IS THE ANSWER TO THE CIRCULARITY",
    "OBJECTION and the number to quote when it is raised: the DCV axis uses a threshold FITTED by",
    "type-concordance on peptidergic types, so that half could be built in, but the output axis is",
    "the unthresholded edgelist partner count and the fit never sees it. Conditioning on DCV-rich",
    "holds the circular half constant and the output axis still predicts the label on its own. The",
    "brain arm is 9 of 9 so its odds are infinite; there is deliberately no row for it.")) |>
  # ---- Numbers the Doc was quoting as PLAIN TEXT -------------------------------
  # Audited 2026-09-21 against the live Doc: 49 var/ links resolved, and these four
  # statistics were typed into the body with no variable behind them at all. Each is
  # PARSED from the sidecar its panel writes, never typed, so the body and the panel
  # cannot drift the way "about 9%" already had against umap_density_knn_tightening's
  # 8.8%.
  # THE SIDECAR'S WORDING CHANGED UNDER THIS PARSE, 2026-09-23, and it wrote NA in silence.
  # The line used to read "Sampled: 1,000 neurons"; when figure 1(l,m) gained the BANC facet the
  # producer began writing "FAFB sample: 1,000 targeted, 999 carry a score and a call ...". The
  # `grep()` then returned NA, `sub()` on NA returns NA, the file EXISTED so the absence guard
  # never fired, and the row went from 1,000 to NA with nothing to say so. That is the
  # warn-loudly rule broken at the level of a parse rather than a fallback, so the miss now
  # WARNS and names both the file and the pattern.
  add_row("fafb_soma_dcv_reviewed_n", {
    p <- "figures/figure_1/links/soma_dcv_manual_review_fafb_stats.txt"
    if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
    else {
      ln <- grep("^FAFB sample:", readLines(p, warn = FALSE), value = TRUE)[1]
      if (is.na(ln)) {
        warning("numbers.R: ", p, " has no '^FAFB sample:' line -- the producer's wording has ",
                "moved again and fafb_soma_dcv_reviewed_n is SKIPPED rather than written NA.")
        NA_character_
      } else sub("^FAFB sample:\\s*([0-9,]+) targeted.*$", "\\1", ln)
    }
  }, "auto", paste(
    "Somata drawn for the independent sparse human review, sampled across the whole",
    "somatic DCV score range. The n with BOTH a score and a Yes/No call is smaller (999);",
    "quote that one only when the denominator matters. Results.")) |>
  # cell_dcv_cluster_share_fold RETIRED 2026-11-01: figure 3(f) is ranked by excess over each neuron's null
  # which crosses zero, so a max/min fold no longer exists. See f3f_excess_* below.
  # ---- The two folds the body quotes beside cell_dcv_partner_contrast_types ------------
  # The sentence reads "a median 1.4-fold ... reaching 5.3-fold at the extreme" and neither had a
  # row, so neither could be checked. Both are PARSED from the panel's own sidecar. The median is
  # computed from the sidecar's FULL 104-row ranking rather than read from its header, because the
  # header's nearest-looking line is "Largest population: Sm15 ... 1.40-fold" -- a different
  # quantity that happens to coincide with the median (the true median is 1.401). Reading that
  # line would have been right by accident and wrong the next time the cohort moved.
  add_row("partner_contrast_median_fold", {
    p <- "figures/figure_3/links/cell_dcv_partner_contrasts_fafb_stats.txt"
    if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
    else {
      ln <- grep("^\\s*\\S+\\s+[0-9]+\\s+[0-9]+\\s+[0-9.]+\\s+\\S+\\s*$",
                 readLines(p, warn = FALSE), value = TRUE)
      v <- suppressWarnings(as.numeric(sub("^\\s*\\S+\\s+[0-9]+\\s+[0-9]+\\s+([0-9.]+).*$", "\\1", ln)))
      v <- v[!is.na(v)]
      # THE HEADER LINE IS THE SOURCE SINCE THE D3 REBUILD (2026-10-15): 23 qualifying types, too few
      # for the >= 50-row ranking guard, so the producer now writes the median itself.
      hd <- grep("^Median fold across the [0-9]+ qualifying types:", readLines(p, warn = FALSE), value = TRUE)
      if (length(hd)) sprintf("%.1f-fold", as.numeric(sub("^.*: ([0-9.]+)-fold.*$", "\\1", hd[1])))
      else if (length(v) < 10) { warning("numbers.R: ", p, " -- no median header and only ", length(v),
                                         " ranking rows; row SKIPPED."); NA_character_ }
      else sprintf("%.1f-fold", stats::median(v))
    }
  }, "auto", paste(
    "MEDIAN p10-p90 spread of median DCV load across a presynaptic cell type's own partner types,",
    "over the cell_dcv_partner_contrast_types types that qualify. NOT a max/min span: the sidecar",
    "says in terms that a top-versus-bottom range is an extreme order statistic and would be",
    "selected upward by the number of partners tested, so do not describe it in the text as the",
    "partners a type loads 'most and least'.")) |>
  add_row("partner_contrast_max_fold", {
    p <- "figures/figure_3/links/cell_dcv_partner_contrasts_fafb_stats.txt"
    if (!file.exists(p)) NA_character_
    else {
      v <- sub("^Largest fold: \\S+ at ([0-9.]+)-fold.*$", "\\1",
               grep("^Largest fold:", readLines(p, warn = FALSE), value = TRUE)[1])
      n <- suppressWarnings(as.numeric(v))
      if (is.na(n)) { warning("numbers.R: ", p, " -- could not read the largest fold from: ", v)
                      NA_character_ } else sprintf("%.1f-fold", n)
    }
  }, "auto", paste(
    "The LARGEST p10-p90 partner spread among those cell types -- EL, over 12 partner types (sidecar rebuilt 2026-10-15). The",
    "extreme of the distribution whose median is partner_contrast_median_fold.")) |>
  add_row("cell_dcv_partner_contrast_types", {
    p <- "figures/figure_3/links/cell_dcv_partner_contrasts_fafb_stats.txt"
    if (!file.exists(p)) { warning("numbers.R: ", p, " ABSENT -- row SKIPPED."); NA_character_ }
    else sub("^\\s*([0-9,]+) cell types qualify.*$", "\\1",
             grep("cell types qualify", readLines(p, warn = FALSE), value = TRUE)[1])
  }, "auto", "Number of FAFB presynaptic cell types with at least 5 DCV-rich neurons whose whole-cell DCV targeting differs across postsynaptic partner types at Benjamini-Hochberg q < 0.05.") |>
  # ---- figure 3(k): the demand-scaling panel -----------------------------------------
  # REPLACES FIVE route-distance rows, retired 2026-10-04 with the panel they described
  # (route_distance_{neurons,detections,cable_null_excess,volume_null_excess,soma_node_excess}_fafb).
  # That panel asked WHERE the off-synapse pool sits relative to the soma-to-presynapse routes, and
  # position cannot separate transit from storage: both predict the same arrangement, and the test
  # had 0.226 of headroom between a volume-matched null already on-route 77.4% of the time and
  # saturation. One of the five was `hardcoded` -- a literal +0.015 that no committed file could
  # reproduce -- and retiring the claim is what finally removes it rather than blessing it.
  #
  # ONLY TWO ROWS REPLACE THEM, because only two are quoted in the body. A row with no consumer is
  # the failure mode this repo has already measured at 332 of 421. The hemisphere pair and the
  # within-cell-type sign test are in the panel's sidecar and in the legend, not here.
  # SPLIT INTO FOUR ROWS, 2026-10-06. `demand_scaling_neurons_fafb` and `demand_scaling_rho_fafb`
  # are RETIRED rather than redefined, and that is deliberate: the panel now reports one rho per
  # COMPARTMENT, and the axon and the dendrite disagree in SIGN (-0.307 against +0.157), so a row
  # still called "demand_scaling_rho_fafb" would have to mean one of them silently. Its old value
  # was a whole-neuron -0.288 carried entirely by the axon. Quietly repointing the name would have
  # changed what a number in the manuscript MEANS while leaving its link intact -- the worst case,
  # because nothing would look wrong. The two `var/` links in the Doc go RED until the Results
  # sentence is replaced with the four below, and red is the correct display for a number nobody
  # has supplied yet, not a fault.
  add_row("demand_scaling_neurons_axon_fafb", .k_arm_stat("axon", "n"), "auto", "Number of FAFB neurons with a whole-cell DCV score and at least 1 presynapse and 1 off-presynapse DCV detection on axonal cable, the axon arm of the demand-scaling analysis.") |>
  add_row("demand_scaling_neurons_dend_fafb", .k_arm_stat("dendrite", "n"), "auto", "Number of FAFB neurons with a whole-cell DCV score and at least 1 presynapse and 1 off-presynapse DCV detection on dendritic cable, the dendrite arm of the demand-scaling analysis.") |>
  add_row("demand_scaling_rho_axon_fafb", .k_arm_stat("axon", "rho"), "auto", "Partial Spearman rho, across FAFB neurons, between the number of off-presynapse whole-cell DCV detections and the number of presynapses on axonal cable, with log10 axonal cable length partialled out of both.") |>
  add_row("demand_scaling_rho_dend_fafb", .k_arm_stat("dendrite", "rho"), "auto", "Partial Spearman rho, across FAFB neurons, between the number of off-presynapse whole-cell DCV detections and the number of presynapses on dendritic cable, with log10 dendritic cable length partialled out of both.") |>
  # THE ALL-DCV CONTROL, re-homed (2026-10-07). The pre-split panel's legend
  # carried "on ALL DCVs the partial rho is -0.023 (P = 0.28)"; it was cut from the legend and
  # never reached the Results, and the split made that number obsolete anyway. Recomputed here,
  # per arm, by the panel's own method (Spearman on residuals of log10 count and log10 n_pre, each
  # on log10 cable) with the off-presynapse count replaced by ALL DCVs (n_ext + n_syn).
  add_row("demand_scaling_alldcv_rho_axon_fafb", local({
      tp <- tryCatch(.rd_csv("data/derived/presynapse/fafb_783_transit_excess_by_compartment.csv",
                             show_col_types = FALSE), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
      if (is.null(tp)) { warning("numbers.R: transit table ABSENT -- demand_scaling_alldcv_rho_axon_fafb is NA, not guessed.", call. = FALSE); NA_character_ } else {
        cnt <- tp$n_ext_ax + tp$n_syn_ax; pre <- tp$n_pre_ax; cab <- tp$cable_um_ax
        ok <- is.finite(cnt) & cnt > 0 & is.finite(pre) & pre > 0 & is.finite(cab) & cab > 0
        ry <- stats::residuals(stats::lm(log10(cnt[ok]) ~ log10(cab[ok])))
        rx <- stats::residuals(stats::lm(log10(pre[ok]) ~ log10(cab[ok])))
        sprintf("%+.2f", suppressWarnings(stats::cor(rx, ry, method = "spearman")))
      } }), "auto", paste(
    "Control for demand_scaling_rho_axon_fafb: the same partial Spearman in the AXON with ALL",
    "DCVs in place of the off-presynapse pool. It is POSITIVE (+0.13 on 2026-10-07, n = 4,031)",
    "where the off-presynapse pool is negative (-0.31): total DCV load rises with release-site",
    "density, as it must when most DCVs sit at presynapses, so the negative scaling is a property",
    "of the OFF-SYNAPSE pool and not of DCVs in general. Quote beside the -0.31, never instead.",
    "Asset cell_dcv_demand_scaling_fafb.")) |>
  # SOURCE (2026-11-19): literature count ('Mao & Davis 2009 et al.'); the reference
  # list for 360 was never assembled.
  add_row("aminergic_literature_neurons", 360, "hardcoded", "Approximate number of non-sensory aminergic neurons in the FAFB central brain supported by published reports, used in the neurotransmitter comparison. Results: neurotransmitter paragraph.") |>
  # ITS SHARE OF THE NEURONS IT IS COUNTED AMONG (2026-10-15). The census is "non-sensory ...
  # in the central brain", so the denominator is FAFB's non-sensory neurons with region ==
  # "central_brain" (optic lobe and neck connective out). Measured that day: 360 / 32,941 =
  # 1.1%. The Results had typed "~0.2%", which matches no scope-matched denominator (all
  # 120,780 non-sensory FAFB neurons, optic lobe included, gives 0.30%).
  add_row("aminergic_literature_neurons_frac", local({
      if (!exists("fafb.meta") || !all(c("region", "super_class") %in% names(fafb.meta))) {
        warning("numbers.R: fafb.meta lacks region/super_class -- aminergic_literature_neurons_frac is NA, not guessed.", call. = FALSE)
        NA_character_
      } else {
        n_cb <- sum(fafb.meta$region %in% "central_brain" & !grepl("^sensory", fafb.meta$super_class))
        sprintf("%.1f%%", 100 * 360 / n_cb)
      } }), "auto", "Number of literature-supported non-sensory aminergic neurons as a percentage of FAFB non-sensory central-brain neurons. Results: neurotransmitter paragraph.") |>
  # THE ONLY AUC IN THE PAPER MEASURED AGAINST REAL NEGATIVES (ASB).
  # Every other separation statistic here scores the protein-evidence types against cell types
  # with NO published evidence -- unlabelled, not negative -- so its "false positives" are
  # undefined. The human review is the exception: a reviewer said Yes or No to 990 FAFB somata
  # sampled across the whole score range. Quote THESE when the paper needs a classifier number.
  add_row("review_auc_neuron", {
    if (!exists("build_manual_review_roc")) source("R/figures/panels_manual_review.R")
    rd <- review_roc_data()
    round(.auc_rank(rd$neuron$soma_dcv_density_now, rd$neuron$called == "Yes"), 3)
  }, "auto", "Area under the ROC curve of somatic DCV density against the human reviewer's Yes/No DCV call, per neuron, over reviewed FAFB neurons.") |>
  add_row("review_auc_celltype", {
    if (!exists("build_manual_review_roc")) source("R/figures/panels_manual_review.R")
    rd <- review_roc_data()
    round(.auc_rank(rd$type$med, rd$type$pos), 3)
  }, "auto", "Area under the ROC curve of cell-type median somatic DCV density against cell-type reviewer calls (positive when at least half of reviewed neurons were called Yes, ties included), over FAFB cell types with at least 2 reviewed neurons.") |>
  add_row("fafb_soma_dcv_miss_rate", .REVIEW$miss, "auto",
          "Percentage of reviewed FAFB neurons with somatic DCV density below the DCV-rich threshold in which the human reviewer saw DCVs. Results.") |>
  add_row("fafb_soma_dcv_reviewed", .REVIEW$n, "auto",
          "Number of FAFB neurons in the sparse human review with a somatic DCV score and a Yes/No DCV call.") |>
  add_row("fafb_soma_dcv_fp_k", .REVIEW$k_fp, "auto",
          "Number of reviewed FAFB neurons with somatic DCV density above the DCV-rich threshold in which the human reviewer saw no DCVs. Results.") |>
  add_row("fafb_soma_dcv_reviewed_at_cut", .REVIEW$n_at_cut, "auto",
          "Number of reviewed FAFB neurons whose somatic DCV density is above the DCV-rich threshold.") |>
  add_row("fafb_soma_dcv_detections", {
    # COMPUTED from the canonical parquet, replacing a hardcoded 20,801,807 whose vintage nobody
    # could name (ASB, 2026-08-30: "the large fold difference suggests ... the old FAFB detection
    # was used for that number"). He was right that the numbers mixed vintages: BANC's two Doc
    # values sum to 61,808,382, within 24 of the CURRENT parquet's 3D total (61,808,406), so BANC
    # is current 3D counts -- while the FAFB figure matched neither the current 2D (32.1M) nor 3D
    # (23.5M) sum. 3D is the vesicle count (2D counts one row per z-slice and overstates by
    # ~1.2-1.4x, per the loader); both connectomes now quote 3D from the same-generation files.
    fp <- "data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet"
    if (!file.exists(fp)) stop("numbers.R: ", fp, " absent -- fafb_soma_dcv_detections cannot be computed")
    x <- arrow::read_parquet(fp, col_select = "dcv_3d_count")$dcv_3d_count
    # 48 v2 somata carry no dcv_3d_count; a bare sum() returned NA and the row went out as NA.
    if (anyNA(x)) warning("numbers.R: fafb_soma_dcv_detections -- ", sum(is.na(x)),
                          " somata with NA dcv_3d_count in ", fp, " left out of the total", call. = FALSE)
    sum(x, na.rm = TRUE)
  }, "auto",
          paste("Total somatic DCV detections across all FAFB cell bodies (KMD),",
                "as the sum of `dcv_3d_count` in",
                "data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet. NAME THE FILE WHEN YOU",
                "QUOTE THIS, because a SECOND number for the same quantity is drawn on the",
                "figure-1 maps: 21,139,909, the row count of",
                "data/fafb/fafb_783_soma_dcv_detection.feather, which is what those panels",
                "actually plot. The two do NOT reconcile and the difference is not 2D-vs-3D --",
                "measured 2026-08-31 over the 103,720 neurons both files share, the per-neuron",
                "counts are equal for 0.3% of neurons against dcv_3d_count and 0.5% against",
                "dcv_2d_count, and a further 6,372 aggregate rows (4,557,351 detections) carry",
                "a nucleus_id that maps to no root in our meta. They are two different exports.",
                "Neither is wrong for what it counts; quoting them as one number is.",
                "Resolving it is KMD's pipeline, not this file.",
                "v2 since 2026-10-21 (47,148,770; the v1 file gave 23,515,574). BANC counterparts:",
                "banc_brain_soma_dcv_detections, banc_vnc_soma_dcv_detections. Results.")) |>
  add_row("fafb_soma_dcv_attempted", .soma_attempted[["fafb"]], "auto",
          "Number of FAFB cells the somatic DCV detector was run on, before any exclusion (detector coverage). Results.") |>
  add_row("fafb_soma_dcv_excluded_unannotated", .soma_excluded[["fafb_unannotated"]], "auto",
          "Number of FAFB neurons scored by the soma DCV detector that have no row in the FAFB neuron annotation table, and so are left out of the scored set. Methods: DCV detection.") |>
  add_row("fafb_soma_dcv_excluded_no_soma", .soma_excluded[["fafb_afferent_ascending"]], "auto",
          "Number of annotated FAFB neurons scored by the soma DCV detector that are afferent or ascending (soma outside the brain volume), and so are left out of the scored set. Methods: DCV detection.") |>
  add_row("fafb_soma_dcv_excluded_zero_or_missing", .soma_excluded[["fafb_other"]], "auto",
          "Number of annotated FAFB neurons scored by the soma DCV detector, not afferent or ascending, whose somatic DCV density is zero or missing, and so are left out of the scored set. Methods: DCV detection.") |>
  add_row("banc_soma_dcv_excluded_no_soma", .soma_excluded[["banc_afferent"]], "auto",
          "Number of screened BANC neurons scored by the soma DCV detector that are afferent (soma outside the volume), and so are left out of the scored set. Methods: DCV detection.") |>
  add_row("banc_soma_dcv_excluded_zero_or_missing", .soma_excluded[["banc_other"]], "auto",
          "Number of screened BANC neurons scored by the soma DCV detector, not afferent, whose somatic DCV density is zero or missing, and so are left out of the scored set. Methods: DCV detection.") |>
  add_row("banc_soma_dcv_excluded_nonneuronal", .soma_excluded[["banc_nonneuronal"]], "auto",
          "Number of BANC nuclei scored by the soma DCV detector whose super class is glia, trachea or not a neuron, and so are left out of the scored set. Methods: DCV detection.") |>
  add_row("banc_soma_dcv_excluded_unscreened", .soma_excluded[["banc_unscreened"]], "auto",
          "Number of BANC nuclei scored by the soma DCV detector that have no super class and fail the neuron screen (a predicted transmitter and at least 1 synapse, input or output), and so are left out of the scored set. Methods: DCV detection.") |>
  # SOURCE (2026-11-19): literature: Nassel and Zandawala 2019; Taghert and Veenstra 2003.
  add_row("np_active_peptides_min", 80, "hardcoded",
          "Lower bound, from the literature, on the number of biologically active neuropeptides produced from Drosophila neuropeptide precursor genes. Introduction.") |>
  # soma_dcv_heldout_prf ('near 80%', hardcoded) RETIRED 2026-11-19 (dcv-laptop2): the Doc now cites the
  # cross-validated soma precision/recall rows directly, and no var/ link used this one.
  add_row("np_genes_curated_panel", nrow(utils::read.csv("data/reference/np_gene_panel.csv")), "auto",
          "Number of neuropeptide precursor genes in the gene panel used by the manuscript's peptidergic rule for single-cell data. Results: peptidergic definition.") |>
  add_row("creba_adult_brain_frac", {
    f <- .rd_csv("data/single_cell/np_celltype_expr_fold.csv", show_col_types = FALSE)
    v <- f$frac_pos_atlas[f$arm == "CX" & f$gene == "CrebA"][1]
    if (!is.finite(v)) stop("numbers.R: CrebA whole-atlas fraction missing from the fold table")
    sprintf("%.1f%%", 100 * v)
  }, "auto", paste("Fraction of the 288,018 Allen adult central-brain neurons with >= 1 CrebA read",
                   "(raw detection).")) |>
  # SOURCE (2026-11-19): measured 2026-08-29 on the deployed exports. AUTO CANDIDATE:
  # data/derived/dcv_calls/detection_units_loglog_summary.json loglog.median_ratio = 6.997 (python/dcv_appearance/detection_units_cross_dataset.py; same file as
  # matched_soma_dcv_n).
  add_row("matched_soma_dcv_ratio", "7.0", "hardcoded",
          paste("Median BANC/FAFB soma-DCV density ratio over those matched neurons: a SCALE",
                "offset between the two detectors, same order as S1's volume calibration (~7.7x).",
                "Spearman is invariant to it. Measured on the DEPLOYED exports (the parquet/CSV",
                "this paper uses); KMD's dcv-segmentation unified pipeline gives ~4.6x on its",
                "own outputs -- a different pipeline, not a contradiction.")) |>
  add_row("banc_soma_dcv_attempted", .soma_attempted[["banc"]], "auto",
          "Number of BANC cells the somatic DCV detector was run on, before any exclusion (detector coverage). Results.")

# --- ASB's `hyperlink` comments on the Doc (2026-08-20) ------------------------------------
# Nine numbers ASB flagged in the manuscript as plain text that ought to be `var/` links. Each
# is parsed from the sidecar of the panel it belongs to, or recomputed from the loader, so the
# prose follows the figure rather than remembering it. Where a number CANNOT be computed from
# what we hold it is entered as `manual` and named as owed, not estimated.
local({
  # Pull the number that FOLLOWS a labelled phrase, e.g. after("... Cramer's V = 0.27 ...",
  # "Cramer's V = "). Positional indexing into a prose line is what put the chi-square 63.34
  # into `dcv_group_nt_v` on the first run of this block: the two HANDLE lines carry different
  # counts of incidental digits ("1a", "X2", "nt_x_dcv_family.R"), so the same index means
  # different things on each. Anchoring to the label cannot drift that way.

  # COMPUTED FROM THE POOLED COUNTS (2026-10-25), no longer parsed from the
  # cell_dcv_extrasynaptic_ecdf_fafb sidecar. cell_dcv_extrasynaptic_axon_frac / _dend_frac are
  # PER-DCV fractions over the pooled compartment-assigned DCVs; the producer
  # (panels_dcv_extrasynaptic_clusters.R; build_extrasynaptic_pool() rewrites the table alone)
  # writes the per-compartment DCV and extrasynaptic counts to this table.
  es_csv <- "data/derived/presynapse/cell_dcv_extrasynaptic_pooled.csv"
  es_tab <- if (!file.exists(es_csv)) {
    warning("numbers.R: ", es_csv, " ABSENT -- the extrasynaptic axon/dendrite rows are SKIPPED. ",
            "Run build_extrasynaptic_pool() (R/figures/panels_dcv_extrasynaptic_clusters.R).",
            call. = FALSE); NULL
  } else suppressMessages(.rd_csv(es_csv, show_col_types = FALSE))
  es_frac <- function(k) {
    r <- if (is.null(es_tab)) NULL else es_tab[es_tab$compartment == k, , drop = FALSE]
    if (is.null(r) || nrow(r) != 1 || r$n_dcv == 0) {
      if (!is.null(es_tab)) warning("numbers.R: no '", k, "' row in ", es_csv, " -- row SKIPPED.",
                                    call. = FALSE)
      return(NA_real_)
    }
    round(r$n_extra / r$n_dcv, 4)
  }
  # FIGURE 3(i)'s THREE NUMBERS ARE COMPUTED, NOT PARSED (2026-10-25). They were read out of
  # cell_dcv_load_structure_fafb_stats.txt, a panel replaced on the page by
  # cell_dcv_partner_load_fafb and kept built only for these rows. The panel itself only takes
  # medians of the table python/presynapse/dcv_load_structure_test.py writes, so the same medians are taken
  # here from that table (R/figures/panels_load_structure.R (removed in 9763618cf8)'s `s` and `w`, re-implemented; that
  # producer retired with its panel on 2026-10-25, so this is now the only implementation). Rounded to the 4 dp the sidecar printed.
  ls_csv <- "data/derived/presynapse/fafb_783_load_structure_ratios.csv"
  ls_tab <- if (!file.exists(ls_csv)) {
    warning("numbers.R: ", ls_csv, " ABSENT -- the dcv_load_excess_* rows are SKIPPED. Run ",
            "python/presynapse/dcv_load_structure_test.py.", call. = FALSE); NULL
  } else {
    x <- suppressMessages(.rd_csv(ls_csv, col_types = readr::cols(pre = readr::col_character(),
                                                                 .default = readr::col_guess())))
    need <- c("compartment", "partner_type|axon", "partner_type|dendrite")
    if (!"excess" %in% names(x) || !all(need %in% x$label)) {
      warning("numbers.R: ", ls_csv, " has no `excess` column or lacks the within-compartment ",
              "partner arms -- it predates the position-conditioned test; dcv_load_excess_* SKIPPED.",
              call. = FALSE); NULL
    } else x[is.finite(x$excess), , drop = FALSE]
  }
  ls_med <- function(lab) if (is.null(ls_tab)) NA_real_ else
    round(stats::median(ls_tab$excess[ls_tab$label == lab]), 4)
  # neurons yielding ALL THREE drawn arms (the panel's paired-comparison cohort, `w`)
  ls_n_paired <- if (is.null(ls_tab)) NA_real_ else {
    ids <- lapply(c("compartment", "partner_type|axon", "partner_type|dendrite"),
                  function(l) unique(ls_tab$pre[ls_tab$label == l]))
    length(Reduce(intersect, ids))
  }
  # The vesicle-profile-family bridge statistics are COMPUTED (2026-10-25) by .dcv_group_bridge()
  # (R/text/numbers_orphan_panels.R) from nt_x_dcv_family_banc.csv, not parsed from the
  # soma_dcv_family_peptide_lists_banc sidecar. NULL (warned) when an input is missing.
  grp <- .dcv_group_bridge()
  gv  <- function(k) if (is.null(grp)) NA_real_ else grp[[k]]

  rows <- list(
    # FIGURE 4e's COHORT SIZE, added 2026-08-24. The Doc quotes it as "the 355 DCV-rich neurons
    # of [stale pointer to OLD figure 4e; today's figure 4 is the wiring page -- cite by ASSET]" and 355 is stale by an order of magnitude: the cohort grew when the
    # 400-neuron sample cap was lifted.
    #
    # I FIRST ADDED A SECOND ROW HERE FOR THE DOC'S OTHER FIGURE-4 COUNT, "349 DCV-rich
    # neurons ... spanning the full range of the segregation index", and it was wrong twice
    # over. It duplicated `dcv_rich_segregation_n`, which has existed all along and is the
    # identity applyDocEdits.gs already stages that sentence against -- so the paper would have
    # carried two variables for one quantity. And it took its value from
    # cell_dcv_placement_vs_segregation_stats.txt, which is dated 2026-08-21 and still reports
    # 349, i.e. it predates the cap being lifted. The tell was there to read: 349 < 400.
    # `dcv_rich_segregation_n` recomputes from the live per-neuron CSV and gets 3,834 AT THE TIME.
      # BOTH FIGURES IN THIS PARAGRAPH ARE NOW STALE, checked 2026-09-10. The sidecar no
      # longer reports 349 -- it was regenerated 2026-09-04 and again 09-09 and now says 6,809 --
      # and `dcv_rich_segregation_n` is 6,809 too, not 3,834. The two AGREE today, so the
      # cross-check below passes; what rotted is the worked example, not the mechanism.
      # The irony is the point: this paragraph's own moral is "a number transcribed out of a text
      # file is a number that can go stale silently", and it then transcribed two numbers into
      # itself. Quote the ROW and the SIDECAR by name in future, not their values.
    #
    # The comment on that row already said why, in as many words: "not copied from its sidecar
    # -- a number transcribed out of a text file is a number that can go stale silently." I
    # read the sidecar anyway. Hence this row reads the CSV too, and only cross-checks against
    # the panel.
    # THE PER-NEURON MEDIAN AND IQR, added 2026-08-24. The Doc's SIFa sentence quotes "median
    # 48%, interquartile range 42-59%" as plain text, pre-cap and unlinked, so it cannot refresh.
    #
    # THESE ARE NOT cell_dcv_extrasynaptic_frac, and the near-identical values are exactly why
    # that matters: the pooled PER-DCV fraction is 49.9% and the PER-NEURON median is 49.4%.
    # Two different quantities that happen to land half a point apart -- quote one for the other
    # and nothing looks wrong. The Doc's sentence is about where a NEURON sits among neurons, so
    # it wants the per-neuron median.
    #
    # Worth knowing: lifting the 400-neuron sample cap moved these barely at all (48 -> 49.4,
    # IQR 42-59 -> 43-58) across an 11x larger cohort. The old sample was not biased; it was
    # just small, which is why only the n and the rank language needed correcting.
    list("cell_dcv_extrasynaptic_median_frac", {
           f <- "data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv"
           if (!file.exists(f)) { warning("numbers.R: ", f, " ABSENT -- row SKIPPED.", call. = FALSE); NA_character_ }
           else sprintf("%.1f%%", 100 * stats::median(
                  suppressMessages(.rd_csv(f, show_col_types = FALSE))$frac_extra, na.rm = TRUE))
         }, "auto",
         paste("MEDIAN over neurons of each DCV-rich FAFB neuron's extrasynaptic fraction.",
               "Distinct from cell_dcv_extrasynaptic_frac, which pools every DCV and is a",
               "per-DCV fraction -- the two land within half a point of each other, so they are",
               "easy to interchange and must not be. Quote with cell_dcv_extrasynaptic_iqr.",
               "the SIFa comparison (figure 3's placement family; cite by ASSET, letters move).")),
    list("cell_dcv_extrasynaptic_iqr", {
           f <- "data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv"
           if (!file.exists(f)) NA_character_
           else { q <- stats::quantile(suppressMessages(.rd_csv(f, show_col_types = FALSE))$frac_extra,
                                       c(.25, .75), na.rm = TRUE)
                  sprintf("%.0f-%.0f%%", 100 * q[1], 100 * q[2]) }
         }, "auto",
         paste("Interquartile range of that per-neuron extrasynaptic fraction. It is the spread",
               "SIFa's 96% is being called extreme AGAINST, so it belongs in the same sentence.",
               "the SIFa comparison (figure 3's placement family; cite by ASSET, letters move).")),
    list("cell_dcv_extrasynaptic_neurons_n", {
           f <- "data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv"
           if (!file.exists(f)) {
             warning("numbers.R: ", f, " ABSENT -- cell_dcv_extrasynaptic_neurons_n SKIPPED.",
                     call. = FALSE); NA_real_
           } else {
             n_csv <- nrow(suppressMessages(.rd_csv(f, show_col_types = FALSE)))
             n_pan <- if (is.null(es_tab)) NA_real_ else es_tab$n_neurons[1]
             if (!is.na(n_pan) && n_pan != n_csv)
               warning("numbers.R: the figure-4e cohort DISAGREES between its analysis output (",
                       n_csv, " rows in ", f, ") and the drawn panel (", n_pan,
                       ", per ", es_csv, "). Quoting the CSV. A gap here means the panel was ",
                       "drawn from a different filter or a different vintage -- resolve it ",
                       "rather than letting the text and the figure state different n.",
                       call. = FALSE)
             n_csv
           }
         }, "auto",
         paste("DCV-rich FAFB neurons in the whole-cell extrasynaptic cohort -- the denominator",
               "behind cell_dcv_extrasynaptic_frac and behind SIFa's percentile rank. Counted",
               "from the analysis's own per-neuron CSV, with the drawn panel's sidecar used",
               "only as a cross-check that warns on disagreement.")),
    # The compartment split, quoted in Results as "only 19% of axonal DCVs ... against 60% of
    # dendritic ones". PER-DCV distance fractions: recomputing them from the per-neuron
    # ext_/syn_ columns gives 56%/81%, a different quantity, so they must come from the panel.
    # FIGURE 3(i), the position-conditioned excess (external review C4, 2026-09-10). These
    # REPLACE nothing -- the retired F ratios were never given var/ rows; the legend quoted
    # "33x" and "2.2x" as literals, which is how they survived the statistic being invalid.
    # RE-AIMED 2026-09-18. ASB re-cut the panel on 2026-09-17 so the partner arms are measured
    # WITHIN ONE COMPARTMENT AT A TIME, and the page became figure 3. The parses below still
    # resolve -- "^Partner cell type" now matches the WITHIN THE AXON line first, which is the
    # arm the panel draws, and "^Paired over the" now counts the three-arm cohort -- so the
    # VALUES follow the sidecar on the next run. It is the DESCRIPTIONS that had rotted: they
    # said "over the whole neuron" (the pooled arm, which is no longer drawn), quoted a p-value
    # and a partner-neuron excess from the superseded cohort, and called the page figure 4.
    list("dcv_load_excess_compartment", ls_med("compartment"), "auto",
         paste("The median EXCESS of variance in log10 presynaptic DCV load explained",
               "by the axon/dendrite split, over a null that permutes the label within spatial",
               "blocks of the same neuron -- so the grouping gets no credit for where its synapses",
               "sit. 0 means it says no more than position does. Quote it beside",
               "dcv_load_excess_partner; the CONTRAST is the claim.")),
    list("dcv_load_excess_partner", ls_med("partner_type|axon"), "auto",
         paste("The same for the PARTNER CELL TYPE, measured WITHIN THE AXON -- the arm the",
               "panel draws. It is NOT the pooled-over-both-compartments arm, which the sidecar",
               "reports and the panel deliberately does not draw, because pooling lets the",
               "axon/dendrite difference re-enter through the partner label. Larger than",
               "dcv_load_excess_compartment, which is why the page is no longer titled 'not by",
               "partner'. Grouping by the individual partner NEURON instead gives +0.072, so the",
               "result does not turn on the unit.")),
    list("dcv_load_excess_n", ls_n_paired, "auto",
         paste("Neurons yielding ALL THREE drawn arms of figure 3(i), i.e. the denominator of",
               "the paired comparison (within-axon partner over compartment, Wilcoxon",
               "p = 1.15e-117). Not the per-arm n, which are larger.")),
    list("cell_dcv_extrasynaptic_axon_frac", es_frac("axon"), "auto",
         paste("Fraction of AXONAL cell-DCVs more than 1 um from the neuron's own nearest",
               "presynapse. Quote it with cell_dcv_extrasynaptic_dend_frac -- the contrast",
               "is the claim; the pooled whole-cell figure is",
               "cell_dcv_extrasynaptic_frac.")),
    list("cell_dcv_extrasynaptic_dend_frac", es_frac("dendrite"), "auto",
         paste("The same for DENDRITIC DCVs. The dendrite carries few DCVs in absolute",
               "terms; the contrast is in their placement, not their number.")),
    # motor_family_null_frac/_sd RETIRED 2026-09-03 with the rest of the motor_family_*
    # family: the census family space is gone and S13(e)'s max-share null on
    # (i)'s partition replaced it (community_motor_concentration_pct).
    # Hemilineage and transmitter association with vesicle-profile group.
    list("dcv_group_hemilineage_v", gv("v_hemi"), "auto",
         paste("Cramer's V for hemilineage x vesicle-profile family across BANC cell types --",
               "the bridge that lets a vesicle group be given candidate peptides via a",
               "transcriptome carrying hemilineage labels. Quote with its permutation P.")),
    list("dcv_group_nt_v", gv("v_nt"), "auto",
         paste("Cramer's V for predicted fast transmitter x vesicle-profile family --",
               "the same bridge, via transmitter, and WEAKER."))
  )
  for (r in rows) {
    if (is.na(r[[2]])) next            # after() has already said why, by name
    df <<- add_row(df, r[[1]], r[[2]], r[[3]], r[[4]])
  }

  # ASB, 2026-08-21: "Some of my comments that say 'hyperlink' are on a number that numbers.R
  # should be MODIFIED TO PRODUCE." These four are exactly that. The commented span reads
  # "Cramer's V = 0.74, permutation P < 5e-5 across 175 cell types in 52 hemilineages" and
  # "V = 0.27, P = 0.03" -- so the V's had variables and everything ELSE in the same sentence
  # did not. A statistic whose effect size is a live variable and whose P and n are typed
  # constants is half-wired, and the typed half is the half that goes stale silently.
  n_types <- gv("n_types")
  n_hemi  <- gv("n_hemi")
  p_nt    <- gv("p_nt")
  if (!is.na(n_types)) df <<- add_row(df, "dcv_group_hemilineage_n_types", n_types, "auto",
    "BANC cell types entered into the hemilineage x vesicle-profile-family test. Quote it with dcv_group_hemilineage_v.")
  if (!is.na(n_hemi)) df <<- add_row(df, "dcv_group_hemilineage_n_hemilineages", n_hemi, "auto",
    "Hemilineages those types span (each contributing >= 2 types).")
  # SOURCE (2026-11-19): permutation floor of the hemilineage x family test (sidecar
  # soma_dcv_family_peptide_lists_banc). AUTO CANDIDATE: add the hemilineage permutation to .dcv_group_bridge()
  # (numbers_orphan_panels.R), which already permutes for p_nt.
  if (!is.na(p_nt)) df <<- add_row(df, "dcv_group_nt_p", p_nt, "auto",
    "Permutation P for predicted fast transmitter x vesicle-profile family -- the weaker of the two bridges. Quote with dcv_group_nt_v.")

  # Recomputed rather than parsed: these two have no panel of their own.
  th <- tryCatch(readRDS("data/thresholds/peptidergic_threshold.rds"), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (!is.null(th) && exists("banc.dcv")) {
    df <<- df |>
      add_row("banc_protein_types_drawn", {
        b <- banc.dcv[banc.dcv$known_peptides_evidence %in% "protein_expression" &
                      !grepl("^KC", banc.dcv$cell_type) & !is.na(banc.dcv$banc_soma_dcv_density), ]
        if (exists("cell_type_from_connectivity"))
          dplyr::n_distinct(cell_type_from_connectivity(b$cell_type)) else NA_integer_ },
        "auto", "What FIGURE 2(a) `soma_dcv_known_peptides_banc` actually DRAWS, and one fewer than banc_gt_types_protein_level. The panel normalises names through cell_type_from_connectivity(), which merges LNd_a and LNd_c into LNd -- measured, that single merge is the entire difference. So 'all N such cell types' on that panel is honest, it just counts NORMALISED names while numbers.R counts raw ones.") |>
      add_row("banc_protein_types_multi_neuron", {
        b <- banc.dcv[banc.dcv$known_peptides_evidence %in% "protein_expression" &
                      !grepl("^KC", banc.dcv$cell_type) & !is.na(banc.dcv$banc_soma_dcv_density), ]
        n <- table(b$cell_type); sum(n >= 2) },
        "auto", "BOTTOM RUNG: of the protein-evidence types, how many have at least TWO scored neurons, i.e. how many can be checked for within-type consistency at all -- the first of the project's three reproducibility axes. Quote this whenever a claim rests on within-type agreement.")
  }
  bg <- tryCatch(.rd_csv("data/derived/single_cell/fca_np_background.csv", show_col_types = FALSE),
                 error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (!is.null(bg)) {
    v <- bg$frac_pos_background[bg$gene == "Proc-R" & bg$atlas == "head"][1]
    if (!is.na(v)) df <<- add_row(df, "procr_head_atlas_background_frac", round(v, 4), "auto",
      paste("Proc-R detection fraction across ALL cells of the FCA HEAD atlas -- the",
            "background that makes procr_head_muscle_frac (46.4%) mean something. Head, not",
            "body: the body background is 11.5% and pairing head muscle with it would",
            "understate the enrichment threefold. Asset",
            "`fca_muscle_npr_expression_singlecell`."))
  }
  # --- How big is a DCV? (added 2026-08-24, answering Am Zee's Doc comment) -----------------
  # Am Zee: "not sure if we should specify the size since I am not sure we have an idea of the
  # size range across the entire brain. Are we able to estimate the size of DCVs (or a size
  # range)?" We can, over every detection rather than a sample -- 51.5M in BANC, 21.1M in FAFB.
  # BANC is the one to quote: it is the larger set, spans brain and nerve cord, and is the
  # dataset whose pixel basis is corroborated by two independent routes.
  dia <- tryCatch(.rd_csv("data/derived/dcv_appearance/dcv_diameter_summary.csv", show_col_types = FALSE),
                  error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (!is.null(dia) && "banc" %in% dia$dataset) {
    b <- dia[dia$dataset == "banc", ][1, ]
    f <- dia[dia$dataset == "fafb", ][1, ]
  }
  # --- SIFaR prevalence across atlases (added 2026-08-24) -----------------------------------
  # The Doc's SIFa paragraph reads "SIFaR transcript is detected in [XXX%] of optic lobe
  # neurons, 3.0% of adult central-brain neurons and [18.9%] of pupal nerve-cord cells". Two of
  # those three were PLAIN TEXT carrying ASB's `hyperlink` comment and the third was a literal
  # `var/hyperlink` placeholder URL, which resolves as MALFORMED rather than merely stale. Both
  # computable values are recovered here FROM THE TRACKED TABLE THAT PRODUCED THEM, so the
  # prose follows the analysis instead of remembering it.
  sr_vnc <- tryCatch(.rd_csv("data/derived/sifa/sifar_vnc_hemilineage.csv", show_col_types = FALSE),
                     error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (!is.null(sr_vnc) && all(c("n", "sifar_pct") %in% names(sr_vnc))) {
    v <- stats::weighted.mean(sr_vnc$sifar_pct, sr_vnc$n, na.rm = TRUE)
  }
  sr_cb <- tryCatch(.rd_csv("data/derived/single_cell/allen_autocrine_pairs.csv", show_col_types = FALSE),
                    error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (!is.null(sr_cb)) {
    r <- sr_cb[sr_cb$receptor == "SIFaR", , drop = FALSE]
    if (nrow(r) == 1) df <<- add_row(df, "sifar_central_brain_frac",
      sprintf("%.1f%%", 100 * r$n_rec[1] / r$n_cells[1]), "auto",
      sprintf(paste("SIFaR detection across adult central-brain neurons (Allen et al. 2026,",
                    "GSE296540; %s of %s cells), RAW detection. ASB RULED 2026-10-07: use the ADULT",
                    "source for this region and the PUPAL sources for optic lobe and nerve cord, and",
                    "DO NOT DEPTH MATCH -- so this raw figure is the one to quote, beside",
                    "sifar_optic_lobe_frac and sifar_pupal_vnc_frac. The depth-matched value is",
                    "%.1f%%, recorded because it exists and NOT as the number to use. The three",
                    "regions therefore come from three atlases at two life stages; the sentence",
                    "should say so. Results."),
              format(r$n_rec[1], big.mark = ","), format(r$n_cells[1], big.mark = ","),
              100 * r$n_rec_ds[1] / r$n_cells_ds[1]))
  }
  # The optic-lobe third, NO LONGER OWED (computed 2026-08-24). It needed one pass over the
  # Kurmangaliyev atlas because the committed optic-lobe tables carry peptides and machinery
  # genes only, no receptors -- python/single_cell/optic_lobe_sifar.py does it, same raw >= 1 read rule and
  # same class == "N" cohort as its two neighbours.
  #
  # AND THE POOLED NUMBER NEEDS ITS RANGE BESIDE IT, which is why there are two rows. SIFaR in
  # this atlas is enormously stage-dependent: 1.2% at 24 h APF, rising to 82.0% at 84 h, then
  # collapsing to 4.9% at 96 h. So 25.8% is a weighted average over whichever stages happened to
  # be sequenced most deeply (48 h alone is 57,002 of 162,709 neurons), and quoting it beside
  # "3.0% of ADULT central-brain neurons" without the range would be the more misleading half of
  # a true sentence.
  #
  # THE 96 h COLLAPSE IS REAL, NOT A BATCH EFFECT, and that was worth checking rather than
  # assuming: the atlas's two sets are sampled unevenly across stages (36/60/84 h are DGRP only),
  # so stage is confounded with set by construction. Split by both, the sets AGREE wherever both
  # were sampled at 48 h (20.3 vs 17.8%), 72 h (60.5 vs 68.3%) and 96 h (6.0 vs 4.0%) -- the
  # collapse reproduces INDEPENDENTLY in each genotype. (They disagree only at 24 h, 3.07% vs
  # 0.08%, where detection is near the floor anyway.) Reproducibility across independent copies
  # is this project's own filter for signal, and here it passes.
  sr_ol <- tryCatch(.rd_csv("data/derived/optic_lobe/kurmangaliyev_sifar.csv", show_col_types = FALSE),
                    error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (!is.null(sr_ol) && "headline" %in% sr_ol$kind) {
    h  <- sr_ol[sr_ol$kind == "headline", ][1, ]
    st <- sr_ol[sr_ol$kind == "stage", ]
    if ("frac_ge2" %in% names(sr_ol)) {
    } else {
      warning("kurmangaliyev_sifar.csv lacks frac_ge2 (old-format CSV): ",
              "sifar_optic_lobe_ge2_frac NOT written -- rerun python/single_cell/optic_lobe_sifar.py")
    }
  }
  # ---------------------------------------------------------------------------------------
  # FIGURE 5's CUT PANEL, NOW COMPUTED HERE (cut 2026-09-25; computed 2026-10-25). ASB cut
  # `soma_dcv_efferent_rich_banc` from the page -- *"We do not really need 5a"* -- because four
  # percentages are a sentence rather than a panel. Until 2026-10-25 these rows parsed that panel's
  # `_stats.txt`, so the panel stayed BUILT only as their source. They now call the producer's own
  # `.en_efferent_rich_data()` (R/figures/panels_efferent_neuroendocrine.R, sourced into its own
  # environment: constants and functions only, nothing is built or saved), which is the one
  # definition of the four groups and of the type-median DCV-rich call -- so nothing is copied.
  # One computation, eight rows, so a re-run moves all of them together.
  {
    er <- tryCatch({
      if (!exists("banc.dcv")) stop("banc.dcv is not loaded")
      pe <- new.env(); sys.source("R/figures/panels_efferent_neuroendocrine.R", envir = pe)
      pe$.en_efferent_rich_data()
    }, error = function(e) {
      warning("numbers.R: the efferent DCV-rich shares could not be computed (",
              conditionMessage(e), ") -- the eight dcv_rich_share_* / dcv_rich_n_types_* rows ",
              "are SKIPPED.", call. = FALSE); NULL })
    if (!is.null(er)) {
      for (tg in list(c("endocrine efferent", "endocrine_efferent"),
                      c("motor efferent", "motor_efferent"),
                      c("other intrinsic", "other_intrinsic"),
                      c("ascending / descending", "ascending_descending"))) {
        i <- which(as.character(er$grp) == tg[1])
        if (length(i) != 1) {
          warning("numbers.R: group '", tg[1], "' absent from .en_efferent_rich_data() -- its two ",
                  "rows are SKIPPED.", call. = FALSE); next
        }
        g <- list(pct = er$pct[i], n = er$n_types[i])
        # `<<-`, NOT `<-`. The rows around this one all superassign; a local `df <-` inside
        # this block would build a copy and drop every row on exit, silently.
        df <<- add_row(df, paste0("dcv_rich_share_", tg[2]), round(g$pct, 1), "auto",
          sprintf(paste("Percentage of BANC %s cell types whose MEDIAN somatic DCV density clears",
                        "the DCV-rich threshold, over %s types. A cell-type median call, never per",
                        "neuron. Computed by .en_efferent_rich_data() in",
                        "panels_efferent_neuroendocrine.R -- the panel that drew it was CUT from",
                        "figure 4 on 2026-09-25 (ASB), so quote the number, never the figure."),
                  tg[1], format(g$n, big.mark = ",")))
        # PERCENTAGE FORM for narrative text (ASB 2026-11-04: "Some numbers are words, e.g. 'a third', let's not do
        # that, let's have percentages"). The words form (dcv_rich_share_words_*) was retired 2026-11-19: no var/ link in the live Doc.
        df <<- add_row(df, paste0("dcv_rich_share_pct_", tg[2]), sprintf("%.0f%%", g$pct), "auto",
          sprintf("Percentage of BANC %s cell types whose median somatic DCV density is above the DCV-rich threshold, rounded to a whole percent.%s",
                  tg[1], if (tg[2] == "motor_efferent") " Summary; Results; Discussion." else ""))
        df <<- add_row(df, paste0("dcv_rich_n_types_", tg[2]), g$n, "auto",
          sprintf("BANC %s cell types considered by the DCV-rich share above. Same computation.", tg[1]))
      }
    }
  }

  # np_metric_peptide_accuracy RETIRED 2026-09-03 with the rest of the np_metric_peptide_*
  # family: the figure-5(a) classifier panel it described is no longer drawn.
  # Git history keeps the row and python/np_metric_top1_accuracy.py (removed in aeac5733bf).
})

# --- Figure 7 / S20: the neuromodulation thought experiment -- see R/text/numbers_neuromodulation.R -----
# REPLACED 2026-10-13 (ASB: "If the older model comparison is no longer valid, then we need to update
# numbers.R to the most valid calculations"). The block that stood here described the RETIRED three-model
# comparison (LIF / linear / traversal on the BANC count>=5 graph; 17 rows in numbers.csv). No `var/` link
# in the Doc cited any of its rows and no page draws that analysis. Its 53 replacements are computed from the
# tables Figure 7 and S20 draw, in their own file so they can be run and checked without recomputing the
# rest of the paper. Git history keeps the old block.
source("R/text/numbers_neuromodulation.R", local = TRUE)
# DCV-rich BANC types with no neuron in the screen's wiring graph (2026-11-24, Methods): rich = screened + efferent + absent.
# Read from the two tables section (h) of numbers_neuromodulation.R reads.
local({
  f_sb <- "data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv"
  f_sl <- "data/derived/dcv_appearance/banc_celltype_rich_current.csv"
  if (!all(file.exists(f_sb, f_sl))) {
    warning("numbers.R: ", f_sb, " or ", f_sl, " ABSENT -- influence_model_screen_absent_types NOT written.", call. = FALSE)
    return(invisible())
  }
  sb <- utils::read.csv(f_sb, stringsAsFactors = FALSE)
  sl <- utils::read.csv(f_sl, stringsAsFactors = FALSE)
  rich <- unique(sl$cell_type[as.character(sl$rich) %in% c("1", "TRUE", "True")])
  absent <- setdiff(rich, sb$cell_type)
  if (length(rich) != length(absent) + length(unique(sb$cell_type)))
    warning("numbers.R: rich BANC types (", length(rich), ") != screen rows (", length(unique(sb$cell_type)),
            ") + absent (", length(absent), "): the screen holds types no longer DCV-rich.", call. = FALSE)
  df <<- add_row(df, "influence_model_screen_absent_types", length(absent), "auto", "Number of DCV-rich BANC cell types (connectivity types pooled to cell types) with no neuron in the influence screen's wiring graph, so not screened. Methods.")
})

# --- formatting: only _frac/_pct -> %, big integers -> thousands, tiny -> sci.
# Correlations / R-squared / rho / index / phi keep their plain decimal.
fmt <- function(name, v) {
  if (grepl("%|,", v)) return(v)
  num <- suppressWarnings(as.numeric(v)); if (is.na(num)) return(v)
  if (grepl("_(frac|pct)$", name)) {
    # A _frac/_pct row stores a FRACTION and is rendered as a percentage here. A value outside
    # [0, 1] means the producer already multiplied by 100, and the row then reads 100x too
    # large in the Doc -- h_lr_same_cluster_pct shipped as "6680%" and repertoire_modulatory_pct
    # as "6440%" that way. Warn rather than render an impossible percentage silently.
    if (!is.na(num) && (num < 0 || num > 1)) {
      warning(sprintf("numbers.R: `%s` is a _frac/_pct row but its value is %s, outside [0, 1] -- ",
                      name, format(num)),
              "the producer has almost certainly multiplied by 100 already, and fmt() is about ",
              "to do it again. Store the fraction.", call. = FALSE)
    }
    return(paste0(signif(num * 100, 3), "%"))
  }
  if (num >= 1000 && num == round(num)) return(formatC(num, format = "d", big.mark = ","))
  if (num > 0 && num < 0.01) return(formatC(num, format = "g", digits = 3))   # thresholds
  v
}
df$value <- mapply(fmt, df$variable_name, df$value, USE.NAMES = FALSE)

dir.create("manuscript/preprint", showWarnings = FALSE, recursive = TRUE)
# --- the splittable-type analysis, Figure S3b -------------------
# Every number the S3b paragraph quotes is read from the analysis's own output, so the text cannot
# drift from the panels. If a file is missing the block is SKIPPED with a warning rather than
# writing a stale value -- the rows simply stay absent and the Doc shows them red, which is the
# correct display for a number nobody has supplied.
local({
  f_scr <- "data/derived/dcv_split/dcv_split_screen.csv"
  f_sd  <- "data/derived/dcv_split/dcv_split_candidate_sd.csv"
  f_cos <- "data/derived/dcv_split/dcv_split_pair_cosine_summary.csv"
  if (!all(file.exists(f_scr, f_sd, f_cos))) {
    warning("numbers: the split-analysis tables are absent (", 
            paste(c(f_scr, f_sd, f_cos)[!file.exists(c(f_scr, f_sd, f_cos))], collapse = ", "),
            ") -- the Figure S5b rows are NOT written. Run R/analysis/dcv_split_candidates.R.",
            call. = FALSE)
    return(invisible(NULL))
  }
  scr <- .rd_csv(f_scr, show_col_types = FALSE)
  sdd <- .rd_csv(f_sd,  show_col_types = FALSE)
  cand <- scr[scr$candidate, , drop = FALSE]
  df <<- add_row(df, "split_candidates_n", nrow(cand), "auto",
                 "Number of cell types, across FAFB and BANC, whose somatic DCV counts show high spread among neurons within a hemisphere and a small left-right difference, the criteria of the split screen for heterogeneity preserved across hemispheres.")
  df <<- add_row(df, "split_pfnpm_fold", sprintf("%.1f", sdd$fold[sdd$cell_type == "PFNp/m"][1]), "auto",
                 "Fold difference in geometric-mean somatic DCV count (10 to the power of the difference in mean log10 count) between the DCV-high and DCV-low pools of neurons in the split screen, for PFNp and PFNm cell types treated as one population. Results.")
})

# --- T1: the transcript-without-protein example -----------------
# Read from the optic-lobe transcriptome tables and the live DCV data, never typed, because the
# Results sentence quotes all three and they must move together if either input is refreshed.
local({
  f <- "data/derived/optic_lobe/kurmangaliyev_type_peptides.csv"
  if (!file.exists(f)) { warning("numbers: ", f, " absent -- the T1 rows are NOT written.",
                                 call. = FALSE); return(invisible(NULL)) }
  k <- .rd_csv(f, show_col_types = FALSE)
  if (!"Crz" %in% names(k) || !"T1" %in% k$cell_type) {
    warning("numbers: Crz or T1 missing from ", f, " -- T1 rows NOT written.", call. = FALSE)
    return(invisible(NULL))
  }
  crz <- k$Crz[k$cell_type == "T1"][1]
  med <- stats::median(k$Crz, na.rm = TRUE)
  df <<- add_row(df, "t1_crz_frac", sprintf("%.0f%%", 100 * crz), "auto",
                 "Fraction of T1 cells with a corazonin transcript (Kurmangaliyev et al. 2020 optic-lobe atlas). Rank 1 of 187 optic cell types. Results, DCV-rich threshold paragraph.")
})

# --- Aminergic co-expression: WHICH peptide, not just how many (draft prose 487) ---
# Every fraction is written BESIDE its own atlas background, because that pairing is the stable
# quantity: across three regenerations of the Allen cache in one evening the absolute brain
# fractions moved thirteen points while the octopamine-to-background ratio moved by 0.02.
# The SIFa rows are scored on MORE THAN ONE READ (`*_multi` in the per-gene table), never on `> 0`.
# 80% of SIFa-positive cells carry a single read, and the `> 0` ranking of that same table put cord
# natalisin top at 19.2x -- a number retracted the same day as pure ambient.

# =============================================================================
# PLAIN-TEXT NUMBERS GIVEN A VARIABLE (2026-10-07, ASB: "Scan the gdoc for non-hyperlinked
# numbers ... make sure they get their var link"). Each row below is a statistic the Doc quoted
# as plain text that is machine-written somewhere in this tree; the row is the source, and the
# Doc span was hyperlinked to it the same day (manuscript/preprint/addNumberLinks18.gs). Every value
# is READ, never typed; a sidecar whose line goes missing leaves the row NA and the link red.
# =============================================================================
local({
  rd  <- function(f) if (file.exists(f)) readLines(f, warn = FALSE) else NULL
  num <- function(txt, pat) {
    ln <- grep(pat, txt, value = TRUE)[1]
    if (is.na(ln)) return(NA_real_)
    suppressWarnings(as.numeric(regmatches(ln, gregexpr("[0-9][0-9,]*\\.?[0-9]*(e-?[0-9]+)?", ln))[[1]] |> gsub(pattern = ",", replacement = "")))
  }
  cm <- function(x) if (is.na(x)) NA_character_ else format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

  # -- the DCV-rich threshold's own concordance numbers (Methods) -- from the calibration object
  th <- if (file.exists("data/thresholds/peptidergic_threshold.rds")) readRDS("data/thresholds/peptidergic_threshold.rds") else NULL
  if (!is.null(th)) {
    df <<- df |>
      add_row("banc_concordance_kappa", sprintf("%.2f", th$banc_concordance_kappa), "auto",
              "AUDIT (the 2026-09 rule, replaced 2026-10-23): Cohen's kappa of a BANC cut chosen to match FAFB's own Youden calls. The rule now runs the other way; see fafb_concordance_kappa.") |>
      add_row("banc_concordance_agreement", sprintf("%.0f%%", 100 * th$banc_concordance_agreement), "auto",
              "Percentage agreement of the same two sets of calls. Methods.") |>
      add_row("banc_concordance_n_shared", cm(th$banc_concordance_n_shared), "auto",
              "Number of cell types shared between FAFB and BANC over which Cohen's kappa between the two datasets' DCV-rich calls was computed. Methods.") |>
      add_row("banc_threshold_youden", formatC(th$banc_threshold_youden, format = "e", digits = 2) |> sub(pattern = "e-0", replacement = "e-"), "auto",
              "The BANC Youden cut against its protein-level positive types, retained for audit (not the cut the paper uses). Methods quotes it ('under BANC's own Youden cut ... (8.28e-3), 15.2% of BANC cell types'; the share is banc_own_youden_dcv_rich_types_frac).") |>
      add_row("banc_threshold_specmatched_audit", formatC(th$banc_threshold_specmatched_audit, format = "e", digits = 2) |> sub(pattern = "e-0", replacement = "e-"), "auto",
              "The earlier specificity-matched BANC cut, retained for audit. Methods.")
    # ---- the 2026-10-23 rule: BANC reference cut at the plateau start; FAFB by concordance with BANC (ASB) ----
    if (!is.null(th$banc_plateau_se)) {
      df <<- df |>
        add_row("banc_dcv_rich_types_frac_rule", sprintf("%.1f%%", th$banc_rich_pct_at_cut), "auto",
                "Percentage of BANC cell types that are DCV-rich at the BANC reference threshold, set where the share of DCV-rich types reaches its plateau. Methods.") |>
        add_row("banc_dcv_rich_types_rule_ci95", sprintf("%.1f\u2013%.1f%%", th$banc_plateau_boot_rich_pct_lo, th$banc_plateau_boot_rich_pct_hi), "auto",
                "95% bootstrap interval of the percentage of BANC cell types that are DCV-rich, with the plateau-start threshold rule re-derived in each of 1,000 resamples of cell types. Methods.") |>
        add_row("banc_plateau_sens", sprintf("%.0f%%", 100 * th$banc_plateau_sens), "auto",
                "Share of BANC's protein-level positive cell types (brain and nerve cord) above the reference cut. Methods.") |>
        add_row("banc_n_pos_types_cns", format(th$banc_n_pos_types, big.mark = ","), "auto",
                "Number of BANC cell types with protein-level evidence of a neuropeptide, brain and nerve cord together, used as positives to fit the BANC reference DCV-rich threshold. Methods.") |>
        add_row("fafb_concordance_kappa", sprintf("%.2f", th$fafb_concordance_kappa), "auto",
                "Cohen's kappa between FAFB DCV-rich cell-type calls at the FAFB threshold and BANC calls at the BANC reference threshold, over cell types shared by both datasets; the FAFB threshold is chosen to maximize this agreement. Methods.") |>
        add_row("fafb_concordance_agreement", sprintf("%.0f%%", 100 * th$fafb_concordance_agreement), "auto",
                "Percentage agreement of the same two sets of calls. Methods.") |>
        add_row("fafb_concordance_sens", sprintf("%.0f%%", 100 * th$fafb_concordance_sens), "auto",
                "Share of FAFB's own protein-level positive cell types above the BANC-derived FAFB cut: the independent check on FAFB. Methods.")
    }
    # ---- since 2026-11-28 the threshold is fitted on soma NP-DCV density; the same rule on all-DCV density is
    # kept in the RDS (th$all_dcv, th$all_dcv_comparison_<ds>) for the Methods comparison ----
    if (is.null(th$all_dcv) || is.null(th$all_dcv_comparison_banc)) {
      warning("numbers.R: data/thresholds/peptidergic_threshold.rds has no all-DCV comparison (fitted before 2026-11-28?) -- all_dcv_threshold_* rows NOT written.",
              call. = FALSE)
    } else {
      nm <- c(banc = "BANC", fafb = "FAFB")
      for (ds in names(nm)) {
        cmp <- th[[paste0("all_dcv_comparison_", ds)]]
        cut_all <- if (ds == "banc") th$all_dcv$banc_threshold else th$all_dcv$threshold
        auc_all <- th$all_dcv[[paste0(ds, "_auc")]]
        rich_pct_all <- th$all_dcv[[paste0(ds, "_rich_pct_at_cut")]]
        df <<- df |>
          add_row(sprintf("all_dcv_threshold_%s", ds), formatC(cut_all, format = "e", digits = 2) |> sub(pattern = "e-0", replacement = "e-"), "auto",
                  sprintf("The %s DCV-rich threshold fitted by the same rule on all-DCV soma density (not NP-DCV soma density), for comparison only. Methods: The DCV-rich threshold.", nm[[ds]])) |>
          add_row(sprintf("all_dcv_threshold_rich_types_frac_%s", ds), sprintf("%.1f%%", rich_pct_all), "auto",
                  sprintf("Percentage of %s cell types that would be DCV-rich if the threshold were fitted on all-DCV soma density instead of NP-DCV soma density. Methods: The DCV-rich threshold.", nm[[ds]])) |>
          add_row(sprintf("all_dcv_threshold_rich_types_jaccard_%s", ds), sprintf("%.0f%%", 100 * cmp$jaccard), "auto",
                  sprintf("Jaccard overlap of %s DCV-rich cell types between the NP-DCV threshold (soma DCV density x the neuron's triage-called neuropeptidergic DCV share) and the same rule fitted on all-DCV soma density. Methods: The DCV-rich threshold.", nm[[ds]])) |>
          add_row(sprintf("all_dcv_threshold_auc_%s", ds), sprintf("%.2f", auc_all), "auto",
                  sprintf("ROC AUC of all-DCV cell-type soma density against protein-level neuropeptide cell types, %s (compare the NP-DCV AUC). Methods: The DCV-rich threshold.", nm[[ds]])) |>
          add_row(sprintf("all_dcv_threshold_changed_near_cut_pct_%s", ds), sprintf("%.0f%%", cmp$changed_near_cut_pct), "auto",
                  sprintf("Of the %s cell types whose DCV-rich call differs between the NP-DCV and the all-DCV threshold, the percentage whose all-DCV type density lies within 1.25-fold of the all-DCV threshold. Methods: The DCV-rich threshold.", nm[[ds]])) |>
          add_row(sprintf("all_dcv_threshold_types_leave_%s", ds), format(cmp$leave, big.mark = ","), "auto",
                  sprintf("Number of %s cell types DCV-rich on all-DCV soma density but not on NP-DCV soma density. Methods: The DCV-rich threshold.", nm[[ds]])) |>
          add_row(sprintf("all_dcv_threshold_types_join_%s", ds), format(cmp$join, big.mark = ","), "auto",
                  sprintf("Number of %s cell types DCV-rich on NP-DCV soma density but not on all-DCV soma density. Methods: The DCV-rich threshold.", nm[[ds]]))
      }
    }
  }

  # -- the efferent motor/endocrine split's fitted cut (figure 5a,b) -- from its sidecar
  es <- rd("figures/figure_4/links/soma_dcv_efferent_known_split_banc_stats.txt")
  if (!is.null(es)) {
    df <<- df |>
      add_row("efferent_known_split_cut", sprintf("%.5f", num(es, "^CUT:")[1]), "auto",
              "Somatic DCV density threshold (DCVs per unit soma volume) separating BANC efferent cell types known from light microscopy to be visceral or circulatory from those known to be motor, fitted by Youden's J. Methods.")
  }

  # -- figure 1(o): Nplp1 DETECTED share vs median soma DCV density, per nerve-cord hemilineage
  ca <- rd("figures/figure_1/links/cachero_dcv_vs_np_hemilineage_banc_stats.txt")
  if (!is.null(ca))
    df <<- add_row(df, "cachero_nplp1_detected_rho", sprintf("%.2f", num(ca, "^Spearman rho = ")[1]), "auto",
      "Spearman rho, across nerve-cord hemilineages, between the share of cells with Nplp1 detected (Cachero et al. 2026) and the hemilineage's median BANC soma NP-DCV density.")

  # -- figure S1(l, m): the dense-core check (Doc comment C195). Numbers on a line
  # are read in order, commas stripped, so "n = 120,906 detections from 282 neurons" gives 120906, 282.
  nums <- function(x, pat) {
    l <- grep(pat, x, value = TRUE)[1]
    if (is.na(l)) { warning("numbers.R: no line matching '", pat, "' -- dense-core row SKIPPED", call. = FALSE); return(NULL) }
    as.numeric(regmatches(gsub(",", "", l), gregexpr("[0-9]+\\.?[0-9]*", gsub(",", "", l)))[[1]])
  }
  dl <- rd("figures/figure_1/links/soma_dcv_dense_core_banc_stats.txt")
  if (!is.null(dl)) {
    n1 <- nums(dl, "^n = "); md <- nums(dl, "^median lumen AUC"); g7 <- nums(dl, "^lumen AUC > 0.7")
    lt <- nums(dl, "LIGHTER than cytoplasm")
    df <<- df |>
      add_row("dense_core_detections", format(n1[3], big.mark = ","), "auto",
              "Number of BANC soma DCV detections, in cropped EM images, with a measurable lumen (at least 12 nm inside the detection boundary).") |>
      add_row("dense_core_neurons", n1[2], "auto", "Number of BANC neurons contributing the soma DCV detections with a measurable lumen (at least 12 nm inside the boundary).") |>
      add_row("lumen_auc_median", sprintf("%.2f", md[1]), "auto",
              "Median lumen AUC, the probability that a pixel inside the detection is darker than a cytoplasm pixel 8 to 32 nm outside it, over BANC soma DCV detections with a measurable lumen.") |>
      add_row("lumen_auc_null_median", sprintf("%.2f", md[3]), "auto",
              "Median lumen AUC (probability that a pixel inside the mask is darker than cytoplasm 8 to 32 nm outside) when each BANC soma DCV detection mask is moved onto vesicle-free cytoplasm; 0.5 means no darker.") |>
      add_row("lumen_auc_disc_median", sprintf("%.2f", md[2]), "auto",
              "Median probability that a pixel inside a disc of the detection's measured diameter is darker than cytoplasm 8 to 32 nm outside, over BANC soma DCV detections, a shape-free control for the lumen AUC.") |>
      add_row("lumen_auc_gt07_pct", sprintf("%.0f", g7[2]), "auto", "Percentage of BANC soma DCV detections with a measurable lumen whose lumen AUC (probability a lumen pixel is darker than cytoplasm 8 to 32 nm outside) exceeds 0.7.") |>
      add_row("lumen_auc_gt07_null_pct", sprintf("%.1f", g7[4]), "auto", "Percentage of control masks, BANC soma DCV detection masks moved onto vesicle-free cytoplasm, with lumen AUC above 0.7.") |>
      add_row("lumen_lighter_pct", sprintf("%.0f", lt[2]), "auto", "Percentage of BANC soma DCV detections with a measurable lumen whose lumen is lighter than cytoplasm 8 to 32 nm outside (lumen AUC below 0.5).")
  }
  dm <- rd("figures/figure_1/links/soma_dcv_dense_core_by_percentile_combined_stats.txt")
  if (!is.null(dm)) {
    br <- function(ds, b) { l <- grep(sprintf("^\\|%s +\\|%s +\\|", ds, b), dm, value = TRUE)
      if (length(l) != 1) { warning("numbers.R: dense-core bracket ", ds, " ", b, " not found", call. = FALSE); return(NA) }
      100 * as.numeric(trimws(tail(strsplit(l, "\\|")[[1]], 1))) }
    df <<- df |>
      add_row("fafb_core_darker_pct", sprintf("%.0f", nums(dm, "^FAFB: ")[2]), "auto",
              "% of FAFB soma detections whose core (mask eroded by one 16 nm pixel) is darker than the adjacent ring (two-pixel dilation annulus). Asset soma_dcv_dense_core_by_percentile_combined.") |>
      add_row("banc_core_darker_pct", sprintf("%.0f", nums(dm, "^BANC: ")[2]), "auto",
              "% of BANC soma detections whose core (mask eroded by one 16 nm pixel) is darker than the adjacent ring (two-pixel dilation annulus). Asset soma_dcv_dense_core_by_percentile_combined.") |>
      add_row("banc_core_darker_lt1_pct", sprintf("%.0f", br("BANC", "<1")), "auto",
              "Percentage of soma DCV detections whose core (mask eroded by one 16 nm pixel) is darker than the surrounding two-pixel ring, in BANC neurons below the 1st percentile of somatic DCV density.") |>
      # On the 10-27 export the weakest BANC bracket is the TOP one, which the legend now quotes
      add_row("banc_core_darker_gt99_pct", sprintf("%.0f", br("BANC", ">99")), "auto",
              "Percentage of soma DCV detections whose core (mask eroded by one 16 nm pixel) is darker than the surrounding two-pixel ring, in BANC neurons above the 99th percentile of somatic DCV density.")
  }

  # -- the error-class shares as PERCENTAGES (the Doc quotes 25.1% / 19.6%; the fraction rows stay)
  rk <- rd("figures/figure_2/links/figure_2_review_class_composition_stats.txt")

  # -- the appearance corpus and the neuron layout (figure 2d, 2i/j)
  # RE-POINTED 2026-10-29: figure 2(a) draws appearance_map_corpus_banccelldark3 (manifest); this
  # read umap_quad_known_peptide_banc's "DCV map" line, which describes S11's retired BANC-soma layout sample.
  uq <- rd("figures/figure_2/links/cell_dcv_metric_class_umap_banc_core3_stats.txt")
  if (!is.null(uq)) {
    df <<- df |>
      add_row("appearance_corpus_vesicles", cm(num(uq, "^crops: ")[1]), "auto", "DCV crops in the appearance corpus drawn on the placement-class map (BANC whole cell, asset cell_dcv_metric_class_umap_banc_core3). Results.") |>
      add_row("appearance_corpus_neurons", cm(num(uq, "^neurons: ")[1]), "auto", "Number of BANC neurons that the whole-cell DCV image crops drawn on the placement-class map come from. Legends; Methods.")
  }
  # RE-POINTED 2026-10-29: figure 2(i) now draws neuron_embedding_cosine_supcon_banc (the redesigned
  # vision NP-set repertoires; figure_2.manifest.json), so the count is that panel's sidecar "bank: ...; neurons N"
  # line. It was the _banccelldark3 metric-class layout's row count, which no page draws since the redesign.
  ne_f <- "figures/figure_2/links/neuron_embedding_cosine_supcon_banc_stats.txt"
  ne_l <- if (file.exists(ne_f)) grep("^bank: ", readLines(ne_f, warn = FALSE), value = TRUE)[1] else NA_character_
  ne_n <- if (is.na(ne_l)) NA else suppressWarnings(as.numeric(gsub(",", "", sub("^.*; neurons ([0-9,]+);.*$", "\\1", ne_l))))
  if (is.na(ne_n)) warning("numbers.R: no 'bank: ...; neurons N;' line in ", ne_f, " -- neuron_embedding_n SKIPPED.", call. = FALSE)
  if (!is.na(ne_n))
    df <<- add_row(df, "neuron_embedding_n", cm(ne_n), "auto",
      "Neurons placed in the neuron-level repertoire embedding of figure 2i (BANC whole cell, neurons with >= 10 vision NP-set detections; asset neuron_embedding_cosine_supcon_banc). Results.")

  # -- the communities of figure 2(j): motor and visceral/circulatory concentration
  # RE-POINTED 2026-10-29: figure 2(j) draws celltype_embedding_supcon_banc (manifest), whose sidecar
  # carries the efferent-concentration test as JSON. These rows came from data/derived/dcv_appearance/cluster_identity_types.csv,
  # the OLD metric-class embedding whose communities S10 still draws (S10's own rows are s10a_* / s10b_*).
  # THE CLAIM CHANGES, not only the numbers: motor types concentrate (p 0.001); visceral/circulatory do NOT
  # (p 0.38). The Doc sentence quoting both as concentrating must change with the numbers.
  ce_f <- "figures/figure_2/links/celltype_embedding_supcon_banc_stats.txt"
  ce_l <- if (file.exists(ce_f)) grep("^efferent concentration", readLines(ce_f, warn = FALSE), value = TRUE)[1] else NA_character_
  ce <- if (is.na(ce_l)) NULL else tryCatch(jsonlite::fromJSON(sub("^[^{]*", "", ce_l)), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(ce)) warning("numbers.R: no parseable 'efferent concentration' JSON in ", ce_f, " -- community_* rows SKIPPED.", call. = FALSE)
  if (!is.null(ce)) {
    mo <- ce[["motor"]]; vc <- ce[["visceral/circulatory"]]
  }

  # -- figure 5d: the sensory sub-classes ranked for the brain-vs-cord agreement test
  ag <- rd("figures/figure_4/links/soma_dcv_efferent_agreement_test_banc_stats.txt")
  if (!is.null(ag))
    df <<- add_row(df, "sensory_subclasses_paired", cm(num(ag, "sensory sub-classes paired:")[1]), "auto",
      "Number of BANC sensory sub-classes whose mean influence (other sensory channels silenced) on brain efferents and on nerve-cord efferents was ranked and paired for the agreement test. Results.")

  # -- the ambient-RNA audit (Methods, single-cell): SIFamide and Pdf in the Allen central brain
  aa <- "data/derived/single_cell/ambient_transcript_audit.csv"
  if (file.exists(aa)) {
    a <- read_csv_robust(aa); g <- function(gene, col) a[[col]][a$tissue == "central brain" & a$gene == gene][1]
  }
})

# FIGURE S17(b), THE DCV-RICH MOTOR ANATOMY: its legend quoted "408 neurons across 111 cell
# types, 65 brain, 343 cord" as plain text, and the panel had moved to 412 / 113 / 65 / 347 under
# it (2026-10-09). Read from the panel's stats sidecar, which the builder rewrites on every run.
.mna <- "figures/figure_1/links/soma_dcv_motor_anatomy_banc_stats.txt"
if (!file.exists(.mna)) {
  warning("numbers.R: ", .mna, " ABSENT -- the motor_anatomy_* rows are SKIPPED (carried forward ",
          "from the committed CSV below). Rebuild with R/figures/panels_motor_dcv_anatomy.R.",
          call. = FALSE)
} else {
  df <- df |>
    add_row("motor_anatomy_types_banc", .eat_side_num(.mna, "^cell types:", 1L), "auto",
            "Number of DCV-rich BANC motor cell types (median somatic DCV density above the BANC DCV-rich threshold) whose neurons are drawn.") |>
    add_row("motor_anatomy_neurons_banc", .eat_side_num(.mna, "^cell types:", 2L), "auto",
            "Number of BANC neurons belonging to DCV-rich motor cell types (median somatic DCV density above the BANC DCV-rich threshold), all drawn.")
}

# NB these blocks sit AFTER the `df$value <- mapply(fmt, ...)` pass above, so every value is passed
# through fmt() here by hand -- without it a _frac row reaches the Doc as "0.217" (it did, 2026-10-09).
# PROC-R IN INDIRECT FLIGHT MUSCLE (added 2026-10-09). Its siblings procr_cardiomyocyte_frac and
# procr_head_muscle_frac sit inside the motor-neuron block above, which is SKIPPED (carried forward)
# whenever the per-cell motor cache is offline -- as it is on this machine. The muscle table itself is
# tracked, so this row stands alone and is computed every run.
.mmi <- "data/single_cell/fca_muscle_npr_expression.csv"
if (!file.exists(.mmi)) {
  warning("numbers.R: ", .mmi, " ABSENT -- procr_ifm_frac SKIPPED (carried forward).", call. = FALSE)
} else {
  .mmi_t <- .rd_csv(.mmi, show_col_types = FALSE)
  df <- add_row(df, "procr_ifm_frac",
                fmt("procr_ifm_frac", round(.mmi_t$frac_pos[.mmi_t$gene == "Proc-R" & .mmi_t$annotation == "indirect flight muscle"][1], 3)), "auto",
                "Proc-R detection fraction in FCA indirect flight muscle (GSE218661 body) -- the LOWEST of the eight muscle populations drawn. Legend; asset `fca_muscle_npr_expression_singlecell`.")
}

# NPLP1 DETECTION PER REGION, AND THE PROCESSING-ENZYME RANGE (added 2026-10-09). ASB's denominator
# for the Results' "(XXX% also express Nplp1 across the optic lobe, central brain and nerve cord
# transcriptomes)": "across the allen, kurmangaliyev and cachero datasets, % of cells with 1 Nplp1
# transcript or more". Read from data/derived/single_cell/rule_candidate_rates.csv, the table figure 1(f)'s rule
# comparison draws (python/dcv_appearance/rule_candidate_rates.py), so the body number and the panel cannot
# disagree. Every cell is thinned to the common 2,817 UMI depth before "detected" is asked, which
# is what makes the three atlases comparable; the per-region rows are the panel's own bars.
.rc <- "data/derived/single_cell/rule_candidate_rates.csv"
if (!file.exists(.rc)) {
  warning("numbers.R: ", .rc, " ABSENT -- the nplp1_detected_* / proc_enzyme_detect_* rows are ",
          "SKIPPED (carried forward). Regenerate with python/dcv_appearance/rule_candidate_rates.py.", call. = FALSE)
} else {
  .rc_t <- .rd_csv(.rc, show_col_types = FALSE)
  .rc_np <- .rc_t[.rc_t$rule == "Nplp1", ]
  stopifnot(nrow(.rc_np) == 3L, setequal(.rc_np$region, c("optic lobe", "central brain", "nerve cord")))
  .rc_src <- paste(sprintf("%s: %s (%s cells)", .rc_np$region, .rc_np$source,
                           format(.rc_np$n_cells_depth_matched, big.mark = ",")), collapse = "; ")
  .rc_desc <- paste0("Cells with >= 1 Nplp1 transcript after thinning every cell to ",
                     format(unique(.rc_t$depth_umi)[1], big.mark = ","), " UMI (ASB's denominator, 2026-10-09: ",
                     "% of cells with 1 Nplp1 transcript or more, across Kurmangaliyev 2020 [optic lobe], ",
                     "Allen 2026 [central brain] and Cachero 2026 [nerve cord]). Same table as figure 1(f)'s ",
                     "Nplp1 bars. Sources -- ", .rc_src, ".")
  for (.r in c("optic lobe", "central brain", "nerve cord")) {
    .k <- gsub(" ", "_", .r)
    df <- df |>
      add_row(sprintf("nplp1_detected_%s_frac", .k), fmt("x_frac", round(.rc_np$pct[.rc_np$region == .r] / 100, 3)), "auto",
              paste0("Share of ", .r, " cells with Nplp1 detected. ", .rc_desc, " Results: DCV features correlate with cell type information.")) |>
      add_row(sprintf("nplp1_detected_%s_cells", .k), fmt("x", .rc_np$n_cells_depth_matched[.rc_np$region == .r]), "auto",
              paste0("Denominator of nplp1_detected_", .k, "_frac: ", .r, " cells at or above the thinning depth."))
  }
  # "the processing enzymes range from 6% to 97% by gene and region" -- the min and max detection
  # over the six processing genes x three regions in the same table (Pal1 in the optic lobe; 7B2 in
  # the central brain, when this was written). The release genes (IA-2, Cadps) are not in the range.
  .rc_pe <- .rc_t[.rc_t$rule %in% c("amon", "svr", "Phm", "Pal1", "Pal2", "7B2"), ]
  stopifnot(nrow(.rc_pe) == 18L)
  df <- df |>
    add_row("proc_enzyme_detect_min_frac", fmt("x_frac", round(min(.rc_pe$pct) / 100, 3)), "auto",
            "Lowest percentage of cells with the transcript detected, over six peptide-processing genes (amon, svr, Phm, Pal1, Pal2, 7B2) in the optic-lobe, central-brain and nerve-cord single-cell atlases, after thinning every cell to 2,817 UMI. Results.") |>
    add_row("proc_enzyme_detect_max_frac", fmt("x_frac", round(max(.rc_pe$pct) / 100, 3)), "auto",
            "Highest percentage of cells with the transcript detected, over six peptide-processing genes (amon, svr, Phm, Pal1, Pal2, 7B2) in the optic-lobe, central-brain and nerve-cord single-cell atlases, after thinning every cell to 2,817 UMI. Results.") |>
    add_row("rule_depth_umi", fmt("x", unique(.rc_t$depth_umi)[1]), "auto",
            "Sequencing depth (UMI per cell) to which every single-cell atlas cell is thinned before a transcriptomic detection rule is applied.")
}

# EDITORIAL PASS 2 (2026-10-09 evening): plain-text statistics the body and Methods quote that had
# no row. Each is read from a tracked sidecar or table, never typed. Passed through fmt() by hand
# because this block sits after the fmt pass (see the note above the Proc-R block).
.eks <- "figures/figure_4/links/soma_dcv_efferent_known_split_banc_stats.txt"
.eus <- "figures/figure_4/links/soma_dcv_efferent_unknown_split_banc_stats.txt"
if (!all(file.exists(.eks, .eus))) {
  warning("numbers.R: efferent split sidecars ABSENT -- efferent_known_*/efferent_unknown_types SKIPPED (carried forward).", call. = FALSE)
} else {
  .el <- readLines(.eks, warn = FALSE)
  .e_mot <- grep("^known motor:", .el, value = TRUE)[1]
  .e_vis <- grep("^known (visceral|vc|vis)", .el, value = TRUE, ignore.case = TRUE)[1]
  .e_n <- function(x) as.integer(sub("^known[^:]*:[[:space:]]+([0-9]+) cell types.*$", "\\1", x))
  .ul <- readLines(.eus, warn = FALSE)
  .e_unk <- grep("no-light-microscopy-evidence set \\(([0-9]+) cell types", .ul, value = TRUE)[1]
  if (is.na(.e_mot) || is.na(.e_vis) || is.na(.e_unk)) {
    warning("numbers.R: efferent split sidecar lines not found (motor/visceral/unknown) -- rows SKIPPED.", call. = FALSE)
  } else {
    df <- df |>
      add_row("efferent_known_motor_types", fmt("x", .e_n(.e_mot)), "auto",
              "Number of BANC efferent cell types known from light microscopy to be motor, used with the known visceral or circulatory types to fit the somatic DCV density threshold separating them. Methods.") |>
      add_row("efferent_known_vc_types", fmt("x", .e_n(.e_vis)), "auto",
              "Number of BANC efferent cell types known from light microscopy to be visceral or circulatory, used with the known motor types to fit the somatic DCV density threshold separating them. Methods.") |>
      add_row("efferent_unknown_types", fmt("x", as.integer(sub(".*set \\(([0-9]+) cell types.*", "\\1", .e_unk))), "auto",
              "Number of BANC efferent cell types with no light-microscopy identity, to which the fitted visceral-or-circulatory versus motor somatic DCV density threshold is applied. Methods.")
  }
}
# The cohort is COUNTED from the segregation set the load cache is built over
# (compute_presynapse_dcv_load.py load_neuron_set()), not parsed from the axon/dendrite load
# sidecar: that sidecar dates from 2026-08-21 and still said 3,928 (v1), while the set has held
# 3,966 since the 2026-09-11 rebuild (b933b00a3).
.seg <- "data/derived/presynapse/fafb_783_dcv_synapse_segregation.csv"
if (!file.exists(.seg)) {
  warning("numbers.R: ", .seg, " ABSENT -- placement_neurons_fafb SKIPPED (carried forward).", call. = FALSE)
}
.csr <- "figures/figure_1/links/crossspecies_rule_consistency_stats.txt"
if (!file.exists(.csr)) {
  warning("numbers.R: ", .csr, " ABSENT -- nplp1_detect_{honeybee,mosquito}_frac SKIPPED (carried forward).", call. = FALSE)
} else {
  .cl <- readLines(.csr, warn = FALSE)
  .hdr_i <- which(grepl("^\\|", .cl) & grepl("Nplp1", .cl))[1]
  .sep_i <- which(grepl("^\\|[- :|]+\\|$", .cl))
  .sep_i <- .sep_i[.sep_i < .hdr_i]; .sep_i <- .sep_i[length(.sep_i)]
  .hdr <- if (length(.sep_i)) trimws(strsplit(.cl[.sep_i - 1L], "\\|")[[1]]) else character(0)
  .row <- trimws(strsplit(.cl[.hdr_i], "\\|")[[1]])
  .bee <- grep("bee|apis", .hdr, ignore.case = TRUE)[1]; .mos <- grep("mosquito|aedes", .hdr, ignore.case = TRUE)[1]
  if (is.na(.bee) || is.na(.mos) || length(.row) < max(.bee, .mos)) {
    warning("numbers.R: could not locate the honeybee/mosquito columns in ", .csr, " -- rows SKIPPED.", call. = FALSE)
  }
}

# CONTRADICTIONS CORRECTED 2026-10-09 (ASB: "correct the contradictions"). Three statements in the
# Doc disagreed with the machine record; each now reads a row from the record. fmt() by hand (post-pass).
.cis <- "figures/figure_2/links/figure_2_cluster_identity_stats.txt"
if (!file.exists(.cis)) {
  warning("numbers.R: ", .cis, " ABSENT -- appearance_unknown_types SKIPPED (carried forward).", call. = FALSE)
} else {
  .cl <- grep("^cell types drawn:", readLines(.cis, warn = FALSE), value = TRUE)[1]
  .n_drawn <- as.integer(gsub(",", "", sub("^cell types drawn: ([0-9,]+);.*", "\\1", .cl)))
  .n_ver <- as.integer(sub(".*verified-neuropeptide: ([0-9]+).*", "\\1", .cl))
  if (is.na(.n_drawn) || is.na(.n_ver)) warning("numbers.R: could not parse ", .cis, " -- appearance_unknown_types SKIPPED.", call. = FALSE) else
    df <- add_row(df, "appearance_unknown_types", fmt("x", .n_drawn - .n_ver), "auto",
                  paste0("DCV-rich cell types in the vesicle-appearance community analysis (figure 2k) with NO verified neuropeptide: the ",
                         format(.n_drawn, big.mark = ","), " types drawn minus the ", .n_ver, " with a verified neuropeptide, read from the panel's sidecar. ",
                         "Results: 'a first description of the N DCV-rich types whose neuropeptide is unknown'. NOT discovery_types_total (3,217), ",
                         "which is the paper-wide discovery set over both connectomes by each dataset's threshold; this is the subset drawn in the appearance map."))
}
.inf <- "figures/figure_6/links/soma_dcv_influence_merged_banc_stats.txt"
if (!file.exists(.inf)) {
  warning("numbers.R: ", .inf, " ABSENT -- clusters_top_target_retrocerebral SKIPPED (carried forward).", call. = FALSE)
} else {
  .il <- grep("^\\|C[0-9]+ *\\|", readLines(.inf, warn = FALSE), value = TRUE)
  .ip <- do.call(rbind, lapply(strsplit(sub("^\\|", "", sub("\\|$", "", .il)), "\\|"), function(x) data.frame(
    cluster = trimws(x[1]), target = trimws(x[2]), score = suppressWarnings(as.numeric(x[3])), kind = trimws(x[4]), stringsAsFactors = FALSE)))
  .ip <- .ip[.ip$kind == "effector group" & is.finite(.ip$score), ]
}
.tev <- "data/derived/single_cell/threshold_evidence_variant.csv"
if (!file.exists(.tev)) {
  warning("numbers.R: ", .tev, " ABSENT -- rna_variant_* rows SKIPPED (carried forward). Run R/analysis/threshold_evidence_variant.R.", call. = FALSE)
} else {
  .tv <- .rd_csv(.tev, show_col_types = FALSE)
  .row <- function(lab) .tv[.tv$label == lab, ][1, ]
}


# --- vesicle size in raw-EM pixels ------------------------------
# ASB's sentence: "in an X,Y image, at 4 nanometer resolution, and with an average radius of XXX,
# that is only XXX pixels per vesicle."
#
# THREE THINGS THIS MEASURES, AND ONE IT DOES NOT.
#  - `equiv_diam` in the BANC vesicle-feature table is the circle-equivalent diameter of `area_max`
#    in the SAME units, verified: equiv_diam == 2*sqrt(area_max/pi) to a ratio of 1.000 and r = 1.
#  - Those units are 8 nm PIXELS, not nanometres. Traced to the producing pipeline rather than
#    assumed: dcv-segmentation `inference/configs/banc_888.yaml`, `global_dcvs.mip: [8, 8, 45]`.
#  - The sentence's 4 nm is the IMAGING resolution of the raw EM, which is the right number for
#    "how many pixels does a vesicle occupy in an X,Y image". The detector ran at 8 nm; the two
#    must not be conflated.
#  - WHAT IT IS NOT: a vesicle's 3-D diameter. 87.2% of the 51,456,929 detections (the pre-2026-10-21 table;
#    41,542,120 since its rebuild, and the cache below predates that) span a SINGLE
#    z-plane, so this is the cross-section of the detected DENSE CORE in one 45 nm section. It
#    comes out at 36 nm across, well under the 60-120 nm usually quoted for a fly DCV, and that
#    gap is expected from a random section through a sphere plus core-not-membrane segmentation.
#    THE DOC SENTENCE SAID "radius of a vesicle" AND SHOULD NOT HAVE: it is the width of a core cross-section.
#    STALE AS A WARNING, checked 2026-09-10 against doc_export_2026-09-09.json: the
#    phrase is GONE -- "radius of a vesicle", "radius of the vesicle", "vesicle radius" and
#    "diameter of a vesicle" all occur ZERO times, and so do "36 nm" and any `var/dcv_vesicle_size`
#    link. The sentence this guarded no longer exists in the Doc, which does not quote the
#    vesicle-size number at all. Kept as the RECORD of why the number is defined this way --
#    a cross-section, not a 3-D diameter -- and rewritten in the past tense so it stops
#    telling the next reader that the manuscript carries an error it does not.
#
# CACHED, because numbers.R is the LAST stage of build_paper.sh and runs every build. The source is
# 41,542,120 rows (51,456,929 when data/thresholds/dcv_vesicle_size.rds was cached -- so that cache is on the
# pre-rebuild table); the answer is one number. Delete data/thresholds/dcv_vesicle_size.rds to recompute.
.vf <- "data/derived/dcv_appearance/banc_dcv_vesicle_features.parquet"
.vc <- "data/thresholds/dcv_vesicle_size.rds"
if (file.exists(.vc) || file.exists(.vf)) {
} else {
  warning("neither ", .vc, " nor ", .vf, " exists -- dcv_mean_radius_nm and ",
          "dcv_pixels_per_vesicle NOT written. ",
          "The Doc sentence will show them as unresolved rather than stale.", call. = FALSE)
}

# ==== NUMBER AUDIT, 2026-10-14 ===============================================
# ASB: "All numbers that can come from our data, should do." The body, Methods and every legend were
# swept for numbers typed as plain text; each computed one is read here from the sidecar or table its
# producer writes. Parameters, literature values and names stay plain. Per-number decisions (anchor,
# action, source) are in manuscript/preprint/number_audit_2026-10-14.tsv.
if (exists("thr") && is.list(thr) && is.numeric(thr$threshold)) {
} else warning("numbers.R (audit 2026-10-14): `thr` not in scope -- fafb_dcv_rich_threshold_sci SKIPPED.", call. = FALSE)
# --- Body and Methods numbers that were typed as plain text (number audit, 2026-10-14) ---
# ASB: "All numbers that can come from our data, should do." Each row reads the table or sidecar
# the analysis writes; a missing source SKIPS its row with a warning, it never defaults.
local({
  rdcsv <- function(f) if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE) else {
    warning("numbers.R (audit 2026-10-14): ", f, " ABSENT -- its rows SKIPPED.", call. = FALSE); NULL }
  rd <- function(f) if (file.exists(f)) readLines(f, warn = FALSE) else {
    warning("numbers.R (audit 2026-10-14): ", f, " ABSENT -- its rows SKIPPED.", call. = FALSE); NULL }
  nth <- function(txt, pat, k = 1) {
    ln <- grep(pat, txt, value = TRUE)[1]
    if (is.na(ln)) { warning("numbers.R (audit 2026-10-14): no line matching ", pat, call. = FALSE); return(NA) }
    as.numeric(gsub(",", "", regmatches(ln, gregexpr("[0-9][0-9,]*\\.?[0-9]*", ln))[[1]][k]))
  }

  # Optic-lobe atlas arm (Methods, two further transcriptome arms)
  op <- rdcsv("data/single_cell/optic_type_np_expression_by_gene.csv")
  if (!is.null(op)) {
    ct <- unique(op$cell_type); 
  }
  oc <- rd("figures/figure_1/links/np_gene_dcv_correlation_combined_stats.txt")
  if (!is.null(oc)) df <<- add_row(df, "optic_atlas_types_with_dcv", nth(oc, "^\\s*OPTIC n = "), "auto",
                                   "Named optic-lobe atlas types that carry a connectome soma DCV measure. Methods.")

  # Mushroom-body bulk arm (Aso et al. 2019)
  # computed from the panel's inputs (.mb_arm(), R/text/numbers_orphan_panels.R), not its sidecar

  # Ambient-RNA audit: curated neuropeptides whose positive cells mostly carry one read
  am <- rdcsv("data/derived/single_cell/ambient_transcript_audit.csv")
  # Figure 2: kind shares vs detection count as predictors of DCV-rich (cell-type-grouped CV)
  ja <- "data/derived/dcv_appearance/composition_vs_abundance_auc_k15_celltype.json"
  if (file.exists(ja)) {
    j <- jsonlite::fromJSON(ja)
  } else warning("numbers.R (audit 2026-10-14): ", ja, " ABSENT -- kind_share rows SKIPPED.", call. = FALSE)

  # Hand metrics whose FAFB and BANC cell-type means agree (the classifier's input set)
  hm <- rdcsv("data/derived/dcv_appearance/handmetric_cross_dataset_stability.csv")
  if (!is.null(hm)) df <<- add_row(df, "handmetric_cross_dataset_stable", sum(as.character(hm$beats_null) %in% c("True", "TRUE")), "auto",
                                   "Enriched hand metrics whose FAFB and BANC cell-type means agree beyond a shuffled null (the per-neuropeptide classifier's input). Not vesicle_metrics_side_robust. Methods.")

  # Introduction: the FAFB soma-detector mean DCV diameter, and its area in 4 nm pixels
  dd <- rdcsv("data/derived/dcv_appearance/dcv_diameter_summary.csv")
  if (!is.null(dd)) {
    f <- dd[dd$dataset == "fafb", ]
    if (nrow(f) == 1) {
    } else warning("numbers.R (audit 2026-10-14): no single fafb row in dcv_diameter_summary.csv", call. = FALSE)
  }
})

# --- Group A legend numbers (Figure 1, Figures S1-S7): plain-text values given a source --------
# Every value is READ from a machine-written sidecar or tracked table. A missing source or an
# unparseable line leaves the row ABSENT with a warning naming it -- never a typed fallback.
local({
  rd  <- function(f) if (file.exists(f)) readLines(f, warn = FALSE) else NULL
  miss <- function(what, src) warning("numbers.R (group A legends): ", what, " NOT written -- ",
                                      src, " absent or its anchor line not found.", call. = FALSE)
  # first number after a fixed prefix on the first line matching `pat`
  num_after <- function(txt, pat) {
    ln <- grep(pat, txt, value = TRUE)[1]
    if (is.na(ln)) return(NA_real_)
    as.numeric(regmatches(sub(pat, "", ln), regexpr("-?[0-9]+(\\.[0-9]+)?([eE][-+]?[0-9]+)?",
                                                    sub(pat, "", ln))))
  }
  csv <- function(f) if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else NULL
  # first integer after `pat`, thousands commas allowed (num_after() stops at the comma: "3,762" -> 3)
  int_after <- function(txt, pat) {
    ln <- grep(pat, txt, value = TRUE)[1]
    if (is.na(ln)) return(NA_real_)
    x <- sub(pat, "", ln)
    m <- regmatches(x, regexpr("[0-9][0-9,]*", x))
    if (!length(m)) return(NA_real_)
    as.numeric(gsub(",", "", m))
  }

  # ---- Figure 1(h): soma DCV vs whole-cell DCVs per presynapse, per FAFB cell type ------------
  f <- "figures/figure_1/links/soma_dcv_vs_presyn_dcv_fafb_stats.txt"   # panels_dcv_spatial_density.R
  s <- rd(f)
  n_ct <- if (is.null(s)) NA else int_after(s, "^Cell types: ")
  rho  <- if (is.null(s)) NA else num_after(s, "^Spearman per cell type: ")
  if (is.finite(n_ct)) df <<- add_row(df, "soma_density_vs_presyn_dcv_types_fafb", format(n_ct, big.mark = ","), "auto",
    "Number of FAFB cell types with at least 3 neurons that have a somatic DCV score and at least 20 presynapses, the points of the comparison of somatic DCV density with whole-cell DCVs per presynapse.") else
    miss("soma_density_vs_presyn_dcv_types_fafb", f)
  if (is.finite(rho)) df <<- add_row(df, "soma_density_vs_presyn_dcv_rho_fafb", sprintf("%.2f", rho), "auto",
    "Spearman rho, across FAFB cell types (at least 3 neurons with a somatic DCV score and at least 20 presynapses), between median somatic DCV density and median whole-cell DCVs per presynapse.") else miss("soma_density_vs_presyn_dcv_rho_fafb", f)
  r2 <- if (is.null(s)) NA else num_after(s, "^log-log R2 ")
  if (is.finite(r2)) df <<- add_row(df, "soma_density_vs_presyn_dcv_r2_fafb", sprintf("%.2f", r2), "auto",
    "R-squared of the log-log fit of median whole-cell DCVs per presynapse on median somatic DCV density, across FAFB cell types (at least 3 neurons with a somatic DCV score and at least 20 presynapses). Results.") else
    miss("soma_density_vs_presyn_dcv_r2_fafb", f)
  # the two inclusion floors (R/figures/panels_soma_vs_presyn_dcv.R: SPD_MIN_N, SPD_MIN_PRE), as the sidecar states them
  floor_of <- function(pat) { ln <- if (is.null(s)) NA else grep(pat, s, value = TRUE)[1]; if (is.na(ln)) NA_character_ else regmatches(ln, regexec(pat, ln))[[1]][2] }
  min_n <- floor_of("^Cell types: [0-9,]+ with >= ([0-9]+) such neurons")
  min_pre <- floor_of("^Neurons: [0-9,]+ with a soma DCV score and >= ([0-9]+) presynapses")
  if (!is.na(min_n)) df <<- add_row(df, "soma_density_vs_presyn_min_neurons_fafb", min_n, "auto",
    "Minimum number of qualifying neurons (somatic DCV score and at least 20 presynapses) for a FAFB cell type to enter the comparison of somatic DCV density with whole-cell DCVs per presynapse.") else
    miss("soma_density_vs_presyn_min_neurons_fafb", f)
  if (!is.na(min_pre)) df <<- add_row(df, "soma_density_vs_presyn_min_presyn_fafb", min_pre, "auto",
    "Minimum number of presynapses for a FAFB neuron to count in the comparison of somatic DCV density with whole-cell DCVs per presynapse.") else
    miss("soma_density_vs_presyn_min_presyn_fafb", f)
  # Exemplar cell-type tiles draw at most DCV_MARKER_MAX_POINTS detections (R/startup/theme.R; panels_chosen_cell_types.R).
  th <- readLines("R/startup/theme.R", warn = FALSE)
  mp <- regmatches(th, regexec("^DCV_MARKER_MAX_POINTS <- ([0-9]+)", th)); mp <- mp[lengths(mp) > 1]
  if (length(mp) == 1) df <<- add_row(df, "dcv_marker_max_points", format(as.numeric(mp[[1]][2]), big.mark = ","), "auto",
    "Maximum number of DCV detections drawn per exemplar cell-type image, FAFB and BANC; above it a uniform random sample of this size is drawn.") else
    warning("numbers.R: DCV_MARKER_MAX_POINTS not found once in R/startup/theme.R -- dcv_marker_max_points NOT written.", call. = FALSE)

  # ---- Figure 1(i): neuropil direct cell-DCV vs soma-imputed DCV --------------------------------
  f <- "figures/figure_1/links/cell_dcv_neuropil_direct_vs_soma_imputed_fafb_stats.txt"
  s <- rd(f)
  n_np <- if (is.null(s)) NA else int_after(s, "^Neuropils: ")
  rho  <- if (is.null(s)) NA else num_after(s, "^direct vs inferred \\(spearman\\): estimate = ")
  if (is.finite(n_np)) df <<- add_row(df, "neuropil_direct_vs_imputed_neuropils_fafb", n_np, "auto",
    "FAFB neuropils in the direct-vs-soma-imputed DCV comparison. Asset cell_dcv_neuropil_direct_vs_soma_imputed_fafb.") else
    miss("neuropil_direct_vs_imputed_neuropils_fafb", f)
  if (is.finite(rho)) df <<- add_row(df, "neuropil_direct_vs_imputed_rho_fafb", sprintf("%.2f", rho), "auto",
    paste("Spearman, per FAFB neuropil, of whole-cell DCVs per presynapse against presynapse-weighted mean",
          "soma DCV density. Asset cell_dcv_neuropil_direct_vs_soma_imputed_fafb.")) else
    miss("neuropil_direct_vs_imputed_rho_fafb", f)
  # BANC, brain + nerve cord: what figure 1(k) draws since 2026-11-02 (ASB). The two FAFB rows above stay for the
  # FAFB twin; their descriptions still say 1k until the page swaps (it falls back to FAFB until O2's table lands).
  f <- "figures/figure_1/links/cell_dcv_neuropil_direct_vs_soma_imputed_banc_stats.txt"
  s <- rd(f)
  n_np  <- if (is.null(s)) NA else int_after(s, "^Neuropils: ")
  n_vnc <- if (is.null(s)) NA else int_after(s, "^Nerve-cord neuropils: ")
  rho   <- if (is.null(s)) NA else num_after(s, "^direct vs inferred \\(spearman\\): estimate = ")
  if (is.finite(n_np)) df <<- add_row(df, "neuropil_direct_vs_imputed_neuropils_banc", n_np, "auto",
    "Number of BANC neuropils, brain and nerve cord, with at least 50,000 presynapses in the comparison of directly measured whole-cell DCVs per presynapse with soma-imputed DCV density.") else
    miss("neuropil_direct_vs_imputed_neuropils_banc", f)
  if (is.finite(n_vnc)) df <<- add_row(df, "neuropil_direct_vs_imputed_vnc_neuropils_banc", n_vnc, "auto",
    "Number of BANC nerve-cord neuropils (most synapses in the ventral nerve cord) in the comparison of directly measured whole-cell DCVs per presynapse with soma-imputed DCV density.") else
    miss("neuropil_direct_vs_imputed_vnc_neuropils_banc", f)
  if (is.finite(rho)) df <<- add_row(df, "neuropil_direct_vs_imputed_rho_banc", sprintf("%.2f", rho), "auto",
    "Spearman rho, across BANC neuropils (brain and nerve cord, at least 50,000 presynapses), between whole-cell DCVs per presynapse and the mean somatic DCV density of the neurons owning those presynapses.") else
    miss("neuropil_direct_vs_imputed_rho_banc", f)
  # SOURCE (2026-11-19): constant NP_MIN_PRE_BANC in R/figures/panels_dcv_spatial_density.R:1198 (ASB
  # 2026-11-02). AUTO CANDIDATE: read the constant (or its sidecar line) instead of typing it.
  df <<- add_row(df, "neuropil_direct_vs_imputed_min_presyn_banc", "50,000", "hardcoded",
    "Minimum number of presynapses for a BANC neuropil to enter the comparison of directly measured whole-cell DCVs per presynapse with soma-imputed DCV density. Methods.")

  # ---- Figure 1(m): genes in the whole-transcriptome hemilineage scan ---------------------------
  f <- "figures/figure_1/links/hemilineage_gene_scan_volcano_singlecell_stats.txt"   # python/single_cell/hemilineage_dcv_gene_scan.py
  s <- rd(f)
  ln  <- if (is.null(s)) NA else grep("^[0-9,]+ genes x [0-9]+ VNC hemilineages", s, value = TRUE)[1]
  n_g <- if (is.na(ln)) NA else as.numeric(gsub(",", "", sub(" genes x.*", "", ln)))
  if (is.finite(n_g)) df <<- add_row(df, "genes_scanned", format(n_g, big.mark = ","), "auto",
    "Number of genes tested in the nerve-cord hemilineage scan of the Cachero et al. 2026 single-cell atlas, genes detected in at least 5% of cells in at least half of the hemilineages.") else
    miss("genes_scanned", f)

  # ---- S4(e): gene ontology rank test over the same scan --------------------------------------
  # No q < 0.05 count (ASB 2026-11-19): the paper reports the ranking as a trend and claims neither
  # significance nor its absence; s4e_go_terms_q05 (447 under the retired gene-level test, 0 under the permutation null)
  # is retired.
  f <- "data/derived/single_cell/hemilineage_gene_scan_go_rank.csv"   # python/single_cell/go_rank_enrichment_gene_scan.py
  go <- if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else NULL
  if (!is.null(go) && nrow(go) > 0) {
    df <<- add_row(df, "go_terms_tested", format(nrow(go), big.mark = ","), "auto",
      "Number of Gene Ontology terms tested (10 to 500 scanned genes annotated, FlyBase annotations propagated up is_a and part_of) in a rank test of member versus non-member gene Spearman rho with median BANC somatic DCV density across nerve-cord hemilineages (Cachero et al. 2026), with P values from 10,000 permutations. Methods.")
  } else {
    miss("go_terms_tested", f)
  }

  # ---- S1(e): reviewed somata and reviewed cell types behind the two ROC curves --------------
  f <- "figures/figure_1/links/soma_dcv_review_roc_fafb_stats.txt"
  s <- rd(f)
  n_neu <- if (is.null(s)) NA else num_after(s, "^Per NEURON: n = ")
  n_ct  <- if (is.null(s)) NA else num_after(s, "^Per CELL TYPE.*: n = ")
  if (is.finite(n_neu)) df <<- add_row(df, "review_roc_neurons", format(n_neu, big.mark = ","), "auto",
    "Number of FAFB neurons whose somata were scored yes or no for DCVs by a human reviewer, entering the per-neuron ROC analysis of somatic DCV density.") else miss("review_roc_neurons", f)
  if (is.finite(n_ct)) df <<- add_row(df, "review_roc_celltypes", format(n_ct, big.mark = ","), "auto",
    "Number of FAFB cell types with at least 2 reviewed neurons (positive when at least half are scored yes) entering the per-cell-type ROC analysis of somatic DCV density.") else
    miss("review_roc_celltypes", f)

  # ---- S1(l): left/right reproducibility of the visual-column DCV maps -------------------------
  # COMPUTED (2026-10-25) by .ol_column_lr() (R/text/numbers_orphan_panels.R), which evaluates the
  # producer's pure ol_column_dcv_table(write = FALSE) and .ol_lr_rho() from
  # panels_ol_column_dcv.R; no longer parsed from cell_dcv_ol_column_map_fafb_stats.txt.
  f <- "R/figures/panels_ol_column_dcv.R (inputs data/fafb/column_assignment.csv.gz, data/cache/dcv_counts.rds, fafb.meta)"
  ol <- .ol_column_lr()
  r_cell <- ol$cell; r_soma <- ol$soma; r_den <- ol$soma_den
  if (is.finite(r_cell)) df <<- add_row(df, "ol_column_lr_rho_cell", sprintf("%.2f", r_cell), "auto",
    paste("Left-right Spearman of the FAFB visual-column map of mean whole-cell-model DCV count per",
          "neuron, over columns present in both eyes. Passes its own denominator control.",
          "Producer panels_ol_column_dcv.R.")) else miss("ol_column_lr_rho_cell", f)
  if (is.finite(r_soma)) df <<- add_row(df, "ol_column_lr_rho_soma", sprintf("%.2f", r_soma), "auto",
    paste("The same left-right Spearman for the SOMA-model map; compare it with",
          "ol_column_lr_rho_soma_denominator (neurons per column), the bar it must clear. Quoted nowhere. Producer panels_ol_column_dcv.R.")) else
    miss("ol_column_lr_rho_soma", f)
  if (is.finite(r_den)) df <<- add_row(df, "ol_column_lr_rho_soma_denominator", sprintf("%.2f", r_den), "auto",
    paste("Left-right Spearman of the soma-model map's DENOMINATOR (neurons per column), the bar the",
          "soma-model rho must clear. Computed by the producer; the drawn subtitle types its own",
          "figure, which can disagree. Producer panels_ol_column_dcv.R.")) else
    miss("ol_column_lr_rho_soma_denominator", f)

  # ---- S4(f): fold error of the Nplp1 switch term and of the processing-trio rule --------------
  f <- "figures/figure_1/links/rule_candidates_by_region_stats.txt"
  s <- rd(f)
  i0 <- if (is.null(s)) NA else grep("^AS FOLD OF THE OBSERVED RATE", s)[1]
  ln <- if (is.na(i0)) NA else grep("^  Nplp1 ", s[i0:length(s)], value = TRUE)[1]
  if (!is.na(ln)) {
    fo <- as.numeric(regmatches(ln, gregexpr("[0-9]+\\.[0-9]+(?=x)", ln, perl = TRUE))[[1]])
    if (length(fo) == 3 && all(is.finite(fo)) && all(fo > 0)) {
      df <<- add_row(df, "nplp1_max_fold_error", sprintf("%.1f", max(pmax(fo, 1 / fo))), "auto",
        paste("Largest fold error, over the three regions, of the Nplp1-detected rate (depth-matched,",
              "2,817 UMI) against the connectome's DCV-rich rate. Link span",
              "is the number before '-fold'. Legend; asset rule_candidates_by_region."))
    } else miss("nplp1_max_fold_error (fold line unparseable)", f)
  } else miss("nplp1_max_fold_error", f)

  f <- "data/derived/single_cell/cord_rule_transfer.csv"
  d <- csv(f)
  r <- if (is.null(d)) NULL else d[d$rule_gene == "amon+Pal2+7B2 (geo. mean) detected [>= 2 of 3]" &
                                    d$apply_region == "optic lobe", , drop = FALSE]
  if (!is.null(r) && nrow(r) == 1 && is.finite(r$predicted_frac_pooled) && r$observed_region_rate > 0) {
    df <<- add_row(df, "trio_optic_overcall_fold",
                   sprintf("%.1f", r$predicted_frac_pooled / r$observed_region_rate), "auto",
      paste("Optic-lobe over-call of the processing-trio rule (>= 2 of amon, Pal2, 7B2 detected at",
            "2,817 UMI): predicted neuropeptidergic share of Kurmangaliyev optic cells over BANC's",
            "optic-lobe DCV-rich rate. Legend ('the processing rules over-call the optic",
            "lobe N-fold'); source python/single_cell/three_region_rule_calibration.py."))
  } else miss("trio_optic_overcall_fold", f)

  # ---- S5(i): birth-order test on Nplp1 detection, depth-matched -------------------------------
  # NOT birthtime_peptide_score_paired_p: that row tests pep_sum MEDIANS; the panel tests per-hemilineage
  # MEANS of Nplp1 detected after thinning to 2,817 UMI. Primary cells are sequenced deeper, so native
  # depth overstated this (P 5.1e-5 native, until 2026-11-04). Every thinned test ran over seeds 1-100:
  # the unsuffixed row is the MEDIAN over seeds, the row to quote; _min and _max are the spread; _seed1 is
  # the draw the panel shows. Read from the tracked table, so this works where the atlas is absent.
  f <- "data/derived/single_cell/cachero_birthtime_nplp1_thinning.csv"
  d <- csv(f)
  if (!is.null(d) && all(c("scope", "depth", "seed", "p", "n_hemilineages") %in% names(d))) {
    d <- d[as.character(d$depth) == "2817", , drop = FALSE]
    fmt_p <- function(x) formatC(signif(x, 2), digits = 2, format = "fg", flag = "#")
    arms <- list(list(scope = "all stages", suffix = "", what = "pooled over stages"),
                 list(scope = "6", suffix = "_6h", what = "at 6 h after puparium formation"),
                 list(scope = "24", suffix = "_24h", what = "at 24 h after puparium formation"),
                 list(scope = "36", suffix = "_36h", what = "at 36 h after puparium formation"),
                 list(scope = "48", suffix = "_48h", what = "at 48 h after puparium formation"))
    for (arm in arms) {
      x <- d[as.character(d$scope) == arm$scope, , drop = FALSE]
      if (!nrow(x) || !all(is.finite(x$p))) { miss(paste0("birthtime_nplp1_paired_p", arm$suffix), f); next }
      nm <- paste0("birthtime_nplp1_paired_p", arm$suffix)
      base <- paste("Wilcoxon signed-rank P, primary vs secondary, on the per-hemilineage share of cells with",
                    "Nplp1 detected after thinning to 2,817 UMI,", arm$what, "(Cachero 2026, hemilineages with",
                    ">= 20 cells in both classes). Legend; asset birthtime_peptide_score_singlecell.")
      df <<- add_row(df, nm, fmt_p(stats::median(x$p)), "auto", sprintf(paste(
        "Median over %d thinning seeds of the Wilcoxon signed-rank P comparing primary and secondary neurons in the per-hemilineage",
        "share of cells with Nplp1 detected after thinning to 2,817 UMI, %s (Cachero et al. 2026; hemilineages with at least 20 cells",
        "in both classes)."), nrow(x), sub("pooled over stages", "pooled over developmental stages", arm$what)))
      df <<- add_row(df, paste0(nm, "_min"), fmt_p(min(x$p)), "auto", paste("Smallest P over thinning seeds.", base))
      df <<- add_row(df, paste0(nm, "_max"), fmt_p(max(x$p)), "auto", paste("Largest P over thinning seeds.", base))
      df <<- add_row(df, paste0(nm, "_seed1"), fmt_p(x$p[x$seed == 1]), "auto", paste("Seed 1, the draw the panel shows.", base))
      df <<- add_row(df, paste0("birthtime_nplp1_paired_n", arm$suffix), sprintf("%d", x$n_hemilineages[x$seed == 1]), "auto",
                     paste("Hemilineages in the paired test,", arm$what, "(seed 1)."))
    }
    x <- d[as.character(d$scope) == "all stages", , drop = FALSE]
    if (nrow(x)) {
      df <<- add_row(df, "birthtime_nplp1_thinning_seeds", sprintf("%d", nrow(x)), "auto",
                     "Number of random thinning seeds (each thinning Cachero et al. 2026 nerve-cord cells to 2,817 UMI) over which the median Wilcoxon P for primary versus secondary Nplp1 detection is taken.")
    }
  } else miss("s5i_birthtime_nplp1_* rows", f)

  # ---- S4(k): gene-pool sizes that cap the pooled count ----------------------------------------
  f <- "figures/figure_1/links/s3f_pooled_pmf_stats.txt"
  s <- rd(f)
  tl <- if (is.null(s)) character(0) else grep("^\\|[0-9]+ *\\|", s, value = TRUE)
  if (length(tl)) {
    cells <- lapply(strsplit(tl, "\\|"), trimws)
    tb <- data.frame(arm = vapply(cells, `[`, "", 3), group = vapply(cells, `[`, "", 4),
                     pool = as.numeric(vapply(cells, `[`, "", 5)), stringsAsFactors = FALSE)
    rng <- function(x) if (min(x) == max(x)) sprintf("%d", min(x)) else sprintf("%d-%d", min(x), max(x))
    fly <- tb$pool[tb$group == "fly"]
    ins <- tb$pool[tb$group == "sp" & !grepl("spider", tb$arm)]
    if (length(fly) && all(is.finite(fly))) df <<- add_row(df, "fly_gene_pool_range", rng(fly), "auto",
      "Range, over the five Drosophila single-cell atlases analyzed, of the number of genes in the pooled neuropeptide cargo and DCV machinery gene set, which caps the per-cell count of detected genes.") else miss("fly_gene_pool_range", f)
    if (length(ins) && all(is.finite(ins))) df <<- add_row(df, "insect_gene_pool_range", rng(ins), "auto",
      "Range, over the ant, honeybee and mosquito single-cell atlases, of the number of genes in the pooled neuropeptide cargo and DCV machinery gene set, which caps the per-cell count of detected genes.") else miss("insect_gene_pool_range", f)
  } else miss("s4k_* gene-pool rows", f)

  # ---- S6(b): receptor co-detection rate among the significant autocrine pairs ----------------
  f <- "data/derived/single_cell/allen_autocrine_pairs.csv"
  d <- csv(f)
  if (!is.null(d) && all(c("obs_over_exp", "p_hypergeom_enriched", "frac_pep_cells_with_receptor") %in% names(d))) {
    d <- d[is.finite(d$obs_over_exp) & d$obs_over_exp > 0, , drop = FALSE]   # the drawn pairs
    sg <- d$frac_pep_cells_with_receptor[d$p_hypergeom_enriched < 0.05]
    if (length(sg)) {
      q <- stats::quantile(sg, c(0.25, 0.75), names = FALSE)
      df <<- add_row(df, "sig_pair_codetection_iqr", sprintf("%.0f-%.0f%%", 100 * q[1], 100 * q[2]), "auto",
        paste("Interquartile range, over the autocrine pairs significant at hypergeometric P < 0.05",
              "(Allen central brain, raw counts), of the share of peptide-expressing cells that also",
              "carry the receptor. Legend ('on co-detection rates of N%'); asset",
              "np_autocrine_pairs_singlecell."))
    } else miss("sig_pair_codetection_iqr (no significant pairs)", f)
  } else miss("sig_pair_codetection_iqr", f)

  # ---- S7(a,b): optic-lobe DCV-rich types, transcriptome coverage, T1 corazonin ----------------
  f <- "data/derived/optic_lobe/optic_dcv_rich_subjects.csv"
  d <- csv(f)
  if (!is.null(d)) {
    keep <- d[d$fafb_n >= 5 & d$banc_n >= 5, , drop = FALSE]   # ODS_MIN_N, panels_optic_dcv_supplement.R
    df <<- add_row(df, "optic_dcv_rich_types", nrow(keep), "auto",
      paste("Optic-lobe intrinsic cell types DCV-rich in BOTH connectomes with >= 5 neurons in each",
            "(ODS_MIN_N). Legend; source R/process/compute_optic_dcv_subjects.R."))
    oz <- csv("data/derived/optic_lobe/ozel_adult_type_expression.csv")
    mp <- csv("data/derived/optic_lobe/optic_type_atlas_map.csv")
    v1 <- csv("data/derived/optic_lobe/kurmangaliyev_v11a_type_expression.csv")
    if (!is.null(oz) && !is.null(mp) && !is.null(v1)) {
      has <- vapply(keep$cell_type, function(t) {
        if (t %in% oz$cell_type) return(TRUE)
        a <- mp$atlas_type2[mp$connectome_type == t]
        length(a) > 0 && any(v1$type2 == a[1])
      }, logical(1))
      df <<- add_row(df, "optic_dcv_rich_types_no_transcriptome", sum(!has), "auto",
        paste("Of optic_dcv_rich_types, how many reach neither Ozel's adult atlas nor a mapped",
              "Kurmangaliyev V1.1a type, mirroring .ods_expr()'s lookup order."))
    } else miss("optic_dcv_rich_types_no_transcriptome", "an Ozel / atlas-map / V1.1a table")
  } else miss("optic_dcv_rich_types", f)

  f <- "data/derived/optic_lobe/ozel_adult_type_expression.csv"
  oz <- csv(f)
  x <- if (is.null(oz)) NULL else oz[oz$cell_type == "T1" & oz$gene == "Crz", , drop = FALSE]
  if (!is.null(x) && nrow(x) >= 1 && is.finite(x$det_pct[1])) {
    df <<- add_row(df, "t1_crz_ozel_adult_pct", sprintf("%.1f%%", x$det_pct[1]), "auto",
      paste(sprintf("Share of T1 nuclei detecting corazonin (Crz) in Ozel's ADULT optic-lobe atlas (n = %s",
                    format(x$n_cells[1], big.mark = ",")),
            "nuclei). NOT t1_crz_frac, which is Kurmangaliyev's developmental atlas.",
            "Legend; asset optic_peptide_no_dcv_fafb."))
  } else miss("t1_crz_ozel_adult_pct", f)
})

# --- Group B: Figure 2 and Figures S8-S11 legend numbers (numaudit, 2026-10-14) ---------------
# Every value is READ from the sidecar its panel's producer writes; a missing file or line leaves
# the row ABSENT with a warning naming it, never a typed fallback. Formats follow the legend text.
local({
  rd <- function(f) {
    if (file.exists(f)) return(readLines(f, warn = FALSE))
    warning("numbers.R group B: ", f, " ABSENT -- its rows are NOT written.", call. = FALSE)
    NULL
  }
  # first line matching `pat`, or NA with a warning naming file + pattern
  ln <- function(txt, pat, src) {
    if (is.null(txt)) return(NA_character_)
    x <- grep(pat, txt, value = TRUE)
    if (!length(x)) { warning("numbers.R group B: no line matching '", pat, "' in ", src, call. = FALSE); return(NA_character_) }
    x[1]
  }
  # capture group 1 of `re` in string s (NA if s is NA or no match)
  cap <- function(s, re) {
    if (is.na(s) || !grepl(re, s, perl = TRUE)) return(NA_character_)
    sub(paste0("^.*?", re, ".*$"), "\\1", s, perl = TRUE)
  }
  num  <- function(x) suppressWarnings(as.numeric(gsub(",", "", x)))
  big  <- function(x) if (is.na(x)) NA_character_ else format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  pct0 <- function(x) if (is.na(x)) NA_character_ else sprintf("%.0f%%", x)          # x already in %
  put <- function(name, value, desc) {
    if (is.na(value)) { warning("numbers.R group B: ", name, " NOT written (source value missing).", call. = FALSE); return(invisible()) }
    df <<- add_row(df, name, value, "auto", desc)
  }
  L  <- "figures/figure_2/links/"
  LC <- L   # the fafbcell stats moved here when figure_2_cell/ was retired, 2026-10-18 (ASB)
  # RE-POINTED 2026-10-29: each row reads the sidecar of the asset its page DRAWS, per the page
  # manifests (figures/figure_2/figure_2.manifest.json, figure_S11.manifest.json). After the redesign the
  # plane-choice / metric-anatomy / metric-vector panels are S11(c)-(e) on _banccelldark3 (BANC whole cell), and
  # figure 2(b)-(e) draw _banccelldark3 too; the un-suffixed sidecars were the retired BANC-soma family.
  B3 <- "_banccelldark3"

  # ---- Figure 2 ---------------------------------------------------------------------------------
  f <- paste0(L, "dcv_plane_choice", B3, "_stats.txt"); s <- rd(f)
  put("sections_corpus_dcvs_million",
      { n <- num(cap(ln(s, "^corpus: ", f), "^corpus: (\\d+) vesicles")); if (is.na(n)) NA_character_ else sprintf("%.1f million", n / 1e6) },
      "BANC whole-cell DCVs (3D vesicles, after collapsing section rows) over which sections-per-DCV is counted, in millions. Legend; asset dcv_plane_choice_banccelldark3.")
  put("single_section_pct",
      pct0(num(cap(ln(s, "^sections=1: ", f), "^sections=1: ([0-9.]+)%"))),
      "Percentage of BANC whole-cell DCVs detected on a single EM section (of all DCVs in the corpus). Legend; asset dcv_plane_choice_banccelldark3.")

  # ---- Methods "Per-DCV measurements", whole cell (request H.1, 2026-11-02) --------------------------------------
  # Computed from the CORPUS SUMMARY the S11(c) sidecar is itself derived from (figure5_plane_choice.py
  # --suffix _banccelldark3 writes it: one row per sections-spanned value, z_extent bincount over every detection),
  # not by parsing the sidecar (ASB's rule). section rows = sum(sections x n_vesicles).
  f <- "data/derived/dcv_appearance/sections_per_dcv_banccelldark3.csv"
  h <- if (file.exists(f)) .rd_csv(f) else { warning("numbers.R group B: ", f, " ABSENT -- f2wc_* rows NOT written.", call. = FALSE); NULL }
  if (!is.null(h)) {
    n_det <- sum(as.numeric(h$n_vesicles)); 
  }

  # ---- Step 2g: grouping cell types by their DCV distributions (O2 script fig2_step2g/RESULTS.md; none passed) ----------
  f <- "data/derived/dcv_appearance/clustering_screen_joint_leaderboard.csv"
  lb <- if (file.exists(f)) .rd_csv(f) else { warning("numbers.R group B: ", f, " ABSENT -- fig2_typegroup_* rows NOT written.", call. = FALSE); NULL }
  if (!is.null(lb)) {
    pp <- toupper(as.character(lb$pass_pass)) == "TRUE"
  }

  f <- paste0(L, "dcv_metric_anatomy", B3, "_stats.txt"); s <- rd(f)

  f <- paste0(L, "dcv_metric_vector_banccellcore3_stats.txt"); s <- rd(f)   # figure 2(a)'s 14-measurement fit

  f <- "data/derived/dcv_appearance/appearance_space_fafbcellcore3_full.json"   # FAFB refit: the same 14 measurements as BANC's fit
  if (file.exists(f)) put("side_robust_metrics_n", length(jsonlite::fromJSON(f)$features),
      "Hand metrics of the FAFB final placement-class fit (fafbcellcore3, 14 classes), the same measurements as BANC's (hand_metrics_n). Methods.") else warning("numbers.R: ", f, " ABSENT -- side_robust_metrics_n NOT written.", call. = FALSE)
  f <- "data/derived/dcv_appearance/appearance_space_banccellcore3_full.json"
  if (file.exists(f)) put("hand_metrics_n", length(jsonlite::fromJSON(f)$features),
      "Hand metrics of the BANC final placement-class fit (banccellcore3, 20 classes). Methods.") else warning("numbers.R: ", f, " ABSENT -- hand_metrics_n NOT written.", call. = FALSE)

  f <- paste0(L, "example_neuron", B3, "_stats.txt"); s <- rd(f)
  if (!is.null(s)) {
    i <- grep("^\\[l-LNv\\]", s)
    v <- if (length(i)) cap(ln(s[i:length(s)], "^n_detections: ", f), "^n_detections: (\\d+)") else NA_character_
    # s-LNv block precedes l-LNv, so bound the search to it rather than take the file's first n_detections
    i <- grep("^\\[s-LNv\\]", s); j <- grep("^\\[l-LNv\\]", s)
    v <- if (length(i) && length(j) && j[1] > i[1])
           cap(ln(s[i[1]:(j[1] - 1)], "^n_detections: ", f), "^n_detections: (\\d+)") else NA_character_
  }

  f <- paste0(L, "heatmap_classes_metrics", B3, "_stats.txt"); s <- rd(f)

  # RE-POINTED 2026-10-29: figure 2(j) is celltype_embedding_supcon_banc; its motor concentration
  # p replaces the max of the old embedding's motor and neuroendocrine p (figure_2_cluster_identity_stats.txt, which
  # describes the communities S10 still draws). Visceral/circulatory types are NOT concentrated there (p 0.38).
  f <- paste0(L, "celltype_embedding_supcon_banc_stats.txt"); s <- rd(f)
  if (!is.null(s)) {
    el <- ln(s, "^efferent concentration", f)
  }

  # ---- Figure S8 --------------------------------------------------------------------------------
  f <- paste0(L, "metric_dual_robustness_stats.txt"); s <- rd(f)

  f <- paste0(L, "bilateral_class_validation_stats.txt"); s <- rd(f)
  k <- ln(s, "^K: ", f)
  # The same ratio under the name the Results' "[0.29] times" sentence links (page now S9c, asset
  # bilateral_class_validation). The Results said "a third"; the measured ratio is 0.29.

  f <- paste0(L, "review_class_composition_stats.txt"); s <- rd(f)

  # COMPUTED (2026-10-25) from the producer's per-type rank table (tight block) by
  # .pilot_lr_counts() (R/text/numbers_orphan_panels.R), no longer parsed from the
  # pilot_lr_similarity_wide_ctx _panel_stats sidecar. NULL (warned) skips all four rows.
  pl <- .pilot_lr_counts()
  if (!is.null(pl)) {
    x <- pl$k; n <- pl$n; z <- qnorm(0.975)
    ph <- x / n; 
  }

  # ---- Figure S9 --------------------------------------------------------------------------------
  f <- paste0(L, "umap_quad_known_peptide_banc_stats.txt"); s <- rd(f)
  o <- ln(s, "^octopamine ground truth", f)

  f <- paste0(L, "umap_quad_dcv_rich_banc_stats.txt"); s <- rd(f)

  f <- paste0(L, "umap_quad_metric_equiv_diam_banc_stats.txt"); s <- rd(f)

  f <- paste0(L, "umap_quad_region_side_banc_stats.txt"); s <- rd(f)
  reg <- function(r) {
    a <- num(cap(ln(s, paste0("^\\s+", r, ", left: "),  f), ": ([0-9,]+) neurons"))
    b <- num(cap(ln(s, paste0("^\\s+", r, ", right: "), f), ": ([0-9,]+) neurons"))
    big(a + b)
  }

  # ---- Figure S10 -------------------------------------------------------------------------------
  f <- paste0(L, "cluster_identity_density_banc_stats.txt"); s <- rd(f)
  # The community NUMBER is a Leiden label, so a re-cut renames it (5 -> 4 on 2026-10-27, when the embedding
  # was re-cut on the current threshold); the legend links it rather than typing it.

  f <- paste0(L, "cluster_identity_super_class_banc_stats.txt"); s <- rd(f)
  m <- ln(s, "^motor community \\d+: ", f)
  te <- ln(s, "^top enrichments: ", f)

  f <- paste0(LC, "figure_2_appearance_map_corpus_fafbcell_stats.txt"); s <- rd(f)

  # BANC kinds with an agreeing FAFB WHOLE-CELL counterpart (2026-10-15). The Results quoted SEVEN;
  # that 7 is figure5cell_class_correspondence_fafb.json -- the FAFB SOMA vocabulary (22 classes,
  # 7 mutual pairs, 7/7 agree), whose page was retired (PROVENANCE). The whole-cell run is
  # the _fafbcell file: 10 mutual pairs, 1 beating the metric-permutation null, error status
  # agreeing on 6 against a per-pair chance of 0.60. Read the whole-cell value, not the soma one.
  fj <- "data/derived/dcv_appearance/class_correspondence_fafbcell.json"
  cj <- if (file.exists(fj)) tryCatch(jsonlite::fromJSON(fj), error = function(e) { warning("numbers.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL }) else NULL
  if (is.null(cj)) warning("numbers.R group B: ", fj, " ABSENT/unreadable -- fafbcell_kinds_agree NOT written.", call. = FALSE)

  f <- paste0(LC, "review_class_composition_fafbcell_stats.txt"); s <- rd(f)
  sh <- ln(s, "^non-NP share: ", f)

  f <- "figures/figure_3/links/cell_dcv_class_compartments_fafb_stats.txt"; s <- rd(f)   # S12d, the same analysis on the 30-class fit
  put("fafbcell_class_compartment_neurons", cap(ln(s, "^neurons: ", f), "^neurons: ([0-9,]+);"), "Number of FAFB neurons in the analysis of observed over expected whole-cell DCV counts by DCV appearance class and neuronal compartment. Methods.")

  f <- paste0(LC, "bilateral_class_validation_fafbcell_stats.txt"); s <- rd(f)

  f <- paste0(LC, "class_enrichment_controls_fafbcell_stats.txt"); s <- rd(f)

  # ---- Figure S10 -------------------------------------------------------------------------------
  f <- paste0(L, "peptide_class_matrices", B3, "_stats.txt"); s <- rd(f)   # S11 draws the _banccelldark3 asset (manifest)
})

# --- Figures 3, 4 and S12-S18: legend numbers that were plain text (numaudit group C, 2026-10-14) ---
# Every value is READ from a sidecar its builder writes (or a tracked data table), never typed.
# A missing file or an unmatched line leaves the row ABSENT with a warning naming it; the Doc
# then shows the link red, which is the correct failure.
local({
  rd <- function(f) {
    if (!file.exists(f)) { warning("numbers.R [group C]: ", f, " ABSENT -- its rows NOT written.", call. = FALSE); return(NULL) }
    paste(readLines(f, warn = FALSE), collapse = "\n")
  }
  # i-th capture group of the first match of `pat` in `txt`; NA (with a warning) when absent.
  grab <- function(txt, pat, i = 1, what = pat) {
    if (is.null(txt)) return(NA_character_)
    m <- regmatches(txt, regexec(pat, txt, perl = TRUE))[[1]]
    if (length(m) < i + 1) { warning("numbers.R [group C]: no match for '", what, "' -- row NOT written.", call. = FALSE); return(NA_character_) }
    m[i + 1]
  }
  put <- function(name, value, desc) {
    if (length(value) != 1 || is.na(value) || !nzchar(value)) return(invisible(NULL))
    df <<- add_row(df, name, value, "auto", desc)
  }
  num <- function(x) as.numeric(gsub(",", "", x))
  L3 <- "figures/figure_3/links/"
  L4 <- "figures/figure_6/links/"   # trailing slash (restored 2026-11-01: missing since the 10-25 swap, so every L4 row was carried forward stale): every use is paste0(L4, "<file>") (lost in the 10-25 swap)
  # ---------------- Figure 3 ----------------
  # (d) transit excess -- read from the labs subtitle, which prints the medians at the legend's 3 dp
  # (the _stats.txt carries 4 dp, and re-rounding +0.0575 there can land on +0.057).
  tl <- rd(paste0(L3, "cell_dcv_transit_excess_fafb.labs.tsv"))
  put("transit_excess_arm_neurons_min", grab(tl, "between ([0-9,]+) and ([0-9,]+) neurons", 1),
      "Smallest number of FAFB neurons in any compartment of the whole-cell DCV transit-excess comparison (neurons with a missing value for a compartment are dropped from it).")
  put("transit_excess_arm_neurons_max", grab(tl, "between ([0-9,]+) and ([0-9,]+) neurons", 2),
      "Largest number of FAFB neurons in any compartment of the whole-cell DCV transit-excess comparison.")
  for (a in list(c("perisomatic", "perisomatic"), c("primary neurite", "primary_neurite"),
                 c("linker", "linker"), c("axon", "axon"), c("dendrite", "dendrite")))
    put(paste0("f3d_transit_median_", a[2]),
        grab(tl, paste0("\\b", a[1], " ([+-][0-9.]+) \\("), 1, what = paste("transit median", a[1])),
        sprintf(paste("Median per-neuron excess of the off-presynapse DCV pool on soma-to-presynapse traffic-bearing",
                      "cable over a cable-volume x soma-distance model, %s arm (FAFB cell DCV v2). Signed; quote with",
                      "its sign. Legend."), a[1]))

  # (e) demand scaling P values (the rhos are demand_scaling_rho_axon/dend_fafb, already rows)
  ds <- rd(paste0(L3, "cell_dcv_demand_scaling_fafb_stats.txt"))
  pa <- grab(ds, "\\n\\s*axon\\s+rho [+-][0-9.]+\\s+P = ([0-9.eE+-]+)", 1, "demand scaling axon P")
  pd <- grab(ds, "\\n\\s*dendrite\\s+rho [+-][0-9.]+\\s+P = ([0-9.eE+-]+)", 1, "demand scaling dendrite P")
  if (!is.na(pa)) put("demand_scaling_p_axon", sprintf("%.0e", as.numeric(pa)),
      "P value of the partial Spearman correlation, across FAFB neurons, between a neuron's axonal whole-cell DCV count away from presynapses and its axonal presynapse count, with log10 axonal cable length partialled out of both, to 1 significant figure.")
  if (!is.na(pd)) put("demand_scaling_p_dend", sprintf("%.0e", as.numeric(pd)),
      "P value of the partial Spearman correlation, across FAFB neurons, between a neuron's dendritic whole-cell DCV count away from presynapses and its dendritic presynapse count, with log10 dendritic cable length partialled out of both, to 1 significant figure.")

  # (f) cluster share by type: R/text/numbers_dcv_packets.R since 2026-11-08 (packets)

  # (g) partner load
  pl <- rd(paste0(L3, "cell_dcv_partner_load_fafb_stats.txt"))
  put("partner_load_connections", grab(pl, "Connections \\(>= 10 synapses[^:]*: ([0-9,]+) over", 1, "partner load connections"),
      "Connections (one presynaptic neuron onto one partner cell type in one compartment, >= 10 synapses) behind the mean-DCV-load panel. FAFB cell DCV.")
  put("partner_load_neurons", grab(pl, "Connections \\(>= 10 synapses[^:]*: [0-9,]+ over ([0-9,]+) neurons", 1, "partner load neurons"),
      "Number of FAFB presynaptic neurons contributing connections (one presynaptic neuron onto one partner cell type in one compartment, at least 10 synapses) to the mean whole-cell DCV load analysis.")
  fa <- grab(pl, "axon median ([0-9.]+)-fold \\(n", 1, "partner load axon fold")
  fd <- grab(pl, "-fold \\(n = [0-9]+\\), dendrite ([0-9.]+)-fold \\(n", 1, "partner load dendrite fold")
  if (!is.na(fa)) put("partner_spread_axon", sprintf("%.2f", as.numeric(fa)),
      "Median over neurons of the p90/p10 spread of mean DCV load across a neuron's partner types, AXON. Fold; '-fold' sits outside the link.")
  if (!is.na(fd)) put("partner_spread_dend", sprintf("%.2f", as.numeric(fd)),
      "Same, DENDRITE. Legend.")

  # (i) axon/dendrite load channel
  ch <- rd(paste0(L3, "cell_dcv_axon_dendrite_channel_fafb_stats.txt"))
  put("axon_dend_channel_types", grab(ch, "Types plotted: ([0-9,]+)", 1, "channel types plotted"),
      "Number of FAFB cell types in the axon-to-dendrite ratio of presynaptic whole-cell DCV load (at least 8 neurons each with at least 100 own detections, DCVs in axon or dendrite, finite dendritic load).")
  tlo <- grab(ch, "Bands: DCV- <= ([0-9.]+)", 1, "channel lower tertile")
  thi <- grab(ch, "DCV\\+ >= ([0-9.]+) -- the pooled tertiles", 1, "channel upper tertile")
  if (!is.na(tlo)) put("ad_load_tertile_lo", sprintf("%.2f", as.numeric(tlo)),
      "Lower pooled tertile of compartment presynaptic DCV load (DCV per um3): the DCV- band edge. From dcv_load_channel_calibration.py's lo_band via the sidecar of asset cell_dcv_axon_dendrite_channel_fafb. Methods (axon/dendrite load).")
  if (!is.na(thi)) put("ad_load_tertile_hi", sprintf("%.2f", as.numeric(thi)),
      "Upper pooled tertile of compartment presynaptic DCV load (DCV per um3): the DCV+ band edge. Same source as ad_load_tertile_lo. Methods (axon/dendrite load).")

  # ---------------- Figure S11 ----------------
  ex <- utils::read.csv(gzfile("data/derived/presynapse/example_np_dcv.csv.gz"), colClasses = c(root_783 = "character"))
  nex <- function(id) format(sum(ex$root_783 == id), big.mark = ",")
  put("exemplar_detections_smp168", nex("720575940608029707"),
      "Number of DCVs detected over the whole cell in the FAFB SMP168 example neuron.")
  put("exemplar_detections_epg", nex("720575940642634532"),
      "Number of DCVs detected over the whole cell in the FAFB EPG example neuron.")
  put("exemplar_detections_llnv", nex("720575940622355894"),
      "Number of DCVs detected over the whole cell in the FAFB l-LNv example neuron.")
  # s12b_cluster_cable_neurons retired 2026-11-08: S13(b) cable context dropped with the packet rebuild
  ax <- rd(paste0(L3, "cell_dcv_placement_axes_fafb_stats.txt"))
  ca <- grab(ax, "local cable calib[er][er]\\s+axon\\s+([0-9.]+)-fold", 1, "calibre axon")
  cd <- grab(ax, "local cable calib[er][er]\\s+axon\\s+[0-9.]+-fold\\s+dendrite\\s+([0-9.]+)-fold", 1, "calibre dendrite")
  if (!is.na(ca)) put("placement_axes_calibre_swing_axon", sprintf("%.0f", as.numeric(ca)),
      "Fold range (maximum over minimum across quintiles of local cable calibre) of the rate of whole-cell DCVs at presynapses in FAFB axons.")
  if (!is.na(cd)) put("placement_axes_calibre_swing_dend", sprintf("%.0f", as.numeric(cd)),
      "Fold range (maximum over minimum across quintiles of local cable calibre) of the rate of whole-cell DCVs at presynapses in FAFB dendrites.")
  other <- num(c(grab(ax, "branch order \\(Strahler\\)\\s+axon\\s+([0-9.]+)-fold", 1, "strahler axon"),
                 grab(ax, "branch order \\(Strahler\\)\\s+axon\\s+[0-9.]+-fold\\s+dendrite\\s+([0-9.]+)-fold", 1, "strahler dendrite"),
                 grab(ax, "distance from the soma\\s+axon\\s+([0-9.]+)-fold", 1, "distance axon"),
                 grab(ax, "distance from the soma\\s+axon\\s+[0-9.]+-fold\\s+dendrite\\s+([0-9.]+)-fold", 1, "distance dendrite")))
  if (all(is.finite(other))) {
    put("placement_axes_other_axes_swing_min", sprintf("%.1f", min(other)),
        "Smallest fold range (maximum over minimum across quintiles) of the rate of whole-cell DCVs at presynapses along branch order (Strahler) or distance from the soma, over FAFB axons and dendrites.")
    put("placement_axes_other_axes_swing_max", sprintf("%.1f", max(other)),
        "Largest fold range (maximum over minimum across quintiles) of the rate of whole-cell DCVs at presynapses along branch order (Strahler) or distance from the soma, over FAFB axons and dendrites.")
  }

  ef <- grab(ax, "Efferent rule[^:]*: ([0-9,]+) of the [0-9,]+ cohort neurons", 1, "placement-axes efferent excluded")
  if (!is.na(ef)) put("placement_axes_efferent_excluded", ef,
      "Number of efferent neurons excluded from the placement-axes fit, among FAFB neurons with somatic DCV density above the FAFB DCV-rich threshold and at least 100 DCVs, because their own presynapses lie outside the volume.")
  pn <- grab(ax, "Efferent rule[^\\n]*; ([0-9,]+) neurons with segments\\)", 1, "placement-axes neurons after the efferent rule")
  if (!is.na(pn)) put("placement_axes_neurons_fafb", pn,
      "Number of neurons in the placement-axes fit: FAFB neurons with somatic DCV density above the FAFB DCV-rich threshold and at least 100 DCVs, efferent neurons excluded. Methods.")
  # s12d_cluster_cargo_*, f3e_offsyn_*, f3e_above_null_* retired 2026-11-08 (voxel clusters); packets: numbers_dcv_packets.R

  mc <- rd(paste0(L3, "cell_dcv_partner_mechanism_counts_fafb_stats.txt"))
  put("partner_sep_testable_types", grab(mc, "\\n([0-9,]+) testable types", 1, "testable types"),
      "Number of DCV-rich FAFB presynaptic cell types testable for whether their whole-cell DCV load differs between postsynaptic partner types.")
  for (k in list(c("axon/dendrite split only", "split_only"), c("partner identity only", "within_compartment"),
                 c("both routes", "both"), c("no detectable preference", "none")))
    put(paste0("s12e_types_", k[2]),
        grab(mc, paste0(gsub("/", "\\/", k[1], fixed = TRUE), "\\s+permissive\\s+([0-9]+)"), 1, what = paste("mechanism", k[1])),
        sprintf("Number of DCV-rich FAFB presynaptic cell types %s (Kruskal-Wallis across partner types reached by at least 2 member neurons).",
                c(split_only = "whose DCV load differs between partner types only through the axon versus dendrite split",
                  within_compartment = "whose DCV load differs between partner types within a compartment, by partner identity only",
                  both = "whose DCV load differs between partner types both through the axon versus dendrite split and by partner identity within a compartment",
                  none = "with no detectable difference in DCV load between partner types")[[k[2]]]))

  # ---------------- Figure S12 ----------------
  sd <- rd(paste0(L3, "cell_dcv_sifa_distance_sifar_types_fafb_stats.txt"))
  bg <- grab(sd, "Background: ([0-9,]+) neurons", 1, "SIFa background n")
  if (!is.na(bg)) put("sifar_proximity_background_neurons", format(num(bg), big.mark = ","),
      "Neurons in the grey background band (median, IQR) of the SIFaR-type proximity panel AFTER measurement -- the producer samples BG_N = 1,500 (a parameter); this is how many yielded a value.")

  # ---------------- Figure S14 ----------------
  af <- rd(paste0(L4, "cell_dcv_afferent_partner_scatter_fafb_stats.txt"))
  put("afferent_partner_density_afferents_n", grab(af, "Afferents: ([0-9,]+) with a cell-DCV score", 1, "afferents n"),
      "Number of FAFB afferent neurons with a whole-cell DCV density score and at least 3 downstream partners connected by at least 5 synapses.")
  put("afferent_partner_rho", grab(af, "Pooled Spearman rho \\(afferent vs partners' DCV density\\): ([+-][0-9.]+)", 1, "afferent rho"),
      "Spearman rho, pooled over nerves, between a FAFB afferent neuron's whole-cell DCV density and the synapse-weighted mean density of its downstream partners (at least 3 partners at 5 or more synapses).")
  # ---------------- Figure S15 (vignette partner shares, from the vignette profile tables) ----------------
  # Construction: the per-HEMISPHERE same-side share, range over the two sides, in the dataset the
  # panel draws -- the construction the IN17A085 input range already uses.
  rdc <- function(f) if (file.exists(f)) utils::read.csv(f, colClasses = "character") else {
    warning("numbers.R [group C]: ", f, " ABSENT -- S24 rows NOT written.", call. = FALSE); NULL }
  side <- function(x) sub(".*\\|", "", x)
  rng <- function(x, nm) {
    x <- as.numeric(x)
    if (length(x) != 2 || any(!is.finite(x))) { warning("numbers.R [group C]: ", nm, " expected 2 sides, got ", length(x), " -- row NOT written.", call. = FALSE); return(NA_character_) }
    sprintf("%.0f-%.0f%%", 100 * min(x), 100 * max(x))
  }
  pf <- rdc("data/derived/vignettes/focus_partner_profile_fafb.csv")
  if (!is.null(pf)) {
    r <- pf[grepl("^l-LNv\\|", pf$focus) & pf$direction == "input" & grepl("^aMe4\\|", pf$partner) &
              side(pf$focus) == side(pf$partner), ]
    put("ame4_llnv_input_share", rng(r$share_of_focus_input, "aMe4 -> l-LNv"),
        "Share of l-LNv's input supplied by the same-side aMe4, per hemisphere, FAFB (the panel's dataset); range over the two sides.")
  }
  pb <- rdc("data/derived/vignettes/focus_partner_profile_banc.csv")
  if (!is.null(pb)) {
    r <- pb[grepl("^IN17A085\\|", pb$focus) & pb$direction == "input" & grepl("^SNpp16\\|", pb$partner) &
              side(pb$focus) == side(pb$partner), ]
    put("in17a085_snpp16_input_share", rng(r$share_of_focus_input, "SNpp16 -> IN17A085"),
        "Share of IN17A085's input from the same-side wing proprioceptor SNpp16, per hemisphere, BANC; range over sides.")
    r <- pb[grepl("^IN17A085\\|", pb$focus) & pb$direction == "output" & grepl("^tpn\\|", pb$partner) &
              side(pb$focus) == side(pb$partner), ]
    put("in17a085_tpn_output_share", rng(r$share_of_focus_output, "IN17A085 -> tpn"),
        "Share of IN17A085's output onto the same-side tpn wing motor neuron, per hemisphere, BANC; range over sides.")
  }

  # ---------------- Figure S16 ----------------
  an <- rd(paste0(L4, "soma_dcv_same_peptide_anatomy_banc.labs.tsv"))
  co <- rd(paste0(L4, "soma_dcv_same_peptide_cosine_banc.labs.tsv"))
  put("np_connectivity_cosine_types", grab(co, "every pair of the ([0-9]+) BANC", 1, "S19b types"),
      "BANC cell types with a protein-level call for a neuropeptide made by three or more such types, used in the same-neuropeptide connectivity test. Methods.")
  put("np_connectivity_cosine_nps", grab(co, "over the ([0-9]+) neuropeptides made by", 1, "S19b neuropeptides"),
      "Neuropeptides made by three or more BANC cell types with a protein-level call. Methods.")
  for (d in list(c("input", "in"), c("output", "out"))) {
    pat <- paste0(d[1], " profile: ([0-9.]+%) of same-neuropeptide pairs exceed the dotted [0-9.]+ line against ([0-9.]+%) of different-neuropeptide pairs \\(Fisher P = ([0-9.eE+-]+)\\)")
    put(paste0("s18b_", d[2], "_same_np_frac"), grab(co, pat, 1, paste("S19b", d[1], "same")),
        sprintf("Percentage of pairs of BANC neuropeptidergic cell types (protein-level evidence, neuropeptides made by 3 or more types) sharing the same neuropeptide whose %s-connectivity cosine similarity exceeds 0.10.", d[1]))
    put(paste0("s18b_", d[2], "_diff_np_frac"), grab(co, pat, 2, paste("S19b", d[1], "diff")),
        sprintf("Percentage of pairs of BANC neuropeptidergic cell types (protein-level evidence, neuropeptides made by 3 or more types) with different neuropeptides whose %s-connectivity cosine similarity exceeds 0.10.", d[1]))
    put(paste0("s18b_", d[2], "_fisher_p"), grab(co, pat, 3, paste("S19b", d[1], "P")),
        sprintf("Fisher's exact test P comparing same-neuropeptide and different-neuropeptide pairs of BANC neuropeptidergic cell types in the share with %s-connectivity cosine similarity above 0.10.", d[1]))
  }
  inf <- rd(paste0(L4, "soma_dcv_same_peptide_influence_banc.labs.tsv"))
  put("np_pair_influence_influence_types", grab(inf, "between every pair of ([0-9]+) neuropeptidergic", 1, "S19c types"),
      "Number of BANC neuropeptidergic cell types with a sensory influence profile computed on the full connectivity graph, other sensory channels silenced.")
  ip <- "([0-9.]+%) of same-neuropeptide pairs exceed the dotted [0-9.]+ line against ([0-9.]+%) of different-neuropeptide pairs \\(Fisher P = ([0-9.eE+-]+)\\)"
  put("np_pair_influence_same_np_frac", grab(inf, ip, 1, "S19c same"),
      "Percentage of pairs of BANC neuropeptidergic cell types sharing the same neuropeptide whose sensory influence profiles (other sensory channels silenced) correlate, by Spearman rho, above the upper quartile of all pairs.")
  put("np_pair_influence_diff_np_frac", grab(inf, ip, 2, "S19c diff"),
      "Percentage of pairs of BANC neuropeptidergic cell types with different neuropeptides whose sensory influence profiles (other sensory channels silenced) correlate, by Spearman rho, above the upper quartile of all pairs.")
  put("np_pair_influence_fisher_p", grab(inf, ip, 3, "S19c P"),
      "Fisher's exact test P comparing same-neuropeptide and different-neuropeptide pairs of BANC neuropeptidergic cell types in the share whose sensory influence profiles correlate above the upper quartile of all pairs.")
  fp <- "weakly: ([0-9.]+)-fold, against ([0-9.]+)-fold for direct inputs and ([0-9.]+)-fold for direct outputs"
  put("np_pair_influence_direct_input_fold", grab(inf, fp, 2, "S19c input fold"),
      "Fold enrichment of same-neuropeptide over different-neuropeptide pairs of BANC neuropeptidergic cell types in the share with direct input-connectivity cosine similarity above 0.10.")
  # Figure S14c (numbers.R tag s18c): sensory sub-classes in the silenced influence profiles,
  # from the same panel subtitle "(108 sensory sub-classes; ...)".
  put("np_pair_influence_sensory_subclasses", grab(inf, "\\(([0-9]+) sensory sub-classes", 1, "S19c sensory sub-classes"),
      "Number of BANC sensory sub-classes over which each neuropeptidergic cell type's sensory influence profile (other sensory channels silenced) is built.")

  # Figure 4c: protein-level neuropeptide types coloured in the joint embedding. Producer: the
  # groundtruth UMAP panel (panels_dcv_connectivity_umap.R) writes the n into its subtitle.
  gt4 <- rd(paste0(L4, "soma_dcv_connectivity_umap_groundtruth_combined.labs.tsv"))
  put("connectivity_embedding_np_types", grab(gt4, "the ([0-9,]+) embedded cell types with PROTEIN", 1, "embedding protein-level neuropeptide types"),
      "Rows of the joint FAFB+BANC connectivity embedding (one per dataset copy of a cell type) whose cell type has a protein-level neuropeptide call, Kenyon cells excluded. FAFB and BANC copies are counted separately.")
})

# --- Figure 5 and Figures S17-S21: plain-text legend numbers, read from the panels' sidecars ------
# (2026-10-14 number audit, group D.) Every value is parsed from a line the panel's PRODUCER writes
# into its `_stats.txt` or `.labs.tsv`; a missing file or line leaves the row ABSENT with a warning
# naming it -- a red number in the Doc is the correct failure, a typed fallback is not.
# Figure 7 / S20 legend numbers not already in R/text/numbers_neuromodulation.R are all parameters.
local({
  L5  <- "figures/figure_4/links/"   # trailing slash: every use is paste0(L5, "<file>") (lost in the 10-25 swap)
  L1  <- "figures/figure_1/links/"
  rd  <- function(f) {
    if (!file.exists(f)) { warning("D_rows: ", f, " ABSENT -- its rows SKIPPED.", call. = FALSE); return(NULL) }
    readLines(f, warn = FALSE)
  }
  # capture groups of the first line matching `pat` (a regex with groups); NULL + warning if none
  grab <- function(txt, pat, f) {
    if (is.null(txt)) return(NULL)
    ln <- grep(pat, txt, value = TRUE, perl = TRUE)[1]
    if (is.na(ln)) { warning("D_rows: no line matching '", pat, "' in ", f, " -- row(s) SKIPPED.", call. = FALSE); return(NULL) }
    m <- regmatches(ln, regexec(pat, ln, perl = TRUE))[[1]]
    gsub(",", "", m[-1])
  }
  big  <- function(x) format(as.numeric(x), big.mark = ",", scientific = FALSE, trim = TRUE)
  word <- function(n, cap = FALSE) {
    w <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten",
           "eleven", "twelve")[as.integer(n)]
    if (is.na(w)) return(as.character(n))
    if (cap) paste0(toupper(substr(w, 1, 1)), substr(w, 2, nchar(w))) else w
  }
  put <- function(name, value, desc) if (!is.null(value) && length(value) == 1 && !is.na(value))
    df <<- add_row(df, name, value, "auto", desc)

  # ---- Figure 5a: soma_dcv_efferent_identity_split_banc (the medians sentence is in its subtitle;
  # this read the old known_split stem, whose .labs.tsv is no longer written, and carried the
  # two rows forward silently until 2026-10-24) -------------------------------------------------
  f <- paste0(L5, "soma_dcv_efferent_identity_split_banc.labs.tsv"); t <- rd(f)
  g <- grab(t, "medians ([0-9.]+) and ([0-9.]+)", f)
  f <- paste0(L5, "soma_dcv_efferent_known_split_banc_stats.txt"); t <- rd(f)
  g <- grab(t, "^Mann-Whitney U \\(visceral vs motor\\) = [0-9,]+, p = ([0-9.eE+-]+)", f)
  if (!is.null(g)) put("efferent_known_split_mw_p", sprintf("%.1e", as.numeric(g[1])),
      "Mann-Whitney P comparing median somatic DCV density between BANC efferent cell types known from light microscopy to be visceral or circulatory and those known to be motor, at the cell-type level.")

  # ---- Figure 5c: soma_dcv_efferent_count_vs_output_banc --------------------------------------
  # COMPUTED, NOT PARSED (2026-10-25): the producer's own per-type table, `.ecvo_data()`
  # (R/figures/panels_efferent_count_vs_output.R, sourced into its own environment -- constants and
  # functions only), from data/derived/influence/efferent_cns_output.csv + banc.dcv.all. The panel is on no page
  # (assemble_manuscript.R: "dropped, producer kept"), so it no longer has to be built for these.
  # "Figure 5c legend" in the descriptions predates that drop and is left until the legend that
  # quotes these is located.
  ecvo <- tryCatch({
    pe <- new.env(); sys.source("R/figures/panels_efferent_count_vs_output.R", envir = pe)
    pe$.ecvo_data()
  }, error = function(e) {
    warning("D_rows: the efferent count-vs-output table could not be built (", conditionMessage(e),
            ") -- its four rows SKIPPED.", call. = FALSE); NULL })
  if (!is.null(ecvo)) {
    # super_class == "visceral_circulatory" ONLY, as the producer's sidecar line computed it: the
    # three ascending_visceral_circulatory types are not folded in here.
  }

  # ---- Figure 5i: soma_dcv_vc_sensory_influence_summary_banc ----------------------------------
  f <- paste0(L5, "soma_dcv_vc_sensory_influence_summary_banc_stats.txt"); t <- rd(f)
  g <- grab(t, "^Cell types by ganglion: brain ([0-9]+), nerve cord ([0-9]+)", f)
  if (!is.null(g)) {
    put("efferent_vc_influence_types_brain", g[1],
        "Number of BANC visceral or circulatory efferent cell types in the brain averaged in the summary of sensory influence by modality (other sensory channels silenced).")
    put("efferent_vc_influence_types_cord", g[2],
        "Number of BANC visceral or circulatory efferent cell types in the nerve cord averaged in the summary of sensory influence by modality (other sensory channels silenced).")
  }
  g <- grab(t, "^Motor cell types by ganglion: brain ([0-9]+), nerve cord ([0-9]+)", f)
  if (!is.null(g)) {
    put("efferent_motor_influence_types_brain", g[1],
        "Number of BANC motor cell types in the brain averaged in the summary of sensory influence by modality (other sensory channels silenced).")
    put("efferent_motor_influence_types_cord", g[2],
        "Number of BANC motor cell types in the nerve cord averaged in the summary of sensory influence by modality (other sensory channels silenced).")
  }

  # ---- Figure 5j: soma_dcv_vc_andn_sharing_banc (added 2026-10-16; the UMAP moved to 5k) ------
  # No stats sidecar: the panel writes its counts into its own subtitle, so read the .labs.tsv.
  f <- paste0(L5, "soma_dcv_vc_andn_sharing_banc.labs.tsv"); t <- rd(f)
  g <- grab(t, "the ([0-9]+) AN/DN cell types supplying at least 2% of the input of 3 or more of the ([0-9]+) VC types.*?a median ([0-9]+)% of", f)
  if (!is.null(g)) {
    put("vc_shared_andn_types", g[1],
        "Number of BANC ascending or descending neuron cell types that each supply at least 2% of the synaptic input of at least 3 visceral or circulatory efferent cell types.")
    put("vc_andn_sharing_vc_types", g[2],
        "Number of BANC visceral or circulatory efferent cell types in the matrix of input shared from ascending and descending neuron cell types.")
    put("vc_andn_input_share_median", paste0(g[3], "%"),
        "Median, across BANC visceral or circulatory efferent cell types, of the share of each type's ascending and descending neuron input carried by the ascending and descending cell types that each supply at least 2% of the input of at least 3 such types.")
  }

  # ---- Figure 5k: soma_dcv_efferent_sensory_influence_umap_banc -------------------------------
  # COMPUTED, NOT PARSED (2026-10-25): the number embedded is the rows of the influence matrix the
  # producer's `.eiu_read()` keeps (non-zero influence from at least one sensory sub-class; it
  # warns on any it drops). The UMAP layout itself is not needed for the count, so the panel does
  # not have to be built. "Figure 5k" is stale (figure_4.manifest.json does not draw it) and is
  # left until the legend quoting it is located.
  eiu_n <- tryCatch({
    pe <- new.env(); sys.source("R/figures/panels_efferent_influence_umap.R", envir = pe)
    nrow(pe$.eiu_read()$M)
  }, error = function(e) {
    warning("D_rows: the efferent influence matrix could not be read (", conditionMessage(e),
            ") -- efferent_efferent_umap_neurons SKIPPED.", call. = FALSE); NULL })
  if (!is.null(eiu_n)) put("efferent_efferent_umap_neurons", big(eiu_n),
      "BANC efferent neurons embedded on the UMAP of their (silenced, full-graph) influence from the sensory sub-classes. Legend.")

  # ---- Figure S17a: soma_dcv_motor_subclass_banc ----------------------------------------------
  # NB the panel now draws every scored EFFERENT neuron (motor + visceral/circulatory); the legend's
  # "every BANC motor neuron ... (n = 799)" predates that.
  f <- paste0(L1, "soma_dcv_motor_subclass_banc.labs.tsv"); t <- rd(f)
  g <- grab(t, "somatic DCV score \\(n = ([0-9,]+)\\)", f)
  if (!is.null(g)) put("efferent_scored_neurons", big(g[1]),
      "Number of BANC efferent neurons (motor and visceral or circulatory) with a somatic DCV score, drawn one point each by cell sub-class.")

  # ---- Figure S17c: fca_muscle_npr_expression_singlecell --------------------------------------
  f <- paste0(L1, "fca_muscle_npr_expression_singlecell_stats.txt"); t <- rd(f)
  if (!is.null(t)) {
    rk <- grep("^  \\S.*[0-9.]+%  \\(mean expr [0-9.]+, n=", t, value = TRUE, perl = TRUE)
    if (length(rk) == 0) warning("D_rows: no Proc-R ranking lines in ", f, " -- S14c rows SKIPPED.", call. = FALSE) else {
      put("fca_muscle_populations", word(length(rk)),
          "Number of muscle cell populations in the Fly Cell Atlas drawn in the receptor expression panel and ranked for proctolin receptor (Proc-R) expression, written as a word.")
    }
  }

  # ---- Figure S18a: cell_dcv_vnc_endocrine_gallery_banc ---------------------------------------
  f <- paste0(L5, "cell_dcv_vnc_endocrine_gallery_banc_stats.txt"); t <- rd(f)
  put("vnc_endocrine_types_drawn", grab(t, "^Neurons drawn: [0-9,]+ across ([0-9]+) roster types", f)[1],
      "Number of DCV-rich BANC nerve-cord efferent (endocrine) cell types drawn, one image each.")

  # ---- Figure S18b: soma_dcv_efferent_cns_output_banc -----------------------------------------
  f <- paste0(L5, "soma_dcv_efferent_cns_output_banc_stats.txt"); t <- rd(f)
  n_out <- grab(t, "^With >= 1 CNS output synapse on a connection of >= 5 synapses: ([0-9,]+)", f)[1]
  n_tot <- grab(t, "^Efferent neurons total: ([0-9,]+)", f)[1]
  put("efferent_cns_output_neurons", if (!is.null(n_out)) big(n_out),
      "Number of BANC efferent neurons with at least one output synapse inside the central nervous system on a connection of 5 or more synapses.")
  if (!is.null(n_out) && !is.null(n_tot))
    put("efferent_no_cns_output_neurons", big(as.numeric(n_tot) - as.numeric(n_out)),
        "The remaining BANC efferent neurons, with no such CNS output (efferent_cns_output_n_banc minus efferent_cns_output_neurons).")

  # ---- Figure S18c: soma_dcv_efferent_motor_vs_visceral_banc ----------------------------------
  f <- paste0(L5, "soma_dcv_efferent_motor_vs_visceral_banc.labs.tsv"); t <- rd(f)
  g <- grab(t, "([0-9]+) of the ([0-9]+) parts here are reached by ONE class only", f)

  # ---- Figure S18d: soma_dcv_nsc_ascending_input_share_banc -----------------------------------
  f <- paste0(L5, "soma_dcv_nsc_ascending_input_share_banc.labs.tsv"); t <- rd(f)

  # ---- Figure S21a, b: co-control embeddings ---------------------------------------------------
  f <- paste0(L5, "soma_dcv_nsc_cocontrol_direct_banc.labs.tsv"); t <- rd(f)
  g <- grab(t, "([0-9.]+)% of cells filled", f)
  if (!is.null(g)) put("cocontrol_direct_fill", paste0(g[1], "%"),
      "Share of the neuroendocrine-type x partner-type input matrix that is non-zero (the direct co-control embedding).")
  put("cocontrol_direct_types", grab(t, "([0-9]+) endocrine cell types by [0-9,]+ partner types", f)[1],
      "Number of BANC neuroendocrine cell types embedded by the share of their synaptic input from each partner cell type, the rows of the direct co-control matrix.")
  f <- paste0(L5, "soma_dcv_nsc_cocontrol_influence_banc.labs.tsv"); t <- rd(f)
  g <- grab(t, "([0-9.]+)% of cells filled", f)
  if (!is.null(g)) put("cocontrol_influence_fill", paste0(g[1], "%"),
      "Share of the neuroendocrine-type x sensory-sub-class influence matrix that is non-zero.")
  put("cocontrol_influence_types", grab(t, "([0-9]+) endocrine cell types by [0-9,]+ sensory sub-classes", f)[1],
      "Number of BANC neuroendocrine cell types with a sensory influence profile (other sensory channels silenced), embedded by Spearman correlation of those profiles.")

  # ---- Figure S21c: soma_dcv_vc_sensory_influence_heatmap_banc --------------------------------
  f <- paste0(L5, "soma_dcv_vc_sensory_influence_heatmap_banc_stats.txt"); t <- rd(f)
  put("vc_heatmap_types", grab(t, "^VC cell types \\(rows\\): ([0-9]+)", f)[1],
      "Number of BANC visceral or circulatory efferent cell types (rows) in the heatmap of sensory influence (other sensory channels silenced).")

  # ---- Figure S21d: soma_dcv_efferent_rich_poor_influence_banc --------------------------------
  # COMPUTED, NOT PARSED (2026-10-25): the producer's pure helpers (`.erpi_influence()`,
  # `.erpi_density()`, `.erpi_stats()` in R/figures/panels_efferent_rich_poor_influence.R, sourced
  # into their own environment -- nothing is built) on the cached silenced calculator table; no
  # influence is solved here. The ratio and test counts are the same arithmetic as the producer's
  # `fc_med` / `fc_max` / `n_sig`. "Figure S21d"/"S24d" are stale (the panel is on no page) and are
  # left until the legend quoting these is located.
  erpi <- tryCatch({
    if (!exists("banc.dcv")) stop("banc.dcv is not loaded")
    pe <- new.env(); sys.source("R/figures/panels_efferent_rich_poor_influence.R", envir = pe)
    tab <- pe$.erpi_stats(pe$.erpi_influence(), pe$.erpi_density())$table
    attr(tab, "alpha") <- pe$ERPI_ALPHA   # the producer's BH cut, not retyped
    tab
  }, error = function(e) {
    warning("D_rows: the rich/poor influence table could not be built (", conditionMessage(e),
            ") -- the four s21_rich_poor_* rows SKIPPED.", call. = FALSE); NULL })
  if (!is.null(erpi)) {
    fc <- erpi$`m_DCV-rich` / erpi$`m_DCV-poor`
    fc <- fc[is.finite(fc) & fc > 0]
    fc <- pmax(fc, 1 / fc)
    if (!length(fc)) warning("D_rows: no finite rich/poor ratio -- s21_rich_poor_ratio_* SKIPPED.", call. = FALSE)

  }

  # ---- Figure S21e, f: soma_dcv_visceral_control_output_budget_banc ---------------------------
  f <- paste0(L5, "soma_dcv_visceral_control_output_budget_banc.labs.tsv"); t <- rd(f)
  g <- grab(t, "([0-9]+) AN/DN cell types of the BANC `super_cluster` \\\\?\"visceral control\\\\?\" \\(([0-9,]+) neurons", f)
  if (!is.null(g)) {
    put("visceral_control_types", g[1],
        "Ascending and descending cell types of the BANC 'visceral control' super-cluster drawn in the output and input budgets.")
  }
})

# --- 2026-10-15 batch-2 text suggestions ----------------------------------------
# Twenty suggestions inserted into the Doc on the evening of 2026-10-15
# ("Text suggestions batch 2") typed their numbers as plain text. Each row below reads that number
# from the artefact that produced it, so the typed value can become a var/ link once ASB accepts the
# suggestion. Producers: R/analysis/dcv_rich_prevalence_uncertainty.R (data/derived/a3_*),
# python/dcv_appearance/detection_units_cross_dataset.py (data/derived/detection_units_*), python/presynapse/offsyn_cluster_detector.py (data/derived/a5_*),
# python/connectivity/motor_neuron_peptide_baseline.py (data/derived/a7_*), and live computation on banc.dcv where the paper's
# own rule can be re-run here. NB the data/derived/ tables are untracked on 2026-10-15; every read WARNS
# and skips when its table is absent (carry-forward then keeps the last value, loudly).
local({
  put <- function(name, value, desc, type = "auto") {
    if (is.null(value) || length(value) != 1 || is.na(value) || identical(value, "NA")) {
      warning("numbers.R batch 2: ", name, " NOT written (source value missing).", call. = FALSE)
      return(invisible())
    }
    df <<- add_row(df, name, value, type, desc)
  }
  rd <- function(p) {
    if (!file.exists(p)) { warning("numbers.R batch 2: ", p, " ABSENT -- its rows SKIPPED.", call. = FALSE); return(NULL) }
    .rd_csv(p, show_col_types = FALSE)
  }
  pc1 <- function(x) sprintf("%.1f%%", 100 * x)
  pc0 <- function(x) sprintf("%.0f%%", 100 * x)
  one <- function(v, what) {
    if (length(v) != 1 || is.na(v)) { warning("numbers.R batch 2: ", what, " matched ", length(v),
                                              " values -- row SKIPPED.", call. = FALSE); return(NA_real_) }
    v
  }
  # vintage check: a review table built on a different data vintage from today's loaders
  drift <- function(what, table_value, live_value, tol) {
    if (!is.na(table_value) && !is.na(live_value) && abs(table_value - live_value) > tol)
      warning(sprintf("numbers.R batch 2: %s is %.4g in the review table but %.4g live -- the table is ",
                      what, table_value, live_value), "from an older vintage; rerun its producer.", call. = FALSE)
  }
  b1 <- "Backs a sentence in the manuscript text."

  # ---- A3: how far the DCV-rich share moves with the cut (Methods threshold; Results) -------------
  a3 <- rd("data/derived/dcv_calls/dcv_rich_prevalence_bootstrap.csv")
  if (!is.null(a3)) {
    g <- function(q, col) one(a3[[col]][a3$quantity == q], paste(q, col))
    drift("FAFB DCV-rich type share", g("fafb_types", "point"), fr_f$frac, 5e-4)
    drift("BANC DCV-rich type share", g("banc_types", "point"), fr_b$frac, 5e-4)
    rng <- function(lo, hi, d) if (is.na(lo) || is.na(hi)) NA_character_ else
      sprintf(paste0("%.", d, "f-%.", d, "f%%"), 100 * lo, 100 * hi)
  }

  # ---- A3: BANC under its OWN Youden cut (Methods; the cut itself is banc_threshold_youden) --------
  # Re-run live with the paper's own type rule rather than read, and cross-checked against the table.
  fy <- ct_rich_frac(banc.dcv, BD, thr$banc_threshold_youden)
  if (!is.null(a3)) drift("BANC own-Youden type share", one(a3$point[a3$quantity == "banc_types_youden"], "banc_types_youden"), fy$frac, 5e-4)

  # ---- A3: BANC neurons BELONGING to a DCV-rich type, by region (Results; Summary) ----------------
  # The sentence "DCV-rich types tend to be small, so they make up X of BANC brain neurons" means
  # type membership, the BANC analogue of dcv_rich_cells_frac. pep_prevalence_banc_brain/_vnc are
  # neurons individually above the cut (14.0% / 18.7%), a different quantity still quoted elsewhere.
  # Type call = CNS-wide type median (rich_neurons()), neurons counted in the region they sit in.
  tm <- banc.dcv %>%
    dplyr::filter(!is.na(.data[[BD]]), .data[[BD]] > 0, !is.na(cell_type), cell_type != "") %>%
    dplyr::mutate(is_vnc = banc_region %in% "ventral_nerve_cord") %>%
    dplyr::group_by(cell_type) %>%
    dplyr::mutate(rich = median(.data[[BD]]) > thr$banc_threshold) %>% dplyr::ungroup()
  for (reg in c("brain", "vnc")) {
    x <- tm[tm$is_vnc == (reg == "vnc"), ]
    put(sprintf("banc_%s_dcv_rich_type_neurons_frac", reg), pc1(mean(x$rich)), sprintf(paste(
      "Percentage of BANC %s neurons with a somatic DCV score and a cell type that belong to a DCV-rich cell type (type median",
      "somatic DCV density, taken across brain and nerve cord, above the BANC DCV-rich threshold). Results; Summary."),
      if (reg == "vnc") "nerve-cord" else "brain"))
  }

  # ---- The FAFB/BANC neuron-share gap is the optic lobe (Results; Wei, Doc comment 2026-10-18) ----
  # dcv_rich_cells_frac (FAFB) is about half banc_brain_dcv_rich_type_neurons_frac although the TYPE shares
  # agree. Outside the optic lobe the neuron shares agree too; the optic lobe is most of the scored FAFB
  # brain and its columnar neurons are DCV-poor. Same type rule as rich_neurons(); OL = these super-classes.
  ol_sc <- c("optic_lobe_intrinsic", "visual_projection", "visual_centrifugal")
  fm <- fafb.meta %>%
    dplyr::filter(!is.na(.data[[FD]]), .data[[FD]] > 0, !is.na(cell_type), cell_type != "") %>%
    dplyr::group_by(cell_type) %>% dplyr::mutate(rich = median(.data[[FD]]) > thr$threshold) %>% dplyr::ungroup()
  bm <- tm[!tm$is_vnc, ]
  for (ds in c("fafb", "banc_brain")) {
    x <- if (ds == "fafb") fm else bm
    nol <- !x$super_class %in% ol_sc
    put(sprintf("%s_dcv_rich_type_neurons_frac_non_ol", ds), pc1(mean(x$rich[nol])), sprintf(paste(
      "Share of scored, typed %s neurons OUTSIDE the optic lobe (super_class not %s) that belong to a",
      "DCV-rich cell type: %s of %s. Shows the ~2x FAFB/BANC gap in the all-neuron share is the optic lobe.",
      "Results (DCV-rich neuron share). %s"), if (ds == "fafb") "FAFB" else "BANC brain",
      paste(ol_sc, collapse = "/"), format(sum(x$rich[nol]), big.mark = ","), format(sum(nol), big.mark = ","), b1))
    put(sprintf("%s_scored_neurons_ol_frac", ds), pc0(mean(!nol)), sprintf(paste(
      "Optic-lobe share (super_class %s) of the scored, typed %s neurons the DCV-rich neuron share is taken over:",
      "%s of %s. Results (DCV-rich neuron share). %s"), paste(ol_sc, collapse = "/"),
      if (ds == "fafb") "FAFB" else "BANC brain", format(sum(!nol), big.mark = ","), format(nrow(x), big.mark = ","), b1))
  }

  # ---- A2: the BANC/FAFB scale offset is not constant (Results; Methods) ---------------------------
  a2 <- if (file.exists("data/derived/dcv_calls/detection_units_loglog_summary.json")) jsonlite::fromJSON("data/derived/dcv_calls/detection_units_loglog_summary.json") else NULL
  if (is.null(a2)) warning("numbers.R batch 2: data/derived/dcv_calls/detection_units_loglog_summary.json ABSENT -- matched_soma_dcv_n SKIPPED.", call. = FALSE)
  if (!is.null(a2)) {
    drift("matched BANC/FAFB median ratio", a2$loglog$median_ratio, as.numeric(df$value[df$variable_name == "matched_soma_dcv_ratio"][1]), 0.05)
  }
  dd <- rd("data/derived/dcv_calls/detection_units_matched_by_decile.csv")
  if (!is.null(dd)) {
    gd <- function(k) one(dd$median_ratio[dd$binned_on == "geometric mean of both" & dd$decile == k], paste("decile", k))
  }
  fl <- rd("data/derived/dcv_calls/detection_units_eye_review_floor.csv")
  if (!is.null(fl)) {
    gf <- function(ds) one(fl$vesicles3d_per_um3_median[fl$dataset == ds & fl$call == "no DCVs (eye)"], ds)
    put("fafb_nodcv_review_vesicles_per_um3", sprintf("%.1f", gf("FAFB")), paste(
      "The same for FAFB (768 of 1,000 reviewed somata). data/derived/dcv_calls/detection_units_eye_review_floor.csv. Methods",
      "('FAFB about 1').", b1))
  }

  # ---- Figure S12c legend (was figure 2a): DCVs spanning four or more sections --------------------------------------
  f <- "figures/figure_2/links/dcv_plane_choice_banccelldark3_stats.txt"   # S11(c) draws this asset
  s <- if (file.exists(f)) readLines(f, warn = FALSE) else { warning("numbers.R batch 2: ", f, " ABSENT.", call. = FALSE); NULL }

  # ---- A5: off-synapse share at other cutoffs; cluster share vs random placement (Results) --------
  sw <- rd("data/derived/presynapse/offsyn_cutoff_sweep_somafix.csv")
  if (!is.null(sw)) {
    gs <- function(cut) one(sw$pooled[sw$metric == "euclidean" & sw$compartment == "all" & sw$purity == "all" &
                                        grepl("^all ", sw$cohort) & sw$cutoff_um == cut], paste("cutoff", cut))
    drift("pooled off-synapse share at 1 um", gs(1), suppressWarnings(as.numeric(sub("%", "", df$value[df$variable_name == "cell_dcv_extrasynaptic_frac"][1]))) / 100, 0.006)
  }
  # offsyn_cluster_share_median / _null_median / offsyn_cluster_cohort_neurons: R/text/numbers_dcv_packets.R since
  # 2026-11-08 (packets replaced the voxel cluster call).

  # ---- A5: what 'axon' means in hDelta neurons (Methods) ------------------------------------------
  # Producer NOT committed: data/derived/presynapse/offsyn_hdelta_split_check_by_type.csv has no script in python/ or R/
  # on 2026-10-15 (grep). Per-type medians of each neuron's share on the axon side of the split.
  hd <- rd("data/derived/presynapse/offsyn_hdelta_split_check_by_type.csv")
  if (!is.null(hd)) {
    hd <- hd[!is.na(hd$frac_outputs_on_axon) & !is.na(hd$frac_inputs_on_axon), ]
    r2 <- function(x) sprintf("%.0f-%.0f%%", 100 * min(x), 100 * max(x))
  }

  # ---- A7: proctolin singles out motor neurons (Results; Figure 5f) -------------------------------
  pr <- rd("data/derived/dcv_calls/motor_neuron_peptide_baseline_proctolin.csv")
  if (!is.null(pr)) {
    gp <- function(atlas, subset, col) one(pr[[col]][pr$atlas == atlas & pr$subset == subset & pr$rule == "ge1"], paste(atlas, col))
    for (reg in c("vnc", "brain")) {
      at <- if (reg == "vnc") "cord_Cachero2026" else "brain_Allen2026"
      ss <- if (reg == "vnc") "48h_APF" else "all"
      where <- if (reg == "vnc") "Cachero et al. 2026 nerve-cord (48 h APF)" else "Allen et al. 2026 adult central-brain"
      put(sprintf("mn_%s_proc_detect_frac", reg), pc0(gp(at, ss, "frac_mn")), sprintf(
        "Percentage of %s with at least 1 proctolin (Proc) read, without depth thinning. Results.",
        if (reg == "vnc") "nerve-cord motor neurons at 48 h after puparium formation in the Cachero et al. 2026 atlas"
        else "adult central-brain motor neurons in the Allen et al. 2026 atlas"))
      put(sprintf("mn_%s_proc_matched_fold", reg), sprintf("%.1f", gp(at, ss, "enrich_nn")), sprintf(paste(
        "Ratio of proctolin (Proc) detection in %s to that in non-motor neurons matched 1:1 on library size (nearest neighbor on",
        "log UMI and log gene count), without depth thinning. Results."),
        if (reg == "vnc") "nerve-cord motor neurons (Cachero et al. 2026, 48 h after puparium formation)"
        else "adult central-brain motor neurons (Allen et al. 2026)"))
    }
  }

  # ---- Whole-cell detector v2 precision (Results; Figure 1b legend) -------------------------------
  # No artefact in the repo: the only record is Slack (data/derived/SLACK_MINING_2026-10-15.md, item 24).
  # fafb_cell_dcv_precision / _recall (v1, 72% / 75%) are KEPT because the Methods still links them.
  # SOURCE (2026-11-19): Slack DM 2026-10-07 (review/SLACK_MINING_2026-10-15.md item 24, on branch v2
  # (a710af922); the data/derived/ path below is pre-prune); no evaluation table in any repo.
})

# --- 2026-10-16 suggestions (O2 replies, efferent CV, arbour shape) -- see R/text/numbers_dcv_size_detection_floor.R ---
source("R/text/numbers_dcv_size_detection_floor.R", local = TRUE)
# --- 2026-10-18 suggestions (Figure 3f size gradient, S12i s-LNv DCV density) -- see R/text/numbers_dcv_size_along_neuron.R ---
source("R/text/numbers_dcv_size_along_neuron.R", local = TRUE)
# --- 2026-10-19 suggestions (sensorimotor loops as participation) -- see R/text/numbers_sensorimotor_loops.R ---
source("R/text/numbers_sensorimotor_loops.R", local = TRUE)
# --- 2026-10-19 review tracks (gene size, threshold propagation, clustering robustness, single-section geometry, serial homology) ---
source("R/text/numbers_gene_soma_size_control.R", local = TRUE)
source("R/text/numbers_threshold_propagation.R", local = TRUE)
source("R/text/numbers_cluster_robustness.R", local = TRUE)
source("R/text/numbers_cns_network.R", local = TRUE)
source("R/text/numbers_antennal_lobe.R", local = TRUE)   # antennal lobe paragraph, S[AL] (2026-10-24)
source("R/text/numbers_serial_homology.R", local = TRUE)
source("R/text/numbers_influence_sensitivity.R", local = TRUE)
# --- 2026-10-20 suggestions (O17: off-synapse DCVs on NP classes only) -- see R/text/numbers_offsyn_np_classes.R ---
source("R/text/numbers_offsyn_np_classes.R", local = TRUE)
# --- Figure 5 (Figure 6 until 2026-10-27), afferent neurons (2026-10-24) -- see R/text/numbers_afferent.R ---
source("R/text/numbers_afferent.R", local = TRUE)
# --- Figure S15, antennal lobe (2026-10-25 review) -- see R/text/numbers_al_neuromodulation.R ---
source("R/text/numbers_al_neuromodulation.R", local = TRUE)
# --- Figure 3 follow-ups (ASB review of Wei-Chung Lee's mockup, 2026-11-02) -- see R/text/numbers_presyn_followups.R ---
source("R/text/numbers_presyn_followups.R", local = TRUE)
# --- Figure 3 on packets (ASB 2026-11-08) -- see R/text/numbers_dcv_packets.R ---
source("R/text/numbers_dcv_packets.R", local = TRUE)
# --- Figure 3 row 2, NP-DCVs on the primary neurite (2026-11-10) -- see R/text/numbers_trunk_pn.R ---
source("R/text/numbers_trunk_pn.R", local = TRUE)
# --- S11 cytoneme survey (2026-11-10): skips with a warning until the O2 run writes the fafb tables ---
source("R/text/numbers_cytoneme_survey.R", local = TRUE)
source("R/text/numbers_cytoneme_census.R", local = TRUE)   # mesh-based soma-process census (3d, 2026-11-13)
# numbers_dcv_membrane.R (dmc_*) and numbers_membrane_density.R (mdn_*) are no longer sourced (2026-11-24: ASB cut
# the automated membrane-apposition results from the paper). Both still run on their own for the ground-truth work.
source("R/text/numbers_monoamines.R", local = TRUE)  # monoamines vs the DCV-rich call (Methods); Figure 6a without same-cell-type pairs (2026-11-22)
source("R/text/numbers_np_multiplicity.R", local = TRUE)  # neuropeptide precursor genes per neuron, Allen central brain (2026-11-22)
source("R/text/numbers_scg_shift.R", local = TRUE)  # which senses each SCG moves drive toward (Figure 7e, f; 2026-11-22)
source("R/text/numbers_compartment_volume_transit.R", local = TRUE)  # Figure 3c volume -> NP-DCV shares and 3g primary neurite vs near-presynapse density (BANC; 2026-11-19)
# --- Antennal-lobe projection neurons: NP-DCV load at T-bars onto receptor neurons (Figure 3k, 3p; Figure S11j) ---------
source("R/text/numbers_al_glom_lr.R", local = TRUE)
# --- Antennal-lobe PN exemplar load ratio and the PN counts behind the T-bar distance analysis (2026-11-29) -----------
# Inputs: data/derived/al_tbar_load/rn_load/al_tbar_load_rn_exemplar.csv (R/analysis/al_tbar_load_load_tables.R; the exemplar's loads are
# computed from its own NP-DCVs and T-bars, so they do not depend on the DCV-rich cohort) and
# data/derived/al_glom_lr/tbar_distance/al_tbar_distance_g.csv (R/analysis/al_pn_load_tbar_dcv_distance.R). A missing table skips its rows.
local({
  f_ex <- "data/derived/al_tbar_load/rn_load/al_tbar_load_rn_exemplar.csv"
  if (!file.exists(f_ex)) warning("numbers.R: missing ", f_ex, " -- al_exemplar_pn_rn_load_ratio skipped", call. = FALSE) else {
    ex <- utils::read.csv(f_ex, colClasses = c(pre = "character"), stringsAsFactors = FALSE)
    r <- ex$ratio[ex$pre == "720575940624661552"]
    stopifnot(length(r) == 1, is.finite(r))
    df <<- add_row(df, "al_exemplar_pn_rn_load_ratio", format(signif(r, 2), nsmall = 1, trim = TRUE), "auto",
      "FAFB VM5v_adPN exemplar (root 720575940624661552): mean DCV load (sum exp(-d/250 nm) over own DCVs) at its dendritic T-bars onto receptor neurons over that at its dendritic T-bars onto identified other partners. Figure S11f legend.")
  }
  f_g <- "data/derived/al_glom_lr/tbar_distance/al_tbar_distance_g.csv"
  if (!file.exists(f_g)) warning("numbers.R: missing ", f_g, " -- glom_lr_tdd_n_pn_* skipped", call. = FALSE) else {
    g <- utils::read.csv(f_g, stringsAsFactors = FALSE)
    for (ds in c("fafb", "banc")) {
      n <- unique(g$n_pn[g$dataset == ds & g$cls == "al_row" & g$set == "np"])
      stopifnot(length(n) == 1, is.finite(n))
      df <<- add_row(df, sprintf("glom_lr_tdd_n_pn_%s", ds), format(n, big.mark = ","), "auto", sprintf(
        "%s: antennal lobe projection neurons with a skeleton entering the DCV distance-from-synapse analysis. Methods, Figure S11k.", toupper(ds)))
    }
  }
})
# --- Figure 3 / S12 Doc rewrite (2026-11-10): legend and Methods rows -----------
source("R/text/numbers_presyn_placement.R", local = TRUE)
# --- Whole-cell NP-DCV packets, recalibrated (ASB 2026-11-24): soma-zone NP-DCVs excluded before the scan,
# packets <= 1 um of cable, calibrated against NP-DCVs shuffled along each neuron's own cable. Inputs:
# data/derived/neurite_trunk/wc_summary.csv (python/presynapse/neurite_trunk_wholecell_stats.py, full cohort) and data/derived/packet_calibration/
# (python/presynapse/packet_calibration_summary.py, fixed-seed sample). Replaces np_in_packets_* and bouton_swell_banc (retired below). ---
local({
  put <- function(n, v, d) if (!is.null(v) && length(v) == 1 && !is.na(v)) df <<- add_row(df, n, v, "auto", d)
  f_sum <- "data/derived/neurite_trunk/wc_summary.csv"
  f_sh <- "data/derived/packet_calibration/packet_calibration_share.csv"
  f_fe <- "data/derived/packet_calibration/packet_calibration_features.csv"
  f_js <- "data/derived/packet_calibration/packet_calibration.json"
  if (!all(file.exists(c(f_sum, f_sh, f_fe, f_js)))) {
    warning("numbers.R: whole-cell packet inputs missing (", paste(c(f_sum, f_sh, f_fe, f_js)[!file.exists(c(f_sum, f_sh, f_fe, f_js))],
            collapse = ", "), "); packet rows carried forward", call. = FALSE)
    return(invisible())
  }
  pc <- function(x) paste0(trimws(formatC(signif(100 * x, 2), digits = 2, format = "fg")), "%")   # two significant figures
  s2 <- function(x) trimws(formatC(signif(x, 2), digits = 2, format = "fg", flag = "#"))
  ci <- function(e, lo, hi) sprintf("%.2f [%.2f, %.2f]", e, lo, hi)   # fold ratios near 1: two decimals
  pv <- function(p) if (p < 0.001) "< 0.001" else sprintf("%.2g", p)
  S <- data.table::fread(f_sum); Sh <- data.table::fread(f_sh); Fe <- data.table::fread(f_fe)
  js <- jsonlite::fromJSON(f_js)
  for (ds in c("banc", "fafb")) {
    D <- toupper(ds); s <- S[dataset == ds]
    if (nrow(s) == 1) {
      put(paste0("packet_cohort_neurons_", ds), format(s$n_neurons, big.mark = ","),
          sprintf("%s neurons in the whole-cell packet analysis (primary-neurite cohort with the soma at the skeleton root), after excluding efferent neurons. Methods.", D))
      put(paste0("packet_cohort_efferent_excluded_", ds), format(s$n_efferent_excluded, big.mark = ","),
          sprintf("%s efferent neurons (motor, neurosecretory, other efferent) excluded from the whole-cell packet analysis because their own presynapses are incomplete. Methods.", D))
      put(paste0("packet_share_cohort_", ds), pc(s$share_in_packets_pooled),
          sprintf("%s: share of all DCVs outside the soma zone that lie in whole-cell packets (<= 1 um of cable, >= 5 DCVs), pooled over the cohort. Results; Methods.", D))
      put(paste0("packet_cable_median_um_", ds), s2(s$packet_cable_um_median),
          sprintf("%s: median cable length (um) of a whole-cell DCV packet (capped at 1 um). Methods.", D))
      put(paste0("packet_component_cable_median_um_", ds), s2(s$component_cable_um_median),
          sprintf("%s: median cable length (um) of the significant stretch a packet was split from, before the 1 um cap. Methods.", D))
    }
    for (nl in c("uni", "vol")) {
      r <- Sh[dataset == ds & null == nl]
      if (nrow(r) != 1) next
      nm <- c(uni = "uniform", vol = "caliber")[[nl]]
      if (nl == "uni") put(paste0("packet_share_obs_", ds), pc(r$obs_pooled_share),
          sprintf("%s: share of DCVs outside the soma zone in packets, pooled over the calibration sample (observed DCVs). Results.", D))
      put(paste0("packet_share_shuffle_", nm, "_", ds), pc(r$null_pooled_share_mean),
          sprintf("%s: the same share when each neuron's DCVs are shuffled along its own cable %s (mean over shuffles). Results.", D,
                  c(uni = "in proportion to cable length (uniform shuffle)", vol = "in proportion to cable volume (caliber-preserving shuffle)")[[nl]]))
    }
    put(paste0("packet_calibration_neurons_", ds), format(js[[ds]]$neurons_after_efferent_rule, big.mark = ","),
        sprintf("%s neurons in the shuffle calibration of the packet caller (fixed-seed random sample of the cohort, efferent neurons excluded). Methods.", D))
    for (ft in c("own presynapse", "bouton", "near nucleus", "mitochondrion", "branch point")) {
      key <- c("own presynapse" = "presynapse", bouton = "bouton", "near nucleus" = "nucleus", mitochondrion = "mitochondrion",
               "branch point" = "branch_point")[[ft]]
      for (nl in c("uni", "vol")) {
        r <- Fe[dataset == ds & null == nl & chance == "cable" & feature == ft]
        if (nrow(r) != 1) next
        nm <- c(uni = "uniform", vol = "caliber")[[nl]]
        put(sprintf("packet_calibrated_%s_%s_%s", key, nm, ds), ci(r$calibrated_ratio, r$calibrated_lo, r$calibrated_hi),
            sprintf("%s: packets at %s relative to nearby cable, observed over packets of DCVs shuffled %s, with 95%% CI from resampling cell types. Results.",
                    D, ft, c(uni = "uniformly along the cable", vol = "with caliber preserved")[[nl]]))
        put(sprintf("packet_calibrated_%s_%s_%s_p", key, nm, ds), pv(r$p_perm),
            sprintf("%s: one-sided permutation P of that ratio (observed against the shuffles).", D))
      }
    }
  }
  put("packet_calibration_shuffles", js$banc$permutations_per_model,
      "Shuffles per model (uniform, caliber-preserving) in the calibration of the packet caller. Methods.")
})
# --- S11 d: share of soma-surround NP-DCVs in thin processes, s-LNv vs controls (cell_dcv_s12v3_slnv_soma_share_banc) -------
# Read from the panel's sidecar (R/figures/panels_lnv_cytoneme.R; analysis R/analysis/lnv_cytoneme_shell.R on NP-DCVs).
local({
  f <- "figures/figure_3/links/cell_dcv_s12v3_slnv_soma_share_banc_stats.txt"
  L <- if (file.exists(f)) readLines(f, warn = FALSE) else character()
  one <- function(pat) { l <- grep(pat, L, value = TRUE); if (length(l) != 1) { warning("numbers.R: S11d line '", pat, "' not found once in ", f, call. = FALSE); return(character()) }; l }
  nl <- one("^n: s-LNv"); ml <- one("^medians \\(%\\):"); pl <- one("^Mann-Whitney vs DCV-rich controls:")
  n <- regmatches(nl, regexec("s-LNv ([0-9]+), l-LNv ([0-9]+), DCV-rich controls ([0-9]+), DCV-poor controls ([0-9]+)", nl))[[1]]
  m <- regmatches(ml, regexec("s-LNv ([0-9.]+), l-LNv ([0-9.]+), DCV-rich ([0-9.]+), DCV-poor ([0-9.]+)", ml))[[1]]
  p <- regmatches(pl, regexec("s-LNv P = ([0-9.e-]+); l-LNv P = ([0-9.e-]+)", pl))[[1]]
  g <- function(v, i, k) if (length(v) == k) v[i] else NA
  G <- c(slnv = "s-LNv", llnv = "l-LNv", rich = "DCV-rich control", poor = "DCV-poor control")
  for (i in seq_along(G)) {
    df <<- add_row(df, sprintf("s11_slnv_share_n_%s", names(G)[i]), g(n, i + 1, 5), "auto",
      sprintf("BANC %s neurons in the thin-process share panel (cell_dcv_s12v3_slnv_soma_share_banc).", G[[i]]))
    df <<- add_row(df, sprintf("s11_slnv_share_median_%s", names(G)[i]), if (is.na(g(m, i + 1, 5))) NA else paste0(trimws(formatC(signif(as.numeric(g(m, i + 1, 5)), 2), format = "fg", digits = 2)), "%"), "auto",
      sprintf("Median, over %s neurons, of the share of DCVs 1-3 um outside the soma that lie in thin processes (BANC). Results.", G[[i]]))
  }
})
# --- Figure 3h: left-right reproducible partner-specific NP-DCV load, per cell type x partner type pair ---------------------
# (cell_dcv_v4_partner_lr_pairs_combined; R/analysis/connection_load_pair_lr.R writes data/derived/connection_load/connection_load_pair_lr_stats.txt;
# within-compartment arm; testable = >= 2 neurons per side, each with >= 5 synapses onto the partner type)
local({
  f <- "data/derived/connection_load/connection_load_pair_lr_stats.txt"
  if (!file.exists(f)) { warning("numbers.R: ", f, " missing -- figure 3h pair rows left NA"); return(invisible()) }
  s <- readLines(f, warn = FALSE)
  for (ds in c("FAFB", "BANC")) {
    lo <- tolower(ds)
    t1 <- regmatches(s, regexec(sprintf("^%s: ([0-9]+) testable pairs \\(>= [0-9]+ neurons?\\(?s?\\)? per side\\) from ([0-9]+) DCV-rich cell types; Spearman left vs right over pairs (-?[0-9]+\\.[0-9]+)", ds), s))
    t1 <- t1[lengths(t1) > 0][[1]]
    t2 <- regmatches(s, regexec(sprintf("^%s: pairs with q < 0.05: ([0-9]+) .* in ([0-9]+) of ([0-9]+) cell types", ds), s))
    t2 <- t2[lengths(t2) > 0][[1]]
    t3 <- regmatches(s, regexec(sprintf("^%s: sign agreement .* both \\|log2\\| >= log2\\(1.5\\): ([0-9.]+)%% of ([0-9]+)", ds), s))
    t3 <- t3[lengths(t3) > 0][[1]]
    df <<- add_row(df, paste0("f3h_pairs_testable_", lo), format(as.integer(t1[2]), big.mark = ","), "auto",
                   sprintf("%s cell type x compartment x partner cell type pairs testable for left-right reproducible DCV load (DCV-rich types; >= 1 neuron per side, each >= 5 synapses onto the partner type; type-size floor removed 2026-11-11). Results; Methods.", ds))
    df <<- add_row(df, paste0("f3h_pairs_sig_", lo), t2[2], "auto",
                   sprintf("%s pairs whose DCV load onto the partner type, relative to the neuron's other partners, is reproducible left and right (within-neuron partner-shuffle P, BH q < 0.05 over testable pairs). Results.", ds))
    df <<- add_row(df, paste0("f3h_pairs_types_sig_", lo), t2[3], "auto",
                   sprintf("%s DCV-rich cell types with at least one left-right reproducible partner pair. Results.", ds))
    df <<- add_row(df, paste0("f3h_pairs_types_", lo), format(as.integer(t2[4]), big.mark = ","), "auto",
                   sprintf("%s DCV-rich cell types with at least one testable partner pair. Results.", ds))
    df <<- add_row(df, paste0("f3h_pairs_lr_rho_", lo), formatC(signif(as.numeric(t1[4]), 2), format = "fg", digits = 2), "auto",
                   sprintf("%s Spearman correlation, over testable pairs, of the left and right mean log2 fold of DCV load. Results.", ds))
    t4 <- regmatches(s, regexec(sprintf("^%s: %d testable pairs .*shuffle null (-?[0-9]+\\.[0-9]+) \\+- ([0-9]+\\.[0-9]+); z = ([0-9]+\\.[0-9]+)", ds, as.integer(t1[2])), s))
    t4 <- t4[lengths(t4) > 0][[1]]
    t5 <- regmatches(s, regexec(sprintf("^%s: pairs with >= 5 neurons per side: ([0-9]+); Spearman left vs right (-?[0-9]+\\.[0-9]+)", ds), s))
    t5 <- t5[lengths(t5) > 0][[1]]
    df <<- add_row(df, paste0("f3h_pairs_lr_rho_null_", lo), formatC(signif(as.numeric(t4[2]), 2), format = "fg", digits = 2), "auto",
                   sprintf("%s left-right Spearman over testable pairs when partner labels are shuffled within each neuron x compartment (mean of 999 shuffles); the observed value is f3h_pairs_lr_rho_%s. Results.", ds, lo))
    df <<- add_row(df, paste0("f3h_pairs_lr_z_", lo), trimws(formatC(signif(as.numeric(t4[4]), 2), format = "fg", digits = 2)), "auto",
                   sprintf("%s observed left-right Spearman over testable pairs, in standard deviations of the shuffle null. Results.", ds))
    df <<- add_row(df, paste0("f3h_pairs_n5_", lo), t5[2], "auto",
                   sprintf("%s cell type x compartment x partner pairs with >= 5 neurons on each side. Results.", ds))
    df <<- add_row(df, paste0("f3h_pairs_lr_rho_n5_", lo), formatC(signif(as.numeric(t5[3]), 2), format = "fg", digits = 2), "auto",
                   sprintf("%s left-right Spearman over pairs with >= 5 neurons on each side. Results.", ds))
    df <<- add_row(df, paste0("f3h_pairs_strong_sign_pct_", lo), paste0(trimws(formatC(signif(as.numeric(t3[2]), 2), format = "fg", digits = 2)), "%"), "auto",
                   sprintf("%s share of testable pairs at least 1.5-fold on both sides whose left and right folds share a sign (chance 50%%). Results.", ds))
  }
})
# --- Non-NP classes: where they sit and what they measure (2026-11-02) -- see R/text/numbers_nonnp_share.R
source("R/text/numbers_nonnp_share.R", local = TRUE)

# --- MIP model: gain raised on lLN2P_b partners ------------------------------------------------------------------------
.mip <- read_csv_robust("data/derived/influence/al_neuromod_example_gain_unsigned_sil.csv")
.mip <- .mip[.mip$arm == "lLN2P_b" & .mip$direction == "up" & .mip$readout == "lateral horn", ]
df <- add_row(df, "mip_channels_n", length(unique(.mip$channel)), "auto", "FAFB olfactory influence model: sensory channels in the model in which the gain of the direct partners of lLN2P_b (the MIP-expressing local neuron) is raised. Results, modeled neuromodulation.")


# --- Figure 7, drive reallocated (2026-11-12, Ramin Khajeh's comments): python/influence/al_neuromod_reallocation.py -------------------
# R = 1/2 sum_k |p'_k - p_k| x 100%, a readout neuron's share of summed influence over the 61 channels, mean over readout neurons.
local({
  f2 <- function(x) paste0(trimws(formatC(signif(x, 2), format = "fg", digits = 2)), "%")
  mip <- read_csv_robust("data/derived/influence/al_neuromod_realloc_mip.csv")
  mip <- unique(mip[mip$direction == "raised", c("readout", "drive_reallocated_pct")])
  if (nrow(mip) != 2) warning("numbers.R: al_neuromod_realloc_mip.csv has no unique raised row per readout", call. = FALSE)
  g <- function(r) mip$drive_reallocated_pct[mip$readout == r]
  df <<- add_row(df, "mip_realloc_lh_pct", f2(g("lateral horn")), "auto",
    "FAFB olfactory influence model: drive reallocated at lateral-horn output neurons when the gain of the direct partners of lLN2P_b (MIP) is raised 1.34-fold, defined as half the summed absolute change in each neuron's share of influence over all sensory channels, mean over neurons, in percent. Results.")
  df <<- add_row(df, "mip_realloc_kc_pct", f2(g("Kenyon cells")), "auto",
    "FAFB olfactory influence model: drive reallocated at Kenyon cells when the gain of the direct partners of lLN2P_b (MIP) is raised 1.34-fold, defined as half the summed absolute change in each neuron's share of influence over all sensory channels, mean over neurons, in percent. Results.")
  m <- read_csv_robust("data/derived/influence/al_neuromod_realloc_by_modulator.csv")
  pools <- m[grepl("^LH_C[0-9]+$", m$modulator), ]   # lateral-horn types pooled by Figure 6 cluster (2026-11-12), counted apart
  m <- m[!grepl("^LH_C[0-9]+$", m$modulator), ]
  lh <- m[m$readout == "lateral horn", ]; kc <- m[m$readout == "Kenyon cells", ]
  kc <- kc[match(lh$modulator, kc$modulator), ]
  plh <- pools[pools$readout == "lateral horn", ]; pkc <- pools[pools$readout == "Kenyon cells", ]
  pkc <- pkc[match(plh$modulator, pkc$modulator), ]
  df <<- add_row(df, "lh_pools_n", nrow(plh), "auto",
    "FAFB olfactory influence model: connectivity clusters pooling the DCV-rich lateral-horn cell types that send at least 5% of their output to antennal-lobe projection neurons, each modeled as one modulator. Results.")
  df <<- add_row(df, "lh_pools_lh_gt_kc_n", sum(plh$drive_reallocated_pct > pkc$drive_reallocated_pct), "auto",
    "FAFB olfactory influence model: pooled lateral-horn modulator clusters that reallocate more drive at lateral-horn output neurons than at Kenyon cells when their partners' gain is raised 1.34-fold. Results.")
  df <<- add_row(df, "lh_pools_max_pct", f2(max(plh$drive_reallocated_pct)), "auto",
    "FAFB olfactory influence model: largest drive reallocated at lateral-horn output neurons, in percent, by a pooled lateral-horn modulator cluster with its partners' gain raised 1.34-fold. Results.")
  df <<- add_row(df, "al_modulators_n", nrow(lh), "auto", "Antennal-lobe modulators whose partners' gain was raised in the FAFB olfactory model. Results.")
  df <<- add_row(df, "al_realloc_lh_min_pct", f2(min(lh$drive_reallocated_pct)), "auto",
    "FAFB olfactory influence model: smallest drive reallocated at lateral-horn output neurons, in percent, over the antennal-lobe modulators with their partners' gain raised 1.34-fold. Results.")
  df <<- add_row(df, "al_realloc_lh_max_pct", f2(max(lh$drive_reallocated_pct)), "auto",
    "FAFB olfactory influence model: largest drive reallocated at lateral-horn output neurons, in percent, over the antennal-lobe modulators with their partners' gain raised 1.34-fold. Results.")
  df <<- add_row(df, "al_realloc_kc_gt_lh_n", sum(kc$drive_reallocated_pct > lh$drive_reallocated_pct), "auto",
    "FAFB olfactory influence model: antennal-lobe modulators that reallocate more drive at Kenyon cells than at lateral-horn output neurons when their partners' gain is raised 1.34-fold. Results.")
  # rank versus reallocation (python/influence/al_neuromod_reallocation.py -> al_neuromod_realloc_vs_rank.csv)
  rv <- read_csv_robust("data/derived/influence/al_neuromod_realloc_vs_rank.csv")
  df <<- add_row(df, "rank_lh_gt_kc_n", sum(lh$rank_departure > kc$rank_departure), "auto",
    "FAFB olfactory influence model: antennal-lobe modulators whose partner gain change alters the order of sensory channels (rank departure, 1 minus Spearman rho per readout neuron) more at lateral-horn output neurons than at Kenyon cells. Results.")
  df <<- add_row(df, "rank_realloc_rho", sprintf("%.2f", stats::cor(lh$drive_reallocated_pct, lh$rank_departure, method = "spearman")), "auto",
    "FAFB olfactory influence model: Spearman rho, across antennal-lobe modulators (lateral-horn cluster pools excluded), between drive reallocated and rank departure at lateral-horn output neurons. Results.")
  df <<- add_row(df, "eff_channels_kc", sprintf("%.0f", rv$eff_channels_kc_median), "auto",
    "Median effective number of sensory channels driving a Kenyon cell in the FAFB olfactory model, 1 / sum_k p_k^2 of its baseline channel shares (neurons with no drive dropped). Results.")
  df <<- add_row(df, "eff_channels_lh", sprintf("%.0f", rv$eff_channels_lh_median), "auto",
    "FAFB olfactory influence model: median effective number of sensory channels driving a lateral-horn output neuron, 1 / sum of squared baseline channel shares (neurons with no drive dropped). Results.")
})

# ---- Figure 4(f): brain vs nerve-cord agreement of sensory influence, VC vs motor (re-plot of 2026-11-02) --------
local({
  f <- "figures/figure_4/links/soma_dcv_vc_sensory_influence_summary_banc_stats.txt"
  L <- if (file.exists(f)) readLines(f, warn = FALSE) else character()
  l <- grep("^Brain vs nerve-cord Spearman rho over modalities:", L, value = TRUE)
  m <- if (length(l) == 1) regmatches(l, regexec("visceral / circulatory ([0-9.]+) \\(n = ([0-9]+)\\), motor ([0-9.]+) \\(n = ([0-9]+)\\)", l))[[1]] else character()
  if (length(m) != 5) warning("numbers.R: 4(f) rho line not found once in ", f, call. = FALSE)
  g <- function(i) if (length(m) == 5) m[i] else NA
  # 95% bootstrap intervals and the difference test drawn on 4d (ASB 2026-11-09: test on the plot).
  ci <- grep("^95% bootstrap intervals", L, value = TRUE)
  k  <- if (length(ci) == 1) regmatches(ci, regexec("visceral / circulatory ([-0-9.]+) to ([-0-9.]+), motor ([-0-9.]+) to ([-0-9.]+)", ci))[[1]] else character()
  dl <- grep("^Difference \\(visceral / circulatory - motor\\):", L, value = TRUE)
  d  <- if (length(dl) == 1) regmatches(dl, regexec(":\\s*([-0-9.]+), 95% bootstrap interval ([-0-9.]+) to ([-0-9.]+); share of draws with motor >= visceral / circulatory: ([0-9.]+)", dl))[[1]] else character()
  if (length(k) != 5 || length(d) != 5) warning("numbers.R: 4d bootstrap lines not found once in ", f, " -- interval rows NA", call. = FALSE)
  num <- function(x) as.numeric(sub("\\.$", "", x))   # the sidecar ends each sentence with a full stop
  f2 <- function(v, i) if (length(v) == 5) sprintf("%.2f", num(v[i])) else NA
  df <<- add_row(df, "brain_cord_rho_diff_p", if (length(d) == 5) { p <- num(d[5]); if (p == 0) "< 0.0005" else signif(p, 2) } else NA, "auto",
    "Bootstrap P for the difference: share of the 2,000 draws in which the motor rho is at least the visceral / circulatory rho (0 of 2,000 is written < 0.0005, as on the panel).")
})

# ---- S4(c): mitochondria per um of cable and the size-controlled mitochondria excess against soma DCV density ------
# ASB Doc bracket 2026-11-02 on "more mitochondria": "control for size". Since 2026-11-04 the heatmap reads Noah
# Pettit's HOST-MAPPED per-neuron counts (O2 script mito_per_neuron.py), not banc_888_meta's CAVE-segment column,
# which was zero for 69% of cohort neurons with >= 10 host-mapped mitochondria. The old rows soma_density_vs_mito_count_rho_banc /
# mito_density_rho_banc read that column and are retired.
# Read from the S4(c) heatmap's sidecar table (row: <series> | neuron | <metric> | rho | n | lo | hi | p).
local({
  f <- "figures/figure_1/links/soma_dcv_metric_correlation_heatmap_stats.txt"
  L <- if (file.exists(f)) readLines(f, warn = FALSE) else character()
  get <- function(series, metric) {
    l <- grep(sprintf("^\\|%s \\|neuron +\\|%s +\\|", series, metric), L, value = TRUE)
    if (length(l) != 1) { warning("numbers.R: S5(c) row '", series, " / ", metric, "' not found once in ", f,
                                  call. = FALSE); return(NA) }
    sprintf("%.2f", as.numeric(trimws(strsplit(l, "|", fixed = TRUE)[[1]][5])))
  }
  for (ds in c(banc = "BANC", fafb = "FAFB")) {
    k <- tolower(ds)
    df <<- add_row(df, sprintf("s4c_mito_per_cable_rho_%s", k), get(paste(ds, "soma DCV"), "mitochondria / µm cable"), "auto",
      sprintf("Spearman rho, per %s neuron, of soma DCV density against host-mapped mitochondria per um of cable. Results.", ds))
    df <<- add_row(df, sprintf("s4c_mito_excess_rho_%s", k),
      get(paste(ds, "soma DCV"), "mitochondria excess \\(size-controlled\\)"), "auto",
      sprintf("Spearman rho, per %s neuron, of soma DCV density against mitochondria excess (residual of log count on log cable, caliber and synapse counts, fitted without efferent neurons, which carry no excess: their output count is truncated) -- the size-controlled form. Results.", ds))
  }
})

# ---- Placement classes (formerly the figure 2 metric classes): the step-1 NP call per class (O2 script fig2_step1/CALL_RULE.md, amendment 2) -----------
# Counts quoted in the Methods "Metric classes of whole-cell detections". Input: the committed class tables.
local({
  # description words for the class verdicts (ASB 2026-11-29: never "NP classes"; the call_final labels stay as data)
  .cls_word <- c(NP = "not enriched in DCV-poor neurons (other classes)", `non-NP` = "enriched in DCV-poor neurons", unresolved = "unresolved")
  for (fam in c(banc = "banccellcore3", fafb = "fafbcellcore3")) {
    ds <- names(which(c(banc = "banccellcore3", fafb = "fafbcellcore3") == fam))
    f <- sprintf("data/derived/dcv_appearance/class_inclusion_%s.csv", fam)
    if (!file.exists(f)) { warning("numbers.R fig2 step 1: ", f, " absent -- rows skipped", call. = FALSE); next }
    cl <- read.csv(f, stringsAsFactors = FALSE)
    for (k in c(np = "NP", nonnp = "non-NP", unresolved = "unresolved")) {
      nm <- names(which(c(np = "NP", nonnp = "non-NP", unresolved = "unresolved") == k))
      # fig2_classes_* carry the FINAL call, the one the text and the flags use; the vote alone is fig2_classes_vote_*.
      df <<- add_row(df, sprintf("fig2_classes_vote_%s_%s", nm, ds), as.character(sum(cl$call == k)), "auto", sprintf(
        "%s whole-cell placement classes called %s by the step-1 two-axis vote alone, before rulings (of %d; O2 script fig2_step1/CALL_RULE.md amendment 2).",
        toupper(ds), .cls_word[[k]], nrow(cl)))
      df <<- add_row(df, sprintf("fig2_classes_%s_%s", nm, ds), as.character(sum(cl$call_final == k)), "auto", sprintf(
        "%s whole-cell placement classes %s in the final call (of %d; O2 script fig2_step1/inclusion.py). Results; Methods, Metric classes of whole-cell detections.",
        toupper(ds), .cls_word[[k]], nrow(cl)))
    }
    # The FINAL calls (evidence call + ASB's rulings, inclusion.py RULE_BANC), which figure 2a/b draw and the
    # figure 3 NP flags use. FAFB has no ruling, so its final counts equal the evidence counts.
    if ("call_final" %in% names(cl)) {
      for (k in c(np = "NP", nonnp = "non-NP", unresolved = "unresolved")) {
        nm <- names(which(c(np = "NP", nonnp = "non-NP", unresolved = "unresolved") == k))
        df <<- add_row(df, sprintf("fig2_classes_final_%s_%s", nm, ds), as.character(sum(cl$call_final == k)), "auto", sprintf(
          "%s whole-cell placement classes %s in the FINAL call (evidence call plus expert rulings; O2 script fig2_step1/inclusion.py). Results; Methods.",
          toupper(ds), .cls_word[[k]]))
      }
      df <<- add_row(df, sprintf("fig2_classes_ruled_nonnp_%s", ds),
        as.character(sum(cl$call_final == "non-NP" & cl$call != "non-NP")), "auto", sprintf(
        "%s placement classes unresolved by the evidence call and ruled enriched in DCV-poor neurons by an expert (incl. those flagged to revisit). Results; Methods.", toupper(ds)))
      df <<- add_row(df, sprintf("fig2_np_detection_share_%s", ds),
        sprintf("%.1f%%", 100 * sum(cl$share_of_corpus[cl$call_final == "NP"])), "auto", sprintf(
        "Share of %s classed whole-cell detections in the other classes, those not enriched in DCV-poor neurons (final call). Results.", toupper(ds)))
    } else warning("numbers.R fig2 step 1: ", f, " has no call_final -- final-call rows skipped", call. = FALSE)
    # the total, so "Of the 21 classes" is linked too (ASB 2026-11-02, "should be dynamic number")
    df <<- add_row(df, sprintf("fig2_classes_n_%s", ds), as.character(nrow(cl)), "auto", sprintf(
      "%s whole-cell placement classes in the step-1 vote, the denominator of fig2_classes_*_%s. Results; Methods.",
      toupper(ds), ds))
  }
})

# ---- Metric classes: soma enrichment against class size (ASB 2026-11-29) ----------------------------------------
# Spearman rho across the sub-pixel metric classes (the classes figure 1 draws) between each class's soma log2
# enrichment over the whole corpus (soma_log2e of the class inclusion table, O2 script fig2_step1/inclusion.py) and its
# median sub-pixel diameter (the "class N ...: median=" lines of the size-density sidecar, O2 script fig2_step3/class_size_density.py).
local({
  for (ds in c("banc", "fafb")) {
    f_inc  <- sprintf("data/derived/dcv_appearance/class_inclusion_%scellsp.csv", ds)
    f_size <- sprintf("figures/figure_2/links/cell_dcv_class_size_density_%s_sp_stats.txt", ds)
    nm <- sprintf("metric_classes_soma_diameter_rho_%s", ds)
    if (!all(file.exists(c(f_inc, f_size)))) {
      warning("numbers.R metric classes: ", f_inc, " or ", f_size, " ABSENT -- ", nm, " NOT written.", call. = FALSE)
      next
    }
    inc <- read.csv(f_inc, stringsAsFactors = FALSE)
    size_lines <- grep("^class [0-9]+ (NP|non-NP): n=[0-9]+ .*median=[0-9.]+", readLines(f_size, warn = FALSE), value = TRUE)
    size <- data.frame(display_id = as.integer(sub("^class ([0-9]+) .*", "\\1", size_lines)),
                       diam_median_nm = as.numeric(sub(".* median=([0-9.]+) .*", "\\1", size_lines)))
    # the sidecar numbers classes by display id, as the inclusion table's display_id does; every class must match once
    both <- merge(inc[, c("display_id", "soma_log2e")], size, by = "display_id")
    if (nrow(both) != nrow(inc) || nrow(both) != nrow(size))
      stop("numbers.R metric classes: ", nrow(inc), " classes in ", f_inc, ", ", nrow(size), " in ", f_size,
           ", ", nrow(both), " matched on display_id")
    rho <- suppressWarnings(cor.test(both$soma_log2e, both$diam_median_nm, method = "spearman"))
    df <<- add_row(df, nm, formatC(signif(unname(rho$estimate), 2), digits = 2, format = "fg", flag = "#"), "auto", sprintf(
      "%s: Spearman rho, across the %d whole-cell metric classes, between each class's log2 enrichment in the soma (share of the class's detections in the soma over the share of all detections there, whole corpus) and the class's median DCV diameter; Spearman p = %.2g. Results (NP-DCVs are trafficked from the cell body).",
      toupper(ds), nrow(both), rho$p.value))
  }
})

# ---- Figure 2 on CONTINUOUS axes (O2 2026-11-02) -----------------------------------------
# Inputs are written by O2 script fig2_step3/axes.py (stages table/axes/pertype/crossds/retrieval) and copied small into
# data/derived/dcv_appearance/; the step-2e grouping verdict is data/derived/dcv_appearance/clustering_screen_leaderboard_banc.csv. Every row WARNS and is
# skipped (then carried forward) if its file is absent. Axis names follow axes.py AXES.
local({
  rj <- function(f) if (file.exists(f)) jsonlite::fromJSON(f) else { warning("numbers.R fig2 step 3: ", f, " absent -- rows skipped", call. = FALSE); NULL }
  big <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
  f2 <- function(x) sprintf("%.2f", x)
  for (ds in c("banc", "fafb")) {
    DS <- toupper(ds)
    # S9f, S10e on the final population: axes_2p.py. The retrieval rows below stay on the older selection (no panel, not cited).
    tb <- rj(sprintf("data/derived/dcv_appearance/appearance_axes_%s_lr.json", ds))
    if (!is.null(tb)) {
      df <<- add_row(df, sprintf("fig2_axes_dcvs_%s", ds), big(tb$dcvs), "auto", sprintf(
        "%s primary-neurite and linker DCVs of DCV-rich neurons on the 13 mask features (O2 script fig2_step3/axes_2p.py).", DS))
      df <<- add_row(df, sprintf("fig2_axes_artefact_share_%s", ds), sprintf("%.1f%%", 100 * tb$share_flagged), "auto", sprintf(
        "%s: percentage of usable primary-neurite and linker DCVs of DCV-rich neurons removed by the dataset's artifact rule before measuring the 4 nm mask features. Methods, 4 nm mask features.", DS))
    }
    lr <- tb
    if (!is.null(lr)) {
      df <<- add_row(df, sprintf("fig2_axes_neurons_%s", ds), big(lr$neurons), "auto", sprintf(
        "%s neurons of DCV-rich types with >= %d primary-neurite and linker DCVs, each the mean of its DCVs on each feature.", DS, lr$min_dcv_per_neuron))
      if (!is.null(lr$anchors_lr_spearman))
        df <<- add_row(df, sprintf("fig2_axes_anchor_lr_rho_%s", ds), f2(max(unlist(lr$anchors_lr_spearman))), "auto", sprintf(
          "%s: the highest left-right Spearman rho among the per-neuron CALIBRATION anchors (cytoplasm level, membrane level, their difference) over two-sided cell types -- the check that calibrated darkness (fig2_axes_lr_rho_darkness_%s) agrees left-right beyond what the calibration itself carries (review A3). Methods.", DS, ds))
      df <<- add_row(df, sprintf("fig2_axes_two_sided_types_%s", ds), big(lr$two_sided_types), "auto", sprintf(
        "%s cell types with neurons of DCV-rich types with enough primary-neurite and linker DCVs measured on the 4 nm mask features on both sides of the body, used for the left-right agreement of cell-type positions.", DS))
      for (ax in c("diameter", "darkness", "contrast", "edge_sharp", "centre_edge", "halo_frac", "axis_ratio"))
        df <<- add_row(df, sprintf("fig2_axes_lr_rho_%s_%s", ax, ds), f2(lr$axes[[ax]]$lr_spearman), "auto", sprintf(
          "%s: Spearman rho between the left and right medians of two-sided cell types on the %s axis (O2 script fig2_step3/axes_2p.py).", DS, ax))
    }
  }
  cx <- rj("data/derived/dcv_appearance/appearance_axes_crossds.json")
  if (!is.null(cx)) {
    df <<- add_row(df, "axes_shared_types", big(cx$shared_types), "auto",
      "Cell types present in both FAFB and BANC with neurons of DCV-rich types with enough primary-neurite and linker DCVs measured on the 4 nm mask features (BANC grouped by FAFB cell type, connectivity types pooled).")
    for (ax in c("diameter", "darkness", "contrast", "edge_sharp", "centre_edge", "halo_frac", "axis_ratio"))
      df <<- add_row(df, sprintf("fig2_axes_banc_fafb_rho_%s", ax), f2(cx$axes[[ax]]$spearman), "auto", sprintf(
        "Spearman rho between BANC and FAFB cell-type medians on the %s axis (shuffled 95th percentile %.2f).", ax, cx$axes[[ax]]$null_p95))
  }
  lb <- "data/derived/dcv_appearance/clustering_screen_leaderboard_banc.csv"
  if (file.exists(lb)) {
    L <- utils::read.csv(lb)
    cand <- L[L$candidate %in% c(TRUE, "True") & !(L$collapsed_full %in% c(TRUE, "True")), ]
  } else warning("numbers.R fig2 step 3: ", lb, " absent -- grouping rows skipped", call. = FALSE)
})

# ---- Figure S10 (a): rank of a held-out cell type's other-side copy, CNN against hand-feature set model ----
# Repointed 2026-11-05 from step 2k's table (0.10, hand 0.13, 190 types; a retired model). Input: the panel's sidecar, and the per-n CIs of its source table.
# Ranks: 0 = nearest, 0.5 = chance. The four BANC<->FAFB rows of step 2k have no counterpart on this page and are retired.
local({
  f <- "figures/figure_2/links/cell_dcv_setmodel_retrieval_combined_stats.txt"
  if (!file.exists(f)) { warning("numbers.R S10a: ", f, " ABSENT -- fig2_setmodel_* rows NOT written.", call. = FALSE); return(invisible()) }
  s <- readLines(f, warn = FALSE)
  f2 <- function(x) formatC(signif(x, 2), format = "fg", digits = 2, flag = "#")   # two significant figures: 0.029, not 0.03
  add <- function(nm, v, d) df <<- add_row(df, nm, v, "auto", d)
  cu <- grep("^s[0-9]+ curve: ", s, value = TRUE)
  if (length(cu) != 3) warning("numbers.R S10a: expected 3 seeds, found ", length(cu), call. = FALSE)
  at <- function(n, what) sapply(cu, function(l) as.numeric(regmatches(l, regexec(sprintf("n%d [^(]*?%s ([0-9.]+)", n, what), l, perl = TRUE))[[1]][2]), USE.NAMES = FALSE)
  sh <- grep("^shuffled-partner CNN", s, value = TRUE)
  if (length(sh) == 1) add("setmodel_shuffle_rank64_banc", f2(as.numeric(regmatches(sh, regexec("n64 ([0-9.]+)", sh))[[1]][2])), "The CNN trained with shuffled partners (seed 42), 64 DCVs. Results.")
})
local({
  f <- "data/derived/dcv_appearance/continuous_axes_banc_type_axes.csv"
  if (!file.exists(f)) { warning("numbers.R fig2 (d): ", f, " ABSENT -- fig2_celltypes_* rows NOT written.", call. = FALSE); return(invisible()) }
  t <- utils::read.csv(f, stringsAsFactors = FALSE)
  pct <- function(x) 100 * rank(x, ties.method = "average", na.last = "keep") / sum(!is.na(x))
  t$diameter_pct <- pct(t$diameter)
  pep <- t$evidence %in% "protein_expression" & !is.na(t$known_peptides) & t$known_peptides != "" &
         !grepl("^KC", t$cell_type) & t$n_neurons >= 3
  add <- function(nm, v, d) df <<- add_row(df, nm, v, "auto", d)
  g <- "data/derived/dcv_appearance/class_inclusion_banccellcore3.csv"
  if (file.exists(g)) {
    cl <- utils::read.csv(g, stringsAsFactors = FALSE)
    if ("call_final" %in% names(cl)) add("classes_ruled_np_banc", as.character(sum(cl$call_final == "NP" & cl$call != "NP")),
      "BANC placement classes of the final fit (banccellcore3) ruled NP by an expert where the evidence call was not NP. Results; Methods.")
    if (all(c("call_final", "presyn_log2e", "soma_log2e", "dense_share") %in% names(cl))) {
      non <- cl[cl$call_final != "NP", ]
      soma <- non[non$soma_log2e > 0, ]
      if (nrow(soma) != 1) stop("numbers.R: expected one soma-enriched BANC non-NP class, found ", nrow(soma))
    }
  } else warning("numbers.R fig2 (d): ", g, " absent -- classes_ruled_np_banc NOT written.", call. = FALSE)
})

# ---- Figure 2 (d-f), S10 on the final NP-DCV population. These were typed in the Sheet; now read from the sidecars. ----
local({
  add <- function(nm, v, d) { if (!length(v)) return(invisible()); df <<- add_row(df, nm, v, "auto", d) }  # skipped row keeps its carried-forward value
  L <- "figures/figure_2/links/"
  need <- function(f) { if (file.exists(f)) readLines(f, warn = FALSE) else { warning("numbers.R fig2 final: ", f, " ABSENT -- its rows NOT written.", call. = FALSE); NULL } }
  got <- function(s, rx) { x <- regmatches(s, regexec(rx, s)); x <- x[lengths(x) > 1]; if (!length(x)) { warning("numbers.R fig2 final: NO LINE MATCHES ", rx, " -- row SKIPPED (carried forward). If the Figure 2 sidecar format has changed, update this parser.", call. = FALSE); return(character(0)) }; x[[1]][2] }
  big <- function(x) format(as.numeric(gsub(",", "", x)), big.mark = ",", scientific = FALSE, trim = TRUE)
  # Cell types drawn on the Figure 2a map (DCV-rich types with at least 20 usable primary-neurite and linker DCVs), one dot
  # per type in the final-run triage map sidecar. NOT the supervised network's population: that is sup_population_types_*.
  s <- need(paste0(L, "cell_dcv_triage_map_banc_stats.txt"))
  if (!is.null(s))
    add("rich_map_types_banc", big(got(s, "^type dots: ([0-9,]+) cell types")), "BANC cell types in the networks' population (types with at least 20 usable primary-neurite and linker DCVs) that are DCV-rich on soma NP-DCV density, drawn one dot each on the triage map. Methods.")
  s <- need(paste0(L, "cell_dcv_setmodel_retrieval_combined_stats.txt"))
  if (!is.null(s)) {
    cu <- grep("^s42 curve: ", s, value = TRUE)[1]
    for (n in c(10, 20, 40, 64, 128)) add(sprintf("fig2_cnn_types%d", n), got(cu, sprintf("n%d [^(]*\\(types ([0-9]+)\\)", n)), sprintf("Held-out test types with enough neurons on both sides for bags of %d DCVs.", n))
  }
  s <- need(paste0(L, "cell_dcv_artefact_filter_banc_stats.txt"))
  if (!is.null(s)) {
    j <- jsonlite::fromJSON(grep("^\\{", s, value = TRUE)[1])
  }
  f <- "data/derived/dcv_appearance/np_metric_classes_banccellcore3.csv"
  if (file.exists(f)) add("vision_fit_classes", nrow(.rd_csv(f)), "Classes of the BANC placement-class fit the vision population is selected from (banccellcore3). Methods.")
  f <- "data/derived/dcv_appearance/appearance_axes_banc_lr.json"
  if (file.exists(f)) add("axes_rows_banc", big(jsonlite::fromJSON(f)$rows_usable), "Usable BANC DCVs of the final population before the artifact rule. Legend; Methods, 4 nm mask features.")
  s <- need(paste0(L, "cell_dcv_axes_types_banc_stats.txt"))
  if (!is.null(s)) add("types_axes_np_rows", as.character(sum(grepl("^[^\t]+ \\([^\t]*\\)\t", s))), "Cell types with protein-level neuropeptide evidence named in the BANC mask-feature cell-type panel (asset cell_dcv_axes_types_banc). Legend.")
  f <- "data/derived/dcv_calls/dcv_diameter_populations.csv"
  if (file.exists(f)) {
    p <- .rd_csv(f); key <- c(`all classed whole-cell detections` = "all", `whole-cell NP-DCVs` = "np")
    for (i in which(p$population %in% names(key))) {
      k <- key[[p$population[i]]]
      add(sprintf("dcv_diam_median_%s_%s_nm", k, p$dataset[i]), sprintf("%.0f", p$median_diam_nm[i]), sprintf("%s: median diameter, in nm, of %s. Introduction.", toupper(p$dataset[i]), sub("detections", "DCV detections", p$population[i])))
      add(sprintf("dcv_disc_px4_%s_%s", k, p$dataset[i]), sprintf("%.0f", p$disc_px_4nm[i]), sprintf("%s: area in pixels, at 4 nm per pixel, of a disc whose diameter is the median diameter of %s. Introduction.", toupper(p$dataset[i]), sub("detections", "DCV detections", p$population[i])))
    }
  }
  # S10 supervised models and the label-free clustering network.
  # Read from the committed results, so a missing file warns and writes no row.
  q_dir <- "data/derived/fig2_cnn/"
  # Only arm q64 is reported (ASB 2026-11-05); the soma and 160 nm arms chose it and stay in results/ as the record.
  q_files <- paste0(q_dir, c("q64_summary.json", "q64_tests.json"))
  if (all(file.exists(q_files))) {
    q_64 <- jsonlite::fromJSON(q_files[1])
    add("sup_types_n", q_64$n_types, "Cell types of the supervised neuropeptide classifier: protein-level labels, Kenyon cells excluded, DCV-rich types with at least 2 neurons in the supervised population. Methods.")
    add("sup_heads_n", q_64$n_heads, "BANC: outputs (one per neuropeptide) of the supervised neuropeptide classifier trained on primary-neurite and linker DCV crops of DCV-rich neurons. Methods.")
    q_cap <- read.csv(paste0(q_dir, "curve.csv"))
    q_cap <- q_cap[q_cap$model == "q64", ]
    # The pair test is drawn in the similarity panel (asset cell_dcv_peptide_cnn_s26_similarity_banc); its sidecar carries the
    # test JSON that O2 script fig2_step2m/assemble_s26.py read, so these rows quote what the panel shows.
  } else warning("numbers.R fig2 final: step 2q results ABSENT -- S10 rows NOT written.", call. = FALSE)
  # S10 (f): non-protein pairs through the q64 models. Read from the committed results; a missing file warns and writes no row.
  rna_dir <- "data/derived/fig2_cnn/"
  rna_files <- paste0(rna_dir, c("rna_summary.json", "rna_head_tests.csv", "rna_pair_scores.csv"))
  if (all(file.exists(rna_files))) {
    rna_s <- jsonlite::fromJSON(rna_files[1])
    rna_h <- read_csv_robust(rna_files[2])
    rna_p <- read_csv_robust(rna_files[3])
    add("sup_rna_pairs_n", rna_s$n_pairs, "BANC: (cell type, neuropeptide) pairs with RNA-level or other non-protein evidence, tested on a supervised neuropeptide classifier output that passed the held-out cell-type test.")
    add("sup_rna_types_n", rna_s$n_types, "BANC: cell types in the (cell type, neuropeptide) pairs with RNA-level or other non-protein evidence tested on a passing supervised neuropeptide classifier output.")
    add("sup_rna_heads_n", rna_s$n_heads_with_pairs, "BANC: supervised neuropeptide classifier outputs that passed the held-out cell-type test and have at least 1 (cell type, neuropeptide) pair with RNA-level or other non-protein evidence.")
    for (i in which(rna_h$n_carriers >= 2)) {
      add(sprintf("sup_rna_auc_%s", rna_h$head[i]), sprintf("%.2f", rna_h$auc[i]), sprintf("AUC, carrier types with non-protein evidence against cell types without evidence, output %s. Results.", rna_h$head[i]))
      add(sprintf("sup_rna_q_%s", rna_h$head[i]), sprintf("%.2g", rna_h$q[i]), sprintf("BH q of that AUC, output %s, cell-type permutation null. Results.", rna_h$head[i]))
    }
    for (i in which(rna_h$n_carriers == 1 & rna_h$head != "hug")) {
      r1 <- rna_p[rna_p$head == rna_h$head[i], ]
      add(sprintf("sup_rna_rank_%s", rna_h$head[i]), r1$rank, sprintf("Rank of %s on the %s output among cell types without evidence. Results.", r1$ctype, rna_h$head[i]))
    }
    rna_hug <- rna_p[rna_p$head == "hug", ]
    if (nrow(rna_hug) == 1) {
    } else warning("numbers.R fig2 final: ", nrow(rna_hug), " hug rows in ", rna_files[3],
                   " (hug is not a passing output of this model) -- sup_rna_hug_rank / sup_rna_hug_bg_n NOT written.", call. = FALSE)
  } else warning("numbers.R fig2 final: rna_* results ABSENT -- sup_rna rows NOT written.", call. = FALSE)
  # Doc var/ links that had no row (checked 2026-11-05). Each read from its producer's output, none typed here.
  lb <- function(x) need(paste0(L, x))
  s <- lb("cell_dcv_cnn_dcv_umap_banc_stats.txt")
  if (!is.null(s)) add("cnn_bag_size", got(s, "^bags [0-9,]+ of ([0-9]+) DCVs"), "BANC: number of DCVs in one bag, the unit embedded by the CNN map of primary-neurite and linker DCVs.")
  s <- lb("cell_dcv_cnn_celltype_umap_banc.labs.tsv")
  if (!is.null(s)) add("cnn_n_dcvs", got(s, "\\(([0-9]+) DCVs per neuron\\)"), "DCVs per neuron in each neuron's embedding on the cell-type map.")
  s <- lb("cell_dcv_setmodel_retrieval_combined_stats.txt")
  if (!is.null(s)) add("cnn_seeds", length(grep("^s[0-9]+: cnn ", s)), "Seeds of the CNN and set models. Methods.")
  s <- lb("cell_dcv_axes_parity_combined.csv")
  if (!is.null(s)) add("hand_set_features", got(s, "^features,\"([0-9]+),"), "Mask features given to the hand-feature set model. Methods.")
  s <- lb("cell_dcv_core_ring_ccv_cut_combined_stats.txt")
  if (!is.null(s)) add("ccv_cut_banc", got(s, "^BANC:.*cut core/ring >= ([0-9.]+)"), "BANC: cut on the ratio of core to ring mean intensity of a whole-cell detection; detections at or above it are removed as clear-core vesicles. Methods.")
  s <- lb("cell_dcv_class_inclusion_banc_core3.labs.tsv")
  if (!is.null(s)) add("class_rule_log2", got(s, "log2 > ([0-9.]+), 95% CI above 0"), "Enrichment in DCV-poor neurons above which a placement class is called enriched in DCV-poor neurons (log2). Methods.")
  s <- lb("cell_dcv_celltype_profile_banc.labs.tsv")
  if (!is.null(s)) add("profile_metrics_n", got(s, "metrics of Figure 2a \\(([0-9]+) of [0-9]+;"), "Whole-cell metrics drawn in the cell-type matrix, after dropping duplicates.")
  s <- lb("cell_dcv_metric_class_umap_banc_core3_stats.txt")
  s <- lb("cell_dcv_metric_class_umap_fafb_stats.txt")
  if (!is.null(s)) {
    add("appearance_corpus_vesicles_fafb", big(got(s, "^crops: ([0-9]+)")), "FAFB DCV crops in the metric map layout. Methods.")
    add("appearance_corpus_neurons_fafb", big(got(s, "^neurons: ([0-9]+)")), "Number of FAFB neurons that the whole-cell DCV image crops drawn on the placement-class map come from. Legends; Methods.")
  }
  # The class size densities on figure 2 and S8 are the sub-pixel panels (python/page_assembly/assemble_pages.py: *_sp), so these rows read the _sp sidecars.
  s <- lb("cell_dcv_class_size_density_banc_sp_stats.txt")
  s <- lb("cell_dcv_class_size_density_fafb_sp_stats.txt")
  if (!is.null(s)) add("size_one_value_classes_fafb", got(s, "^classes with >= [0-9.]+ of detections on one diameter value: ([0-9]+)"), "Metric classes with at least 85% of detections on one sub-pixel diameter value, FAFB.")
  for (ds in c("banc", "fafb")) {
    f <- sprintf("data/derived/dcv_appearance/dcv_poor_types_%s.csv", ds)
    if (file.exists(f)) {
      p <- utils::read.csv(f)
      add(sprintf("dcv_poor_types_%s", ds), big(sum(tolower(p$dcv_poor) == "true")), sprintf("DCV-poor cell types, %s: below the 5th percentile of cell-type medians. Methods.", toupper(ds)))
      add(sprintf("dcv_poor_types_of_%s", ds), big(nrow(p)), sprintf("Cell types with a median soma DCV density, %s. Methods.", toupper(ds)))
    } else warning("numbers.R fig2 final: ", f, " ABSENT -- its rows NOT written.", call. = FALSE)
  }
  f <- "data/derived/fig2_cnn/eval_2r.json"
  if (file.exists(f)) {
    r2 <- jsonlite::fromJSON(f); 
  } else warning("numbers.R fig2 final: ", f, " ABSENT -- its rows NOT written.", call. = FALSE)
})
# ---- Housekeeping-gene sentences of the Methods, figures S6 and S4(e) ----------------------------
# S6 rows read the committed check tables of R/analysis/expression_normalization_check.R. The S4(e) ratio and partial are
# computed here on the scan's own inputs and stop if the raw rho does not reproduce the scan.
local({
  f_chk <- "data/derived/single_cell/expression_normalization_check.csv"; f_hk <- "data/derived/single_cell/expression_normalization_housekeeping.csv"
  if (!all(file.exists(c(f_chk, f_hk)))) {
    warning("numbers.R: ", f_chk, " or ", f_hk, " absent -- s6_ and hk_ rows not computed", call. = FALSE)
    return(invisible(NULL))
  }
  chk <- .rd_csv(f_chk, show_col_types = FALSE); hk <- .rd_csv(f_hk, show_col_types = FALSE)
  add <- function(nm, v, d) df <<- add_row(df, nm, v, "auto", d)
  arm_name <- c(ORN = "olfactory receptor neuron", CX = "central-complex", PN = "projection neuron",
                OPTIC = "optic-lobe", MB = "mushroom-body")
  for (a in names(arm_name)) {
    b <- chk[chk$arm == a & chk$normalization == "cp10k", ]
    if (nrow(b) != 1) stop("numbers.R: ", f_chk, " has ", nrow(b), " cp10k rows for arm ", a)
    if (b$n_above_chance != 0)
      warning("numbers.R: a gene clears chance in S7 arm ", a, ", so the sentence these rows support is false", call. = FALSE)
    # MB's strongest gene sits at the bar, so its pair is given to three places; two would read as a tie.
    fmt <- if (a == "MB") "%.3f" else "%.2f"
    add(paste0("s6_rho_max_", tolower(a)), sprintf(fmt, b$max_abs_rho),
        paste0("Largest |Spearman rho| of any displayed gene against DCV density in the ", arm_name[[a]],
               " arm of S7 (", b$top_gene, ", ", b$n_types, " cell types). ", f_chk, ", cp10k. Methods."))
    add(paste0("s6_chance_", tolower(a)), sprintf(fmt, b$chance_fw95),
        paste0("Family-wise chance level for s6_rho_max_", tolower(a),
               ": 95th percentile of the maximum |rho| over 2,000 shuffles of DCV density. Methods."))
  }
  s <- hk[hk$measure == "excluded_gene_share" & hk$arm %in% names(arm_name), ]
  if (nrow(s) != length(arm_name)) stop("numbers.R: ", f_hk, " lacks excluded_gene_share for an S7 arm")

  # The genes the Results name from the S4(e) scan, on its own estimator (mean cp10k) and hemilineages.
  genes <- c("Nplp1", "Pal2", "amon", "7B2", "Rab3", "CtsB1", "Vha68-1", "Vha16-1")
  ref <- c("Act5C", "Gapdh1", "alphaTub84B", "RpL32", "RpS17")
  pb <- .rd_csv("data/single_cell/cachero_hemilineage_pseudobulk.csv.gz", show_col_types = FALSE)
  pb <- pb[pb$gene %in% c(genes, ref), c("hemilineage", "gene", "mean_cp10k")]
  dcv <- .rd_csv("data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv", show_col_types = FALSE)
  dcv <- dcv[is.finite(dcv$banc_med_dcv_density), ]
  hem <- intersect(unique(.rd_csv("data/single_cell/cachero_hemilineage_gene_expression.csv", show_col_types = FALSE)$hemilineage),
                   dcv$hemilineage)
  x <- sapply(c(genes, ref), function(g) {
    p <- pb[pb$gene == g, ]
    v <- p$mean_cp10k[match(hem, p$hemilineage)]
    if (anyNA(v)) stop("numbers.R: ", g, " lacks a hemilineage in the cord pseudobulk")
    v
  })
  y <- dcv$banc_med_dcv_density[match(hem, dcv$hemilineage)]
  G <- exp(rowMeans(log(x[, ref] + 1)))
  sp <- function(a, b) stats::cor(a, b, method = "spearman")
  scan <- .rd_csv("data/derived/single_cell/hemilineage_dcv_gene_scan.csv", show_col_types = FALSE)
  raw <- apply(x[, genes], 2, sp, y)
  d <- max(abs(raw - scan$rho_dcv_density[match(genes, scan$gene)]))
  if (!is.finite(d) || d > 0.001) stop("numbers.R: cord rho differs from the S5(e) scan by ", signif(d, 2))
  ratio <- apply(x[, genes] / G, 2, sp, y)
})

# Figure S12 (k): R/text/numbers_dcv_packets.R since 2026-11-08; S12(l) dropped.

# ---- Figure 4a: the known VC-motor split with soma size taken out (Methods) ----------------
# AUC of median soma DCV density over the known types, after regressing log10 median soma volume
# out of log10 density, and of soma volume alone. Same types as soma_dcv_efferent_known_split_banc
# (connectivity types pooled); the density-only AUC here must reproduce that panel's 0.88.
.sv_auc <- local({
  fp <- "data/banc/banc_888_soma_dcv_density_scores_v2.parquet"
  if (!file.exists(fp) || !file.exists("data/derived/influence/efferent_cns_output.csv") || !file.exists("data/derived/influence/efferent_lm_evidence.csv")) {
    warning("numbers.R: Figure 4a soma-size rows left NA -- an input is absent")
    c(density = NA_real_, residual = NA_real_, volume = NA_real_)
  } else {
    s <- arrow::read_parquet(fp, col_select = c("banc_888_id", "soma_vol_um3", "dcv_density_score"), as_data_frame = FALSE)
    s <- as.data.frame(dplyr::mutate(s, root_id = arrow::cast(banc_888_id, arrow::utf8())))   # uint64: text inside arrow
    e <- utils::read.csv("data/derived/influence/efferent_cns_output.csv", colClasses = "character")[, c("root_id", "cell_type")]
    e$cell_type <- sub("_[a-z]$", "", e$cell_type)
    lm_ev <- utils::read.csv("data/derived/influence/efferent_lm_evidence.csv", colClasses = "character")[, c("cell_type", "evidence_class")]
    lm_ev <- lm_ev[lm_ev$evidence_class %in% c("lm_vc", "lm_motor") & !duplicated(lm_ev$cell_type), ]
    m <- merge(merge(e, s, by = "root_id"), lm_ev, by = "cell_type")
    per_type <- stats::aggregate(cbind(dcv_density_score, soma_vol_um3) ~ cell_type + evidence_class, m, stats::median)
    is_vc <- per_type$evidence_class == "lm_vc"
    auc <- function(v) (sum(rank(v)[is_vc]) - sum(is_vc) * (sum(is_vc) + 1) / 2) / (sum(is_vc) * sum(!is_vc))
    ld <- log10(per_type$dcv_density_score); lv <- log10(per_type$soma_vol_um3)
    c(density = auc(ld), residual = auc(stats::residuals(stats::lm(ld ~ lv))), volume = auc(lv))
  }
})
df <- df |>
  add_row("efferent_known_auc_soma_residual", sprintf("%.2f", .sv_auc[["residual"]]), "auto",
          "BANC efferent cell types known from light microscopy: AUC separating visceral or circulatory types from motor types on median somatic DCV density after regressing log10 median soma volume out of log10 density. Methods.") |>
  add_row("efferent_known_auc_soma_volume", sprintf("%.2f", .sv_auc[["volume"]]), "auto",
          "BANC efferent cell types known from light microscopy: AUC separating visceral or circulatory types from motor types on median soma volume alone. Methods.")

# CARRY-FORWARD AND CSV WRITE MOVED HERE, below every block (2026-10-14). They used to sit above the
# vesicle-size block and everything after it, so those rows reached the Sheet but never numbers.csv --
# the tracked file a reader checks was silently missing rows the Doc resolved.
# ROWS THIS RUN COULD NOT COMPUTE ARE CARRIED FORWARD, LOUDLY (added 2026-10-07). Many rows read
# inputs that can go missing for reasons that say nothing about the number -- the single-cell
# tree is a Dropbox folder whose files become 0-byte placeholders when it is not "available
# offline". Each such block already WARNS and skips; but the CSV was then rewritten without the
# row and write_sheet() REPLACED the Sheet tab, so a dehydrated folder silently deleted 67 rows
# from the Sheet on 2026-10-07 and would have turned every var/ link to them red in the Doc.
# A row absent from this run but present in the last committed numbers.csv is now kept at its
# previous value and NAMED here. Set DCV_NUMBERS_DROP_MISSING=1 to retire such rows on purpose.
# CUT ROWS (numbers audit, ASB 2026-11-24: "Number definitions should be clear. If definition unclear, and not used, cut.").
# These rows are unused in the manuscript and their definitions were unclear. Their code is shared with rows that are kept
# (loops, shared blocks) or feeds a kept row, so it still runs; the rows are dropped from numbers.csv and the Sheet at the write.
# Rows whose code emitted nothing else were deleted with their code instead. Add a name here to cut a row.
.cut_rows <- c(
  # the NP-adjusted threshold check, retired when the threshold itself moved to NP-DCV density (2026-11-28);
  # its comparison now runs the other way, as the all_dcv_threshold_* rows
  paste0("np_adjusted_threshold_", rep(c("rich_types_jaccard", "auc", "changed_near_cut_pct"), each = 2), "_", c("banc", "fafb")),
  # manual placeholders that were never filled; listed so the Sheet merge below does not bring them back
  "banc_cell_dcv_precision", "banc_cell_dcv_recall", "fafb_cell_gt_neurons", "banc_cell_gt_neurons",
  "proctolin_motor_neurons_brain", "proctolin_motor_neurons_vnc",
  "ad_load_tertile_hi", "ad_load_tertile_lo", "aff_wiring_inputs_banc_n_types", "aff_wiring_inputs_banc_rho_within_function",
  "aff_wiring_inputs_fafb_n_types", "aff_wiring_inputs_fafb_rho_within_function", "aff_wiring_targets_fafb_n_types",
  "aff_wiring_targets_fafb_rho_within_function", "al_enr_axon_fafb", "al_enr_dendrite_banc", "al_enr_dendrite_fafb",
  "al_enr_linker_banc", "al_enr_linker_fafb", "al_enr_primary_neurite_banc", "al_enr_primary_neurite_fafb",
  "al_enr_soma_fafb", "al_np_axon_banc", "al_np_axon_fafb", "al_np_dendrite_banc", "al_np_dendrite_fafb", "al_np_linker_banc",
  "al_np_linker_fafb", "al_np_primary_neurite_banc", "al_np_primary_neurite_fafb", "al_np_soma_banc", "al_np_soma_fafb",
  "al_pct_cn_banc", "al_pct_cn_fafb", "al_pct_ln_banc", "al_pct_ln_fafb", "al_pct_mpn_banc", "al_pct_mpn_fafb",
  "al_pct_rn_banc", "al_pct_rn_fafb", "al_pct_upn_banc", "al_pct_upn_fafb", "al_pn_allen_nplp1_rank_mean",
  "al_pn_allen_pal2_rank_mean", "al_pn_allen_phm_rank_mean", "al_pn_allen_snpf_rank_mean", "al_pn_allen_svr_rank_mean",
  "al_pn_allen_tk_rank_mean", "al_pn_elk_amon_rank_adpn", "al_pn_elk_amon_rank_lpn", "al_pn_elk_amon_rank_vpn",
  "al_pn_pct_cell_cn_banc", "al_pn_pct_cell_cn_fafb", "al_pn_pct_cell_ln_banc", "al_pn_pct_cell_ln_fafb",
  "al_pn_pct_cell_mpn_banc", "al_pn_pct_cell_mpn_fafb", "al_pn_pct_cell_rn_banc", "al_pn_pct_cell_rn_fafb",
  "al_pn_pct_cell_upn_banc", "al_pn_pct_cell_upn_fafb", "al_pn_types_cn_banc", "al_pn_types_cn_fafb", "al_pn_types_ln_banc",
  "al_pn_types_ln_fafb", "al_pn_types_mpn_banc", "al_pn_types_mpn_fafb", "al_pn_types_upn_banc", "al_pn_xie_amon_pct",
  "al_pn_xie_phm_pct", "al_pn_xie_proc_pct_adpn", "al_pn_xie_proc_pct_lpn", "al_pn_xie_proc_pct_vpn", "al_pn_xie_snpf_pct",
  "al_pn_xie_tk_pct", "al_rich_types_cn_banc", "al_rich_types_cn_fafb", "al_rich_types_ln_banc", "al_rich_types_ln_fafb",
  "al_rich_types_mpn_banc", "al_rich_types_mpn_fafb", "al_rich_types_rn_banc", "al_rich_types_rn_fafb",
  "al_rich_types_upn_banc", "al_rich_types_upn_fafb", "al_vol_axon_banc", "al_vol_axon_fafb", "al_vol_dendrite_banc",
  "al_vol_dendrite_fafb", "al_vol_linker_banc", "al_vol_linker_fafb", "al_vol_neurons_banc", "al_vol_neurons_fafb",
  "al_vol_primary_neurite_banc", "al_vol_primary_neurite_fafb", "al_vol_soma_banc", "al_vol_soma_fafb",
  "ame4_chromatic_bias_2hop", "aorta_cb0991_axonal_cut", "aorta_cb0991_axonal_range", "aorta_cb0991_axonal_rich_n",
  "aorta_cb0991_dcv_count_pct_min", "aorta_cb0991_dcv_count_range", "aorta_cb0991_type_median_axonal_dcv",
  "aorta_cb0991_type_rank", "appearance_n_classes", "appearance_pcs", "appearance_unknown_types",
  "autocrine_pairs_above_chance_ds", "axes_anchor_lr_rho_banc", "axes_anchor_lr_rho_fafb", "axes_banc_fafb_rho_axis_ratio",
  "axes_banc_fafb_rho_centre_edge", "axes_banc_fafb_rho_edge_sharp", "axes_banc_fafb_rho_halo_frac", "axes_dcvs_banc",
  "axes_dcvs_fafb", "axes_lr_rho_axis_ratio_banc", "axes_lr_rho_axis_ratio_fafb", "axes_lr_rho_centre_edge_banc",
  "axes_lr_rho_centre_edge_fafb", "axes_lr_rho_contrast_banc", "axes_lr_rho_contrast_fafb", "axes_lr_rho_darkness_banc",
  "axes_lr_rho_darkness_fafb", "axes_lr_rho_diameter_banc", "axes_lr_rho_diameter_fafb", "axes_lr_rho_edge_sharp_banc",
  "axes_lr_rho_edge_sharp_fafb", "axes_lr_rho_halo_frac_banc", "axes_lr_rho_halo_frac_fafb", "axes_rows_banc",
  "axis1_median_held_out_banc", "axis1_median_held_out_fafb", "axis1_median_nsc_annotated_banc",
  "axis1_median_nsc_annotated_fafb", "axis1_median_vc_other_banc", "axis1_median_vc_other_fafb",
  "axis1_rho_soma_dcv_density_banc", "axis1_rho_soma_dcv_density_fafb", "axon_dend_sifa_resid_pct_banc",
  "axon_dend_sifa_resid_pct_fafb", "axon_dend_sifa_resid_pct_min_banc", "axon_dend_sifa_resid_pct_min_fafb",
  "banc_brain_dcv_rich_type_neurons_frac_non_ol", "banc_brain_scored_neurons_ol_frac", "banc_cell_dcv_detections",
  "banc_concordance_agreement", "banc_concordance_kappa", "banc_plateau_sens", "banc_protein_types_drawn",
  "banc_protein_types_multi_neuron", "banc_soma_dcv_fp_rate", "banc_soma_gt_annotated", "banc_soma_gt_assigned",
  "banc_threshold_specmatched_audit", "banc_threshold_youden", "birthtime_nplp1_paired_n", "birthtime_nplp1_paired_n_24h",
  "birthtime_nplp1_paired_n_36h", "birthtime_nplp1_paired_n_48h", "birthtime_nplp1_paired_n_6h",
  "birthtime_nplp1_paired_p_24h_max", "birthtime_nplp1_paired_p_24h_min", "birthtime_nplp1_paired_p_24h_seed1",
  "birthtime_nplp1_paired_p_36h_max", "birthtime_nplp1_paired_p_36h_min", "birthtime_nplp1_paired_p_36h_seed1",
  "birthtime_nplp1_paired_p_48h_max", "birthtime_nplp1_paired_p_48h_min", "birthtime_nplp1_paired_p_48h_seed1",
  "birthtime_nplp1_paired_p_6h_max", "birthtime_nplp1_paired_p_6h_min", "birthtime_nplp1_paired_p_6h_seed1",
  "birthtime_nplp1_paired_p_max", "birthtime_nplp1_paired_p_min", "birthtime_nplp1_paired_p_seed1",
  "cell_dcv_extrasynaptic_axon_frac", "cell_dcv_extrasynaptic_dend_frac", "cell_dcv_extrasynaptic_frac",
  "cell_dcv_extrasynaptic_iqr", "cell_dcv_extrasynaptic_median_frac", "cell_dcv_extrasynaptic_neurons_n", "chance_cx",
  "chance_mb", "chance_optic", "chance_orn", "chance_pn", "class_rule_log2", "classes_final_nonnp_banc",
  "classes_final_nonnp_fafb", "classes_final_np_banc", "classes_final_np_fafb", "classes_final_unresolved_banc",
  "classes_final_unresolved_fafb", "classes_nonnp_fafb", "classes_ruled_nonnp_banc", "classes_ruled_nonnp_fafb",
  "classes_ruled_np_banc", "classes_unresolved_banc", "classes_unresolved_fafb", "classes_vote_nonnp_banc",
  "classes_vote_nonnp_fafb", "classes_vote_np_banc", "classes_vote_np_fafb", "classes_vote_unresolved_banc",
  "classes_vote_unresolved_fafb", "cnn_bags_fafb", "cnn_n_dcvs", "cnn_seeds", "cnn_types10", "cnn_types128", "cnn_types20",
  "cnn_types40", "cnn_types64", "cocontrol_influence_fill", "compartment_np_n_banc", "compartment_np_n_fafb",
  "cord_dcv_rich_region", "creba_adult_brain_frac", "cx_np_expr_dcv_rho", "cyt_census_or_raw_banc", "cyt_census_or_raw_fafb",
  "cyt_census_proc_len_median_banc", "cyt_census_proc_len_median_fafb", "cyt_census_ref_neurons_banc",
  "cyt_census_ref_neurons_fafb", "cyt_census_ref_share_ci_banc", "cyt_census_ref_share_ci_fafb",
  "cyt_census_rich_neurons_banc", "cyt_census_rich_neurons_fafb",
  "cyt_census_rich_share_ci_banc", "cyt_census_rich_share_ci_fafb",
  "cyt_census_share_DNc01_banc", "cyt_census_share_DNc01_fafb", "cyt_census_share_DNc02_banc", "cyt_census_share_DNc02_fafb",
  "cyt_census_share_sLNv_a_banc", "cyt_census_share_sLNv_a_fafb", "cyt_census_share_sLNv_b_banc",
  "cyt_census_share_sLNv_b_fafb", "cyt_census_types_banc", "cyt_census_types_fafb", "cyt_survey_lr_rho_resid_banc",
  "cyt_survey_lr_rho_resid_fafb", "cyt_survey_mesh_DN1pA", "cyt_survey_mesh_lLNv", "cyt_survey_mesh_sLNvb",
  "cyt_survey_neurons_banc", "cyt_survey_neurons_fafb", "cyt_survey_prev_all_banc", "cyt_survey_prev_all_fafb",
  "cyt_survey_prev_high_load_banc", "cyt_survey_prev_high_load_fafb", "cyt_survey_prev_low_load_banc",
  "cyt_survey_prev_low_load_fafb", "cyt_survey_types_above_null_banc", "cyt_survey_types_above_null_fafb",
  "cyt_survey_types_above_null_reg_banc", "cyt_survey_types_above_null_reg_fafb", "cyt_survey_types_banc",
  "cyt_survey_types_fafb", "dcv_diam_median_all_fafb_nm", "dcv_diam_median_np_fafb_nm",
  "dcv_group_hemilineage_n_hemilineages", "dcv_group_hemilineage_n_types", "dcv_group_hemilineage_v", "dcv_group_nt_p",
  "dcv_group_nt_v", "dcv_load_excess_compartment", "dcv_load_excess_partner", "dcv_presence_dcvfree_ref_banc",
  "dcv_presence_dcvfree_ref_fafb", "dcv_presence_neurons_banc_n", "dcv_presence_neurons_fafb_n", "dcv_presence_no_dcv_banc_n",
  "dcv_presence_no_dcv_fafb_n", "dcv_presence_rn_sd_banc", "dcv_presence_rn_sd_fafb", "dcv_rich_n_types_ascending_descending",
  "dcv_rich_n_types_endocrine_efferent", "dcv_rich_n_types_motor_efferent", "dcv_rich_n_types_other_intrinsic",
  "dcv_rich_share_ascending_descending", "dcv_rich_share_endocrine_efferent", "dcv_rich_share_motor_efferent",
  "dcv_rich_share_other_intrinsic", "dcv_rich_share_pct_ascending_descending", "dcv_rich_share_pct_endocrine_efferent",
  "dcv_rich_share_pct_other_intrinsic", "dcv_rich_share_words_ascending_descending",
  "dcv_rich_share_words_endocrine_efferent", "dcv_rich_share_words_motor_efferent", "dcv_rich_share_words_other_intrinsic",
  "dcv_rich_top_classes_banc", "dcv_rich_top_classes_detail_banc", "dcv_rich_top_classes_detail_fafb",
  "dcv_rich_top_classes_fafb", "dcv_rich_top_hemilineages_banc", "dcv_rich_top_hemilineages_detail_banc",
  "dcv_rich_top_hemilineages_detail_fafb", "dcv_rich_top_hemilineages_fafb", "demand_scaling_alldcv_rho_axon_fafb",
  "discrim_chance_top1_banc", "discrim_chance_top1_fafb", "discrim_chance_top10_banc", "discrim_chance_top10_fafb",
  "efferent_cns_output_frac_banc", "efferent_known_split_fold", "efferent_nmatched_null_banc",
  "efferent_no_cns_output_neurons", "endocrine_candidates_corner_brain_banc", "endocrine_candidates_corner_cord_banc",
  "endocrine_corner_conditioned_odds_cord_banc", "endocrine_known_in_corner_brain_banc",
  "endocrine_known_in_corner_cord_banc", "erd_classes", "erd_neurons_seeded", "erd_rho_bottom", "erd_rho_bottom_class",
  "erd_rho_family_wilcox_p", "erd_rho_motor_median", "erd_rho_nsc_median", "erd_rho_skeletal_negative", "erd_rho_spec_bottom",
  "erd_rho_spec_bottom_class", "erd_rho_spec_top", "erd_rho_spec_top_class", "erd_rho_top", "erd_rho_top_class",
  "fafb_banc_superclass_rho", "fafb_concordance_agreement", "fafb_concordance_sens", "fafb_dcv_rich_celltypes_pct_round",
  "fafb_dcv_rich_type_neurons_frac_non_ol", "fafb_nodcv_review_vesicles_per_um3", "fafb_scored_neurons_ol_frac",
  "fafb_soma_dcv_detections", "fafb_soma_dcv_reviewed_n", "fb1a_exemplar_packet_cal", "fb1a_exemplar_packet_share",
  "glom_lr_pair_n_pn_banc", "glom_lr_pair_n_pn_fafb", "group_motor_all_map_p_banc", "group_motor_all_map_p_fafb",
  "group_motor_all_n_banc", "group_motor_all_n_fafb", "group_motor_all_p_banc", "group_motor_all_p_fafb",
  "group_motor_all_ratio_banc", "group_motor_all_ratio_fafb", "group_motor_heldout_map_p_banc",
  "group_motor_heldout_map_p_fafb", "group_motor_heldout_n_banc", "group_motor_heldout_n_fafb", "group_motor_heldout_p_banc",
  "group_motor_heldout_p_fafb", "group_motor_heldout_ratio_banc", "group_motor_heldout_ratio_fafb",
  "group_nsc_annotated_all_map_p_banc", "group_nsc_annotated_all_map_p_fafb", "group_nsc_annotated_all_n_banc",
  "group_nsc_annotated_all_n_fafb", "group_nsc_annotated_all_p_banc", "group_nsc_annotated_all_p_fafb",
  "group_nsc_annotated_all_ratio_banc", "group_nsc_annotated_all_ratio_fafb", "group_nsc_annotated_heldout_map_p_banc",
  "group_nsc_annotated_heldout_map_p_fafb", "group_nsc_annotated_heldout_n_banc", "group_nsc_annotated_heldout_n_fafb",
  "group_nsc_annotated_heldout_p_banc", "group_nsc_annotated_heldout_p_fafb", "group_nsc_annotated_heldout_ratio_banc",
  "group_nsc_annotated_heldout_ratio_fafb", "group_vc_other_all_map_p_banc", "group_vc_other_all_n_banc",
  "group_vc_other_all_p_banc", "group_vc_other_all_ratio_banc", "group_vc_other_heldout_map_p_banc",
  "group_vc_other_heldout_n_banc", "group_vc_other_heldout_p_banc", "group_vc_other_heldout_ratio_banc", "hand_metrics_n",
  "hand_set_features", "handmetric_cross_dataset_stable", "hemi_gene_rho", "hemi_n_genes", "hemi_rho_best_peptide",
  "ipc_exemplar_packet_cal", "ipc_exemplar_packet_share", "matched_soma_dcv_ratio", "metric_fit_neurons_banc",
  "metric_fit_neurons_fafb", "mito_density_rho_banc", "mito_excess_rho_banc", "mito_excess_rho_fafb",
  "mn_brain_np_rich_broad_frac", "mn_brain_np_rich_strict_frac", "mn_vnc_np_rich_broad_frac", "mn_vnc_np_rich_strict_frac",
  "monoamine_dopamine_rich_types_fafb", "monoamine_dopamine_types_fafb", "monoamine_np_kind_share_poor_fafb",
  "monoamine_np_kind_share_protein_np_fafb", "monoamine_np_kind_share_verified_rich_fafb", "monoamine_np_only_rank_rho_banc",
  "monoamine_np_only_rank_rho_fafb", "monoamine_np_only_rich_overlap_banc", "monoamine_np_only_rich_overlap_fafb",
  "monoamine_octopamine_rich_types_fafb", "monoamine_octopamine_types_fafb", "monoamine_overcall_neurons_banc",
  "monoamine_overcall_neurons_fafb", "monoamine_overcall_or_banc", "monoamine_overcall_or_fafb", "monoamine_overcall_p_banc",
  "monoamine_overcall_p_fafb", "monoamine_rich_pct_without_verified_fafb", "monoamine_rich_types_banc",
  "monoamine_rich_types_fafb", "monoamine_rich_verified_types_banc", "monoamine_rich_verified_types_fafb",
  "monoamine_rich_verified_with_neuropeptide_banc", "monoamine_rich_verified_with_neuropeptide_fafb",
  "monoamine_serotonin_rich_types_fafb", "monoamine_serotonin_types_fafb", "monoamine_verified_types_banc",
  "monoamine_verified_types_fafb", "ne_n", "neuroendocrine_nn_same_group_p", "neuron_embedding_n",
  "neuropil_direct_vs_imputed_neuropils_fafb", "neuropil_direct_vs_imputed_rho_fafb", "nonnp_floor", "np_acetylcholine_frac",
  "np_dcv_min_count_glia_pct_banc", "np_dcv_min_count_glia_pct_fafb", "np_dcv_min_count_neurons_pct_banc",
  "np_dcv_min_count_neurons_pct_fafb", "np_dopamine_frac", "np_gaba_frac", "np_gene_density_rho_max_cx",
  "np_gene_density_rho_max_mb", "np_gene_density_rho_max_optic", "np_gene_density_rho_max_orn", "np_gene_density_rho_max_pn",
  "np_genes_census_panel", "np_glutamate_frac", "np_octopamine_frac", "np_rich_brain_adult_frac",
  "np_rich_manuscript_optic_lobe_24h_frac", "np_rich_manuscript_optic_lobe_48h_frac",
  "np_rich_manuscript_optic_lobe_72h_frac", "np_rich_manuscript_optic_lobe_96h_frac", "np_rich_manuscript_vnc_24h_frac",
  "np_rich_manuscript_vnc_36h_frac", "np_rich_manuscript_vnc_48h_frac", "np_rich_manuscript_vnc_6h_frac",
  "np_rich_optic_24h_frac", "np_rich_optic_36h_frac", "np_rich_optic_48h_frac", "np_rich_optic_60h_frac",
  "np_rich_optic_72h_frac", "np_rich_optic_84h_frac", "np_rich_optic_96h_frac", "np_rich_vnc_24h_frac",
  "np_rich_vnc_36h_frac", "np_rich_vnc_48h_frac", "np_rich_vnc_6h_frac", "np_serotonin_frac",
  "nplp1_detected_central_brain_cells", "nplp1_detected_central_brain_frac", "nplp1_detected_nerve_cord_cells",
  "nplp1_detected_nerve_cord_frac", "nplp1_detected_optic_lobe_cells", "nplp1_detected_optic_lobe_frac",
  "nplp1_max_fold_error", "nt_da_census", "nt_da_overcall_factor", "nt_da_precision", "nt_da_predicted", "nt_oa_census",
  "nt_oa_overcall_factor", "nt_oa_precision", "nt_oa_predicted", "nt_sert_census", "nt_sert_overcall_factor",
  "nt_sert_precision", "nt_sert_predicted", "offsyn_axon_pooled_frac", "offsyn_dendrite_pooled_frac",
  "offsyn_perisomatic_lead_frac", "offsyn_perisomatic_median_frac", "ol_column_lr_rho_cell", "ol_column_lr_rho_soma",
  "ol_column_lr_rho_soma_denominator", "optic_atlas_types_with_dcv", "optic_dcv_rich_types",
  "optic_dcv_rich_types_no_transcriptome", "partner_contrast_max_fold", "partner_contrast_median_fold", "partner_spread_axon",
  "partner_spread_dend", "pep_efferent_enrichment_banc", "pep_efferent_enrichment_fafb",
  "pep_efferent_enrichment_matched_banc", "pep_efferent_enrichment_matched_fafb", "pep_efferent_expected_frac_banc",
  "pep_efferent_expected_frac_fafb", "pep_efferent_share_of_rich_banc",
  "pep_efferent_share_of_rich_fafb", "pep_intrinsic_share_of_rich_banc", "pep_intrinsic_share_of_rich_fafb",
  "pep_prevalence_banc_brain", "pep_prevalence_fafb_brain", "pile_pos_banc", "pile_pos_fafb", "pn_exemplar_packet_cal",
  "pn_exemplar_packet_share", "pn_packet_pairs_lr_rho_null_banc", "pn_packet_pairs_lr_rho_null_fafb",
  "pn_packet_presyn_samecal_banc", "pn_packet_presyn_samecal_fafb", "pn_survey_two_sided_types_banc",
  "pn_survey_two_sided_types_fafb", "pn_vs_presyn_largest_negative_residual_banc",
  "pn_vs_presyn_largest_negative_residual_fafb", "pn_vs_presyn_largest_positive_residual_banc",
  "pn_vs_presyn_largest_positive_residual_fafb", "pn_vs_presyn_median_ratio_fafb", "pn_vs_presyn_rho_banc",
  "pn_vs_presyn_rho_fafb", "pn_vs_presyn_slope_banc", "pn_vs_presyn_slope_fafb", "pn_vs_presyn_types_fafb",
  "primary_neurite_app_log_ratio_banc", "primary_neurite_app_log_ratio_fafb", "primary_neurite_clumped_banc",
  "primary_neurite_clumped_fafb", "primary_neurite_flow_split_unfilt_banc", "primary_neurite_flow_split_unfilt_fafb",
  "primary_neurite_geom_neurons_banc", "primary_neurite_geom_neurons_fafb", "primary_neurite_ipc_spacing_banc",
  "primary_neurite_ipc_spacing_fafb", "primary_neurite_length_median_banc", "primary_neurite_length_median_fafb",
  "primary_neurite_oe_branch_banc", "primary_neurite_oe_branch_fafb", "primary_neurite_oe_mito_banc",
  "primary_neurite_oe_mito_calibre_matched_banc", "primary_neurite_oe_mito_calibre_matched_fafb",
  "primary_neurite_oe_mito_fafb", "primary_neurite_oe_presyn_banc", "primary_neurite_oe_presyn_fafb",
  "primary_neurite_packet_extent_banc", "primary_neurite_packet_extent_fafb", "primary_neurite_packet_share_banc",
  "primary_neurite_packet_share_fafb", "primary_neurite_periodic_banc", "primary_neurite_periodic_fafb",
  "primary_neurite_regular_banc", "primary_neurite_regular_fafb", "primary_neurite_transit_types_banc",
  "primary_neurite_transit_types_fafb", "primary_neurite_turnover_nsc_banc", "primary_neurite_turnover_nsc_fafb",
  "primary_neurite_types_banc", "primary_neurite_types_fafb", "primary_vs_secondary_ratio_banc",
  "primary_vs_secondary_ratio_fafb", "procr_cardiomyocyte_frac", "procr_head_atlas_background_frac", "procr_head_muscle_frac",
  "procr_ifm_frac", "profile_metrics_n", "rd_mix_lr_types_banc", "rd_mix_lr_types_fafb", "rd_neurons_banc", "rd_neurons_fafb",
  "rd_retrieval_top10_banc", "rd_retrieval_top10_fafb", "rd_top1_all_untrained_banc", "rd_top1_all_untrained_fafb",
  "rd_top1_null_banc", "rd_top1_null_fafb", "rd_top1_one_banc", "rd_top1_one_fafb",
  "scg_shift_c1_retina_clock_after", "scg_shift_c1_retina_clock_before", "scg_shift_c13_retina_cxin_after",
  "scg_shift_c13_retina_cxin_before", "scg_shift_c20_abdomen_repro_after", "scg_shift_c20_abdomen_repro_before",
  "scg_shift_c22_antenna_cxout_after", "scg_shift_c22_antenna_cxout_before", "scg_shift_c24_antenna_rcc_after",
  "scg_shift_c24_antenna_rcc_before", "scg_shift_c25_antenna_rcc_after", "scg_shift_c25_antenna_rcc_before",
  "scg_shift_c26_antenna_pam_after", "scg_shift_c26_antenna_pam_before", "scg_shift_c35_antenna_cxout_after",
  "scg_shift_c35_antenna_cxout_before", "screen_types_solved", "sections_corpus_dcvs_million",
  "sensory_labelled_not_in_graph", "sensory_not_in_graph_below_count5", "sensory_not_in_graph_no_edge",
  "side_robust_metrics_n", "sie_paths_background_frac_banc", "sie_paths_banc", "sie_paths_dcv_rich_frac_banc",
  "sie_paths_enrichment_banc", "sifa_reach_um", "sifar_central_brain_frac", "sifar_proximity_background_neurons",
  "sig_pair_codetection_iqr", "slnv_share_n_llnv", "slnv_share_n_poor", "slnv_share_n_rich", "slnv_share_n_slnv",
  "srd_region_channels", "srd_region_channels_external", "srd_region_channels_flagged", "srd_region_channels_flagged_list",
  "srd_region_channels_internal", "srd_region_channels_not_solved", "srd_region_rho_aorta", "srd_region_rho_bottom",
  "srd_region_rho_bottom_channel", "srd_region_rho_external_median", "srd_region_rho_isn", "srd_region_rho_site_perm_p",
  "srd_region_rho_site_wilcox_p", "srd_region_rho_spec_aorta", "srd_region_rho_top", "srd_region_rho_top_channel",
  "sup_rna_q_astc", "sup_rna_q_dh31", "sup_rna_q_dh44", "sup_rna_q_itp", "sup_rna_q_sifa", "sup_rna_q_snpf",
  "sup_rna_rank_asta", "sup_rna_rank_capa", "t1_crz_ozel_adult_pct", "thrprop_wiring_oe_cns_banc_own_youden",
  "thrprop_wiring_oe_cns_cut_high", "thrprop_wiring_oe_cns_cut_low", "thrprop_wiring_oe_cns_paper", "transit_median_axon",
  "transit_median_dendrite", "transit_median_linker", "transit_median_perisomatic", "transit_median_primary_neurite",
  "trio_optic_overcall_fold", "two_pools_slope_fafb", "types_axes_np_rows", "vision_fit_classes",
  # unused rows with clear definitions, cut 2026-11-25; their code is shared with kept rows
  "aff_wiring_inputs_banc_p", "aff_wiring_inputs_banc_p_within_function", "aff_wiring_inputs_banc_rho",
  "aff_wiring_inputs_fafb_p", "aff_wiring_inputs_fafb_p_within_function", "aff_wiring_inputs_fafb_rho",
  "aff_wiring_targets_fafb_p", "aff_wiring_targets_fafb_p_within_function", "aff_wiring_targets_fafb_rho",
  "al_pn_density_banc", "al_pn_density_fafb", "al_rn_density_banc", "al_rn_density_fafb", "al_types_cn_banc",
  "al_types_cn_fafb", "al_types_ln_banc", "al_types_ln_fafb", "al_types_mpn_banc", "al_types_mpn_fafb",
  "al_types_rn_banc", "al_types_rn_fafb", "al_types_upn_banc", "al_types_upn_fafb", "aorta_cb0991_soma_cut",
  "aorta_cb0991_soma_density_range", "axes_banc_fafb_rho_contrast", "axes_banc_fafb_rho_darkness",
  "axes_banc_fafb_rho_diameter", "axis1_lr_r_banc", "axis1_lr_r_fafb", "axis1_median_motor_banc",
  "axis1_median_motor_fafb", "axis1_rho_contrast_banc", "axis1_rho_contrast_fafb", "axis1_rho_darkness_banc",
  "axis1_rho_darkness_fafb", "axis1_rho_diameter_banc", "axis1_rho_diameter_fafb", "axis1_rho_rim_banc",
  "axis1_rho_rim_fafb", "banc_soma_val_voxel_precision", "banc_syn_val_voxel_precision", "brain_cord_rho_diff_p",
  "cell_dcv_cluster_share_fold", "celltypes_motor_n_banc", "classes_np_fafb", "cluster_lr_ari_banc",
  "cluster_lr_ari_fafb", "cluster_seed_ari_hi_banc", "cluster_seed_ari_hi_fafb", "cluster_seed_ari_lo_banc",
  "cluster_seed_ari_lo_fafb", "cnn_types_test", "cnn_types_train", "cnn_types_val", "cns_net_rich_abdominal_vnc",
  "cns_net_rich_central_complex_related", "cns_net_rich_dorsal_vnc", "cns_net_rich_flange_median_bundle",
  "cns_net_rich_inferior_brain", "cns_net_rich_lateral_brain", "cns_net_rich_leg_vnc",
  "cns_net_rich_motor_efferent_", "cns_net_rich_olfactory", "cns_net_rich_optic_lobe_intrinsic",
  "cns_net_rich_posterior_brain", "cns_net_rich_superior_brain", "cns_net_rich_visceral_circulatory_efferent_",
  "cns_net_rich_visual", "cocontrol_direct_fill", "cyt_exp_dm20_banc", "cyt_exp_dn1pa_banc",
  "cyt_exp_epg_banc", "cyt_exp_epg_fafb", "cyt_exp_occ02b_banc",
  "cyt_exp_sifa_banc", "cyt_survey_Dm20_exp_banc", "cyt_survey_Dm20_exp_fafb",
  "cyt_survey_Dm20_prev_banc", "cyt_survey_Dm20_prev_fafb", "cyt_survey_IbSpsP_exp_banc",
  "cyt_survey_IbSpsP_exp_fafb", "cyt_survey_IbSpsP_prev_banc", "cyt_survey_IbSpsP_prev_fafb",
  "cyt_survey_KCgm_exp_banc", "cyt_survey_KCgm_exp_fafb", "cyt_survey_KCgm_prev_banc", "cyt_survey_KCgm_prev_fafb",
  "cyt_survey_OCC02b_exp_banc", "cyt_survey_OCC02b_exp_fafb", "cyt_survey_OCC02b_prev_banc",
  "cyt_survey_OCC02b_prev_fafb", "dcv_disc_px4_all_fafb", "dcv_disc_px4_np_banc", "dcv_disc_px4_np_fafb",
  "dcv_load_excess_n", "dcv_poor_types_banc", "dcv_poor_types_fafb", "dcv_poor_types_of_banc",
  "dcv_poor_types_of_fafb", "dcv_presence_ln_sd_banc", "dcv_presence_ln_sd_fafb", "dcv_presence_pn_dend_axon_p",
  "discrim_top1_banc", "discrim_top1_fafb", "discrim_top10_banc", "discrim_top10_fafb",
  "discriminability_heldout_types_fafb", "efferent_efferent_umap_neurons", "erd_rho_neuron_range",
  "fafb_soma_val_voxel_precision", "fafb_syn_val_voxel_precision", "hemi_n_peptides",
  "metric_fit_sample_banc", "metric_fit_sample_fafb", "mito_per_cable_rho_banc", "mito_per_cable_rho_fafb",
  "mn_brain_n", "mn_vnc_n", "np_dcv_axes_neurons_banc", "np_dcv_axes_neurons_fafb", "np_detection_share_fafb",
  "np_rich_pupal_24h_frac", "np_rich_pupal_36h_frac", "np_rich_pupal_48h_frac", "np_rich_pupal_6h_frac",
  "pep_efferent_frac_fafb", "pep_efferent_n_banc", "pep_efferent_n_fafb", "pep_intrinsic_frac_banc",
  "pep_intrinsic_frac_fafb", "pep_intrinsic_n_banc", "pep_intrinsic_n_fafb", "pile_drop2_banc", "pile_drop2_fafb",
  "pile_med_banc", "pile_med_fafb", "pile_null_banc", "pn_packet_pairs_lr_rho_banc", "pn_packet_pairs_lr_rho_fafb",
  "pn_packet_pairs_lr_rho_n5_banc", "pn_packet_pairs_lr_rho_n5_fafb", "pn_packet_pairs_lr_z_banc",
  "pn_packet_pairs_lr_z_fafb", "pn_packet_pairs_n5_banc", "pn_packet_pairs_n5_fafb", "pn_packet_pairs_sig_banc",
  "pn_packet_pairs_sig_fafb", "pn_packet_pairs_strong_sign_pct_banc", "pn_packet_pairs_strong_sign_pct_fafb",
  "pn_packet_pairs_testable_banc", "pn_packet_pairs_testable_fafb", "pn_packet_pairs_types_banc",
  "pn_packet_pairs_types_fafb", "pn_packet_pairs_types_sig_banc", "pn_packet_pairs_types_sig_fafb",
  "pn_survey_pile_null_fafb", "primary_neurite_arbor_packets_n_banc", "primary_neurite_arbor_packets_n_fafb",
  "primary_neurite_flow_split_qual_banc", "primary_neurite_flow_split_qual_fafb", "primary_neurite_ipc_cv2_banc",
  "primary_neurite_ipc_cv2_fafb", "primary_neurite_ipc_k_regular_banc", "primary_neurite_ipc_k_regular_fafb",
  "primary_neurite_packets_n_banc", "primary_neurite_packets_n_fafb", "primary_neurite_rho_extent_distance_banc",
  "primary_neurite_rho_extent_distance_fafb", "primary_neurite_rho_pn_arbor_banc",
  "primary_neurite_rho_pn_arbor_fafb", "primary_neurite_rho_spacing_distance_banc",
  "primary_neurite_rho_spacing_distance_fafb", "primary_neurite_rho_turnover_npre_banc",
  "primary_neurite_rho_turnover_npre_fafb", "primary_neurite_turnover_median_banc",
  "primary_neurite_turnover_median_fafb", "proto_ari_lo_banc", "rd_mix_lr_rho_banc", "rd_mix_lr_rho_fafb",
  "rd_pool_neurons_banc", "rd_pool_neurons_fafb", "rd_pool_types_banc", "rd_pool_types_fafb",
  "rd_retrieval_top1_banc", "rd_retrieval_top1_fafb", "rd_top1_all_banc", "rd_top1_all_fafb",
  "rd_top1_all_hand_banc", "rd_top1_all_hand_fafb", "rd_top1_all_nearpairs_banc", "rd_top1_all_nearpairs_fafb",
  "rd_type_lr_top1_banc", "rd_type_lr_top1_fafb", "setmodel_shuffle_rank64_banc", "size_one_value_classes_fafb",
  "slnv_share_median_llnv", "slnv_share_median_poor", "slnv_share_median_rich", "slnv_share_median_slnv",
  "soma_density_vs_mito_count_rho_banc", "soma_pile_lr_rho_banc", "soma_pile_lr_rho_fafb",
  "srd_region_rho_internal_median", "sup_rna_auc_astc", "sup_rna_auc_dh31", "sup_rna_auc_dh44", "sup_rna_auc_itp",
  "sup_rna_auc_sifa", "sup_rna_auc_snpf",
  # built by the cytoneme census blocks (ASB 2026-11-29 cut at >= 5 NP-DCVs), not cited in the Doc
  "cyt_named_pos_sifa_fafb", "cyt_named_pos_slnv_fafb", "cyt_named_pos_dn1pa_fafb", "cyt_named_pos_occ02b_fafb", "cyt_named_pos_dm20_fafb", "cyt_named_n_epg_fafb", "cyt_named_pos_epg_fafb", "cyt_named_n_llnv_fafb", "cyt_named_pos_llnv_fafb", "cyt_named_n_sifa_banc", "cyt_named_pos_sifa_banc", "cyt_named_pos_slnv_banc", "cyt_named_n_dn1pa_banc", "cyt_named_pos_dn1pa_banc", "cyt_named_n_occ02b_banc", "cyt_named_pos_occ02b_banc", "cyt_named_n_dm20_banc", "cyt_named_pos_dm20_banc", "cyt_named_n_epg_banc", "cyt_named_pos_epg_banc", "cyt_named_n_llnv_banc", "cyt_named_pos_llnv_banc", "cyt_k10_slnv_banc", "cyt_k10_exp_slnv_fafb", "cyt_k10_exp_sifa_fafb", "cyt_k10_exp_occ02b_fafb", "cyt_k10_exp_dm20_fafb", "cyt_k10_exp_dn1pa_fafb", "cyt_k10_exp_epg_fafb", "cyt_k10_exp_slnv_banc", "cyt_k10_exp_sifa_banc", "cyt_k10_exp_occ02b_banc", "cyt_k10_exp_dm20_banc", "cyt_k10_exp_dn1pa_banc", "cyt_k10_exp_epg_banc")
.carry_rows <- integer(0)   # row indices of the carried block, for the de-duplication before the CSV write
.prev_csv <- "manuscript/preprint/numbers.csv"
if (file.exists(.prev_csv) && !identical(Sys.getenv("DCV_NUMBERS_DROP_MISSING"), "1")) {
  .prev <- utils::read.csv(.prev_csv, colClasses = "character", check.names = FALSE)
  # An unquoted comma in a value shifts the columns and read.csv wraps the extra field into a new row, so check `type`.
  .bad_type <- setdiff(.prev$type, c("auto", "hardcoded", "manual"))
  if (length(.bad_type)) stop(.prev_csv, " is malformed: `type` holds ", paste(sQuote(utils::head(.bad_type, 3)), collapse = ", "),
                              ". Look for an unquoted comma in a value before running numbers.R.")
  .carry <- .prev[.prev$type != "manual" & !.prev$variable_name %in% df$variable_name, , drop = FALSE]
  # RETIRED ROWS (ASB 2026-11-19): no code emits these 46 any more, so they are never carried forward.
  # Emitters removed in e535c6ea3 (fig7_, 2026-10-13), 75347c7c5 (f3f_, 2026-11-01) and de11da270 (sup_motor_, motor model
  # decommissioned 2026-11-09). Checked 2026-11-19: none is a var/ link in the live Doc. Add a name here to retire a row.
  .retired_rows <- c("fig7_model_nodes", "fig7_recruit_unsigned_lif_frac", "fig7_recruit_unsigned_linear_frac",
                     "fig7_recruit_unsigned_traversal_frac", "fig7_recruit_signed_lif_median",
                     "fig7_channel_rho_linear_signed", "fig7_channel_rho_lif_signed", "fig7_modulators_tested",
                     "fig7_tau3_reorders_linear", "fig7_tau3_reorders_lif", "fig7_tau3_reorders_traversal",
                     "fig7_through_T_rho_linear", "fig7_through_T_rho_traversal", "fig7_through_T_rho_lif",
                     "fig7_dnc02_partners", "fig7_h1_p_traversal", "fig7_h1_p_lif_min", "sup_motor_types_n",
                     "sup_motor_neurons_n", "sup_motor_f1", "sup_motor_q", "sup_motor_auc", "sup_motor_brain_n",
                     "sup_motor_brain_called_n", "sup_motor_cord_n", "sup_motor_cord_called_n", "sup_motor_single_n",
                     "sup_motor_single_called_n", "sup_motor_other_types_n", "sup_motor_other_called_n",
                     "sup_motor_other_called_pct", "f3f_cluster_share_median_type",
                     "soma_dcv_heldout_prf",
                     # 2026-11-19: no var/ link in the live Doc; descriptions pointed at a retired Figure 6.
                     "dcv_rich_segregation_n", "dcv_rich_segregation_rho_extra", "dcv_rich_segregation_rho_dist",
                     # 2026-11-20: Methods condensed to one paragraph; these detector-comparison rows lost their var/ links.
                     # 2026-11-24: the whole-cell packet caller was fixed and recalibrated; these described the old caller
                     # (their Doc links are replaced by the packet_* rows).
                     "np_in_packets_banc", "np_in_packets_fafb", "bouton_swell_banc",
                     "vesiclepy_fafb_n_gt", "vesiclepy_banc_n_gt", "vesiclepy_fafb_ours_vesicle_precision", "vesiclepy_banc_ours_vesicle_precision", "vesiclepy_fafb_ft_vesicle_precision", "vesiclepy_banc_ft_vesicle_precision", "vesiclepy_reverse_fafb_detected_t03", "vesiclepy_reverse_banc_detected_t03", "vesiclepy_reverse_vpy_recall", "vesiclepy_reverse_vpy_precision",
                     # 2026-11-29 (ASB minor fixes): SCG-shift example rows named by the PRE-refit cluster numbers. The refit
                     # renumbered the clusters; numbers_scg_shift.R now writes these examples as c32, c8, c2,
                     # c1, c13, c12, c4, c5 and c14, so these names were only ever carried forward.
                     paste0("scg_shift_c13_antenna_", rep(c("cxout", "clock", "ca"), each = 2), c("_before", "_after")),
                     paste0("scg_shift_c22_midleg_cxout", c("_before", "_after")),
                     paste0("scg_shift_c35_retina_cxout", c("_before", "_after")),
                     paste0("scg_shift_c26_", rep(c("enteric", "pharynx"), each = 2), "_crop", c("_before", "_after")),
                     paste0("scg_shift_c27_antenna_rcc", c("_before", "_after")),
                     paste0("scg_shift_c19_abdomen_repro", c("_before", "_after")),
                     # 2026-11-29: the nearest-neighbour assignment rows exist only for a map carrying $membership_update (the
                     # pre-refit map); the refitted map has none, so the block above writes nothing and the rows must not carry.
                     "umap_joint_assigned_types", "umap_joint_dropped_types", "umap_joint_assign_loo_pct")
  .carry <- .carry[!.carry$variable_name %in% c(.retired_rows, .cut_rows), , drop = FALSE]
  # ASB 2026-11-24: automated membrane-apposition (dmc_*, mdn_*) and blind MVB-scoring (mvb_blind_*) results cut from
  # the paper; their emitters are no longer sourced, so retire every row with those prefixes.
  .carry <- .carry[!grepl("^(dmc_|mdn_|mvb_blind_)", .carry$variable_name), , drop = FALSE]
  if (nrow(.carry)) {
    warning(sprintf(paste0("numbers.R: %d row(s) were NOT computed this run and are CARRIED FORWARD at ",
                           "their previous values (their inputs were missing -- see the warnings above): %s. ",
                           "Rerun with the inputs present to refresh them, or DCV_NUMBERS_DROP_MISSING=1 to retire them."),
                    nrow(.carry), paste(utils::head(.carry$variable_name, 12), collapse = ", ")), call. = FALSE)
    .carry_rows <- seq.int(nrow(df) + 1L, length.out = nrow(.carry))
    df <- dplyr::bind_rows(df |> dplyr::mutate(dplyr::across(dplyr::everything(), as.character)), .carry)
  }
  # A row computed as NA this run (its sidecar was deleted or unreadable) whose committed value was not NA is carried
  # forward the same way, LOUDLY (2026-11-02: figure 2's retired panels' sidecars were deleted while the Doc still
  # cites six of their rows; writing "NA" would turn those var/ links red before the text that cites them is replaced).
  .na_now <- df$type != "manual" & (is.na(df$value) | df$value %in% c("NA", ""))
  .pv <- stats::setNames(.prev$value, .prev$variable_name)[df$variable_name]
  .fix <- .na_now & !is.na(.pv) & !(.pv %in% c("NA", ""))
  if (any(.fix)) {
    warning(sprintf("numbers.R: %d row(s) computed as NA this run were CARRIED FORWARD at their previous values: %s.",
                    sum(.fix), paste(utils::head(df$variable_name[.fix], 12), collapse = ", ")), call. = FALSE)
    df$value[.fix] <- .pv[.fix]
  }
  # The record of what this run did not compute. numbers.csv alone cannot show it, because a carried row keeps its type.
  .carried <- data.frame(variable_name = c(.carry$variable_name, df$variable_name[.fix]),
                         reason = c(rep("not computed this run", nrow(.carry)), rep("computed as NA this run", sum(.fix))))
  readr::write_tsv(.carried, "manuscript/preprint/numbers_carried.tsv")
}
# One precision per passage in the text: these rows round here, so the Doc and the Sheet agree.
.round_rows <- c(banc_soma_dcv_cv_precision = 0, banc_soma_dcv_cv_recall = 0, fafb_soma_dcv_cv_precision = 0, fafb_soma_dcv_cv_recall = 0, dcv_rich_cells_frac = 1, dcv_celltype_cross_dataset_spearman = 2, f3f_types_above_chance = 0)
for (.r in names(.round_rows)) {
  .i <- which(df$variable_name == .r)
  if (length(.i) != 1) { warning("numbers.R: rounding row absent: ", .r); next }
  .pct <- grepl("%$", df$value[.i])
  .num <- suppressWarnings(as.numeric(sub("%$", "", df$value[.i])))
  if (!is.na(.num)) df$value[.i] <- paste0(formatC(.num, format = "f", digits = .round_rows[[.r]]), if (.pct) "%" else "")
}
# Supplemental Data 1 also lists known-peptide types that are not DCV-rich, so the DCV-rich total is not its row count.
census_sd1 <- read_csv_robust("data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv")
census_rich <- census_sd1[census_sd1$fafb_rich %in% c(TRUE, "TRUE") | census_sd1$banc_rich %in% c(TRUE, "TRUE"), ]
df <- add_row(df, "census_rich_either", format(nrow(census_rich), big.mark = ","), "auto",
              "Cell types DCV-rich in either connectome, BANC types named by their FAFB match. Results.")
# Share of neurons with at least one neuropeptidergic DCV; python/single_cell/np_dcv_any_share.py writes the table.
np_any <- read_csv_robust("data/derived/single_cell/np_dcv_any_share.csv")

# The share of neurons whose NP-DCV count is too large to be detector error alone. If each detection is
# false with probability 1 - precision, a neuron's detections are ALL false with probability (1 - precision)^k; k is
# the smallest count that takes this below 0.05 at the LOWER of the two soma instance precisions (BANC 72% -> k = 3).
.np_prec <- suppressWarnings(as.numeric(sub("%$", "", df$value[match(c("banc_soma_dcv_cv_precision",
                                                                         "fafb_soma_dcv_cv_precision"), df$variable_name)]))) / 100
if (anyNA(.np_prec)) {
  warning("numbers.R: np_dcv_min_count_* SKIPPED -- soma instance precision rows absent", call. = FALSE)
} else {
  .np_k <- ceiling(log(0.05) / log(1 - min(.np_prec)))
  .np_col <- sprintf("pct_with_%d_np_dcvs", .np_k)
  if (!.np_col %in% names(np_any)) {
    warning("numbers.R: np_dcv_min_count_* SKIPPED -- ", .np_col, " absent from data/derived/single_cell/np_dcv_any_share.csv; ",
            "re-run python/single_cell/np_dcv_any_share.py", call. = FALSE)
  } else {
    .np_pct <- function(ds, grp) np_any[[.np_col]][np_any$dataset == ds & np_any$group == grp]
    for (.ds in c("banc", "fafb")) {
      df <- add_row(df, sprintf("np_dcv_min_count_neurons_pct_%s", .ds), sprintf("%.0f", floor(.np_pct(.ds, "neurons"))), "auto",
                    sprintf("Whole percent (rounded down) of %s neurons, glia excluded, with at least np_dcv_min_count DCVs on the final whole-cell flags (exact %.2f%%); written 'over N%%'. Read beside np_dcv_min_count_glia_pct_%s: glia clear the same bar, so this count does not show that a neuron uses neuropeptides. data/derived/single_cell/np_dcv_any_share.csv.", toupper(.ds), .np_pct(.ds, "neurons"), .ds))
      df <- add_row(df, sprintf("np_dcv_min_count_glia_pct_%s", .ds), sprintf("%.0f%%", .np_pct(.ds, "glia")), "auto",
                    sprintf("Percent of %s GLIA with at least np_dcv_min_count DCVs on the same flags (exact %.2f%%) -- the reference for np_dcv_min_count_neurons_pct_%s. data/derived/single_cell/np_dcv_any_share.csv.", toupper(.ds), .np_pct(.ds, "glia"), .ds))
    }
  }
}
if (!"fafb_dcv_rich_celltypes_pct_round" %in% df$variable_name)
  df <- add_row(df, "fafb_dcv_rich_celltypes_pct_round", sprintf("%.0f%%", 100 * fr_f$frac), "auto", "fafb_dcv_rich_celltypes_frac rounded to a whole percent. Summary; Introduction.")
# Rows the Doc quotes beyond the plain form: P values in scientific notation, and rho values whose minus sits inside the link.
.pretty_p <- function(v) {
  m <- regmatches(v, regexec("^([0-9.]+)e([-+]?)0*([0-9]+)$", v))[[1]]
  if (!length(m)) return(v)
  sup <- c("0" = 8304, "1" = 185, "2" = 178, "3" = 179, "4" = 8308, "5" = 8309, "6" = 8310, "7" = 8311, "8" = 8312, "9" = 8313)
  paste0(m[2], " ", intToUtf8(215), " 10", if (m[3] == "-") intToUtf8(8315) else "",
         intToUtf8(sup[strsplit(m[4], "")[[1]]]))
}
for (.n in c("dcv_presence_pn_dend_axon_p", "efferent_agreement_gap_p", "np_connectivity_in_fisher_p", "np_connectivity_out_fisher_p", "np_pair_influence_fisher_p"))
  df$value[df$variable_name == .n] <- .pretty_p(as.character(df$value[df$variable_name == .n]))
for (.n in c("srd_region_rho_spec_external_median", "erd_rho_spec_motor_median", "glom_lr_ge30_rho_az_fb_pooled", "dimm_dcv_rho"))
  df$value[df$variable_name == .n] <- sub("^-", intToUtf8(8722), as.character(df$value[df$variable_name == .n]))
# Denominators of the DCV-rich fractions, and two S12 numbers the legends quote.
df <- add_row(df, "banc_celltypes_scored", format(fr_b$n_tot, big.mark = ","), "auto", "BANC cell types with a somatic DCV score, the denominator of the DCV-rich cell-type fraction. Results.")
df <- add_row(df, "fafb_celltypes_scored", format(fr_f$n_tot, big.mark = ","), "auto", "FAFB cell types with a somatic DCV score, the denominator of the DCV-rich cell-type fraction. Results.")
# s-LNv_b fusion sites and docked DCVs by distance band from the neuron's own T-bars, against calibre-matched cable on the
# same neurons (panel cell_dcv_s12v2_slnv_fusion_bands_fafb, on the membrane + fusion supplement). Read from the panel's
# own source table at the panel's settings (az_cut_um 0.2, null_geom matched_<arm>); a missing table or row leaves NA and warns.
local({
  f <- "data/derived/presynapse/slnv_fusion_bands_pooled.csv"
  S <- if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else {
    warning("numbers.R: ", f, " missing -- the s-LNv fusion-band rows are NA", call. = FALSE); NULL }
  if (!is.null(S)) S <- S[abs(S$az_cut_um - 0.2) < 1e-9 & S$null_geom == paste0("matched_", S$arm), ]
  g <- function(arm, band, k) {
    v <- if (is.null(S)) numeric(0) else S[[k]][S$arm == arm & S$band == band]
    if (length(v) != 1) { if (!is.null(S)) warning("numbers.R: s-LNv fusion-band row ", arm, "/", band, " not unique (", length(v), ") -- NA", call. = FALSE); return(NA) }
    v
  }
  s2 <- function(x) if (is.na(x)) NA else sub("\\.$", "", trimws(formatC(signif(x, 2), format = "fg", digits = 2, flag = "#")))
  put <- function(n, v, d) df <<- add_row(df, n, v, "auto", d)
  put("slnv_fusion_sites_n", g("omega", "peri", "n_points"),
      "FAFB: DCV fusion sites (omega profiles) marked by hand on the s-LNv_b neurons traced in CATMAID (Hofbauer et al. 2024) and placed in the fusion-band panel. Membrane and fusion supplementary figure legend; Methods.")
  put("slnv_fusion_neurons", g("omega", "peri", "n_neurons"),
      "Number of FAFB s-LNv_b neurons with hand-marked DCV fusion sites, counted for the fusion-band panel. Membrane and fusion supplementary figure legend.")
  put("slnv_fusion_perisynaptic_oe", s2(g("omega", "peri", "OE")),
      sprintf("Observed over expected FAFB s-LNv_b fusion sites 0.2-1 um from the neuron's own nearest T-bar, expected from caliber-matched cable on the same neurons (%s observed, %.1f expected; %s of %s neurons above 1). Results; membrane and fusion supplementary figure legend.",
              g("omega", "peri", "O"), g("omega", "peri", "E"), g("omega", "peri", "neurons_OE_gt1"), g("omega", "peri", "neurons_defined")))
  put("slnv_fusion_extrasynaptic_oe", s2(g("omega", "extra", "OE")),
      sprintf("Observed over expected FAFB s-LNv_b fusion sites more than 1 um from the neuron's own nearest T-bar, expected from caliber-matched cable on the same neurons (%s observed, %.1f expected). Results; membrane and fusion supplementary figure legend.",
              g("omega", "extra", "O"), g("omega", "extra", "E")))
})
# Numbers typed in the Doc that sidecars already hold; each row reads the producer's own line, so a missing line leaves NA.
local({
  rd  <- function(f) if (file.exists(f)) readLines(f, warn = FALSE) else character(0)
  got <- function(txt, pat) { ln <- grep(pat, txt, value = TRUE, perl = TRUE)[1]; if (is.na(ln)) NA_character_ else regmatches(ln, regexec(pat, ln, perl = TRUE))[[1]][2] }
  put <- function(n, v, d) df <<- add_row(df, n, v, "auto", d)
  o <- rd("figures/figure_3/links/cell_dcv_omega_slnv_profile_fafb_stats.txt")
  al <- paste(rd("figures/figure_3/links/cell_dcv_al_pn_glomerulus_density_fafb.labs.tsv"), collapse = " ")
  m <- rd("figures/figure_1/links/fca_muscle_npr_expression_singlecell_stats.txt")
  put("fca_muscle_receptors_n", got(m, "; ([0-9]+) receptors\\."), "Neuropeptide receptors scored in Fly Cell Atlas muscle. Methods.")
  cn <- rd("figures/figure_2/links/cell_dcv_triage_map_fafb_stats.txt")
  put("rich_map_types_fafb", format(as.numeric(gsub(",", "", got(cn, "^type dots: ([0-9,]+) cell types"))), big.mark = ",", trim = TRUE), "FAFB cell types in the networks' population (types with at least 20 usable primary-neurite and linker DCVs) that are DCV-rich on soma NP-DCV density, drawn one dot each on the triage map. Methods.")
  pr <- rd("figures/figure_2/links/cell_dcv_celltype_profile_banc_stats.txt")
  if (file.exists("data/derived/influence/al_neuromod_pin_check_unsigned_sil.csv")) {
    p <- read.csv("data/derived/influence/al_neuromod_pin_check_unsigned_sil.csv")
    p <- p[abs(p$pin - 0.99) < 1e-9 & p$level == max(p$level[p$level < 1.5]), ]
    put("pin_unstable_modulators", sum(p$stable_all_channels %in% c(FALSE, "False")), "FAFB olfactory influence model: modulators whose channel operator reaches or exceeds 1 at the top gain step, with the connectivity scaled to a leading eigenvalue of 0.99. Methods.")
  }
  put("ccv_cut_fafb", got(rd("figures/figure_2/links/cell_dcv_core_ring_ccv_cut_combined_stats.txt"), "^FAFB:.*cut core/ring >= ([0-9.]+)"), "FAFB: cut on the ratio of core to ring mean intensity of a whole-cell detection; detections at or above it are removed as clear-core vesicles. Methods.")
  v <- function(n) as.numeric(gsub("[,%]", "", df$value[df$variable_name == n][1]))
  put("efferent_mn_above_cut_pct", sprintf("%.0f%%", 100 * v("efferent_mn_above_cut_types") / v("efferent_mn_named_types")), "BANC: percentage of efferent cell types carrying a MANC motor-neuron (MN) name and no light-microscopy evidence whose median somatic DCV density lies above the endocrine cut fitted by Youden's J on the light-microscopy-known types.")
  put("efferent_known_motor_above_cut_pct", sprintf("%.0f%%", 100 * v("efferent_known_motor_above_cut_types") / v("efferent_known_motor_types")), "BANC: percentage of light-microscopy-known motor cell types whose median somatic DCV density lies above the endocrine cut fitted by Youden's J on the known types.")
})
# ---- Figure 2 (e-h), S8 (c-f), S9 (g-i): the label-free DCV-level network, sets of 32 DCVs with far positives.
# Read from the panels' own sidecars (O2 script fig2_redirect/*.py write them); a missing sidecar warns and writes no row.
local({
  L <- "figures/figure_2/links/"
  put <- function(n, v, d) if (!is.null(v) && length(v) == 1 && !is.na(v)) df <<- add_row(df, n, v, "auto", d)
  rd <- function(f) { f <- paste0(L, f); if (file.exists(f)) readLines(f, warn = FALSE) else { warning("numbers.R fig2 redirect: ", f, " ABSENT -- its rows NOT written.", call. = FALSE); NULL } }
  pct <- function(x) sprintf("%.2g%%", 100 * x)
  big <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  ds_name <- c(banc = "BANC", fafb = "FAFB")
  # the seven representations scored by one held-out test (compare_rd.py); the label holds spaces, so the 12 numbers are the last 12 fields
  cm <- rd("cell_dcv_rd_compare_combined_stats.txt")
  if (!is.null(cm)) {
    hdr <- strsplit(trimws(grep("^dataset ", cm, value = TRUE)), "\\s+")[[1]]; num_cols <- tail(hdr, 12)
    rows <- lapply(grep("^\\s+(banc|fafb)\\s", cm, value = TRUE), function(l) {
      t <- strsplit(trimws(l), "\\s+")[[1]]; v <- setNames(as.numeric(tail(t, 12)), num_cols); c(list(dataset = t[1], run = t[2]), as.list(v)) })
    one <- function(ds, run, col) { for (r in rows) if (r$dataset == ds && r$run == run) return(r[[col]]); NA }
    runs <- c(set_k32_far = "the network of figure 2 (sets of 32 DCVs, positives from different compartments)", untrained = "the same network untrained",
              hand = "the 13 hand features", contrast = "single DCVs with positives within 5 um")
    key <- c(set_k32_far = "", untrained = "_untrained", hand = "_hand", contrast = "_nearpairs")
    for (ds in c("banc", "fafb")) {
      for (rn in names(runs))
        put(sprintf("fig2_rd_top1_all%s_%s", key[[rn]], ds), pct(one(ds, rn, "top1_all")),
            sprintf("%s held-out neurons whose nearest held-out neuron is of their own cell type, every DCV pooled, %s. Results.", ds_name[[ds]], runs[[rn]]))
      put(sprintf("fig2_rd_top1_null_%s", ds), sprintf("%.2g%%", 100 * one(ds, "set_k32_far", "null_top1")), sprintf("The same with cell-type labels shuffled across the held-out neurons, %s. Results.", ds_name[[ds]]))
      put(sprintf("fig2_rd_top1_one_%s", ds), pct(one(ds, "set_k32_far", "top1_1")), sprintf("The same from one DCV per neuron, %s. Results.", ds_name[[ds]]))
      put(sprintf("fig2_rd_pool_neurons_%s", ds), big(one(ds, "set_k32_far", "neurons")), sprintf("Held-out neurons with at least 64 DCVs in the pooling test, %s. Methods.", ds_name[[ds]]))
      put(sprintf("fig2_rd_pool_types_%s", ds), big(one(ds, "set_k32_far", "types")), sprintf("Their cell types (2 or more such neurons each), %s. Methods.", ds_name[[ds]]))
      put(sprintf("fig2_rd_type_lr_top1_%s", ds), pct(one(ds, "set_k32_far", "type_lr_top1_K256")), sprintf("Held-out cell types whose left copy finds its right copy first among all held-out types, %s. Results.", ds_name[[ds]]))
    }
  }
  # 2g / S8e: retrieval within the top k, compartments weighted equally (panels_rd.py)
  for (ds in c("banc", "fafb")) {
    s <- rd(sprintf("cell_dcv_rd_retrieval_%s_stats.txt", ds))
    if (is.null(s)) next
    m <- regmatches(s, regexec("^top1 ([0-9.]+) \\(null ([0-9.]+)\\); top10 ([0-9.]+) \\(null ([0-9.]+)\\)", s)); m <- m[lengths(m) > 1]
    if (!length(m)) { warning("numbers.R fig2 redirect: retrieval line not found, ", ds, call. = FALSE); next }
    v <- as.numeric(m[[1]][-1])
    put(sprintf("fig2_rd_retrieval_top1_%s", ds), pct(v[1]), sprintf("%s held-out neurons whose nearest neuron is of their own cell type (compartments weighted equally).", ds_name[[ds]]))
    put(sprintf("fig2_rd_retrieval_top10_%s", ds), pct(v[3]), sprintf("The same within the 10 nearest, %s.", ds_name[[ds]]))
  }
  # S9i: mixedness left against right (panels_rd_supp.py)
  s <- rd("cell_dcv_rd_mixedness_lr_combined_stats.txt")
  for (ds in c("banc", "fafb")) {
    l <- grep(sprintf("^%s: ", ds), s, value = TRUE)
    if (!length(l)) next
    put(sprintf("fig2_rd_mix_lr_rho_%s", ds), sprintf("%.2f", as.numeric(sub(".*Spearman ([0-9.]+).*", "\\1", l))), sprintf("Spearman rho of held-out cell types' DCV mixedness, left copy against right copy, %s.", ds_name[[ds]]))
    put(sprintf("fig2_rd_mix_lr_types_%s", ds), sub("^[a-z]+: ([0-9]+) held-out types.*", "\\1", l), sprintf("Held-out cell types with both copies in that test, %s.", ds_name[[ds]]))
  }
  # DCV-mixedness sampling, read from the O2 producer's constants line (copied to data/derived/fig2_cnn/levels_rd_constants.txt) "KS, K_DRAW, N_MIX, N_DRAW, KNN = (...), 256, 40, 20, 10"
  lv <- grep("^KS, K_DRAW, N_MIX, N_DRAW, KNN = ", readLines("data/derived/fig2_cnn/levels_rd_constants.txt", warn = FALSE), value = TRUE)
  lm <- if (length(lv) == 1) regmatches(lv, regexec("\\), ([0-9]+), ([0-9]+), ([0-9]+), ([0-9]+)\\s*$", lv))[[1]] else character(0)
  if (length(lm) == 5) {
    put("rd_mix_dcvs_per_neuron", lm[3], "Number of NP-DCVs randomly subsampled per neuron to compute DCV mixedness, the effective number of coarse regions of the label-free network's DCV embedding space that a neuron's DCVs occupy (FAFB and BANC). Methods.")
    put("rd_mix_draws", lm[4], "Number of random NP-DCV subsamples per neuron averaged to compute DCV mixedness, the effective number of coarse regions of the label-free network's DCV embedding space that a neuron's DCVs occupy (FAFB and BANC). Methods.")
  } else warning("numbers.R fig2 redirect: N_MIX/N_DRAW line not parsed in data/derived/fig2_cnn/levels_rd_constants.txt -- rows NOT written.", call. = FALSE)
  put("rd_seeds", 3, "Training seeds of the label-free network; S9g shows their range. Methods.")
})
# Number ranges take an en dash and integers a thousands comma, as the Doc prints them.
df$value <- gsub("^([0-9.,]+)-([0-9.,]+)(%?)$", paste0("\\1", intToUtf8(8211), "\\2\\3"), as.character(df$value))
# Two significant figures unless there is a reason otherwise (ASB, 2026-11-05). Counts stay exact, so only decimals move.
# Left alone: thresholds, cuts and gains the methods apply exactly, a percentage that would round to 100%, and a value already at one or two figures.
.sf2_keep <- "threshold|_cut($|_)|^influence_model_spectral_radius|_rule_|bandwidth|version|cv_folds|^influence_model_gain_fold"
.sf2_num <- function(s) {
  dec <- function(x) {
    neg <- grepl("^[-−]", x); plus <- grepl("^\\+", x); comma <- grepl(",", x)
    v <- as.numeric(gsub("[-−+,]", "", x)); if (is.na(v) || v == 0) return(x)
    if (nchar(sub("^0*", "", gsub("[.,]", "", sprintf("%s", gsub("[-−+,]", "", x))))) <= 2) return(x)   # no added digits
    k <- floor(log10(v)) - 1; y <- floor(v / 10^k + 0.5 + 1e-9) * 10^k    # half up, so 49.5 reads 50
    d <- max(0, 1 - floor(log10(y)))
    out <- if (d == 0) format(y, big.mark = if (comma) "," else "", scientific = FALSE, trim = TRUE) else sprintf(paste0("%.", d, "f"), y)
    paste0(if (neg) sub("[0-9].*", "", x) else if (plus) "+" else "", out)
  }
  dp <- "[-−+]?[0-9][0-9,]*\\.[0-9]+"
  if (grepl(paste0("^", dp, "%?( [a-zµ]+)?$"), s)) {
    n <- sub("^([-−+]?[0-9][0-9,]*\\.[0-9]+).*$", "\\1", s); rest <- substring(s, nchar(n) + 1)
    if (grepl("^%", rest) && as.numeric(gsub(",", "", sub("^[+]", "", n))) >= 99.5) return(s)
    return(paste0(dec(n), rest))
  }
  m <- regmatches(s, regexec(paste0("^(", dp, ")([–])(", dp, ")(%?)$"), s))[[1]]
  # a range whose two ends would round to the same figure keeps its producer's decimals (2026-11-20: the S11c CI
  # dmc_banc_apposed_all_ci 10.5-11.4% printed as "11-11%")
  if (length(m) && dec(m[2]) == dec(m[4])) return(s)
  if (length(m)) return(paste0(dec(m[2]), m[3], dec(m[4]), m[5]))
  m <- regmatches(s, regexec("^([0-9]\\.[0-9]+)( × 10.*|e[-+][0-9]+)$", s))[[1]]
  if (length(m)) return(paste0(dec(m[2]), m[3]))
  s
}
.sf2_do <- df$type != "manual" & !grepl(.sf2_keep, df$variable_name)
df$value <- as.character(df$value)
df$value[.sf2_do] <- vapply(df$value[.sf2_do], .sf2_num, "", USE.NAMES = FALSE)
# The gallery's roster is gitignored and laptop-side; where it is absent the row is carried forward.
if (file.exists("data/si_gallery/gallery_neurons.tsv"))
  df <- add_row(df, "dcv_rich_gallery_types", format(nrow(readr::read_tsv("data/si_gallery/gallery_neurons.tsv", show_col_types = FALSE)), big.mark = ","), "auto",
                "Cell types with a tile in Supplemental Information 2, the gallery of DCV-rich cell types (DCV-rich by median somatic DCV density, or for afferents by axonal DCV density), connectivity subtypes pooled. Supplemental Information 2.")
for (.sd in list(list("supplemental_data_neurons_banc", "supplemental_data_file_1", "BANC"), list("supplemental_data_neurons_fafb", "supplemental_data_file_2", "FAFB"))) {
  .f <- file.path("manuscript/supplemental_data", paste0(.sd[[2]], ".csv"))
  if (file.exists(.f)) df <- add_row(df, .sd[[1]], format(nrow(read_csv_robust(.f)), big.mark = ","), "auto", paste(.sd[[3]], "neurons with a row in the per-neuron Supplemental Data table. Supplemental Data."))
}
# The second look at BANC somata first called DCV-poor above the cut.
source("R/text/numbers_cnn_axis.R", local = TRUE); df <- add_cnn_axis_rows(df)
# CARRIED ROWS RECOMPUTED BELOW THE CARRY BLOCK ARE DROPPED (2026-11-19, off-pin audit). The rows emitted after the
# carry (dcv_rich_gallery_types, np_dcv_total_banc_million, supplemental_data_neurons_*, banc_second_review_*, census_rich_either, add_cnn_axis_rows ...)
# are absent from df when the carry runs, so the previous copy was carried AND the row recomputed: one extra copy per run
# (np_dcv_total_banc_million had three). Keep the computed copy, drop the carried one, and say so.
if (length(.carry_rows)) {
  .later_names <- df$variable_name[seq.int(max(.carry_rows) + 1L, length.out = nrow(df) - max(.carry_rows))]
  .drop_rows <- .carry_rows[df$variable_name[.carry_rows] %in% .later_names]
  if (length(.drop_rows)) {
    message(sprintf("numbers.R: %d carried row(s) were recomputed below the carry block; the carried copies are dropped: %s",
                    length(.drop_rows), paste(utils::head(unique(df$variable_name[.drop_rows]), 12), collapse = ", ")))
    df <- df[-.drop_rows, , drop = FALSE]
  }
}
# FIGURE 2 ON THE SUB-PIXEL REFIT AND THE CHOSEN LABEL-FREE NETWORK (2026-11-23). One table written on O2 by
# O2 script fig2_subpixel/fig2_numbers.py from the run's own outputs (class calls, the fit sample, the map corpus, held-out retrieval, the
# network population, the neuroendocrine neighbour test, the supervised summary, ICC and retest). Its rows REPLACE any earlier row of
# the same name -- those read figure 2's pre-refit sidecars -- so this block sits after the carry de-duplication.
local({
  f <- "data/derived/dcv_calls/triage_sp_numbers.csv"
  if (!file.exists(f)) { warning("numbers.R: ", f, " ABSENT -- figure 2 rows keep their earlier values", call. = FALSE); return(invisible()) }
  t <- read_csv_robust(f, col_types = readr::cols(.default = "c"))
  stopifnot(all(c("variable_name", "value", "description") %in% names(t)), !anyDuplicated(t$variable_name))
  old <- df$variable_name %in% t$variable_name
  if (any(old)) message(sprintf("numbers.R: the figure 2 table replaces %d earlier row(s): %s", sum(old), paste(utils::head(df$variable_name[old], 25), collapse = ", ")))
  df <<- df[!old, , drop = FALSE]
  for (i in seq_len(nrow(t))) df <<- add_row(df, t$variable_name[i], t$value[i], "auto", t$description[i])
})
# ORN cell types in the triage NP training class (Methods). O2 script fig2_final/triage/triage_labels.py writes the table; the class
# counts themselves (triage_training_types_*) come from data/derived/dcv_calls/triage_sp_numbers.csv above.
local({
  fc <- "data/derived/dcv_appearance/triage_types_banc.csv"
  if (!file.exists(fc)) {
    warning("numbers.R: ", fc, " ABSENT -- triage_training_types_np_orn_banc NOT written ",
            "(O2 script fig2_final/triage/triage_labels.py makes them on O2).", call. = FALSE)
    return(invisible())
  }
  tc <- read_csv_robust(fc, col_types = readr::cols(.default = "c"))
  df <<- add_row(df, "triage_training_types_np_orn_banc", sum(tc$triage_class == "np" & grepl("^ORN", tc$cell_type)), "auto", "Number of BANC olfactory receptor neuron (ORN) cell types in the neuropeptidergic training class of the triage network (a cell type joins that class when any typed neuron has protein-level neuropeptide evidence); as afferents they have no somatic DCV score and are not among the protein-level neuropeptide types used to set the DCV-rich threshold. Methods (Neuropeptide ground truth).")
})
# NP-DCV DEFINITION CHECKS AND THE NETWORK POPULATIONS (ASB 2026-11-29). Inputs in data/derived/np_definition_checks/, written by
# O2 script np_definition_checks/ (O2 run 2026-11-29; see data/PROVENANCE.tsv), plus the DCV-poor placement-class calls and the DCV-rich
# calls on NP-DCV vs all-DCV soma density (R/process/compute_threshold.R). One guarded part per input: a missing file warns and
# leaves only its own rows out.
local({
  dd <- "data/derived/np_definition_checks"
  nm <- c(banc = "BANC", fafb = "FAFB")
  absent <- function(f, rows) { warning("numbers.R: ", f, " ABSENT -- ", rows, " NOT written", call. = FALSE); invisible() }
  # (1) triage-NP share of the capped sample (up to 256 DCVs per neuron), pooled over every DCV-rich-type cohort neuron
  f <- file.path(dd, "capped_sample_counts.csv.gz")
  if (!file.exists(f)) absent(f, "dcv_rich_triage_np_share_*_pct") else {
    cs <- read_csv_robust(f, col_types = readr::cols(id = "c", dataset = "c", .default = "d"))
    for (ds in names(nm)) {
      x <- cs[cs$dataset == ds, ]
      if (!nrow(x)) { warning("numbers.R: ", f, " has no ", ds, " rows", call. = FALSE); next }
      df <<- add_row(df, sprintf("dcv_rich_triage_np_share_%s_pct", ds), sprintf("%.0f%%", 100 * sum(x$n_tri_np) / sum(x$n_capped)), "auto",
                     sprintf("Percentage of DCVs that the triage network calls neuropeptidergic, pooled over the capped whole-cell sample (up to 256 DCVs per neuron) of the %s neurons of DCV-rich cell types in the presynaptic-placement cohort (%s neurons, %s DCVs). Results; Methods.",
                             nm[[ds]], format(nrow(x), big.mark = ","), format(sum(x$n_capped), big.mark = ",")))
    }
  }
  # (2) placement classes of the whole-cell DCV set used for placement, and how many of them are enriched in DCV-poor neurons
  fb <- "data/derived/dcv_appearance/class_inclusion_banccellcore3.csv"
  ff <- "data/derived/dcv_appearance/np_metric_classes_fafbcellcore3.csv"
  if (!file.exists(fb)) absent(fb, "dcv_set_classes_*_banc") else {
    cb <- read_csv_robust(fb, col_types = readr::cols(.default = "c"))
    stopifnot(!anyNA(cb$call_final), all(cb$call_final %in% c("NP", "non-NP")))
    df <<- df |>
      add_row("dcv_set_classes_n_banc", nrow(cb), "auto",
              "Number of placement classes fitted on BANC whole-cell DCVs from 14 measurements of size, shape and intensity on the 16 nm instance segmentation (the class set that defines which whole-cell DCVs count in the presynaptic-placement analyses). Results; Methods.") |>
      add_row("dcv_set_classes_poor_n_banc", sum(cb$call_final == "non-NP"), "auto",
              "Number of those BANC whole-cell placement classes enriched in DCV-poor neurons (called non-NP); their detections are left out of the DCV set used for presynaptic placement. Results; Methods.")
  }
  if (!file.exists(ff)) absent(ff, "dcv_set_classes_*_fafb") else {
    cf <- read_csv_robust(ff, col_types = readr::cols(.default = "c"))
    cf$is_np_class <- toupper(cf$is_np_class)   # python writes True/False
    stopifnot(!anyNA(cf$is_np_class), all(cf$is_np_class %in% c("TRUE", "FALSE")))
    df <<- df |>
      add_row("dcv_set_classes_n_fafb", nrow(cf), "auto",
              "Number of placement classes fitted on FAFB whole-cell DCVs from 14 measurements of size, shape and intensity on the 16 nm instance segmentation (the class set that defines which whole-cell DCVs count in the presynaptic-placement analyses). Results; Methods.") |>
      add_row("dcv_set_classes_poor_n_fafb", sum(cf$is_np_class == "FALSE"), "auto",
              "Number of those FAFB whole-cell placement classes enriched in DCV-poor neurons (not NP classes); their detections are left out of the DCV set used for presynaptic placement. Results; Methods.")
  }
  # (3) near-presynapse enrichment of that DCV set vs the triage-called NP-DCVs, per neuron, on the same capped sample: O/E = share of
  # DCVs within 1 um of the neuron's own presynaptic sites over the share of cable volume within 1 um (whole arbor). Neurons scored for
  # both sets; core group; efferent neurons left out (their axons leave the volume).
  f <- file.path(dd, "np_band_check_per_neuron.csv.gz")
  if (!file.exists(f)) absent(f, "dcv_set_vs_np_presyn_oe_*") else {
    pn <- read_csv_robust(f, col_types = readr::cols(id = "c", dataset = "c", cell_type = "c", group = "c", .default = "c"))
    md <- c()
    for (ds in names(nm)) {
      x <- pn[pn$dataset == ds & pn$group %in% "core" & pn$efferent %in% c("False", "FALSE") &
                pn$scored_tri_np %in% c("True", "TRUE") & pn$scored_core3_np %in% c("True", "TRUE"), ]
      lt <- log2(as.numeric(x$oe_near_tri_np)); lc <- log2(as.numeric(x$oe_near_core3_np)); k <- is.finite(lt) & is.finite(lc)
      if (sum(k) < 100) { warning("numbers.R: ", f, ": only ", sum(k), " paired ", ds, " neurons; rho row NOT written", call. = FALSE); next }
      rho <- stats::cor(lt[k], lc[k], method = "spearman")
      md[[ds]] <- abs(stats::median(lt[k]) - stats::median(lc[k]))
      df <<- add_row(df, sprintf("dcv_set_vs_np_presyn_oe_rho_%s", ds), sprintf("%.2f", rho), "auto",
                     sprintf("Spearman correlation across %s %s neurons (DCV-rich cell types, efferent neurons excluded) between near-presynapse enrichment (log2 of the share of DCVs within 1 um of the neuron's own presynaptic sites over the share of its cable volume within 1 um) computed on whole-cell DCVs outside the placement classes enriched in DCV-poor neurons and on triage-called NP-DCVs, both from the same capped sample of up to 256 DCVs per neuron. Results; Methods.",
                             format(sum(k), big.mark = ","), nm[[ds]]))
    }
    if (length(md) == 2)
      df <<- add_row(df, "dcv_set_vs_np_presyn_oe_median_diff_log2", sprintf("%.2f", max(unlist(md))), "auto",
                     "Largest difference, over BANC and FAFB, between the median per-neuron log2 near-presynapse enrichment computed on whole-cell DCVs outside the placement classes enriched in DCV-poor neurons and on triage-called NP-DCVs (same neurons, same capped sample). Results; Methods.")
  }
  # (4) the two figure 2 network populations (contrastive, supervised) against the DCV-rich calls on NP-DCV and all-DCV soma density
  f <- file.path(dd, "network_population_types.csv"); fc <- "data/derived/dcv_calls/dcv_rich_call_changes_np_vs_all.csv"
  if (!file.exists(f) || !file.exists(fc)) absent(if (!file.exists(f)) f else fc, "network_types_np_rich_* / np_only_rich_types_outside_network_*") else {
    np <- read_csv_robust(f, col_types = readr::cols(.default = "c"))
    cc <- read_csv_robust(fc, col_types = readr::cols(.default = "c"))
    for (ds in names(nm)) {
      p <- np[np$dataset == ds, ]; c1 <- cc[cc$dataset == ds, ]
      con <- p$cell_type[p$in_contrastive %in% c("True", "TRUE")]; sup <- p$cell_type[p$in_supervised %in% c("True", "TRUE")]
      rich_np <- c1$cell_type[c1$rich_np %in% "TRUE"]; np_only <- c1$cell_type[c1$change %in% "join"]
      if (!length(con) || !length(rich_np)) { warning("numbers.R: network population or DCV-rich calls empty for ", ds, call. = FALSE); next }
      both <- length(intersect(con, rich_np)); out <- length(setdiff(np_only, union(con, sup)))
      df <<- df |>
        add_row(sprintf("network_types_np_rich_%s", ds), format(both, big.mark = ","), "auto",
                sprintf("Number of %s cell types in the contrastive network's population (%s cell types, DCV-rich on all-DCV soma density) that are also DCV-rich on soma NP-DCV density. Methods.", nm[[ds]], format(length(con), big.mark = ","))) |>
        add_row(sprintf("network_types_np_rich_pct_%s", ds), sprintf("%.0f%%", 100 * both / length(con)), "auto",
                sprintf("Percentage of the %s cell types in the contrastive network's population (DCV-rich on all-DCV soma density) that are also DCV-rich on soma NP-DCV density. Results; Methods.", nm[[ds]])) |>
        add_row(sprintf("np_only_rich_types_outside_network_%s", ds), format(out, big.mark = ","), "auto",
                sprintf("Number of %s cell types DCV-rich on soma NP-DCV density but not on all-DCV soma density that are in neither network population (contrastive or supervised). Methods.", nm[[ds]]))
    }
  }
  # (5) held-out cell-type retrieval (top-1, label-free network) with all queries vs queries restricted to NP-DCV DCV-rich cell types
  for (ds in names(nm)) {
    f <- file.path(dd, sprintf("npthr_redirect_%s.json", ds))
    if (!file.exists(f)) { absent(f, sprintf("rd_top1_*_%s_pct", ds)); next }
    j <- jsonlite::fromJSON(f)
    if (abs(j$orig$top1 - j$summary_json_top1_all) > 1e-9)
      warning("numbers.R: ", f, ": the re-implemented top-1 does not reproduce the run's summary.json", call. = FALSE)
    df <<- df |>
      add_row(sprintf("rd_top1_all_queries_%s_pct", ds), sprintf("%.1f%%", 100 * j$orig$top1), "auto",
              sprintf("Top-1 retrieval of held-out %s cell types by the label-free network (nearest held-out neuron by cosine on its NP-DCV codebook profile is of the same type), over all %s query neurons of %s types. Methods.",
                      nm[[ds]], format(j$orig$neurons, big.mark = ","), j$orig$types)) |>
      add_row(sprintf("rd_top1_np_rich_queries_%s_pct", ds), sprintf("%.1f%%", 100 * j$A_queries_restricted$top1), "auto",
              sprintf("The same top-1 retrieval with queries restricted to %s cell types that are DCV-rich on soma NP-DCV density (%s neurons of %s types; gallery unchanged). Methods.",
                      nm[[ds]], format(j$A_queries_restricted$neurons, big.mark = ","), j$A_queries_restricted$types))
  }
})
# Median DCV diameter and DCV count per triage call, FAFB whole cell (bioRxiv preflight, 2026-11-30). Read from the stats sidecar of the
# per-call size distribution (O2 script fig2_step3/class_size_density.py --dataset fafb --by-call), whose lines read
#   call NP: n=4294221 share=0.8044 q25=65.3 median=73.6 q75=83.1 peak_nm=73.4
# A missing sidecar or line skips the row with a warning.
local({
  f <- "figures/figure_2/links/cell_dcv_triage_size_fafb_stats.txt"
  calls <- c(np = "NP", nonnp = "non-NP", ser = "5-HT", oa = "OA")
  words <- c(np = "neuropeptidergic (NP)", nonnp = "non-neuropeptidergic (non-NP)", ser = "serotonergic (5-HT)", oa = "octopaminergic (OA)")
  tx <- if (file.exists(f)) readLines(f, warn = FALSE) else { warning("numbers.R: ", f, " ABSENT -- triage_call_median_diameter_nm_* SKIPPED.", call. = FALSE); return(invisible()) }
  for (k in names(calls)) {
    ln <- grep(sprintf("^call %s: ", calls[[k]]), tx, value = TRUE, fixed = FALSE)
    n <- as.numeric(sub(".* n=([0-9]+) .*", "\\1", ln)); med <- as.numeric(sub(".* median=([0-9.]+) .*", "\\1", ln))
    if (length(ln) != 1 || is.na(n) || is.na(med)) { warning("numbers.R: no parsable 'call ", calls[[k]], ":' line in ", f, " -- its rows SKIPPED.", call. = FALSE); next }
    df <<- df |>
      add_row(sprintf("triage_call_median_diameter_nm_%s_fafb", k), sprintf("%.0f", med), "auto",
              sprintf("FAFB: median diameter, in nm, of whole-cell DCVs the per-DCV triage network calls %s (diameter of the fitted vesicle outline; every DCV the triage network scored). Legend.", words[[k]])) |>
      add_row(sprintf("triage_call_dcvs_%s_fafb", k), format(n, big.mark = ","), "auto",
              sprintf("FAFB: number of whole-cell DCVs the per-DCV triage network calls %s, the n behind triage_call_median_diameter_nm_%s_fafb. Legend.", words[[k]], k))
  }
})
# A failed computation becomes NA here, which looks like a clean run unless it is named.
.na_rows <- df$variable_name[df$type != "manual" & (is.na(df$value) | df$value %in% c("", "NA", "NaN"))]
if (length(.na_rows))
  warning(sprintf("numbers.R: %d non-manual row(s) came back NA and will show red in the Doc: %s",
                  length(.na_rows), paste(.na_rows, collapse = ", ")), call. = FALSE)
df <- df[!df$variable_name %in% .cut_rows, , drop = FALSE]   # rows cut by the numbers audit (see .cut_rows)
readr::write_csv(df, "manuscript/preprint/numbers.csv")
message(sprintf("wrote manuscript/preprint/numbers.csv (%d numbers: %d auto, %d hardcoded).",
                nrow(df), sum(df$type == "auto"), sum(df$type == "hardcoded")))
# --- push to the manuscript variable Google Sheet (skips if no key) ----------
# DCV_NUMBERS_NO_SHEET=1 RECOMPUTES numbers.csv AND STOPS THERE, leaving the Sheet untouched.
# Added 2026-09-03 because the CSV and the Sheet are two different kinds of act: rewriting a
# tracked file in the repo is reversible and reviewable in a diff, whereas write_sheet() edits a
# shared Google Sheet that ASB and others read and that feeds every `var/` link in the manuscript
# Doc. Anyone -- or any agent -- who wants the first without committing to the second previously
# had to either push anyway or hand-edit data/private/keys.csv, which is somebody's credentials
# file and not a switch.
# The DEFAULT is unchanged: with the key present and this unset, the Sheet is written as before.
keys <- tryCatch(.rd_csv("data/private/keys.csv", show_col_types = FALSE), error = function(e) NULL)
gsheet_id <- if (!is.null(keys) && "gsheet_dcv_variables_id" %in% keys$name)
  keys$value[keys$name == "gsheet_dcv_variables_id"] else Sys.getenv("DCV_VARIABLES_SHEET_ID", "")
if (identical(Sys.getenv("DCV_NUMBERS_NO_SHEET"), "1")) {
  message("  DCV_NUMBERS_NO_SHEET=1 -- numbers.csv rewritten; Sheet NOT updated, so the Doc's ",
          "var/ links still show the previous values until a normal run pushes them.")
} else if (!nzchar(gsheet_id %||% "")) {
  message("  gsheet_dcv_variables_id not set (data/private/keys.csv or $DCV_VARIABLES_SHEET_ID) -- skipping Sheet update.")
} else tryCatch({
  suppressMessages(library(googlesheets4))
  # The Google account is per user: $DCV_GSHEET_EMAIL, else a gsheet_email row in data/private/keys.csv,
  # else googlesheets4's own cached-token prompt.
  .gs_email <- Sys.getenv("DCV_GSHEET_EMAIL")
  if (!nzchar(.gs_email) && !is.null(keys) && "gsheet_email" %in% keys$name)
    .gs_email <- keys$value[keys$name == "gsheet_email"][1]
  if (nzchar(.gs_email)) gs4_auth(email = .gs_email) else gs4_auth()
  # The Sheet is read BEFORE it is overwritten, to keep its manual rows. A failed or malformed read must stop the
  # push: writing without it would wipe every manual value typed into the Sheet.
  existing <- tryCatch(read_sheet(gsheet_id, sheet = "variables"),
                       error = function(e) stop("could not read the Sheet before writing (", conditionMessage(e),
                                                "); Sheet NOT written, so its manual rows are kept", call. = FALSE))
  if (!"type" %in% names(existing))
    stop("the Sheet's 'variables' tab has no `type` column; Sheet NOT written, so its manual rows are kept", call. = FALSE)
  manual <- existing %>% dplyr::mutate(dplyr::across(everything(), as.character)) %>%
    dplyr::filter(type == "manual")
  # A value typed into the Sheet for a manual row outlives this run. numbers.R declares those rows with value NA,
  # so the Sheet's non-empty value replaces the NA here, and manual rows only the Sheet holds are kept.
  sheet_value <- stats::setNames(manual$value, manual$variable_name)[df$variable_name]
  take_sheet <- df$type == "manual" & !is.na(sheet_value) & !(sheet_value %in% c("", "NA"))
  df$value <- as.character(df$value); df$value[take_sheet] <- sheet_value[take_sheet]
  new_sheet <- dplyr::bind_rows(df, dplyr::filter(manual, !variable_name %in% c(df$variable_name, .cut_rows))) %>%
    dplyr::distinct(variable_name, .keep_all = TRUE) %>%
    dplyr::mutate(.o = dplyr::case_when(type == "manual" ~ 1L, type == "hardcoded" ~ 2L, TRUE ~ 3L)) %>%
    dplyr::arrange(.o, variable_name) %>% dplyr::select(variable_name, value, type, description)
  write_sheet(new_sheet, ss = gsheet_id, sheet = "variables")
  message("  updated Google Sheet 'variables' (", nrow(new_sheet), " rows; manual rows preserved).")
}, error = function(e) warning("Google Sheet update failed: ", conditionMessage(e), call. = FALSE))
