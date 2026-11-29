# =============================================================================
# Figure 3 — soma DCV density by predicted fast neurotransmitter
#
# MOVED FROM FIGURE 4 (2026-08-04). These two violins are the CONNECTOME half of the
# transmitter cross-validation: the same question — do the aminergic classes carry more
# peptide? — is answered independently from the transcriptome in the Allen adult brain,
# and figure 3 is where the two answers are put side by side
# (see panels_transmitter_peptide_crossvalidation.R). Splitting the two halves across
# two figures would leave neither able to make the comparison.
#
# DCV-vs-metric scatters live in `panels_dcv_metric_correlations.R`, which owns every
# DCV-vs-metric relationship: the survey heatmap chooses which scatters are worth
# drawing, and `build_dcv_metric_detail_scatters()` provides the drill-downs. One panel
# has one home, so no scatter is drawn twice under different rules.
#
# What is left here is the one analysis that is not a metric correlation: the
# distribution of DCV load across the predicted fast transmitters, drawn as ONE BANC panel
# on the cross-dataset-concordant subset (build_dcv_nt_concordant_panel, below). Colour is
# redundant with the x axis (the NT palette fails colour-vision checks and must never be
# the sole encoding), so the violins are safe.
#
#   source("R/figures/panels_dcv_vs_neurotransmitter.R"); build_dcv_nt_concordant_panel()
# =============================================================================

source("R/startup/load_light.R")
if (!exists(".hx_log_labels")) source("R/figures/house_track_fig1_helpers.R")   # house migration local helpers
suppressMessages(library(ggplot2))

FIG <- "figure_1"

canonical_nt <- c("acetylcholine", "gaba", "glutamate",
                  "dopamine", "serotonin", "octopamine")
# BANC now predicts these two as well (ASB 2026-11-03, todo S5e: "we have real tyramine and histamine
# predictions"). FAFB has no such calls, so they CANNOT pass the BANC-FAFB concordance filter that defines
# canonical_nt's classes; they are drawn from BANC's own calls, same exclusions, and the legend says so.
BANC_ONLY_NT <- c("tyramine", "histamine")

# `save_panel()` is theme.R's -- it writes the draft asset, the title-stripped `_main` asset
# figures assemble from, and the .labs.tsv sidecar. This script used to define a local
# `save_panel` one-liner that SHADOWED it, which is why every panel it produced landed in
# the legend as "no .labs.tsv". Do not reintroduce it.


# Percentile reference lines for a DCV-density vector (positive values only).
dcv_percentiles <- function(x) {
  x <- x[!is.na(x) & x > 0]
  qs <- c(`99th` = 0.99, `95th` = 0.95, `75th` = 0.75, `50th` = 0.50,
          `25th` = 0.25, `5th` = 0.05, `1st` = 0.01)
  data.frame(dcv_bracket = names(qs),
             x = unname(quantile(x, qs, na.rm = TRUE)),
             row.names = NULL)
}


# =============================================================================
# ASB 2026-08-04: ONE violin, not two, and on a reproducible subset
# =============================================================================
# "For D and E, we do not need to show both the FAFB and the BANC version. Let's show BANC
# predictions, subsetted to cell types that are cross-mapped between BANC and FAFB and whose
# neurotransmitter prediction is the same in each dataset."
#
# That subsetting is not cosmetic -- it is a REPRODUCIBILITY FILTER, and the strongest one
# available for a transmitter call. The NT prediction is made independently in each
# connectome from synapse morphology, so a type on which the two agree has survived two
# separate detectors on two different animals. Restricting to it means the violin's x axis
# is a transmitter identity we have cross-validated, not one dataset's guess. The cost is
# the neurons dropped, and that number is reported on the panel rather than buried.
#
# The type-level join is `fafb_cell_type`, never BANC's own `cell_type`: the former agrees
# with the per-neuron ground truth 100% of the time, the latter 91.3%, and it collides with
# FAFB names on unrelated optic-lobe types.

#' Cell types present in BOTH connectomes whose majority transmitter call agrees.
#'
#' Returns the BANC neurons of those types, plus the counts needed to state the cost.
#' KNOWN transmitters, from the ground-truth table, for the second group of every class.
#'
#' ASB, 2026-08-30: "we want two groups per neurotransmitter, predicted and 'known', i.e. ground
#' truth types from drosophila_neurotransmitters. This will extend out of the predicted
#' neurotransmitter set." The predictor emits SIX classes; the ground truth carries TEN, so
#' glycine, tyramine, histamine and nitric oxide get a known group and no predicted counterpart.
#'
#' THE JOIN IS SPLIT BY REGION, and it is not cosmetic. `fafb_cell_type` is the
#' verified type-level key (100% against the per-neuron ground truth, against 91.3% for BANC's own
#' `cell_type`) -- but FAFB is a brain volume, so a nerve-cord type has no `fafb_cell_type` at all
#' and joining only that way silently loses the entire cord. So: brain rows join on
#' `fafb_cell_type`, and nerve-cord rows join on `cell_type` RESTRICTED to ground-truth rows whose
#' own region is the nerve cord, which is what makes the weaker key safe -- it cannot collide with
#' the optic-lobe name clashes that make `cell_type` wrong everywhere else.
GT_NT_PATH <- file.path(dcv_path("nt_ground_truth",
                                default = "../synister/drosophila_neurotransmitters"), "gt_data.csv")
GT_NT_ALL <- c("acetylcholine", "glutamate", "gaba", "glycine", "dopamine",
               "serotonin", "octopamine", "tyramine", "histamine")   # nitric_oxide dropped (ASB 2026-11-03, todo S5e)
GT_MIN_NEURONS <- 20L   # a violin on fewer is a rug with a shape drawn round it

#' banc.dcv with `banc_soma_dcv_density` holding SOMA NP-DCV DENSITY, the metric the dashed DCV-rich cut on the soma
#' facet is fitted on (thr$density_col_banc, ROADMAP §790): one metric for the facet, the cut and its statistics.
.nt_banc_dcv <- function() dplyr::mutate(banc.dcv, banc_soma_dcv_density = .data[[dcv_rich_density_col("banc")]])

.nt_known_banc <- function(path = GT_NT_PATH) {
  if (!file.exists(path)) {
    warning("known-transmitter panel: ", path, " ABSENT -- the KNOWN groups are NOT drawn and the ",
            "panel falls back to predicted only. It comes from the drosophila_neurotransmitters repository; clone it ",
            "or set the path.", call. = FALSE)
    return(NULL)
  }
  g <- readr::read_csv(path, show_col_types = FALSE) %>%
    dplyr::filter(species == "adult_drosophila_melanogaster", !is.na(cell_type), cell_type != "")
  have <- intersect(GT_NT_ALL, names(g))
  gl <- g %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(have), ~suppressWarnings(as.numeric(.)))) %>%
    dplyr::select(cell_type, region, dplyr::all_of(have)) %>%
    tidyr::pivot_longer(dplyr::all_of(have), names_to = "nt", values_to = "v") %>%
    dplyr::filter(is.finite(v), v > 0) %>%
    dplyr::distinct(cell_type, region, nt)
  b <- .nt_banc_dcv() %>%
    dplyr::filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0)
  # brain: the verified key
  brain <- if ("fafb_cell_type" %in% names(b))
    b %>% dplyr::mutate(k = as.character(fafb_cell_type)) %>%
      dplyr::filter(!is.na(k), k != "") %>%
      dplyr::inner_join(gl %>% dplyr::filter(region != "ventral_nerve_cord") %>%
                          dplyr::distinct(cell_type, nt),
                        by = c("k" = "cell_type"), relationship = "many-to-many")
  else b[0, ] %>% dplyr::mutate(k = character(0), nt = character(0))
  # nerve cord: BANC's own key, restricted to cord truth rows so it cannot collide
  cord <- b %>% dplyr::mutate(k = as.character(cell_type)) %>%
    dplyr::filter(!is.na(k), k != "") %>%
    dplyr::inner_join(gl %>% dplyr::filter(region == "ventral_nerve_cord") %>%
                        dplyr::distinct(cell_type, nt),
                      by = c("k" = "cell_type"), relationship = "many-to-many")
  out <- dplyr::bind_rows(brain, cord) %>%
    dplyr::distinct(banc_id, nt, .keep_all = TRUE)
  message(sprintf("known transmitters: %s neurons over %s types (%s brain, %s cord)",
                  format(nrow(out), big.mark = ","), dplyr::n_distinct(out$k),
                  format(nrow(brain), big.mark = ","), format(nrow(cord), big.mark = ",")))
  out
}

.nt_concordant_banc <- function() {
  if (!"fafb_cell_type" %in% names(banc.dcv))
    stop("banc.dcv lacks `fafb_cell_type` -- the cross-dataset transmitter filter cannot be ",
         "built without it, and BANC's own cell_type is NOT a safe substitute (91.3% vs 100%).")

  # Majority transmitter per cell type, within each dataset independently.
  major <- function(x) {
    x <- x[!is.na(x) & x %in% canonical_nt]
    if (!length(x)) return(NA_character_)
    names(sort(table(x), decreasing = TRUE))[1]
  }
  f_nt <- fafb.meta %>%
    dplyr::filter(!is.na(cell_type), nzchar(cell_type)) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(nt_fafb = major(top_nt), n_fafb = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(!is.na(nt_fafb))

  bc <- .nt_banc_dcv() %>%
    dplyr::mutate(super_class = ifelse(super_class == "ascending_visceral_circulatory",
                                       "visceral_circulatory", super_class)) %>%
    # ASB, 2026-08-07: exclude EFFERENT neurons. About half of them are DCV-rich against a few
    # percent of intrinsics, so leaving them in makes a transmitter comparison partly a
    # comparison of how many efferents each transmitter class happens to contain.
    dplyr::filter(!grepl("sensory", super_class),
                  !flow %in% "efferent",
                  !super_class %in% c("motor", "visceral_circulatory"),
                  !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0)

  b_nt <- bc %>%
    dplyr::filter(!is.na(fafb_cell_type), nzchar(fafb_cell_type)) %>%
    dplyr::group_by(cell_type = fafb_cell_type) %>%
    dplyr::summarise(nt_banc = major(top_nt), n_banc = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(!is.na(nt_banc))

  j <- dplyr::inner_join(f_nt, b_nt, by = "cell_type")
  agree <- j %>% dplyr::filter(nt_fafb == nt_banc)

  kept <- bc %>% dplyr::filter(fafb_cell_type %in% agree$cell_type)
  # THE DISAGREEMENTS ARE RETURNED, not just counted. Most of them are a single
  # directional swap -- FAFB says acetylcholine, BANC says dopamine -- and that is a result in
  # its own right, because the paper's aminergic claim rests on the dopamine class. If BANC's
  # dopamine class absorbs ~1,600 types FAFB calls cholinergic, the two datasets' "dopamine"
  # is not the same population. Computed here so numbers.R reads it rather than a hardcoded row.
  dis <- j %>% dplyr::filter(nt_fafb != nt_banc) %>%
    dplyr::count(nt_fafb, nt_banc, sort = TRUE)
  ach_da <- sum(dis$n[dis$nt_fafb == "acetylcholine" & dis$nt_banc == "dopamine"])
  # AGREEMENT BY TYPE SIZE, returned for the same reason the disagreements are: so numbers.R
  # reads a measurement rather than a hardcoded row. Agreement rises with type size --
  # consistent with an extra noise component in the per-neuron call that averages out once a
  # type has several members.
  # COMPUTED ON THE SAME FILTERED SET as frac_agree, which is the point. A breakdown by super
  # class cannot be: `bc` above excludes motor, sensory, visceral_circulatory and every
  # efferent, so a by-super-class figure beside frac_agree would put two populations in
  # consecutive sentences. It is deliberately NOT computed here.
  by_size <- j %>%
    dplyr::mutate(sz = cut(pmin(n_banc, n_fafb), breaks = c(0, 1, 3, 10, Inf),
                           labels = c("1", "2-3", "4-10", ">10"))) %>%
    dplyr::group_by(sz) %>%
    dplyr::summarise(n_types = dplyr::n(),
                     frac_agree = mean(nt_fafb == nt_banc), .groups = "drop")
  list(neurons = kept,
       banc_only = bc %>% dplyr::filter(top_nt %in% BANC_ONLY_NT),
       agree_by_size = by_size,
       n_types_mapped = nrow(j), n_types_agree = nrow(agree),
       n_neurons_all = nrow(bc), n_neurons_kept = nrow(kept),
       frac_agree = nrow(agree) / max(nrow(j), 1),
       disagreements = dis,
       n_disagree = sum(dis$n),
       n_ach_to_da = ach_da)
}

# =============================================================================
# CELL DCV DENSITY WITH THE SOMA TAKEN OUT (ASB 2026-11-03, todo S5e: "two vertical facets, soma
# DCV density, and cell DCV density (i.e. which excludes the soma)")
# =============================================================================
# Per neuron: (whole-cell detections - detections in the soma compartment) / (neuron volume - soma
# volume), in detections per cubic micrometre. Inputs and why each one:
#   * data/banc/banc_888_axonal_dcv_density.csv (O2 script banc_cell_compartments.py, the 10-27
#     pinned BANC whole-cell export, all kinds): n_dcv_total and n_dcv_soma per v888 root, and
#     volume_nm3 (the CORRECTED 2026-08-28 banc_888_metrics column, the one the BANC cell-DCV
#     threshold is fitted on). n_dcv_soma is the 5 um soma ZONE of the split skeleton.
#   * banc.dcv$soma_vol_um3: the soma segmentation volume from the soma DCV model.
# VOLUME, NOT CABLE, as the normaliser: it is the unit the paper's cell-DCV threshold already uses
# (detections per um^3), so the facet speaks the same measurement as the rest of the cell-DCV arm.
# The two soma terms are not the same object (a 5 um zone vs the segmented soma), so a few neurons
# can lose more volume than the zone they lose detections from; those with no positive remainder are
# dropped and COUNTED. Neurons with no split skeleton have no soma compartment and are dropped too.
CELL_DCV_TABLE_BANC <- "data/banc/banc_888_axonal_dcv_density.csv"
.cell_nonsoma_density_banc <- function(path = CELL_DCV_TABLE_BANC) {
  if (!file.exists(path)) {
    warning("concordant NT panel: ", path, " ABSENT -- the cell-DCV facet is NOT drawn and the ",
            "panel falls back to the soma facet only.", call. = FALSE)
    return(NULL)
  }
  a <- data.table::fread(path, select = c("id", "n_dcv_total", "n_dcv_soma", "volume_nm3", "cable_um"),
                         colClasses = list(character = "id"))
  sv <- banc.dcv %>% dplyr::transmute(id = as.character(banc_root_id), soma_vol_um3) %>%
    dplyr::filter(!is.na(id), is.finite(soma_vol_um3)) %>% dplyr::distinct(id, .keep_all = TRUE)
  j <- dplyr::inner_join(tibble::as_tibble(a), sv, by = "id") %>%
    dplyr::mutate(n_out = n_dcv_total - n_dcv_soma,
                  vol_out_um3 = volume_nm3 / 1e9 - soma_vol_um3,
                  cell_nonsoma = n_out / vol_out_um3,
                  # TWO ROBUSTNESS FORMS (review 2026-11-04). The drawn ratio subtracts a 5 um soma ZONE
                  # from the numerator but the SEGMENTED soma from the denominator; where little volume is
                  # left outside the soma that mismatch inflates the ratio. (1) the same detections per um
                  # of cable, which has no soma-volume term; (2) the drawn ratio on neurons whose non-soma
                  # volume is at least half the neuron's. The sidecar reports whether the order survives.
                  cell_nonsoma_cable = n_out / cable_um,
                  frac_out = vol_out_um3 / (volume_nm3 / 1e9))
  ok <- is.finite(j$cell_nonsoma) & j$vol_out_um3 > 0 & j$n_out >= 0
  message(sprintf(paste("cell-DCV facet: %s of %s BANC soma-scored neurons have a non-soma density",
                        "(%s no soma compartment, %s no positive non-soma volume)"),
                  format(sum(ok), big.mark = ","), format(nrow(j), big.mark = ","),
                  format(sum(is.na(j$n_dcv_soma)), big.mark = ","),
                  format(sum(!is.na(j$n_dcv_soma) & !(j$vol_out_um3 > 0), na.rm = TRUE), big.mark = ",")))
  j[ok, c("id", "cell_nonsoma", "cell_nonsoma_cable", "frac_out")]
}

# slot_in 6.85, NOT 3.425. MEASURED 2026-09-03: `assemble_manuscript.R` places this panel with
# `slot_in = PAGE_W` (6.85) on supplement-21, but this default said 3.425, so the asset was saved
# 5.47 in wide for a 6.85 in slot. `panel()` pads to a FIXED 0.625 linear scale rather than
# stretching, so the panel drew at 5.47 x 0.625 = 3.42 in inside a 6.85 in slot -- half the page
# width, with 3.4 in of dead white beside it. That is what took the page now numbered S14 to 9.1% ink and
# tripped `page_metrics.py`'s wasted-space flag; the panel itself is fine, its ink filling 92% of
# the asset. The two ends of the build contract simply disagreed. Changing the DEFAULT rather
# than build_paper.sh's call site, so an ad-hoc rebuild cannot reintroduce the mismatch.
# AND IT MOVED AGAIN, to 6/12 (2026-09-16). supplement-21 is decommissioned; this panel is
# S4(i) now, placed at `PAGE_W / 2`, and the default above still said 6.85 -- so the SAME
# mismatch recurred in the other direction and `check_panel_scale` had it drawing at 0.325
# against 0.625, its text 48% smaller than its neighbours. A slot change is a RE-SAVE; the
# default has to follow the page, which is why it is written here and not passed at the call.
# slot_in PAGE_W: the panel has its S4 row to itself and the assembler places it at PAGE_W; a
# half-width save would draw at 1.25x, text twice its neighbours'.
build_dcv_nt_concordant_panel <- function(slot_in = PAGE_W) {
  s <- .nt_concordant_banc()
  # Axis labels are one line of the transmitter name and the x axis title ("transmitter",
  # redundant beside the transmitter names) is blank, so the violins need little height.
  h_main <- 2.8    # two facets (soma DCV density; cell DCV density with the soma excluded), each with its title in a top strip
  w <- .hx_w(slot_in)   # gutter-net (lead correction 2026-10-21)
  d <- s$neurons

  # THE CO-LOCATION CHECK IS RUN, NOT ASSERTED. Transmitter classes are spatially
  # segregated (ACh dominates the optic lobe), so the ordering could be geography.
  # Restrict to central-brain somata and recompute the median ranking; the subtitle only
  # claims robustness if the ordering actually matches, and the sidecar carries both.
  ord_of <- function(x) x %>% dplyr::filter(top_nt %in% canonical_nt) %>%
    dplyr::group_by(top_nt) %>%
    dplyr::summarise(med = stats::median(banc_soma_dcv_density), .groups = "drop") %>%
    dplyr::arrange(med) %>% dplyr::pull(top_nt) %>% as.character()
  ord_all <- ord_of(d)
  d_cb <- d %>% dplyr::filter(banc_region %in% "central_brain")
  ord_cb <- ord_of(d_cb)
  # THE CRITERION: the ordering of the classes the claim rests on must be identical, the same
  # rule its neighbouring panel uses for the same control. Dopamine, serotonin and octopamine
  # are voided: the paper's over-calling caveat covers all three (dopamine and serotonin 28x and
  # 65x over-called against the published counts; octopamine 15.1% precision, 51%
  # photoreceptors), so requiring their ranks to be stable would require stability of a quantity
  # already called noise. The robustness claim rests on the fast transmitters alone.
  VOIDED_NT <- c("dopamine", "serotonin", "octopamine")
  drop_voided <- function(o) o[!o %in% VOIDED_NT]
  region_holds <- identical(drop_voided(ord_all), drop_voided(ord_cb))
  swapped_only_voided <- region_holds && !identical(ord_all, ord_cb)
  if (!region_holds)
    warning("concordant NT panel: central-brain-restricted ordering differs BEYOND the ",
            "voided dopamine/serotonin pair (", paste(ord_cb, collapse = " < "), " vs ",
            paste(ord_all, collapse = " < "), ") -- the subtitle will NOT claim robustness.",
            call. = FALSE)
  region_sentence <- if (region_holds && !swapped_only_voided)
    paste("The ordering is unchanged when BANC is restricted to the central brain, so it is",
          "not an optic-lobe geography effect (see sidecar).")
  else if (swapped_only_voided)
    # NAME WHAT ACTUALLY MOVED. Hardcoding "dopamine and serotonin" was wrong the first time
    # it ran on refreshed data -- the pair that moved was serotonin and GABA. The test is
    # sound either way (a voided class changed rank, and the surviving order is identical),
    # but the sentence has to report the run it is printed on.
    sprintf(paste("Restricting BANC to the central brain moves only %s, whose rank the",
                  "over-calling caveat already voids; the remaining classes keep their order,",
                  "so the ranking this panel relies on is not geography (see sidecar)."),
            paste(intersect(VOIDED_NT, ord_all[ord_all != ord_cb]), collapse = " and "))
  else
    paste("NB restricting to the central brain CHANGES the ordering beyond the voided",
          "dopamine/serotonin pair (see sidecar), so geography is not excluded as a driver.")

  sub <- paste(
    sprintf("BANC neurons, per neuron, log10, restricted to the %s cell types (of %s present in both connectomes) whose",
            format(s$n_types_agree, big.mark = ","), format(s$n_types_mapped, big.mark = ",")),
    sprintf("predicted transmitter AGREES between BANC and FAFB -- %.0f%% of mapped types, keeping %s of %s scored BANC neurons (%s of them in the six classes both connectomes predict; the rest carry rarer or unresolved transmitter calls).",
            100 * s$frac_agree, format(s$n_neurons_kept, big.mark = ","), format(s$n_neurons_all, big.mark = ","),
            format(sum(d$top_nt %in% canonical_nt), big.mark = ",")),
    "The two predictions are made independently, from synapse morphology in different animals, so agreement is a",
    "cross-dataset reproducibility filter on the x axis itself, not a convenience. Types joined on `fafb_cell_type`.",
    "TWO GROUPS PER TRANSMITTER: gray is the PREDICTED class (the concordance filter above), green is the",
    "KNOWN class -- cell types with published transmitter evidence (gt_data.csv, adult D. melanogaster only),",
    "joined on `fafb_cell_type` for brain types and on `cell_type` for nerve-cord types, whose ground truth has",
    "no FAFB counterpart. The two groups are NOT independent: a type can be both predicted and known to be",
    "cholinergic, so the pair shows agreement rather than two samples.",
    "TYRAMINE AND HISTAMINE are predicted by BANC but not by FAFB, so their predicted group is BANC's own call",
    "and has NOT passed the BANC-FAFB concordance filter that the other classes' predicted groups have.",
    "ORDER_SENTENCE Box = median and IQR; dotted lines are the",
    "50th, 95th and 99th percentiles of each facet's predicted neurons; the dashed line is the NP-DCV threshold.",
    "TWO FACETS, the same neurons, in DIFFERENT UNITS (each strip names its own): top, soma NP-DCV density, NP-DCV",
    "volume / soma volume, a dimensionless volume fraction; bottom, cell DCV density with the soma excluded --",
    "whole-cell detections outside the 5 um soma zone per cubic micrometer of neuron volume outside the segmented",
    "soma. The cell facet has no threshold line: the cell-DCV threshold is fitted on axonal density, a different",
    "measurement. The two soma terms are not the same object, so the lower ratio inflates where little volume lies",
    "outside the soma; the sidecar re-ranks it per um of cable and on neurons with >= half their volume outside.",
    "The predicted DA and 5-HT classes are over-called ~28x and ~65x against the aminergic census, so neither",
    "is a population claim.",
    # ASB/Meet review, 2026-08-30: the serotonin signal carries a double caveat, stated where
    # the class is drawn -- monoamines are themselves DCV cargo, and the predictor over-calls
    # the class, so a high serotonergic score is not clean evidence of peptidergic identity.
    "Serotonergic somata may also score DCV-rich partly because monoamines are themselves packaged in",
    "dense-core vesicles, and EM transmitter prediction is known to over-call serotonergic neurons",
    "(Eckstein et al. 2024).", region_sentence)

  # --- PREDICTED beside KNOWN (ASB, 2026-08-30) -------------------------------------------------
  # Two groups per transmitter. The x order is the median of the PREDICTED group, because that is
  # the group every drawn class has -- ordering on the known group would be undefined for classes
  # the ground truth happens not to cover, and ordering on the pooled values would let a large
  # known group drag a class past one it does not outrank on either measure.
  kn <- .nt_known_banc()
  pred <- dplyr::bind_rows(d %>% dplyr::filter(top_nt %in% canonical_nt),
                           s$banc_only) %>%
    dplyr::transmute(id = as.character(banc_root_id), nt = as.character(top_nt),
                     y = banc_soma_dcv_density, grp = "predicted")
  known <- if (is.null(kn)) pred[0, ] else
    kn %>% dplyr::transmute(id = as.character(banc_root_id), nt = as.character(nt),
                            y = banc_soma_dcv_density, grp = "known")
  # A KNOWN GROUP TOO SMALL TO DRAW IS DROPPED AND NAMED, never drawn as a shape over four points.
  small <- known %>% dplyr::count(nt) %>% dplyr::filter(n < GT_MIN_NEURONS)
  if (nrow(small)) {
    warning("known-transmitter groups below ", GT_MIN_NEURONS, " neurons are NOT drawn: ",
            paste(sprintf("%s (n=%d)", small$nt, small$n), collapse = ", "), call. = FALSE)
    known <- known %>% dplyr::filter(!nt %in% small$nt)
  }
  dd <- dplyr::bind_rows(pred, known) %>% dplyr::filter(is.finite(y), y > 0)
  # order: predicted classes by their predicted median, then the known-only classes by theirs,
  # appended rather than interleaved so a reader can see which half of the axis has both groups
  # ORDER FROM `dd`, THE DRAWN DATA, NOT FROM `pred`/`known` (2026-09-21). `dd` is the pair
  # filtered to `is.finite(y), y > 0` -- the log2 axis needs it -- so a median taken before
  # that filter is a median of a DIFFERENT set from the one the boxes show, and the axis could
  # in principle be ordered by numbers the panel does not draw. ASB asked for this panel to be
  # "ordered by the medians of the 'predicted' categories"; taking those medians off the drawn
  # rows is what makes the ordering checkable against the boxes a reader can see.
  .med_by <- function(g) dd %>% dplyr::filter(grp == g) %>% dplyr::group_by(nt) %>%
    dplyr::summarise(m = stats::median(y), .groups = "drop") %>% dplyr::arrange(m)
  ord_pred <- .med_by("predicted") %>% dplyr::pull(nt)
  only_known <- setdiff(unique(known$nt), ord_pred)
  ord_only <- .med_by("known") %>% dplyr::filter(nt %in% only_known) %>% dplyr::pull(nt)
  dd$nt <- factor(dd$nt, levels = c(ord_pred, ord_only))
  dd$grp <- factor(dd$grp, levels = c("predicted", "known"))
  # THE ORDER SENTENCE IS WRITTEN FROM THE DRAWN LEVELS (review 2026-11-04: it said "all six" and
  # "the known-only classes follow" while eight classes were drawn and none was known-only).
  no_known <- setdiff(ord_pred, unique(as.character(known$nt)))
  order_sentence <- paste0(
    sprintf("Classes are ordered by the median of the PREDICTED soma group, which all %d drawn classes have",
            length(ord_pred) + length(ord_only)),
    if (length(no_known)) sprintf(" (%s has no known group)", paste(no_known, collapse = ", ")) else "",
    if (length(ord_only)) sprintf("; the known-only classes (%s) follow.", paste(ord_only, collapse = ", ")) else ".")
  sub <- sub("ORDER_SENTENCE", order_sentence, sub, fixed = TRUE)
  # THE SECOND FACET: the same neurons, the same groups, the same x order (the SOMA predicted
  # medians, so a class sits in one column in both facets), on cell DCV density with the soma out.
  # EACH STRIP CARRIES ITS FACET'S UNIT (review 2026-11-04): the facets read 0.0001-0.1 and 1-1k and
  # are different quantities, so a shared "DCV density" title alone let them pass as one scale.
  # FULL TITLES ON TOP (aesthetic review 2026-11-04): the rotated left strips could hold only
  # 'soma vol. fraction' / 'cell − soma per µm³' under a shared 'DCV density'; across the top each strip
  # names its quantity and unit in words, and the shared y title goes.
  # AND EACH AXIS TITLED (aesthetic review 2026-11-04: with no y title, neither axis had one). The full
  # names did not fit as rotated per-facet titles (a ~0.9 in facet clipped 'soma DCV density'), so the
  # QUANTITY is printed bold above each facet and the UNIT is that facet's y title, as a left strip.
  # The data keep the one-line names (they key the group_n.csv sidecar).
  FACET_SOMA <- "soma DCV density (volume fraction)"
  FACET_CELL <- "cell DCV density, soma excluded (DCVs per µm³)"
  .facet_unit <- c("volume\nfraction", "DCVs\nper µm³")
  names(.facet_unit) <- c(FACET_SOMA, FACET_CELL)
  # ONE WORDING PER QUANTITY (style spec 2026-11-09): the bold heading above each facet carries the quantity AND its
  # unit, horizontally, where the page width has room for it; the left unit strips ("volume fraction") are blanked.
  # Upright mu (\u03bc; Helvetica slants the micro sign).
  .facet_head <- data.frame(metric = c(FACET_SOMA, FACET_CELL),
                            head = c(sub("\n", " ", AXIS_SOMA_NP_DCV, fixed = TRUE),
                                     "cell DCV density, soma excluded (DCVs per \u03bcm\u00b3)"))
  cn <- .cell_nonsoma_density_banc()
  dd$metric <- FACET_SOMA
  if (!is.null(cn)) {
    dc <- dd %>% dplyr::select(-y) %>% dplyr::inner_join(cn, by = "id") %>%
      dplyr::rename(y = cell_nonsoma) %>% dplyr::filter(is.finite(y), y > 0) %>%
      dplyr::mutate(metric = FACET_CELL)
    dd <- dplyr::bind_rows(dd, dc)
  }
  dd$metric <- factor(dd$metric, levels = c(FACET_SOMA, FACET_CELL))
  # AXIS LABELS ARE THE TRANSMITTER NAME AND NOTHING ELSE. The first build put the two group
  # counts under each name; rotated 90 degrees they took two thirds of the panel's height and the
  # violins were squeezed into a strip. The counts belong in the sidecar, which already carries
  # them per class. Underscores become spaces (aesthetic review, criterion 13).
  nlab <- dd %>% dplyr::distinct(nt) %>%
    dplyr::mutate(l = sub("^gaba$", "GABA", gsub("_", " ", as.character(nt))))   # 'GABA' (review S5 e)
  # 50th / 95th / 99th only (review should-fix S5 e: five dotted lines plus the threshold crowded the violins)
  # PER FACET: each facet's lines are percentiles of ITS OWN metric over the drawn concordant neurons
  # (the two measurements are on different scales, so one set of lines cannot serve both).
  pts.df <- dd %>% dplyr::filter(grp == "predicted") %>% dplyr::group_by(metric) %>%
    dplyr::group_modify(~ dcv_percentiles(.x$y)) %>% dplyr::ungroup() %>%
    dplyr::filter(dcv_bracket %in% c("50th", "95th", "99th"))
  .th <- tryCatch(readRDS("data/peptidergic_threshold.rds")$banc_threshold,
                  error = function(e) { warning("panels_dcv_vs_neurotransmitter.R: ", conditionMessage(e), " -- using NA_real_", call. = FALSE); NA_real_ })
  if (!is.finite(.th))
    warning("dcv_vs_neurotransmitter: no BANC threshold in the RDS -- the DCV-rich line is ",
            "OMITTED rather than drawn at a guess.", call. = FALSE)
  p <- ggplot2::ggplot(dd, ggplot2::aes(x = nt, y = y, fill = grp)) +
    ggplot2::geom_hline(data = pts.df, ggplot2::aes(yintercept = x), linetype = 3,
                        colour = unname(paper.cols[["reference_grey"]]), linewidth = 0.5) +
    # house threshold (2026-10-16), SOMA FACET ONLY: the BANC cell-DCV threshold is fitted on AXONAL
    # density, a different metric from the cell-minus-soma one drawn below it, so no line is drawn there.
    { if (is.finite(.th))
        ggplot2::geom_hline(data = data.frame(metric = factor(FACET_SOMA, levels = levels(dd$metric)),
                                              yy = .th),
                            ggplot2::aes(yintercept = yy), linetype = "dashed",
                            colour = house_col("accent"), linewidth = 0.5)
      else NULL } +
    ggplot2::geom_violin(alpha = 0.6, scale = "width", colour = NA,
                         position = ggplot2::position_dodge(width = 0.8)) +
    # `group` IS SET EXPLICITLY, and it has to be. Passing fill = "white" as a constant removes the
    # fill AESTHETIC, and with it the only variable telling geom_boxplot there are two groups per
    # x -- so it collapsed both into a single box drawn between the violins (ASB spotted it:
    # "each member of the group should have its own box plot"). The violins were unaffected
    # because they still map fill. interaction() restores the grouping without re-mapping fill.
    ggplot2::geom_boxplot(ggplot2::aes(group = interaction(nt, grp)),
                          width = 0.12, fill = "white", alpha = 0.5, outlier.shape = NA,
                          position = ggplot2::position_dodge(width = 0.8)) +
    # plain decimals (house axis vocabulary, 2026-10-16), not 2^x
    # DECADE ticks (review should-fix S5 e: the log2 axis printed 0.062 / 0.0078 / 0.00098)
    ggplot2::scale_y_log10(labels = .hx_log_labels) +
    .hx_logticks("l") +
    ggplot2::scale_x_discrete(labels = stats::setNames(nlab$l, nlab$nt)) +
    # the evidence-class keys `nt_predicted` / `nt_known` (colour restore, ASB 2026-10-16)
    ggplot2::scale_fill_manual(values = c(predicted = unname(paper.cols[["nt_predicted"]]),
                                          known = unname(paper.cols[["nt_known"]])), name = NULL,
                               guide = guide_house_keys(nrow = 1)) +
                       # 2.85 mm is 5.1 pt, above the 5 pt floor (check_type_size). These are point labels with hjust, so growing them
              # pushes text further right rather than into the data.
    # the quantity, bold, just above its facet (clip is off): the strip-like heading the facet had before
    house_text(data = transform(.facet_head, metric = factor(metric, levels = levels(dd$metric))),
               ggplot2::aes(label = head), x = -Inf, y = Inf, hjust = 0, vjust = -0.5,
               pt = HOUSE_PT$title, fontface = "bold", inherit.aes = FALSE) +
    house_text(data = pts.df, ggplot2::aes(y = x, label = dcv_bracket), x = Inf,
               hjust = -0.1, colour = "grey35", inherit.aes = FALSE, check_overlap = TRUE) +
    # x TITLE BLANKED, not shortened. Eight transmitter names run vertically under this axis,
    # so a title reading "transmitter" repeats them and costs ~0.2 in of height on a panel
    # whose row-mate on S4 sets the row (aesthetic review criterion 15, ASB 2026-09-21).
    # `labs(x = NULL)` does not remove an axis title in this ggplot -- blank the leaf element,
    # which is done in the theme() call below.
    # SHORT y title (2026-10-07): at h_main 2.5 "soma DCV density" clipped to "soma DCV densit",
    # and wrap_axis_titles() re-flows a hand newline away. "DCV density" fits the run; the
    # legend says it is the soma model.
    # TWO FACETS, stacked (ASB 2026-11-03), free y: soma density is a voxel fraction and the cell
    # one is detections per um^3, so the strips on the left name each axis and the shared title is the quantity.
    # SOMA FACET LOWER LIMIT KEPT AT THE DATA (review 2026-11-04 asked ~5e-4): the violins' thin lower tails
    # reach ~1.5e-4, so a 5e-4 floor would cut drawn neurons off the plot -- rejected, not a presentation change.
    ggplot2::facet_grid(metric ~ ., scales = "free_y", switch = "y",
                        labeller = ggplot2::as_labeller(.facet_unit)) +
    ggplot2::labs(x = NULL, y = NULL,   # ONE line (O2 2026-11-01): AXIS_SOMA_DCV, and a 19-character bracket after it, both ran off the top of this ~1 in tall axis; units in the legend
                  title = "Soma and cell DCV density by transmitter, predicted beside known",
                  subtitle = sub) +
    ggplot2::coord_cartesian(clip = "off") +
    # HORIZONTAL (design review 2026-10-07): eight categories fit across PAGE_W, and the vertical
    # labels cost 0.55 in -- as tall as the violins -- on a page at its cap.
    # KEY INSIDE the soma facet, above histamine (2026-11-04): that column tops out near 0.015, so the
    # band above it is empty, and the bottom key's line is height the page does not have.
    # KEY ON THE HEADING LINE, top right above the soma facet (style review 2026-11-09: inside, it sat over the 0.1 band)
    theme_house(legend = "inside") + house_legend("inside", pos = c(1, 1)) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, vjust = 1, hjust = 0.5,
                                                       lineheight = 0.9),
                   axis.title.x = ggplot2::element_blank(), axis.title.y = ggplot2::element_blank(),
                   # the left strips ARE the y titles: axis-title size and weight (plain), outside the tick labels
                   strip.placement = "outside",
                   strip.text.y.left = ggplot2::element_blank(),
                   legend.justification.inside = c(1, 0),
                   panel.spacing.y = grid::unit(14, "pt"),   # room for the lower facet's heading
                   plot.margin = ggplot2::margin(14, 40, 5.5, 5.5, unit = "pt"))
  save_panel(p, "soma_dcv_vs_neurotransmitter_concordant_banc",
             w = w, h = h_main + label_block_height(plot_label_text(p), w),
             fig = FIG, h_main = h_main)

  # the counts the axis used to carry, written where the legend can quote them
  readr::write_csv(dd %>% dplyr::count(metric, nt, grp, name = "neurons") %>%
                     tidyr::pivot_wider(names_from = grp, values_from = neurons, values_fill = 0),
                   file.path("figures", FIG, "links",
                             "soma_dcv_vs_neurotransmitter_concordant_banc_group_n.csv"))
  tab <- d[d$top_nt %in% canonical_nt, ] %>% dplyr::group_by(top_nt) %>%
    dplyr::summarise(n_neurons = dplyr::n(),
                     median_density = signif(median(banc_soma_dcv_density), 3), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(median_density))
  # THE KNOWN GROUPS' ORDERING, recorded because the legend says THEY are what carries the
  # claim: "READ THE PREDICTED AMINERGIC GROUPS AS DIAGNOSTIC, NOT AS POPULATIONS ... The
  # KNOWN groups carry the transmitter claim; the predicted ones show only how the
  # predictor's classes are placed." Until now this sidecar held only the PREDICTED medians,
  # so the one ordering a writer is permitted to quote was the one ordering nowhere on file,
  # while the forbidden one sat at the bottom of the page under no heading. That is how a
  # caveated panel gets miscited -- not by ignoring the caveat, but by quoting the only table
  # there is.
  ktab <- dd %>% dplyr::filter(grp == "known", metric == FACET_SOMA) %>% dplyr::group_by(nt) %>%
    dplyr::summarise(n_neurons = dplyr::n(),
                     median_density = signif(stats::median(y), 3), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(median_density))
  if (!nrow(ktab))
    warning("concordant NT panel: the KNOWN groups are EMPTY, so the sidecar records only the ",
            "predicted ordering -- which the legend explicitly forbids quoting as a transmitter ",
            "claim. Check GT_NT_PATH.", call. = FALSE)
  # ROBUSTNESS OF THE LOWER FACET (review 2026-11-04). The drawn ratio mixes a 5 um soma ZONE
  # (numerator) with the segmented soma (denominator). Re-rank the class x group medians (1) per um
  # of cable, which has no soma-volume term, and (2) on the drawn ratio restricted to neurons with
  # >= half their volume outside the soma. Spearman over the class x group medians, and the
  # predicted-group class order under each, so a reader can see whether the order is the mismatch.
  rob_lines <- if (!is.null(cn)) {
    cc <- dd %>% dplyr::filter(metric == FACET_CELL)
    m0 <- cc %>% dplyr::group_by(nt, grp) %>% dplyr::summarise(vol = stats::median(y),
            cable = stats::median(cell_nonsoma_cable[is.finite(cell_nonsoma_cable)]),
            vol_half = stats::median(y[frac_out >= 0.5]), n_half = sum(frac_out >= 0.5),
            max_vol = max(y), max_vol_half = suppressWarnings(max(y[frac_out >= 0.5])),
            .groups = "drop")
    rc <- stats::cor.test(m0$vol, m0$cable, method = "spearman", exact = FALSE)
    rh <- stats::cor.test(m0$vol, m0$vol_half, method = "spearman", exact = FALSE)
    po <- function(col) m0 %>% dplyr::filter(grp == "predicted") %>% dplyr::arrange(.data[[col]]) %>%
      dplyr::pull(nt) %>% as.character() %>% paste(collapse = " < ")
    c(paste("ROBUSTNESS OF THE LOWER FACET: the drawn ratio subtracts a 5 um soma ZONE from the",
            "numerator and the SEGMENTED soma from the denominator. Medians per class x group under",
            "(vol) the drawn ratio, (cable) the same detections per um of cable, (vol_half) the drawn",
            "ratio on neurons with >= 50% of their volume outside the soma:"),
      utils::capture.output(print(as.data.frame(m0 %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))))),
      sprintf("Spearman, class x group medians, vol vs cable: rho = %.2f (P = %.2g, n = %d)",
              rc$estimate, rc$p.value, nrow(m0)),
      sprintf("Spearman, class x group medians, vol vs vol_half: rho = %.2f (P = %.2g, n = %d)",
              rh$estimate, rh$p.value, nrow(m0)),
      sprintf("predicted order, vol:      %s", po("vol")),
      sprintf("predicted order, cable:    %s", po("cable")),
      sprintf("predicted order, vol_half: %s", po("vol_half")))
  } else "ROBUSTNESS OF THE LOWER FACET: not computed (no cell-DCV table)."
  writeLines(c(
    "BANC soma NP-DCV density by predicted transmitter, restricted to cross-dataset CONCORDANT cell types.",
    sprintf("cell types in both connectomes: %d", s$n_types_mapped),
    sprintf("cell types whose transmitter call agrees: %d (%.1f%%)", s$n_types_agree, 100 * s$frac_agree),
    sprintf("BANC neurons kept: %d of %d scored", s$n_neurons_kept, s$n_neurons_all),
    "Join key is fafb_cell_type (100% agreement with per-neuron ground truth); BANC cell_type would be 91.3% and collides on optic-lobe names.",
    "Transmitter per type is the majority call among its neurons, computed separately in each dataset.",
    sprintf("REGION CONTROL: full ordering (low->high) %s; central-brain-only (%s neurons) %s; %s.",
            paste(ord_all, collapse = " < "), format(nrow(d_cb), big.mark = ","),
            paste(ord_cb, collapse = " < "),
            if (region_holds && !swapped_only_voided)
              "IDENTICAL -- not an optic-lobe geography effect"
            else if (swapped_only_voided)
              sprintf(paste("differs only where a VOIDED class (%s) changes rank; dropping the",
                            "over-called dopamine and serotonin leaves the two orderings",
                            "identical, so the ranking this panel relies on is not geography"),
                      paste(intersect(VOIDED_NT, ord_all[ord_all != ord_cb]), collapse = ", "))
            else "DIFFERENT beyond the voided pair -- geography not excluded"),
    "",
    paste("KNOWN (ground-truth) groups -- THIS is the ordering that carries the transmitter",
          "claim. Quote these medians, not the predicted ones below."),
    if (nrow(ktab)) utils::capture.output(print(as.data.frame(ktab)))
    else "  (none -- ground truth absent; see the warning this run emitted)",
    "",
    paste("PREDICTED groups -- DIAGNOSTIC ONLY. The aminergic classes are over-called against",
          "the published central-brain census (dopamine ~28x at 5.8% precision, serotonin",
          "~65x, octopamine ~2x at 15% precision), so a median here describes a mostly",
          "mis-assigned set and the ranks among them are not evidence about those",
          "transmitters. Cross-connectome agreement does not remove this: both predictors",
          "are built the same way and share the bias."),
    utils::capture.output(print(as.data.frame(tab))),
    "",
    paste("CELL DCV DENSITY, SOMA EXCLUDED (lower facet): (whole-cell detections - soma-zone detections) /",
          "(neuron volume - soma volume), detections per um^3; medians by class and group:"),
    utils::capture.output(print(as.data.frame(
      dd %>% dplyr::filter(metric == FACET_CELL) %>% dplyr::group_by(nt, grp) %>%
        dplyr::summarise(n_neurons = dplyr::n(), median_density = signif(stats::median(y), 3),
                         .groups = "drop")))),
    "",
    rob_lines),
    file.path("figures", FIG, "links", "soma_dcv_vs_neurotransmitter_concordant_banc_stats.txt"))
  message(sprintf("concordant NT panel: %d/%d types agree (%.0f%%), %d neurons kept",
                  s$n_types_agree, s$n_types_mapped, 100 * s$frac_agree, s$n_neurons_kept))
  invisible(s)
}
