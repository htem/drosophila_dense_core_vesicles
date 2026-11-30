# --- Figure 3 follow-ups from ASB's review of Wei-Chung Lee's mockup (2026-11-02) -----------------------------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row), after numbers_al_neuromodulation.R.
# Report: data/derived/figure3_followups_2026-11-02.md. A missing input SKIPS its rows with a warning.
#   f3v_*  PN receptor-synapse enrichment by odour class, per glomerulus (R/analysis/al_pn_valence.R)
#   f3c_*  antennal lobe classes: median whole-cell DCV percentile and DCV-rich cell types (R/analysis/al_class_dcv_percentile.R)
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  fp <- function(v) formatC(v, format = "g", digits = 2)
  big <- function(v) format(v, big.mark = ",", trim = TRUE)

  # ---- f3v: is the enrichment selective for food odours? ----
  ft <- "data/derived/al/al_pn_valence_tests.csv"; fg <- "data/derived/al/al_pn_valence_glomerulus.csv"
  if (!all(file.exists(c(ft, fg)))) warning("numbers_presyn_followups: ", ft, " or ", fg, " ABSENT -- f3v rows SKIPPED") else {
    tt <- utils::read.csv(ft, stringsAsFactors = FALSE); gg <- utils::read.csv(fg, stringsAsFactors = FALSE)
    src <- "Glomerulus odour scenes from hemibrainr::odour_scenes (Bates et al. 2020, after Mansourian & Stensmyr 2015); food = fruity, decaying fruit, yeasty or alcoholic fermentation. A glomerulus is enriched if any of its tested uniglomerular PNs has BH q < 0.05 (laptop table data/derived/al/al_pn_rn_dcv_synapse.csv, the one figure 3j and S14e draw)."
    a <- tt[tt$dataset == "FAFB" & tt$rule == "food_any", ]; stopifnot(nrow(a) == 1)
    s <- tt[tt$dataset == "FAFB" & tt$rule == "food_all", ]
    v <- tt[tt$dataset == "FAFB" & tt$rule == "appetitive_any", ]
    ph <- gg[gg$dataset == "FAFB" & gg$primary_class %in% "pheromone", ]
    b <- gg[gg$dataset == "BANC", ]
  }

  # ---- f3c: antennal lobe classes, DCV percentile and DCV-rich types ----
  fc <- "data/derived/al/al_class_dcv_percentile.csv"
  if (!file.exists(fc)) warning("numbers_presyn_followups: ", fc, " ABSENT -- f3c rows SKIPPED") else {
    cc <- utils::read.csv(fc, stringsAsFactors = FALSE)
    nm <- c(RN = "receptor neurons (olfactory, hygro-, thermosensory)", uPN = "uniglomerular projection neurons",
            mPN = "multiglomerular projection neurons", LN = "local neurons", CN = "centrifugal neurons")
    for (i in seq_len(nrow(cc))) {
      r <- cc[i, ]; ds <- tolower(r$dataset); k <- tolower(r$class)
      put(sprintf("f3c_pct_%s_%s", k, ds), sprintf("%.0f", r$median_pct), sprintf(
        "Median percentile of whole-cell DCV density (detections per um of cable, the S14a measure, cell_dcv_al_density_by_class_combined) of %s %s, against all %s %s neurons with a cable length (%s neurons). Whole cell, not soma: receptor neurons have no soma in the volume. Results (antennal lobe) /.",
        r$dataset, nm[[r$class]], big(r$n_ref_neurons), r$dataset, big(r$n_neurons)))
      put(sprintf("f3c_rich_types_%s_%s", k, ds), r$n_types_rich, sprintf(
        "%s %s CELL types (connectivity types pooled) that are DCV-rich by the paper's soma rule (type median > data/thresholds/peptidergic_threshold.rds %s cut, soma densities of the 10-27 pin bank), of f3c_types_%s_%s.%s",
        r$dataset, nm[[r$class]], if (ds == "banc") "banc_threshold (reference)" else "threshold (kappa-matched)", k, ds,
        if (r$n_types_scored < r$n_types) sprintf(" Only %d of the %d types have a soma score.", r$n_types_scored, r$n_types) else ""))
      put(sprintf("f3c_types_%s_%s", k, ds), r$n_types, sprintf("%s %s cell types (connectivity types pooled).", r$dataset, nm[[r$class]]))
    }
  }

  # f3f_cohort_* and f3x_* moved to R/text/numbers_dcv_packets.R on 2026-11-08 (packets)
})
