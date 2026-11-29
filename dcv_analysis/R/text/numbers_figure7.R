# --- Figure 7 and Figure S22 numbers: the neuromodulation thought experiment -------------------
# Sourced by R/text/numbers.R (local = TRUE; appends rows to `df`). Only values the text and legends
# cite (writing/gdoc_neuromodulation_section.md). Each is read from the table the panel draws or the
# panel's own data function; a missing table skips its rows with a warning, nothing defaults.

.f6r <- function(f) {
  if (!file.exists(f)) { warning("numbers_figure7.R: ", f, " ABSENT -- its rows SKIPPED.", call. = FALSE); return(NULL) }
  x <- utils::read.csv(f, stringsAsFactors = FALSE)
  # python writes True/False; normalise every column made only of those to logical
  for (k in names(x)) if (is.character(x[[k]]) && all(x[[k]] %in% c("True", "False", "TRUE", "FALSE", NA)))
    x[[k]] <- toupper(x[[k]]) == "TRUE"
  x
}

# ---- convention: Figure 7 lead, S22 -------------------------------------------------------------
.cv <- .f6r("settings/influence_convention.csv")
if (!is.null(.cv)) {
  .cvv <- function(k) .cv$value[.cv$key == k]
  df <- df |>
    add_row("influence_model_spectral_radius", formatC(as.numeric(.cvv("pin")), format = "f", digits = 3), "auto",
            "Spectral radius to which the unsigned connectome influence operator is scaled in the influence model, set equal to the spectral radius of the signed operator.") |>
    add_row("influence_model_gain_fold", formatC(as.numeric(.cvv("gain_top")), format = "f", digits = 2), "auto",
            "Fold change in gain applied to the postsynaptic partners of a modulator cell type in the influence-model perturbation.") |>
    add_row("influence_model_tau_fold_word", c("twofold", "threefold", "fourfold", "fivefold")[match(as.numeric(.cvv("tau_top")), 2:5)], "auto",
            "Fold change in time constant applied to the postsynaptic partners of a modulator cell type in the influence-model perturbation, written as a word. Results.") |>
    add_row("influence_model_al_modulators", as.integer(.cvv("al_modulators_main")), "auto",
            "Number of antennal lobe modulator cell types perturbed one at a time in the influence model.")
}

# ---- (d) the two examples ------------------------------------------------------------------------
.ex <- .f6r("data/derived/fig6_al_example_gain_unsigned_sil.csv")
if (!is.null(.ex)) df <- df |>
  add_row("influence_model_al_channels", length(unique(.ex$channel)), "auto", "Number of sensory channels whose influence ranks are recomputed at each antennal lobe readout in the influence model.")

# ---- (h) the FAFB screen; S22 d-e ------------------------------------------------------------------
.sc <- .f6r("data/derived/fig6_screen_final_unsigned_sil.csv")
.rj <- .f6r("data/derived/fig6_screen_rejections_unsigned_sil.csv")
if (!is.null(.sc) && !is.null(.rj)) {
  .nok <- sum(.sc$status == "ok")
  .sfl <- .f6r("data/derived/dcv_appearance/fafb_celltype_rich_current.csv")
  stopifnot(!is.null(.sfl))
  # the screen is drawn from the current list: a screened type that is no longer DCV-rich means a stale table
  .stf <- setdiff(.sc$cell_type, .sfl$cell_type[.sfl$rich == 1])
  if (length(.stf)) warning("numbers_figure7.R: ", length(.stf), " screened FAFB types are no longer DCV-rich (e.g. ",
                            paste(utils::head(.stf, 3), collapse = ", "), ") -- re-run the FAFB screen chain (FIGURE7_PRODUCERS steps 12-13).", call. = FALSE)
  df <- df |>
    add_row("influence_model_unstable_measured", nrow(.rj), "auto", "Number of DCV-rich FAFB cell types in the influence-model screen for which stability of the network at 1.8-fold partner gain had to be confirmed by measuring the spectral radius directly.") |>
    add_row("influence_model_unstable_bounded", .nok - nrow(.rj), "auto", "Number of DCV-rich FAFB cell types in the influence-model screen whose perturbed network is shown stable at 1.8-fold partner gain by a sub-network bound, without direct measurement.")
  # The S22e legend says no type is unstable at the figure's own gain: a guard, not a quoted number.
  if (sum(.rj$rejected_gain_top) > 0)
    warning("numbers_figure7.R: ", sum(.rj$rejected_gain_top), " type(s) are UNSTABLE at gain_top -- ",
            "the S26d legend's 'no type reaches it at 1.34-fold' is now false.", call. = FALSE)
}

# ---- (h) the BANC screen (ASB 2026-10-21: Figure 7h moves to BANC; python/influence/fig7_screen_banc_sil.py) --------
.sb <- .f6r("data/derived/fig6_screen_final_unsigned_sil_banc.csv")
.sbl <- .f6r("data/derived/dcv_appearance/banc_celltype_rich_current.csv")
if (!is.null(.sb) && !is.null(.sbl)) {
  stopifnot(length(unique(.sb$n_channels)) == 1, length(unique(.sb$n_readout)) == 1)
  .sbr <- sum(.sbl$rich == 1)
  # the screen is drawn from the current list: a screened type that is no longer DCV-rich means a stale table
  .stale <- setdiff(.sb$cell_type, .sbl$cell_type[.sbl$rich == 1])
  if (length(.stale)) warning("numbers_figure7.R: ", length(.stale), " screened BANC types are no longer DCV-rich (e.g. ",
                              paste(utils::head(.stale, 3), collapse = ", "), ") -- re-run python/influence/fig7_screen_banc_sil.py (SCREEN_REFRESH=1).", call. = FALSE)
  df <- df |>
    add_row("influence_model_screen_types", sum(.sb$status != "efferent excluded"), "auto", "Number of DCV-rich BANC cell types perturbed one at a time in the influence-model screen, excluding cell types whose neurons are all efferent.") |>
    add_row("influence_model_screen_efferent_types", sum(.sb$status == "efferent excluded"), "auto", "Number of DCV-rich BANC cell types left out of the sensory-influence screen because all their neurons are efferent, so their axons and postsynaptic partners lie largely outside the dataset. Methods.") |>
    add_row("influence_model_screen_rich_types", format(.sbr, big.mark = ","), "auto", "Number of DCV-rich BANC cell types available to the sensory-influence screen, with connectivity types pooled into their parent cell type.") |>
    add_row("influence_model_screen_channels", unique(.sb$n_channels), "auto", "Number of sensory body-part channels (groups of BANC sensory neurons by body part) used as inputs in the BANC sensory-influence screen.") |>
    add_row("influence_model_screen_ok_types", format(sum(.sb$status == "ok"), big.mark = ","), "auto",
            "Number of DCV-rich BANC cell types solved in the sensory-influence screen, that is, non-efferent types present in the connectivity graph with at least one partner connected by 3 or more synapses and a stable solution.")
  # PARTNER COUNT vs EFFECT, on the panel's OWN axis. Figure 7h draws realloc = sum_abs_pp / 2
  # (the % of sensory drive moved), floored at 1e-4 as the panel does. The panel sidecar's "R2 0.45" is on rel_change,
  # an axis the panel no longer draws; older runs gave 0.29 / 0.71 / 0.69. Quote THIS row.
  .ok7 <- .sb[.sb$status == "ok", ]
  stopifnot(length(unique(.ok7$gain_used)) == 1, nrow(.ok7) > 100)
  .r2_7 <- summary(stats::lm(log10(pmax(.ok7$sum_abs_pp / 2, 1e-4)) ~ log10(pmax(.ok7$n_part, 1))))$r.squared
  df <- df |>
    add_row("reallocation_screen_partner_r2_pct", sprintf("%.0f%%", 100 * .r2_7), "auto",
            "Percentage of the variance in log effect size (percent of sensory drive reallocated when a DCV-rich cell type's partners are manipulated) explained by log partner count, across the stably solved DCV-rich BANC cell types. Results.")
}

# ---- (i, j) BANC clusters ----------------------------------------------------------------------------
.fl <- .f6r("data/derived/fig6_cluster_sensory_effector_flow_unsigned_sil.csv")
if (!is.null(.fl)) df <- df |>
  add_row("influence_model_manipulated_clusters", length(unique(.fl$cluster[.fl$status == "ok"])), "auto",
          "Number of DCV-rich BANC connectivity clusters whose partners were manipulated in the influence model, with efferent member neurons excluded as sources.")


# ---- S22(h): effects off the shortest sensory-to-readout path (2026-10-18) -------------------------
# The Results cite the strongest-path OFF-PATH share among the top 10% of gain effects, for the AL modulators and the
# BANC clusters (python/influence/fig7_offpath.py; the FAFB screen is not quoted because its readout is the whole central brain).
.op <- .f6r("data/derived/fig6_offpath_summary.csv")
if (!is.null(.op)) {
  .opv <- function(arm) .op$strong_OFF.PATH[.op$arm == arm & .op$knob == "gain" & .op$group == "large (top 10%)"]
  df <- df |>
    add_row("influence_model_offpath_banc_strong", paste0(round(100 * .opv("BANC clusters")), "%"), "auto",
            "Percentage of the top 10% largest changes in sensory channel share, after manipulating the partners of DCV-rich BANC connectivity clusters, in which neither the cluster nor a manipulated partner lies on the strongest sensory-to-readout path. Results.")
}
