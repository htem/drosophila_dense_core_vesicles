# --- Figure 7 and Figure S22 numbers: the neuromodulation thought experiment -------------------
# Sourced by R/text/numbers.R (local = TRUE; appends rows to `df`). Only values the text and legends
# cite (writing/gdoc_neuromodulation_section.md). Each is read from the table the panel draws or the
# panel's own data function; a missing table skips its rows with a warning, nothing defaults.

.f6r <- function(f) {
  if (!file.exists(f)) { warning("numbers_neuromodulation.R: ", f, " ABSENT -- its rows SKIPPED.", call. = FALSE); return(NULL) }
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

# ---- size of the FAFB olfactory subnetwork the antennal-lobe model solves on (Methods) ----------------------
# Written by python/influence/al_neuromod_network_size.py with the sweeps' own build_al_network() call; the solve caches are not committed.
local({
  f <- "data/derived/influence/al_neuromod_network_size.json"
  if (!file.exists(f)) { warning("numbers_neuromodulation.R: ", f, " ABSENT -- al_network_neurons_fafb SKIPPED.", call. = FALSE); return(invisible()) }
  j <- jsonlite::fromJSON(f)
  df <<- add_row(df, "al_network_neurons_fafb", format(j$n_neurons, big.mark = ","), "auto",
                 sprintf("Number of neurons in the FAFB olfactory subnetwork of the influence model: neurons whose cell class is olfactory, Kenyon cell, lateral horn, antennal lobe, hygrosensory or thermosensory, plus the %d DCV-rich antennal-lobe centrifugal types outside those classes, keeping neurons with at least one connection of 3 or more synapses inside the set (%s connections). Methods.",
                         length(j$extra_types), format(j$n_edges, big.mark = ",")))
})

# ---- (d) the two examples ------------------------------------------------------------------------
.ex <- .f6r("data/derived/influence/al_neuromod_example_gain_unsigned_sil.csv")
if (!is.null(.ex)) df <- df |>
  add_row("influence_model_al_channels", length(unique(.ex$channel)), "auto", "Number of sensory channels whose influence ranks are recomputed at each antennal lobe readout in the influence model.")

# ---- (h) the FAFB screen; S22 d-e ------------------------------------------------------------------
.sc <- .f6r("data/derived/influence/neuromod_screen_final_unsigned_sil.csv")
.rj <- .f6r("data/derived/influence/neuromod_screen_rejections_unsigned_sil.csv")
if (!is.null(.sc) && !is.null(.rj)) {
  .nok <- sum(.sc$status == "ok")
  .sfl <- .f6r("data/derived/dcv_appearance/fafb_celltype_rich_current.csv")
  stopifnot(!is.null(.sfl))
  # the screen is drawn from the current list: a screened type that is no longer DCV-rich means a stale table
  .stf <- setdiff(.sc$cell_type, .sfl$cell_type[.sfl$rich == 1])
  if (length(.stf)) warning("numbers_neuromodulation.R: ", length(.stf), " screened FAFB types are no longer DCV-rich (e.g. ",
                            paste(utils::head(.stf, 3), collapse = ", "), ") -- re-run the FAFB screen chain (NEUROMODULATION_PRODUCERS steps 12-13).", call. = FALSE)
  df <- df |>
    add_row("influence_model_unstable_measured", nrow(.rj), "auto", "Number of DCV-rich FAFB cell types in the influence-model screen for which stability of the network at 1.8-fold partner gain had to be confirmed by measuring the spectral radius directly.") |>
    add_row("influence_model_unstable_bounded", .nok - nrow(.rj), "auto", "Number of DCV-rich FAFB cell types in the influence-model screen whose perturbed network is shown stable at 1.8-fold partner gain by a sub-network bound, without direct measurement.")
  # The S22e legend says no type is unstable at the figure's own gain: a guard, not a quoted number.
  if (sum(.rj$rejected_gain_top) > 0)
    warning("numbers_neuromodulation.R: ", sum(.rj$rejected_gain_top), " type(s) are UNSTABLE at gain_top -- ",
            "the S26d legend's 'no type reaches it at 1.34-fold' is now false.", call. = FALSE)
}

# ---- (h) the BANC screen (ASB 2026-10-21: Figure 7h moves to BANC; python/influence/neuromod_screen_banc_sil.py) --------
.sb <- .f6r("data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv")
.sbl <- .f6r("data/derived/dcv_appearance/banc_celltype_rich_current.csv")
if (!is.null(.sb) && !is.null(.sbl)) {
  stopifnot(length(unique(.sb$n_channels)) == 1, length(unique(.sb$n_readout)) == 1)
  .sbr <- sum(.sbl$rich == 1)
  # the screen is drawn from the current list: a screened type that is no longer DCV-rich means a stale table
  .stale <- setdiff(.sb$cell_type, .sbl$cell_type[.sbl$rich == 1])
  if (length(.stale)) warning("numbers_neuromodulation.R: ", length(.stale), " screened BANC types are no longer DCV-rich (e.g. ",
                              paste(utils::head(.stale, 3), collapse = ", "), ") -- re-run python/influence/neuromod_screen_banc_sil.py (SCREEN_REFRESH=1).", call. = FALSE)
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

# ---- (d) descending neurons among the labelled known-peptide types (ASB 2026-11-30) ---------------------
# Figure 7d (f7sd_distribution) labels the top seven types, m_NSC_DILP, and every known-neuropeptide (protein-level)
# type ranked within F6SD_KNOWN_RANK on drive reallocated. The label rule and the screen read are the panel's own
# (panels_neuromod_screen_distribution.R, sourced into a private env), so the count follows the panel when the screen is re-solved.
# Descending = the modal BANC super_class of the pooled cell type's neurons (connectivity-type suffix _[a-z] pooled),
# the rule python/influence/neuromod_screen_descending_check.py used. Replaces the parse of neuromod_screen_descending_check.txt (11-04),
# which no longer matched the panel.
local({
  fa <- "data/banc/banc_888_annotations_cache.feather"
  if (!file.exists(fa)) { warning("numbers_neuromodulation.R: ", fa, " ABSENT -- reallocation_screen_dn_labelled SKIPPED.", call. = FALSE); return(invisible()) }
  pe <- new.env(); sys.source("R/figures/panels_neuromod_screen_distribution.R", envir = pe)
  if (pe$f7sd_dataset() != "banc" || pe$f7sd_influence() != "unsigned")
    stop("numbers_neuromodulation.R: F6_SCREEN_DATASET / F6_INFLUENCE are not the main-figure defaults (banc, unsigned)")
  d <- pe$f7sd_read(); d <- d[d$status == "ok", ]
  d <- d[order(-(d$sum_abs_pp / 2)), ]; d$rank <- seq_len(nrow(d))
  kp <- utils::read.csv(pe$f7sd_known_table(), stringsAsFactors = FALSE)
  d$peptides <- kp$peptides[match(d$cell_type, kp$cell_type)]
  lab <- d[d$rank <= 7 | d$cell_type == "m_NSC_DILP" | (!is.na(d$peptides) & d$rank <= pe$F6SD_KNOWN_RANK), ]
  lab <- lab[!is.na(lab$peptides), ]
  a <- as.data.frame(arrow::read_feather(fa, col_select = c("root_id", "cell_type", "super_class")))
  a <- a[!is.na(a$root_id) & !duplicated(as.character(a$root_id)), ]
  a$ct <- sub("_[a-z]$", "", a$cell_type)
  a <- a[!is.na(a$ct) & !is.na(a$super_class), ]
  sc <- tapply(a$super_class, a$ct, function(x) names(sort(table(x), decreasing = TRUE))[1])
  lab$super_class <- unname(sc[lab$cell_type])
  if (anyNA(lab$super_class)) stop("numbers_neuromodulation.R: labelled types with no BANC super_class: ", paste(lab$cell_type[is.na(lab$super_class)], collapse = ", "))
  n_dn <- sum(lab$super_class == "descending")
  message("Figure 7d labelled known-peptide types: ", paste0(lab$cell_type, " [", lab$super_class, "]", collapse = "; "))
  df <<- df |>
    add_row("reallocation_screen_dn_labelled", sprintf("%d of %d", n_dn, nrow(lab)), "auto",
            sprintf("Descending neuron types (modal BANC super_class of the cell type's neurons) among the known-neuropeptide (protein-level) cell types labeled in Figure 7d (BANC sensory-influence screen; labeled = ranked %d or better on drive reallocated, plus the top seven), written 'N of M'. Results.", pe$F6SD_KNOWN_RANK)) |>
    add_row("reallocation_screen_labelled_types", nrow(lab), "auto",
            "Known-neuropeptide (protein-level) cell types labeled in Figure 7d (BANC sensory-influence screen). Results.") |>
    # the plain count alone, so a legend can link "[8] of the [11] labeled cell types" without the 'N of M' text repeating
    add_row("reallocation_screen_dn_labelled_n", n_dn, "auto",
            sprintf("Number of descending neuron types (modal BANC super_class of the cell type's neurons) among the known-neuropeptide (protein-level) cell types labeled on the BANC sensory-influence screen's distribution of drive reallocated (labeled: ranked %d or better on drive reallocated, or among the top seven types, or m_NSC_DILP); the plain count, read against reallocation_screen_labelled_types. Legend.", pe$F6SD_KNOWN_RANK))
})

# ---- (i, j) BANC clusters ----------------------------------------------------------------------------
.fl <- .f6r("data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv")
if (!is.null(.fl)) df <- df |>
  add_row("influence_model_manipulated_clusters", length(unique(.fl$cluster[.fl$status == "ok"])), "auto",
          "Number of DCV-rich BANC connectivity clusters whose partners were manipulated in the influence model, with efferent member neurons excluded as sources.")


# ---- S22(h): effects off the shortest sensory-to-readout path (2026-10-18) -------------------------
# The Results cite the strongest-path OFF-PATH share among the top 10% of gain effects, for the AL modulators and the
# BANC clusters (python/influence/neuromod_offpath.py; the FAFB screen is not quoted because its readout is the whole central brain).
.op <- .f6r("data/derived/influence/neuromod_offpath_summary.csv")
if (!is.null(.op)) {
  .opv <- function(arm) .op$strong_OFF.PATH[.op$arm == arm & .op$knob == "gain" & .op$group == "large (top 10%)"]
  df <- df |>
    add_row("influence_model_offpath_banc_strong", paste0(round(100 * .opv("BANC clusters")), "%"), "auto",
            "Percentage of the top 10% largest changes in sensory channel share, after manipulating the partners of DCV-rich BANC connectivity clusters, in which neither the cluster nor a manipulated partner lies on the strongest sensory-to-readout path. Results.")
}
