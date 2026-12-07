########################################################################
#### The three peptidergic classes, as a panel                        ####
########################################################################
#
# The division between intrinsic peptidergic and efferent
# peptidergic neurons early in the paper for the DCV-rich set, and consistently apply this,
# something including DCV-rich sensories (made only with the FAFB cell-DCV predictions of
# course)." The classifier exists (R/process/peptidergic_classes.R) and every panel now uses
# it, but nothing drew the division. This does.
#
# Two panels, because the classes are not measured the same way and pretending otherwise would
# be the dishonest version:
#
#   (a) how common DCV-rich identity is within each flow class, on the soma model, against a
#       region-matched expectation (raw 14.6x in FAFB, 4.4x once matched). That panel
#       (soma_dcv_peptidergic_classes_combined) is on no page.
#
#   (b) the sensory class, which cannot appear in (a) at all: an afferent's soma is outside the
#       volume, so soma DCV is NA for every one of them. They are ranked on the cell-DCV
#       measure they do have -- axonal DCV per um3 of axon volume -- against the threshold
#       calibrated in R/process/cell_dcv_threshold.R. Not per um of cable (see
#       panel_sensory_peptidergic).
#       Read the metric from the threshold RDS (`t$metric`), never from a comment.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_peptidergic_classes.R")
#   build_peptidergic_class_panels()

suppressMessages({ library(dplyr); library(ggplot2) })

if (!exists("peptidergic_class")) source("R/process/peptidergic_classes.R")
if (!exists(".hx_log_labels")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers

# Colours come from settings/paper_colours.csv, not from literals, so the panels are consistent and can be
# restyled centrally. Each grey is mapped to the palette's nearest purpose-named key, restricted to purpose names:
# the nearest entry by distance alone is often a domain term that happens to share the hex.

# Sensory types always named, whatever their rank, because they are interesting for a reason a
# rank rule cannot see. Add to this rather than raising the top-N.
SENSORY_ALWAYS_LABEL <- c("ISN", "SPSN")   # SPSN: the sex peptide sensory neuron stays named whatever its rank
# More of the DCV-rich afferent types are called out by name (24); the
# panel is saved taller to carry them.
SENSORY_N_LABEL <- 24

#' (b) The sensory distribution, with the above-threshold types named and coloured by function.
#'
#' Lollipop rather than bars, which had three faults. Colour encoded the
#' threshold, so the bars changed colour at the dashed line and said the same thing twice -- "why
#' is there a hard transition between colour categories". It showed a curated 19 of 191 types, so
#' the reader could not see the distribution the threshold sits in. And it gave equal billing to
#' types below the cut, whose identity is not the point: "we don't need to really know the
#' identity of the under threshold types but we do want to get a sense of the whole distribution".
#'
#' So: a density over all measured sensory cell types, and lollipops for the ones that clear the
#' threshold, coloured by cell function. Colour now carries function, the dashed line carries the
#' threshold, and each channel says one thing.
# If cell function is missing, use body part sensory, and if that is missing, use nerve,
# so the label falls through three columns rather than collapsing to "unclassified", which is
# swallowing 8 of the 35 types.
.sensory_function_of <- function(cell_class, body_part, nerve) {
  f <- .sensory_function(cell_class)
  # the side is not a function: BANC's nerve labels carry it ("left_ventral_cervical_nerve")
  bp <- gsub("_", " ", as.character(body_part))
  nv <- gsub("_", " ", sub("^(left|right)_", "", as.character(nerve)))
  f2 <- ifelse(f %in% c("other", "unclassified") & !is.na(bp) & nzchar(bp), bp, f)
  ifelse(f2 %in% c("other", "unclassified") & !is.na(nv) & nzchar(nv), nv, f2)
}

.sensory_function <- function(cell_class) {
  cc <- tolower(as.character(cell_class))
  dplyr::case_when(
    grepl("gustatory", cc)                          ~ "gustatory",
    grepl("olfactory", cc)                          ~ "olfactory",
    grepl("photoreceptor", cc)                      ~ "visual",
    grepl("hygro", cc)                              ~ "hygrosensory",
    grepl("thermo", cc)                             ~ "thermosensory",
    grepl("enteric|pharyn|crop|gut|nutrient", cc)   ~ "enteric / nutrient",
    grepl("bristle|chordotonal|tactile|mechano|campaniform|hair|multidendritic", cc) ~ "mechanosensory",
    # `orphan_neuron` is FAFB's own label for a sensory neuron it has not classified. Calling it
    # "other" would bury that; it is the largest non-gustatory group here and the reader should
    # know it is unassigned rather than assigned to something uninformative.
    grepl("orphan", cc)                             ~ "unclassified",
    TRUE                                            ~ "other")
}

#' Complete a colour vector for categories the fixed palette does not name.
#' The fallback chain can produce any body-part or nerve string. A category that
#' settings/paper_colours.csv names (exactly, or with spaces as underscores, or as a prefix of
#' a CSV key such as "aorta" -> "aorta_hemolymph") takes the CSV colour; only a category the
#' CSV does not carry gets a ramp colour, and that is warned so the key can be added.
.fill_missing_cols <- function(cols, levels_present) {
  miss <- setdiff(levels_present, names(cols))
  if (!length(miss)) return(cols[names(cols) %in% levels_present])
  .csv_key <- function(lv) {
    cand <- c(lv, gsub(" ", "_", lv))
    hit <- cand[cand %in% names(paper.cols)]
    if (!length(hit)) hit <- grep(paste0("^", gsub(" ", "_", lv), "(_|$)"), names(paper.cols), value = TRUE)
    if (length(hit)) unname(paper.cols[[hit[1]]]) else NA_character_
  }
  from_csv <- vapply(miss, .csv_key, character(1))
  still <- miss[is.na(from_csv)]
  if (length(still))
    warning("panels_peptidergic_classes: no palette key for ", paste(still, collapse = ", "),
            " -- ramp colour used; add the key to settings/paper_colours.csv.", call. = FALSE)
  extra <- stats::setNames(
    # the last-resort ramp for a label with no palette key, and it warns above when it fires.
    # Its three stops live in the CSV like everything else, not as a hex here; a hex was a
    # second, invisible definition, which is the defect the palette rule exists to stop.
    grDevices::colorRampPalette(unname(paper.cols[paste0("fallback_ramp_", 1:3)]))(
      max(length(still), 1))[seq_along(still)], still)
  c(cols[names(cols) %in% levels_present], from_csv[!is.na(from_csv)], extra)
}

panel_sensory_peptidergic <- function(dataset = c("fafb", "banc"), slot_in = PAGE_W, y_headroom = 1.2, name_pt = HOUSE_PT$text) {
  # `slot_in`: the page slot the panel is saved for (figure 5(a) BANC: 8/12, sharing row 1 with (c)).
  # One function, both connectomes, so the afferent DCV-rich analysis and
  # plots now use BANC and FAFB data, as we now have BANC-cell-DCV predictions"). Each dataset uses
  # its own axonal table, cut and cell-function annotation; nothing crosses between them.
  dataset <- match.arg(dataset)
  DS <- toupper(dataset)
  # The measure has changed twice. Read it from the threshold RDS, not from this comment:
  # `MET <- t$metric` below, today `dcv_per_um3_axon` (threshold 11.607, AUC 0.967).
  #
  # Axonal DCV per um of cable, not a coverage fraction: coverage divides by
  # presynapse count and carried a rho = -0.50 confound with presynapse density, so a sparsely
  # presynaptic axon scored high without being DCV-rich. The abundance measure also
  # discriminates better on the same positive/negative sets (AUC 0.918 against 0.890).
  # The sensory neuron DCV density scores use DCV density
  # per unit volume rather than unit cable" -> per um3 of axon volume. Per-cable divides by
  # length, so a thick axon scores low for no biological reason.
  #
  # The `%||% "dcv_per_um_axon"` fallback on met is therefore a fallback to an older
  # measure. It is reached only if the RDS lacks `metric`; if that ever happens the axis label
  # follows met and stays truthful, but the threshold would not match the quantity -- so treat a
  # fallback here as a broken RDS, not a default.
  tp <- if (dataset == "banc") "data/thresholds/cell_dcv_threshold_banc.rds" else "data/thresholds/cell_dcv_threshold.rds"
  # The densities must come from the same model as the threshold. Pairing tables from
  # cut once reported 55 sensory neurons against the published 8,736. Both sides are production.
  dp <- if (dataset == "banc") "data/banc/banc_888_axonal_dcv_density.csv" else
          "data/fafb/fafb_783_axonal_dcv_density.csv"
  if (!file.exists(tp) || !file.exists(dp)) {
    warning("panel_sensory_peptidergic: need ", tp, " and ", dp,
            " -- build them with R/process/axonal_dcv_density.R and the ROC in ",
            "R/process/cell_dcv_threshold.R. Panel SKIPPED rather than drawn against an ",
            "uncalibrated cut.")
    return(NULL)
  }
  t <- readRDS(tp)
  # The artefact declares its own metric and this panel follows it, rather than naming one and
  # warning when they differ: a warning that does not change what is drawn is not a fallback, it
  # is a note beside a wrong plot.
  MET <- t$metric %||% "dcv_per_um_axon"
  # The axis text is derived from the metric too, not typed. When the denominator moved from
  # cable to volume the axis still read "per um of cable" beside a cut on a different scale --
  # the panel would have been wrong in the only place a reader could check it.
  # "axonal DCVs per um^3" on every afferent panel of figure 5 ((a), (b), and "afferent axon ..." on (d)); Greek mu
  # (U+03BC), which Helvetica draws upright, not the micro sign
  MET_AXIS <- switch(MET,
    dcv_per_um3_axon = "axonal DCV density (DCVs per \u03bcm\u00b3)",   # quantity, then unit
    dcv_per_um_axon  = "axonal DCV per \u00b5m of cable",
    MET)
  MET_UNIT <- switch(MET,
    dcv_per_um3_axon = "DCV per \u00b5m\u00b3",
    dcv_per_um_axon  = "DCV per \u00b5m",
    MET)
  MET_LONG <- t$metric_long %||% MET_AXIS
  # id is an 18-digit root id: read as character or the join silently empties
  dens <- readr::read_csv(dp, show_col_types = FALSE,
                          col_types = readr::cols(id = "c", .default = readr::col_guess()))
  if (!MET %in% names(dens))
    stop("panel_sensory_peptidergic: the threshold is calibrated on `", MET, "` but ", dp,
         " has no such column. Re-run R/process/axonal_dcv_density.R.")
  # BANC's table carries no grp (O2 measured every neuron): the RDS's sensory_ids is the set.
  sens <- if (!is.null(t$sensory_ids))
    dens %>% dplyr::filter(as.character(id) %in% t$sensory_ids, is.finite(.data[[MET]])) else
    dens %>% dplyr::filter(grp == "sensory", is.finite(.data[[MET]]))
  # One source for the type-level set: the threshold RDS's `sensory_types`, built by
  # R/process/cell_dcv_threshold.R with two governance steps --
  # neurons BANC identifies as ascending interneurons are dropped, and SA_ nerve-bundle
  # labels are resolved against BANC or removed. Re-deriving the set here with a separate
  # fafb.meta join would give a second construction of one statistic, with a different count.
  if (!is.null(t$dropped_sensory_ids))
    sens <- sens %>% dplyr::filter(!(as.character(id) %in% t$dropped_sensory_ids))
  neu <- sens[[MET]]                         # per-neuron distribution, drawn as the density
  n_neu <- length(neu)
  # The production cut, fitted on the reannot_v2 cell export, which covers the afferents.
  t <- cell_dcv_sensory_threshold(dataset)
  if (is.null(t$sensory_types))
    stop("panel_sensory_peptidergic: threshold RDS carries no `sensory_types` table -- ",
         "re-run R/process/cell_dcv_threshold.R; this panel no longer re-derives the set.")
  s <- t$sensory_types %>%
    dplyr::mutate(dcv_rich = f >= t$threshold)
  n_all <- nrow(s)

  # cell function per type, from FAFB's cell_class
  .mode <- function(x) { x <- x[!is.na(x) & nzchar(as.character(x))]
                         if (!length(x)) NA_character_ else names(sort(table(x), decreasing = TRUE))[1] }
  .meta <- if (dataset == "banc" && exists("banc.meta.all")) banc.meta.all else
    if (dataset == "fafb" && exists("fafb.meta")) fafb.meta else NULL
  fn <- if (!is.null(.meta) && "cell_class" %in% names(.meta)) {
    .meta %>% dplyr::filter(!is.na(cell_type), cell_type != "") %>%
      dplyr::group_by(cell_type) %>%
      dplyr::summarise(cc = .mode(cell_class),
                       bp = if ("body_part_sensory" %in% names(.meta)) .mode(body_part_sensory) else NA_character_,
                       nv = if ("nerve" %in% names(.meta)) .mode(nerve) else NA_character_,
                       .groups = "drop")
  } else {
    warning("no `cell_class` available, so the lollipops CANNOT be coloured by function and are ",
            "drawn in one color."); NULL
  }
  k <- match(if ("fafb_name" %in% names(s)) s$fafb_name else s$cell_type, fn$cell_type)
  s$fun <- if (is.null(fn)) "other" else .sensory_function_of(fn$cc[k], fn$bp[k], fn$nv[k])
  # Colour = modality, the grouping figure 5(d) uses. `fun` mixed body parts (abdomen,
  # thorax, middle leg) with modalities in one 11-entry key whose near-duplicate hues could not be told apart on thin
  # stems, and called (d)'s tactile / proprioceptive afferents "mechanosensory". The dataset's own cell_function,
  # grouped by .aw_group() (R/figures/panels_afferent_wiring.R), gives each hue one meaning on the page. `fun` stays in
  # the sidecar table.
  if (!exists(".aw_group")) source("R/figures/panels_afferent_wiring.R")
  cf <- if (!is.null(.meta) && "cell_function" %in% names(.meta))
    .meta %>% dplyr::filter(!is.na(cell_type), cell_type != "") %>% dplyr::group_by(cell_type) %>%
      dplyr::summarise(cf = .mode(cell_function), .groups = "drop") else NULL
  if (is.null(cf)) warning("panel_sensory_peptidergic(", dataset, "): the meta has no cell_function, so every type is ",
                           "coloured 'other' -- the modality key is EMPTY.", call. = FALSE)
  s$grp <- factor(.aw_group(if (is.null(cf)) NA_character_ else cf$cf[match(s$cell_type, cf$cell_type)]), levels = names(AW_GROUPS))

  hi <- s %>% dplyr::filter(dcv_rich) %>% dplyr::arrange(f) %>%
    dplyr::mutate(rank = dplyr::row_number())
  # f is a fraction, so the KDE must be bounded or it spills below 0 and above 1 and
  # implies coverage values that cannot exist.
  # The density plot is on the neuron level and the lollipop reports the cell type
  # medians, when the cell type is over threshold." The two are different populations and saying
  # so matters: 8,723 neurons underlie 191 type medians, and a density over 191 medians hides the
  # spread the medians were computed from.
  dkde <- stats::density(log10(neu[neu > 0]), n = 512, adjust = 1.1)
  dkde$x <- 10^dkde$x     # KDE fitted in log space, drawn on the log axis
  dmax <- max(dkde$y)
  # Lollipops sit above the density in their own band, so neither obscures the other.
  # Heights are a layout device, not data: they stagger the labels so they clear one another.
  # The y axis is therefore unlabelled and unticked, and the subtitle says the height means
  # nothing -- otherwise a reader will try to read it.
  # heads low (0.15) so every name in the right-hand column sits above them: a leader that ran down
  # to a name below the heads crossed the stems to its right
  lolli_base <- dmax * 0.15
  step <- dmax * 0.098   # widened with the taller panel: the stagger is what stops
                         # the 50 labels colliding, and it must scale with the room available
  # One height: a stagger would only be a layout device for in-place
  # labels that carried no meaning on an unlabelled y axis. The names now stand in a right-hand column instead.
  hi$y <- lolli_base

  # The known sNPF ORNs, marked. Derived from the peptide map, never typed: a typed cell-type name
  # that stops matching drops out silently, and the map gains calls over time.
  # They are the only sensory types with protein-level peptide evidence, and most sit below the
  # threshold, so they are drawn as marks under the distribution rather than as lollipops --
  # which is the point of marking them: the reader sees where known-peptidergic afferents fall.
  .pmf <- if (dataset == "banc") "data/banc/banc_888_peptide_map.csv" else "data/fafb/fafb_783_peptide_map.csv"
  .pm <- readr::read_csv(.pmf, show_col_types = FALSE)
  snpf_ct <- unique(.pm$cell_type[grepl("snpf", .pm$known_peptides, ignore.case = TRUE) &
                                    grepl("^ORN_", .pm$cell_type)])
  sn <- s[s$cell_type %in% snpf_ct |
            (if ("fafb_name" %in% names(s)) s$fafb_name %in% snpf_ct else FALSE), , drop = FALSE]
  if (!nrow(sn))
    warning("panel_sensory_peptidergic(", dataset, "): none of the ", length(snpf_ct), " sNPF ORN types in ",
            basename(.pmf), " is in sensory_types -- the sNPF marks are ABSENT.", call. = FALSE)
  sn$y <- -dmax * 0.07

  # The fallback chain can produce any body-part or nerve string, and a fixed palette leaves
  # those as NA -- which ggplot draws grey and omits from the legend, so a real category looks
  # like missing data. Keys present in settings/paper_colours.csv are used; anything else gets a
  # distinct grey-blue so it is visibly a category rather than an absence.
  # Every key from settings/paper_colours.csv. `vision` (#1BB6AF) and
  # `mechanosensory` (#1FA99F) are indistinguishable, as are `enteric_gustatory` and
  # `gustatory`; visual now takes the CSV's `visual_chromatic` and enteric the CSV's
  # `enteric complex` body-part key, both checked for separation from their neighbours.
  cols <- c(gustatory = unname(paper.cols[["gustatory"]]),
            olfactory = unname(paper.cols[["olfactory"]]),
            mechanosensory = unname(paper.cols[["mechanosensory"]]),
            hygrosensory = unname(paper.cols[["hygrosensory"]]),
            thermosensory = unname(paper.cols[["thermosensory"]]),
            visual = unname(paper.cols[["visual_chromatic"]]),
            `enteric / nutrient` = unname(paper.cols[["enteric complex"]]),
            unclassified = unname(paper.cols[["unknown"]]),
            other = unname(paper.cols[["medium"]]))
  # The title states the composition it draws, computed from the drawn lollipops, so it matches the types
  # shown.
  fun_tab <- sort(table(hi$fun), decreasing = TRUE)
  n_gust <- sum(hi$fun == "gustatory")

  # The name row (see the geom_text below). Named: the top SENSORY_N_LABEL by f plus SENSORY_ALWAYS_LABEL.
  lab_df <- hi[rank(-hi$f, ties.method = "first") <= SENSORY_N_LABEL | hi$cell_type %in% SENSORY_ALWAYS_LABEL, , drop = FALSE]
  lab_df <- lab_df[order(lab_df$f), , drop = FALSE]
  lab_df$name <- ifelse(grepl("_cut$", lab_df$cell_type),
                        sprintf("unnamed (%s)", sub("ventral cervical nerve", "VCN",
                                                    gsub("_", " ", sub("^(left|right)_", "", sub("_cut$", "", lab_df$cell_type))))),
                        lab_df$cell_type)
  # x range: the 1st percentile to just past the highest type median, so the axis stops at the data.
  # The names stand in a row above the heads, rotated, which reduces the panel's height
  # ridiculous"). Figure 5(a) is now the whole top row, and one column of 25 names set a minimum height of about 2.3 in
  # drawn. Spaced evenly along the axis from the lowest head to the highest, in order of x, so no two leaders cross.
  # `panel_w_in` is the saved plot width (the full page); the row must fit a 6 pt line at each step, and warns if not.
  x_lo <- stats::quantile(neu[neu > 0], 0.01, names = FALSE)
  x_hi <- max(hi$f) * 1.12
  panel_w_in <- .hx_w(slot_in) - 0.2
  margin_r_in <- 0.12
  dec_per_in <- 1.02 * (log10(x_hi) - log10(x_lo)) / (panel_w_in - margin_r_in)   # log10 units per inch of panel
  lab_step_lo <- log10(min(lab_df$f)) + 0.09 * dec_per_in                          # clear of the threshold line
  # Narrower slot ((a) at 8/12): the row of names keeps one line of text per name plus 15%, so where the
  # heads crowd, the row starts further left, over the grey curve, and stands above the curve there (y_lab below).
  # `name_pt`: the printed size of the rotated names (Figure 4 sets them at the dense 5 pt so the row is short enough to
  # stand over the tail of the curve in a 1.7 in row)
  pitch_need_in <- 1.15 * pt_theme(name_pt) / 72
  lab_step_lo <- min(lab_step_lo, log10(x_hi) - pitch_need_in * (nrow(lab_df) - 1) * dec_per_in)
  # Where the row starts left of the threshold, the dashed threshold line runs up through the names; shift the
  # whole row (at most half a pitch, spacing unchanged) so the line falls midway between two neighbouring names
  # rather than through one. Placement only: no head, leader order or value moves.
  lab_pitch_log <- (log10(x_hi) - lab_step_lo) / max(nrow(lab_df) - 1, 1)
  thr_log <- log10(t$threshold)
  lab_shift_log <- 0
  if (nrow(lab_df) > 1 && thr_log > lab_step_lo && thr_log < log10(x_hi)) {
    thr_frac <- ((thr_log - lab_step_lo) / lab_pitch_log) %% 1
    lab_shift_log <- (thr_frac - 0.5) * lab_pitch_log
  }
  lab_df$x_txt <- 10^(seq(lab_step_lo, log10(x_hi), length.out = nrow(lab_df)) + lab_shift_log)
  name_pitch_in <- (log10(x_hi) - lab_step_lo) / (nrow(lab_df) - 1) / dec_per_in
  if (name_pitch_in < pt_theme(name_pt) / 72)
    warning("panel_sensory_peptidergic(", dataset, "): ", nrow(lab_df), " names at ", round(name_pitch_in, 3),
            " in pitch are tighter than one line of text.", call. = FALSE)
  lab_df$y_lab <- dmax * 0.34                                                       # leaders end here; names start just above
  # the plot is unclipped (the names may overhang the top right), so the density curve is cut to the drawn x range here,
  # with exact end points; it is still fitted on every neuron (the oob_keep note below)
  kx0 <- 10^(log10(x_lo) - 0.02 * (log10(x_hi) - log10(x_lo)))
  kin <- dkde$x > kx0 & dkde$x < x_hi
  kde_df <- data.frame(x = c(kx0, dkde$x[kin], x_hi),
                       y = c(stats::approx(log10(dkde$x), dkde$y, log10(c(kx0, x_hi)))$y[1], dkde$y[kin],
                             stats::approx(log10(dkde$x), dkde$y, log10(x_hi))$y))
  # the names stand clear of the curve over their whole run (they start left of the heads when the slot is narrow)
  # (from half a line left of the first name: a rotated name is centred on its x, so its left half overhangs it)
  lab_df$y_lab <- max(lab_df$y_lab, 1.04 * max(kde_df$y[kde_df$x >= 10^(lab_step_lo + lab_shift_log - 0.5 * pitch_need_in * dec_per_in)]))

  p <- ggplot() +
    # percentile markers on the per-neuron distribution (house policy):
    # they let the reader place the threshold and any named type against the whole
    # afferent population without reading values off the axis
    # 50th, 75th, 95th and 99th only, each labelled horizontally at its top, just right of the line (house standard; style
    # only the labelled lines are drawn, horizontal). ref_vline is the house guide + label.
    lapply(seq_along(SENSORY_PCTS), function(i) ref_vline(stats::quantile(neu[neu > 0], SENSORY_PCTS[i] / 100, names = FALSE),
                                                          kind = "guide", label = .ord_suffix(SENSORY_PCTS[i]))) +
    geom_area(data = kde_df, aes(x, y),
              fill = unname(paper.cols[["pale_grey"]]), colour = paper_col("mid_grey"), linewidth = 0.3, alpha = 0.85) +
    threshold_vline(t$threshold) +   # house threshold
    # known sNPF ORNs in the `olfactory` modality key, the same
    # colour the cell-function key gives olfactory types
    geom_point(data = sn, aes(f, y), shape = 24, size = 1.1, stroke = 0.25,
               fill = unname(paper.cols[["olfactory"]]), colour = paper_col("mid_grey"),
               inherit.aes = FALSE) +
    # label beside the row of marks, left of the lowest one, so it clears both the marks and the
    # axis (placed under them it sat on the axis line)
    { if (nrow(sn)) annotate("text", x = min(sn$f) / 1.06, y = -dmax * 0.07, hjust = 1,
                             label = "known sNPF ORNs",   # the type count is in the stats sidecar (no counts on panels)
                             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = unname(paper.cols[["olfactory"]])) } +
    # Vertical stalks rising from the x axis at each type's own value. Stalks run from the
    # threshold line would draw a length proportional to "distance past the cut" -- a quantity
    # nobody asked for -- and make the threshold look like the origin of the measurement.
    geom_segment(data = hi, aes(x = f, xend = f, y = 0, yend = y, colour = grp),
                 linewidth = 0.3, alpha = 0.75) +
    geom_point(data = hi, aes(f, y, colour = grp), size = 1.3) +
    # Top 12 by the PANEL'S own ranking are named. Naming every over-threshold type piles the
    # labels up illegibly at 46 types; every type keeps its lollipop, the 12 of highest median
    # density are named at floor-clearing size, and the full ranked list goes to the panel's stats
    # sidecar (named in the subtitle) so nothing is lost.
    # Labels: the top 12 by f, plus an explicit always-label set. ISN is in `sensory_types`, clears
    # the threshold (f = 2.64 against 1.91) and is drawn as a lollipop, but it ranks 32nd of the 44
    # DCV-rich sensory types, so a rank rule would leave it unnamed.
    #
    # A rank rule cannot surface a type that is interesting for a reason other than its rank,
    # which is exactly ISN's case: 4 FAFB neurons carrying ilp3. Same pattern as SIFa on the
    # volume-release screen -- name the positive control whatever its rank. Kept as a named set
    # rather than by raising n, because raising n to 32 would add nineteen labels nobody asked
    # for and crowd the ones that earn their place on rank.
    #
    # NB ISN's `known_peptides_evidence` is gene_expression, not protein_expression, so it does
    # not pass the house known-peptidergic filter used elsewhere in the paper (this panel does not
    # use that filter). Prose calling ISN "known to release insulin" rests on transcript, not protein.
    # The name row, ordered by x. Heads and names are both in order of
    # x, so no two leaders cross. Names in bold ink: every named type clears the cut (house: bold = DCV-rich).
    # Placeholder labels for cut nerve fibres ("ventral_cervical_nerve_cut") are not cell types and read "unnamed (<nerve>)".
    geom_segment(data = lab_df, aes(x = f, xend = x_txt, y = y, yend = y_lab), colour = paper_col("mid_grey"),
                 linewidth = 0.2, inherit.aes = FALSE) +
    geom_text(data = lab_df, aes(x = x_txt, y = y_lab + dmax * 0.015, label = name), angle = 90, hjust = 0, vjust = 0.5, fontface = "bold",
              size = pt_size(name_pt), family = "Helvetica", colour = house_col("ink"), inherit.aes = FALSE) +
    # Every cell function in its palette colour:
    # have removed way too much colour"). The house-style pass had kept only gustatory; the
    # modality / body-part keys are back, their key inside top-left over the empty upper band.
    scale_colour_manual(values = .aw_cols(), limits = levels(droplevels(hi$grp)), name = NULL) +
    # Not cropped, deliberately: the left of this panel is dead space by area, but the whole distribution is wanted
    # ("we do want to get a sense of the
    # whole distribution"), and the grey density below the threshold is what shows the DCV-rich
    # sensory types are a tail rather than the bulk. Cropping is worse in two ways:
    # squishing piles the density against the edge, and censoring removes the peak that gives the
    # tail its meaning.
    # Log x: axonal DCV/um spans 0.26 to ~19, and on a linear axis the two extreme types
    # (CB4246, SA_VTV_6) stretch it until 44 of the 50 labels pile into the left fifth
    # unreadably. Log is also the house convention for density distributions.
    # Starts at the 1st percentile:
    # there is just dead space for a bit"). The per-neuron distribution has a thin left tail that
    # occupied a fifth of the axis and carried nothing -- the first percentile line sat well
    # inside the drawn range with empty space to its left.
    #
    # `oob = oob_keep`, and neither squish nor censor. Censoring would redraw the KDE on a
    # truncated sample and change the shape of the peak, which is the one thing this panel's grey
    # curve is for. Squish is visibly worse: it piles every below-limit neuron
    # onto the boundary, and the render came back with a hard vertical spike at x = 1.0 that reads
    # as a real mode in the data. oob_keep leaves the values where they are and lets the panel
    # clip the curve at its edge -- the density is computed on everything and only the view is
    # trimmed, which is what "start at the first percentile" actually asks for.
    guides(colour = guide_house_keys(nrow = 1, override.aes = list(linewidth = 0, size = 1.6))) +
    scale_x_log10(expand = expansion(mult = c(0.02, 0)),
                  limits = c(x_lo, x_hi),
                  oob = scales::oob_keep,
                  labels = .hx_log_labels) +   # "1 10 100", not "1.0 10.0 100.0"
    logticks_paper("b") +
    scale_y_continuous(breaks = NULL) +
    # headroom: the rotated percentile labels hang from the top and sat on the density peak; a short panel passes a
    # larger `y_headroom` so the rotated names above the curve stay inside the canvas
    expand_limits(y = dmax * y_headroom) +
    labs(title = sprintf("DCV-rich sensory cell types in %s: %d of %d gustatory", DS, n_gust, nrow(hi)),
         subtitle = paste(
           sprintf("Gray: distribution over all %s individual sensory NEURONS of axonal DCV density -- %s. Lollipops are CELL-TYPE medians, shown only for types above the threshold.",
                   format(n_neu, big.mark = ","), MET_LONG),
           sprintf("Dashed line is the threshold (%.2f %s; Youden's J on cell body-DCV-defined positives against clear negatives, AUC %.3f). All %d types that clear it are drawn and colored by modality (cell function grouped as in Figure 5c); the %d of highest median density are named, and the full ranked list is in the panel's stats sidecar. Types below the threshold are not individually identified because the distribution, not their identity, is what matters there.",
                   t$threshold, MET_UNIT, t$auc, nrow(hi), SENSORY_N_LABEL),
           "Lollipops share one height, which carries no meaning; names stand above them, ordered by density; VCN, ventral cervical nerve.",
           sprintf("Modality (colour; palette settings/paper_colours.csv): %s.",
                   paste(sprintf("%s %d", names(table(droplevels(hi$grp))), as.integer(table(droplevels(hi$grp)))), collapse = ", ")),
           sep = " "),
         # short: the long form wrapped with an orphan "neuron)"; the subtitle says what the
         # lollipops and the density are
    # axis.title.y: `labs(y = NULL)` deletes the label entry rather than blanking it, so
    # ggplot renamed the axis after its mapping and the panel drew a bare "y" down the left
    # margin -- meaningless, and it stole width from a panel whose labels need every inch.
    # 0.74, not 0.98: the rotated percentile headers hang from the top, and the nine-entry
    # cell-function key would print over "50th"
         x = MET_AXIS, y = NULL) +   # '(log)' dropped: the ticks say it
    # the function key below (two lines); inside, it ran into the rotated percentile labels
    theme_house(legend = "bottom") +
    theme(panel.grid.major.y = element_blank(), axis.title.y = element_blank(),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = margin(2, margin_r_in * 72, 2, 2)) +
    coord_cartesian(clip = "off")   # the last name may overhang the right edge of the plot
  # The full ranked over-threshold list goes to the stats sidecar (the panel names only the
  # top 12; the subtitle points the reader here). Written by build_peptidergic_class_panels().
  attr(p, "stats") <- list(
    title = sprintf("DCV-rich sensory cell types (%s): full ranked list behind cell_dcv_sensory_peptidergic_types_%s", DS, dataset),
    lines = c(sprintf("Sensory neurons measured: %d; cell types with >= 2 neurons: %d",
                      n_neu, n_all),
              sprintf("Threshold: %.3f %s (Youden's J, AUC %.3f)",
                      t$threshold, MET_UNIT, t$auc),
              sprintf("Types above threshold: %d; the panel names the top %d by median (+ always-label set).",
                      nrow(hi), SENSORY_N_LABEL),
              sprintf("Known sNPF ORN types marked (triangles; from %s): %d, of which %d clear the threshold:",
                      basename(.pmf), nrow(sn), sum(sn$f >= t$threshold)),
              if (nrow(sn)) paste0("  ", sn$cell_type[order(-sn$f)], "  ", signif(sort(sn$f, decreasing = TRUE), 3)) else "  (none)"),
    table = hi %>% dplyr::arrange(dplyr::desc(f)) %>%
      dplyr::transmute(rank = dplyr::row_number(), cell_type,
                       median_dcv_per_um = signif(f, 4), n_neurons = n, cell_function = fun, modality = as.character(grp)))
  attr(p, "types") <- s %>% dplyr::mutate(bp = fn$bp[k])   # type table incl. body part
  attr(p, "neurons") <- data.frame(id = as.character(sens$id), f = sens[[MET]])   # per-neuron axonal density, for panel_sensory_subclass()
  attr(p, "metric") <- list(axis = MET_AXIS, unit = MET_UNIT)
  p
}

#' Figure 2's merged (a)+(b): DCV-rich rate by region, four measures per facet.
#'
#' Three facets: optic lobe, central brain and nerve cord. Optic lobe and central brain have a
#' FAFB soma, a FAFB afferent and a BANC soma bar, the nerve cord a BANC soma bar only. All have
#' the transcriptomics bar.
#'
#' Choices, stated here so each can be changed in one line:
#'
#'  1. No flow split. None of the four bars is a flow class, so the intrinsic-vs-efferent axis
#'     is not on this panel.
#'  2. Denominator: the paper's own cell-type-median rule, via `peptidergic_class()`, which is
#'     what `pep_region_rates()` computes. NB the transcriptomics bar is aggregated differently
#'     -- an unweighted mean across populations -- so the two are not the same kind of average.
#'  3. Neurons, not cell types. Four measures x three facets is already twelve bars; the type
#'     counts go to the sidecar.
#'  4. The FAFB optic afferent bar is a real zero on four photoreceptor types, and is drawn as a
#'     labelled zero rather than omitted -- an empty slot reads as "not measured".
#'  5. `neck_connective` is excluded. It is a fourth region in both vocabularies and the panel
#'     has three facets. `pep_region_rates()` still returns it, so nothing is lost.
#'  6. The optic transcriptomics bar is a known failure (the rule calls ~33% against ~9%
#'     observed, Spearman +0.13) and is drawn as it falls.
panel_dcv_rich_by_region <- function() {
  reg_lev <- c("optic_lobe", "central_brain", "ventral_nerve_cord")
  # reg_lab IS a join vocabulary, not just display. Its values are matched against
  # `apply_region` in cord_rule_transfer.csv (`match(tr$apply_region, unname(reg_lab))` below), so
  # shortening them here silently empties `tr` -- which is exactly what happened on the first
  # attempt at the short strips: "replacement has 1 row, data has 0", because nothing matched.
  # Display shortening is done separately, at the factor step, via reg_short.
  reg_lab <- c(optic_lobe = "optic lobe", central_brain = "central brain",
               ventral_nerve_cord = "nerve cord")

  # Short strip labels, applied only for drawing. `facet_grid(space = "free_x")` allocates width
  # by bar count, so with the larval arm added the facets split 4:4:2:1 of a half-page panel --
  # the larval strip gets about 150 px while "larval brain" needs ~180, and "nerve cord"
  # overflowed its two-bar strip too. The render before this clipped two of four labels
  # ("ierve cord", "val br"). One word each is unambiguous, and the full region names survive in
  # the legend and the stats sidecar.
  # The two single-bar developmental facets get about 0.46 in each at 4:4:2:1:1, and the strip
  # font (from theme_paper, not set here) needs roughly 0.6 in for "embryo" -- which is why the
  # first five-facet render showed "mbry". "larva" happens to fit at five characters; "embryo"
  # does not, so both developmental strips are given three-letter forms for symmetry rather than
  # clipping one and not the other. The stats sidecar and the legend carry the full names and the
  # accessions, so nothing is lost by shortening what is drawn.
  # Full names: S5 (c) and (f) on the same page say 'optic lobe', 'central
  # brain', 'nerve cord'; the single-bar facets are widened below (scale_x_discrete expansion) so they fit.
  reg_short <- c(`optic lobe` = "optic lobe", `central brain` = "central brain",
                 `nerve cord` = "nerve cord", embryo = "embryo", larva = "larva")

  # ---- the soma bars: one rate per region, read and never RE-derived ---------------------
  # Both soma bars are the per-neuron rate -- the fraction of that connectome's neurons in the
  # region whose somatic DCV density exceeds that connectome's threshold -- written by
  # R/analysis/population_dcv_rich_fraction.R into dcv_rich_region_rates.csv. See that file's
  # header for why per-neuron and not the cell-type-median census rule: it is the quantity the
  # transcriptome arm's target already uses, so the bar and the rho beneath it are now one
  # measurement. The census rate travels in the same file as `frac_rich_celltype_median` and is
  # quoted in the sidecar, so figure 1's number stays reachable and the ~1.2-point offset is
  # visible rather than inferred.
  .rr_f <- "data/derived/single_cell/dcv_rich_region_rates.csv"
  if (!file.exists(.rr_f))
    stop("panel_dcv_rich_by_region: ", .rr_f, " is absent. Run\n",
         "  Rscript R/analysis/population_dcv_rich_fraction.R\n",
         "This panel will NOT fall back to re-deriving a region rate of its own -- four ",
         "different optic rates in one pipeline is the defect that file exists to close.")
  rr <- readr::read_csv(.rr_f, show_col_types = FALSE, progress = FALSE)
  soma <- rbind(
    data.frame(region = rr$region[rr$dataset == "FAFB"], measure = "FAFB cell body",
               frac = rr$frac_rich[rr$dataset == "FAFB"],
               n = rr$n_neurons[rr$dataset == "FAFB"], n_types = NA_integer_,
               stringsAsFactors = FALSE),
    data.frame(region = rr$region[rr$dataset == "BANC"], measure = "BANC cell body",
               frac = rr$frac_rich[rr$dataset == "BANC"],
               n = rr$n_neurons[rr$dataset == "BANC"], n_types = NA_integer_,
               stringsAsFactors = FALSE))

  # ---- the afferent arm -----------------------------------------------------------------
  # It needs a region per sensory cell type, which the threshold RDS does not carry; it has
  # cell_type, f, n, fafb_name, dcv_rich and no region. Taken as the modal region of that type's
  # neurons in fafb.meta. Types that match nothing are reported, never dropped in silence.
  #
  # This bar is the one average that is not per-individual, and it cannot be: an afferent's soma
  # is peripheral, so it has no somatic DCV measurement at all and the cell model calls a whole
  # type rich or not. So this is an unweighted rate over sensory cell types. Named here and in
  # the legend rather than quietly averaged in beside three per-neuron rates.
  st <- cell_dcv_sensory_threshold()$sensory_types
  fm <- fafb.meta[!is.na(fafb.meta$cell_type) & fafb.meta$cell_type != "" &
                  !is.na(fafb.meta$region) & fafb.meta$region != "", c("cell_type", "region")]
  modal <- stats::aggregate(region ~ cell_type, fm, function(v) names(sort(table(v), decreasing = TRUE))[1])
  st$region <- modal$region[match(as.character(st$fafb_name), modal$cell_type)]
  n_unmatched <- sum(is.na(st$region))
  if (n_unmatched)
    warning("panel_dcv_rich_by_region: ", n_unmatched, " of ", nrow(st), " sensory cell types ",
            "match no region in fafb.meta and are excluded from the afferent bars: ",
            paste(utils::head(as.character(st$fafb_name[is.na(st$region)]), 6), collapse = ", "),
            call. = FALSE)
  aff <- do.call(rbind, lapply(reg_lev, function(k) {
    i <- !is.na(st$region) & st$region == k
    data.frame(region = k, measure = "FAFB afferent",
               n = sum(st$n[i], na.rm = TRUE), n_types = sum(i),
               frac = if (sum(i)) mean(isTRUE_or_false(st$dcv_rich[i])) else NA_real_,
               stringsAsFactors = FALSE)
  }))

  # ---- BANC afferent arm ----------------------------------------------------------------------------------
  # Same construction as the FAFB arm: BANC's own sensory cell types and cut (cell_dcv_sensory_threshold("banc")),
  # an unweighted rate over cell types, region = the modal `region` of that type's neurons in banc.meta.all.
  stb <- cell_dcv_sensory_threshold("banc")$sensory_types
  bm <- banc.meta.all[!is.na(banc.meta.all$cell_type) & banc.meta.all$cell_type != "" &
                      !is.na(banc.meta.all$region) & banc.meta.all$region != "", c("cell_type", "region")]
  bmodal <- stats::aggregate(region ~ cell_type, bm, function(v) names(sort(table(v), decreasing = TRUE))[1])
  stb$region <- bmodal$region[match(as.character(stb$cell_type), bmodal$cell_type)]
  if (any(is.na(stb$region)))
    warning("panel_dcv_rich_by_region: ", sum(is.na(stb$region)), " of ", nrow(stb),
            " BANC sensory cell types match no region in banc.meta.all and are excluded from the BANC afferent bar",
            call. = FALSE)
  affb <- do.call(rbind, lapply(reg_lev, function(k) {
    i <- !is.na(stb$region) & stb$region == k
    data.frame(region = k, measure = "BANC afferent",
               n = sum(stb$n[i], na.rm = TRUE), n_types = sum(i),
               frac = if (sum(i)) mean(isTRUE_or_false(stb$dcv_rich[i])) else NA_real_,
               stringsAsFactors = FALSE)
  }))
  affb <- affb[affb$n_types > 0, , drop = FALSE]   # no BANC afferent types in a region: no bar, not a zero

  # ---- the transcriptome bar: the processing trio, DEPTH-matched ------------------------
  # The rule is amon + Pal2 + 7B2 -- the PC2 convertase, its obligate chaperone, and the
  # amidating enzyme: three sequential steps of one pathway, in place of
  # amon alone (python/single_cell/three_region_rule_calibration.py records the null that licenses the
  # composite and the standing instruction it reverses). At a common sequencing depth the only
  # cut the data supports is detection, and the form is ">= 2 of 3": requiring all three
  # multiplies three dropout probabilities and calls 1% of cord cells against an observed 18.7%.
  #
  # `predicted_frac_cellweighted`, not `predicted_frac_pooled`. The bar is a rate over
  # individuals -- that is what the two soma bars are -- so the transcriptome bar has to be the
  # fraction of cells the rule calls, not the unweighted mean over populations. The two
  # weightings differ most where populations are smallest (the optic lobe's 525 cell types,
  # median 26 neurons), which is exactly where a mixed comparison would mislead.
  .tf <- "data/derived/single_cell/cord_rule_transfer.csv"
  tr <- readr::read_csv(.tf, show_col_types = FALSE, progress = FALSE)
  tr <- tr[as.logical(tr$transferable) & as.logical(tr$chosen) &
           grepl("thinned", tr$normalisation), ]
  if (!nrow(tr))
    stop("panel_dcv_rich_by_region: no chosen depth-matched row in ", .tf,
         " -- re-run python/single_cell/three_region_rule_calibration.py")
  tr$reg_key <- names(reg_lab)[match(tr$apply_region, unname(reg_lab))]
  tr_map  <- stats::setNames(as.numeric(tr$predicted_frac_cellweighted), tr$reg_key)
  # RHO travels with the bar. The transcriptome bar is a level, and a level can
  # agree while the rule behind it orders the populations no better than chance -- which is what
  # amon alone did in the central brain (31.0% against 33.4% observed, but rho +0.12). Four bars
  # per region without it invites the reading that two arms validate the rule when only the one
  # it was fitted on does. Per-population, from the same rows this bar reads.
  rho_map <- stats::setNames(as.numeric(tr$rho_pred_vs_observed), tr$reg_key)

  d <- rbind(soma, aff[, c("region", "measure", "frac", "n", "n_types")],
             affb[, c("region", "measure", "frac", "n", "n_types")],
             data.frame(region = names(tr_map), measure = "transcriptome",
                        frac = unname(tr_map), n = NA_integer_, n_types = NA_integer_,
                        stringsAsFactors = FALSE))
  d <- d[d$region %in% reg_lev, , drop = FALSE]
  # FAFB IS a brain volume, so its two bars do not exist in the nerve cord -- absent, not zero.
  d <- d[!(d$region == "ventral_nerve_cord" & grepl("^FAFB", d$measure)), , drop = FALSE]
  d$region  <- factor(reg_lab[d$region], levels = unname(reg_lab))
  # The afferent key has no parenthetical at half width:
  # "fig 2, a and b in one row"). Four keys, one of them carrying "(cell model)", wrap to two
  # lines at 3.4 in drawn, and the house rule is a one-line legend. Which detector that bar uses
  # is a legend sentence, not a key label -- the figure legend already says it.
  d$measure <- factor(d$measure, levels = c("FAFB cell body", "FAFB afferent",
                                            "BANC cell body", "BANC afferent", "transcriptome"))

  # ---- transcriptome-only developmental arms -----------------------------------------------
  # The embryo and the larva are included in 2E:
  # transcriptome-only facets", after "the larval, embryo data has no connectome counterpart, we
  # are just showing the transcriptome results".
  #
  # Larva is drawn. Embryo is not, and must not be faked: there is no embryo single-cell dataset
  # in neuroanat/insect_single_cell_rna_seq (every catalogue row is adult, pupal or larval), so
  # there is nothing to put in that facet. python/single_cell/developmental_arms.py says the same in
  # its docstring and writes no embryo row. If an embryo atlas is fetched, that producer gains a
  # row and this block picks it up with no change here.
  #
  # The larval bar is elav+ neurons, not all cells: the other arms are neuron-restricted and
  # GSE134722 ships no cell-class annotation, so the filter is a pan-neuronal marker. It moves
  # the number by a quarter (trio 49.2% all cells -> 61.9% neurons), which is why the producer
  # records all three cell sets and marks only one `drawn`.
  # The depth fold is computed, not typed: a typed value drifts from the seeded run, the sidecar and the subtitle.
  # Deriving it
  # here from the same file the sidecar quotes means the two cannot disagree again.
  .devfold <- NA_real_
  .sweep <- "data/derived/single_cell/developmental_depth_sweep.csv"
  if (file.exists(.sweep)) {
    sw <- readr::read_csv(.sweep, show_col_types = FALSE, progress = FALSE)
    sw <- sw[grepl("16", sw$stage), , drop = FALSE]
    if (nrow(sw) > 1) {
      sw <- sw[order(sw$depth_umi), ]
      .rule_col <- if (grepl("Nplp1", unique(as.character(tr$rule_gene))[1], fixed = TRUE))
        "Nplp1_pct" else "trio_ge2_pct"
      lo <- sw[[.rule_col]][1]; hi <- sw[[.rule_col]][nrow(sw)]
      if (is.finite(lo) && is.finite(hi) && lo > 0) .devfold <- hi / lo
    }
  }

  .dev <- "data/derived/single_cell/developmental_rule_arms.csv"
  if (file.exists(.dev)) {
    dv <- readr::read_csv(.dev, show_col_types = FALSE, progress = FALSE)
    dv <- dv[as.logical(dv$drawn), , drop = FALSE]
    if (nrow(dv)) {
      # the rule the panel draws, taken from the same row the regional bars use rather than
      # re-chosen here, so the developmental facet cannot silently draw a different statistic
      # which statistic, read from the transfer table's own chosen row rather than named here.
      # The drawn statistic is named by `tr`, not by a free variable (a binding left in the session could name
      # a different statistic). `tr` is
      # already filtered to transferable & chosen & thinned above, so its rule_gene IS the rule
      # the regional bars draw.
      .rule <- unique(as.character(tr$rule_gene))[1]
      .col <- if (grepl("Nplp1", .rule, fixed = TRUE)) "Nplp1_pct" else "trio_ge2_pct"
      if (!.col %in% names(dv))
        stop("panel_dcv_rich_by_region: the chosen rule is '", .rule, "' but ", .dev,
             " has no '", .col, "' column. Re-run python/single_cell/developmental_arms.py, which must ",
             "score whatever rule the regional bars use -- do NOT fall back to the other column.")
      # `frac`, not `pct`. At this point in the function d carries frac/n/n_types and pct does
      # not exist yet -- it is derived as `d$pct <- 100 * d$frac` about forty lines below. A first
      # version of this block set pct directly; the row survived the rbind, then that line
      # overwrote it with NA from the frac column and the facet drew empty with its strip label
      # present. Setting frac means the one conversion applies to every arm alike.
      add <- data.frame(region = dv$region, measure = "transcriptome",
                        frac = as.numeric(dv[[.col]]) / 100, stringsAsFactors = FALSE)
      # Developmental order for the new facets, embryo before larva, rather than whatever order
      # the producer happened to write. The three adult/connectome regions stay first because they
      # are what the panel is about and what carries the connectome comparison.
      .devorder <- c("embryo", "larva")
      .newlev <- c(.devorder[.devorder %in% dv$region],
                   setdiff(unique(dv$region), .devorder))
      add$region <- factor(add$region, levels = c(levels(d$region), .newlev))
      levels(d$region) <- levels(add$region)
      add$measure <- factor("transcriptome", levels = levels(d$measure))
      for (cn in setdiff(names(d), names(add))) add[[cn]] <- NA
      d <- rbind(d, add[, names(d), drop = FALSE])
    }
  }
  d$pct <- 100 * d$frac

  rho_d <- data.frame(region = names(rho_map), measure = "transcriptome",
                      rho = unname(rho_map), stringsAsFactors = FALSE)
  rho_d <- rho_d[rho_d$region %in% reg_lev, , drop = FALSE]
  rho_d$lab <- sprintf("rho %+.2f", rho_d$rho)
  rho_d$weak <- abs(rho_d$rho) < 0.2
  rho_d$region <- factor(unname(reg_lab[rho_d$region]), levels = unname(reg_lab))
  rho_d$measure <- factor("transcriptome", levels = levels(d$measure))

  # ---- short strips via a labeller, not by mutating the data --------------------------------
  # The version before this relabelled d$region and rho_d$region in place. The panel drew
  # correctly and the STATS sidecar silently blanked: its rate table keys off the long labels
  # (`vapply(c("optic lobe", "central brain", "nerve cord"), ...)` below, via .g() and .rho()),
  # so every lookup would miss and the file would read "optic lobe -- -- NA% NA% NA" while the
  # figure beside it drew 1.3/0.0/6.4/5.2. That is precisely the figure-to-number drift the
  # sidecar exists to prevent, and grepping the sidecar for the new facet is not a check for it --
  # the damage would be to the three existing rows.
  #
  # A labeller changes only what is printed on the strip. The data keeps the long vocabulary, so
  # every join above and every lookup below is untouched, and a developmental arm with no
  # reg_short entry falls through to its own name.
  .strip_lab <- ggplot2::as_labeller(function(x)
    ifelse(x %in% names(reg_short), unname(reg_short[x]), x))

  .fill_vals <- c(`FAFB cell body` = unname(paper.cols[["fafb"]]),
                                 # "afferent", not "sensory". `sensory` is one of six palette
                                 # labels carrying two different hexes -- #F39A13 (type flow) and
                                 # #EBEF37 (type super_class) -- so the lookup silently took
                                 # whichever sorted first, which get_colours.R warns about on every
                                 # load. It happened to return the orange one, so the bar looked
                                 # right, but a colour chosen by alphabetical accident of a column
                                 # this call site cannot see is not a colour choice. `afferent`
                                 # carries the identical hex #F39A13 with a single row, and names
                                 # what this series actually is.
                                 # The DATASET pair keeps red/blue; FAFB afferents take the
                                 # `afferent` flow key; the
                                 # transcriptome bar stays dark grey (a green would read as the
                                 # glutamate key, a hue with no meaning here).
                                 `FAFB afferent` = unname(paper.cols[["afferent"]]),
                                 `BANC cell body` = unname(paper.cols[["banc"]]),
                                 `BANC afferent` = unname(paper.cols[["banc_afferent"]]),
                                 `transcriptome` = house_col("mark_dark"))
  # Value labels staggered where two adjacent ones would touch:
  # facet's '19.3' and '18.6' read as '19.318.6'). Left to right within a facet, a label whose neighbour
  # is also four characters wide and within one label height is lifted above that neighbour's label.
  # Three-character labels ('1.4', '0.0') clear their neighbours side by side, so they are never moved.
  # Labels stay (not dropped): they are the only place the panel prints its rates.
  .lab_h <- 0.075 * max(d$pct, na.rm = TRUE)
  # Two significant figures: 21, 19, 1.4, 0
  .v2 <- function(x) ifelse(is.na(x), "", vapply(x, function(v) format(signif(v, 2), trim = TRUE, drop0trailing = TRUE,
                                                                       scientific = FALSE), ""))
  d <- d[order(d$region, d$measure), , drop = FALSE]
  d$lab_y <- d$pct
  for (.r in unique(d$region)) {
    .i <- which(d$region == .r & !is.na(d$pct))
    for (.k in seq_along(.i)[-1]) {
      .a <- .i[.k - 1]; .b <- .i[.k]
      if (nchar(.v2(d$pct[.a])) + nchar(.v2(d$pct[.b])) >= 6 &&
          abs(d$lab_y[.b] - d$lab_y[.a]) < .lab_h)
        d$lab_y[.b] <- d$lab_y[.a] + .lab_h
    }
  }
  p <- ggplot(d, aes(measure, pct, fill = measure)) +
    geom_col(width = 0.72) +
    # NO "%" on the values: "21.4%" is wider than its bar, so neighbours ran
    # together ("21.4%21.9%"); the y axis already reads "DCV-rich (%)".
    # pt_size, not a bare MM number. A geom_text `size` is in
    # MILLIMETRES, so a number typed here says nothing about what a reader gets: the panel is
    # saved at PAGE_W / 0.625 and drawn at 0.58-0.625 of that, and the nominal value
    # reached the page below Neuron's 5 pt floor. `pt_size()` takes the drawn pt, converts, and
    # warns under 5 -- so the intent is in the call rather than in a comment. 5.5 rather than 5.0
    # because the measured scale is under the nominal one: ~5.1 pt drawn at 0.58, which clears the
    # floor either way without building in a scale correction.
              # 5.5 -> 4.6 pt with the fifth facet. facet_grid(space = "free_x") splits this
              # half-width panel 4:4:2:1:1 once embryo and larva are added, so the brain facet's
              # four value labels have 20% less room than they did with three facets and "21.4%"
              # began overlapping "21.9%" (and "18.7%" the cord's "19.2%"). 4.6 pt is the size at
              # which the widest pair, 4 labels over 4 bars in the brain facet, stops colliding;
              # it is still above the 4 pt floor the house style sets for value labels.
    # The rank agreement behind the transcriptome bar, printed under it. Red where the rule does
    # not order the populations (|rho| < 0.2). Under amon alone that fired in the two regions it
    # was not fitted on; under the trio it fires nowhere, and the threshold stays in the code
    # because it is a reading aid, not a result.
    # y = -0.06 * max, not y = 0 with a vjust. At y = 0 with vjust 1.8 the text sat ON the axis
    # line and the panel edge cut it in half -- visible only by opening the page. Placing it at a
    # small negative y puts it inside the space the lower expansion already reserves, and
    # coord_cartesian(clip = "off") stops the panel border trimming the descenders.
    # a zero bar gets a baseline stub so it reads as measured-zero, not missing
    # Thin, in the BAR'S own colour: a thick black stub read as a sixth,
    # unkeyed category. The '0.0' label above it stays ink.
    geom_errorbar(data = dplyr::filter(d, !is.na(.data$pct), .data$pct == 0),
                  aes(ymin = 0, ymax = 0, colour = paste0("zero_", .data$measure)),
                  width = 0.72, linewidth = 0.4, show.legend = FALSE) +
    # values and rank agreements at the 5 pt dense step
    house_text(aes(y = lab_y, label = .v2(pct)),
               vjust = -0.35, pt = HOUSE_PT$dense, colour = paper_col("ink")) +
    # NO rho under the transcriptome bars: the rank agreements are in the stats sidecar.
    # a weak rho is drawn lighter, not red (red reads as FAFB here)
    scale_colour_manual(values = c(`TRUE` = house_col("mark"), `FALSE` = house_col("ink"),
                                   stats::setNames(.fill_vals, paste0("zero_", names(.fill_vals)))), guide = "none") +
    # facet_grid with space = "free_x", not facet_wrap: the nerve cord has two bars and the
    # others four, and facet_wrap would stretch two bars to the width of four. Same reasoning
    # as panels_aminergic_dcv.R.
    facet_grid(~ region, scales = "free_x", space = "free_x", labeller = .strip_lab) +
    coord_cartesian(clip = "off") +
    scale_fill_manual(values = .fill_vals,
    # Headroom for the value labels. `geom_text(vjust = -0.35)` draws above the bar, and
    # ggplot's default 5% multiplicative expansion is not enough for it at this height: the
    # optic lobe's "32.9%" would be clipped by the panel edge at half width:
    # 10% at the top, none at the bottom; a bar chart's baseline is zero.
                      name = NULL, guide = guide_house_keys(nrow = 2)) +   # 5 keys (with the BANC afferent) do not fit one row
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +   # bottom 0.13 -> 0.02: the rho row under the bars is gone
    # wider discrete padding gives the one-bar embryo and larva facets room for their strip names
    scale_x_discrete(expand = expansion(add = 1.4)) +
    labs(x = NULL, y = "DCV-rich (%)",
         # "four ways" is true of three facets and false of the fourth. The larval arm has one
         # measure, not four, because there is no larval connectome to measure against -- which is
         # the reason it is a transcriptome-only facet. A title that counts
         # measures cannot describe a panel whose facets carry different numbers of them, so it now
         # says what is constant across all four.
         title = "DCV-rich rate by region, connectome against transcriptome",
         subtitle = paste("Per-region rate of DCV-rich neurons, beside the single-cell",
                          "rule (Nplp1 detected at matched sequencing depth, 2,817 UMI).",
                          "Nplp1 is a direct target of the dimm switch, so its detection",
                          "reports whether the regulated-secretory programme is running.",
                          "Cell body bars are",
                          "per-neuron rates on each connectome's own threshold; the afferent",
                          "bar is over sensory cell types, which have no cell body measurement.",
                          "The LARVA and EMBRYO facets are transcriptome-only (GSE134722,",
                          "first-instar larval brain; GSE202987 stage 16 whole embryo), elav+",
                          "neurons at the same 2,817 UMI: there is no larval or embryonic",
                          "connectome, so neither carries a connectome bar or a rank agreement.",
                          "The embryo bar is the one arm where 2,817 UMI keeps a much smaller",
                          "share of cells (20.9% against the larva's 60.2%), and its magnitude is",
                          if (is.finite(.devfold))
                            sprintf("depth-fragile: it moves %.1f-fold between 800 and 2,817 UMI.",
                                    .devfold)
                          else "depth-fragile across the range swept.",
                          "Its DIRECTION is firm: stage 12 reads zero at every depth swept, so",
                          "depth selection inflates a non-zero rate rather than creating one.",
                          "FAFB is a brain volume, so its bars are absent from the nerve cord.",
                          "Under each transcriptome bar is that rule's RANK agreement with the",
                          "connectome over the region's populations. NO REGION IS",
                          "OUT-OF-SAMPLE for the level: the gene was chosen from a search",
                          "scored on all three regional rates. The rank agreements were not",
                          "the selection criterion, and the mechanism is independent of both.")) +
    theme_house(legend = "bottom") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          strip.text = element_text(hjust = 0.5), strip.clip = "off",   # 'embryo' is wider than its one-bar facet
          panel.spacing.x = grid::unit(.pu(4), "pt"))
  attr(p, "stats") <- list(d = d, rho = rho_d, rr = rr, tr = tr)
  p
}

#' NA-safe TRUE test, as `isTRUE()` is not vectorised.
isTRUE_or_false <- function(x) !is.na(x) & x

# ---------------------------------------------------------------------------
# S4(h): one example neuron of each of the two most DCV-rich brain and nerve-cord afferent types of (g),
# with the locations of all detected NP-DCVs as dots on the mesh, scaled by detection size, and an
# independent scale bar for each.
#   types   -- ranked on the BANC axonal cut's own type medians (data/thresholds/cell_dcv_threshold_banc.rds);
#              region = where most of the type's neurons are annotated. Brain CB4246
#              (84.8 per um3) and SNcb01 (71.4); nerve cord SNabg11 (120.4, the top type) and SAxx02 (106.3).
#   neuron  -- pinned to the record in SENS_EX_DCV (right side, most input + output connections when first picked).
#   DCVs    -- NP-DCVs (the active NP-DCV call, settings/np_dcv_source.csv), on a grey mesh;
#              SENS_EX_DCV is written on O2 by O2 script fig5_bouton_insets.py, whose rule is printed in its docstring.
#   EM inset -- one bouton of each neuron, by the same script: SENS_EX_EM (PNGs) and SENS_EX_BOUTON (site, masks, presynapses).
SENS_EX_DCV <- "data/derived/presynapse/sensory_example_np_dcv_banc.csv.gz"
SENS_EX_EM <- "data/banc/sensory_bouton_em"
SENS_EX_BOUTON <- "data/derived/presynapse/sensory_example_bouton_em_coords.csv"
SENS_EX_PRESYN <- "data/derived/presynapse/sensory_example_presynapses_banc.csv.gz"   # every presynaptic site, drawn in red on the mesh
# View geometry, in saved inches (x 0.625 on the page). The panel is a strip of four views across the page: in each,
# the name band, the neuron's mesh cropped to its own extent (a square of the larger extent would leave the flat
# neurons as thin lines in empty squares), and under it the EM disc of one bouton. Every view has the same height, so
# the four discs sit on one line.
SB_SLOT <- 1          # of the page: the strip is a full-width row
SB_EM_IN <- 1.62      # EM disc diameter (~1.0 in on the page)
SB_GAP_IN <- 0.10     # between the mesh box and the disc
SB_BAND_IN <- 0.30    # two-line name band above the mesh, with the scale bar at its right
SB_HCAP_IN <- 1.15    # the mesh box's height; a tall neuron is scaled to fit it
SB_MARGIN_PT <- c(t = 3, r = 5, b = 3, l = 5)   # per view

sensory_example_types <- function() {
  st <- cell_dcv_sensory_threshold("banc")$sensory_types
  st <- st[st$dcv_rich & !grepl("_cut$", st$cell_type), ]
  vnc <- vapply(st$cell_type, function(ct) mean(banc.meta.all$region[banc.meta.all$cell_type %in% ct] %in% "ventral_nerve_cord"), 0)
  st <- st[order(-st$f), ]
  # the top two per region (four neurons, the second top for brain
  # and for vnc"), ordered brain 1, nerve cord 1, brain 2, nerve cord 2 so a 2-column grid reads
  # brain left, nerve cord right, rank down
  b <- st[vnc[st$cell_type] < 0.5, ][1:2, ]; v <- st[vnc[st$cell_type] > 0.5, ][1:2, ]
  data.frame(cell_type = c(b$cell_type[1], v$cell_type[1], b$cell_type[2], v$cell_type[2]),
             where = rep(c("central brain", "nerve cord"), 2), f = c(b$f[1], v$f[1], b$f[2], v$f[2]))
}

panel_sensory_examples <- function() {
  if (!exists("si_gallery_neurons")) suppressMessages(source("R/figures/si_dcv_rich_gallery.R"))
  ty <- sensory_example_types()
  nn <- si_gallery_neurons(data.frame(cell_type = ty$cell_type, basis = "axon"))
  # The neurons are pinned to the record once SENS_EX_DCV exists: BANC's synapse counts move with each meta
  # refresh, so the "most connections" rule re-picks (e.g. CB4246's exemplar root changed) and
  # a presentation-only rebuild would swap a neuron. The recorded neuron of a type is kept, and said so; delete the
  # file to re-pick.
  if (file.exists(SENS_EX_DCV)) {
    rec <- unique(readr::read_csv(SENS_EX_DCV, show_col_types = FALSE, col_types = readr::cols(root_id = "c"),
                                  col_select = c("cell_type", "root_id")))
    k <- match(nn$cell_type, rec$cell_type); moved <- !is.na(k) & rec$root_id[k] != nn$root_id
    if (any(moved)) {
      message("panel_sensory_examples: kept the recorded neuron for ", paste(sprintf("%s (%s; the rule now picks %s)",
              nn$cell_type[moved], rec$root_id[k[moved]], nn$root_id[moved]), collapse = ", "))
      mm <- banc.meta.all[match(rec$root_id[k[moved]], as.character(banc.meta.all$root_id)), ]
      nn$root_id[moved] <- rec$root_id[k[moved]]
      nn$n_syn[moved] <- dplyr::coalesce(as.numeric(mm$input_connections), 0) + dplyr::coalesce(as.numeric(mm$output_connections), 0)
    }
  }
  if (!file.exists(SENS_EX_DCV)) stop(SENS_EX_DCV, " is absent -- run O2 script fig5_bouton_insets.py on O2")
  dcv <- readr::read_csv(SENS_EX_DCV, show_col_types = FALSE, col_types = readr::cols(root_id = "c"))
  if (!setequal(unique(dcv$root_id), nn$root_id))
    stop(SENS_EX_DCV, " holds neurons ", paste(unique(dcv$root_id), collapse = ", "), " but the rule now picks ",
         paste(nn$root_id, collapse = ", "), " -- delete it and re-run to rewrite it")
  bouton <- readr::read_csv(SENS_EX_BOUTON, show_col_types = FALSE, col_types = readr::cols(root_id = "c", group_id = "c"))
  if (!setequal(unique(bouton$root_id), nn$root_id))
    stop(SENS_EX_BOUTON, " holds other neurons than the panel draws -- re-run O2 script fig5_bouton_insets.py on O2")
  presyn <- readr::read_csv(SENS_EX_PRESYN, show_col_types = FALSE, col_types = readr::cols(root_id = "c"))
  if (!setequal(unique(presyn$root_id), nn$root_id))
    stop(SENS_EX_PRESYN, " holds other neurons than the panel draws -- re-run O2 script fig5_bouton_insets.py on O2")
  ds <- si_dataset()
  # The S2 house look: the neuron as its mesh (nat.ggplot, dark grey, rasterised) with its
  # NP-DCVs on top in `dcv_em` amber. Each mesh is rotated by the same project() as the DCVs and drawn with an identity
  # matrix, so the frames cannot part.
  # Second pass (presentation only):
  #  - no neuropil fill. Clipped by each view's own window it drew hard-edged grey rectangles with notches (CB4246,
  #    SNcb01) or a floating blob (SAxx02), so tiles differed by rendering, not by neuron. The views are neuron-scale.
  #  - DCVs at one glyph size per view, not sized by volume: the size had no key, and at SAxx02's wide window the
  #    volume-sized glyphs fused into one amber line over the axon. The glyph shrinks with the view (linear in 20 um / bar,
  #    0.05-0.2); no view is to scale for a ~50 nm vesicle anyway.
  #    Rejected: "show SAxx02's grey mesh between its DCVs". Its NP-DCVs tile the axon end to end, so at
  #    the 100 um view even the 0.1 glyph (~1 px at 300 dpi) covers the 1-2 px axon: the solid amber line is the data.
  #  - scale bar in the name band, top right, the same place in every view and never on the arbor; plain text with Greek
  #    mu (U+03BC, upright in Helvetica), no plaque (not the micro sign U+00B5, slanted in Helvetica, a
  #    white plaque visible only over neuropil, and an auto corner that put SNabg11's bar bottom-left.
  #  Rejected: one shared window per region or one zoom for all four. The neurons span ~10x in extent
  #  (SNcb01 ~40 um, SAxx02 ascends ~400 um), so a shared window leaves the small ones as specks; each view keeps its own
  #  window and says so with its own bar (an independent scale bar for each one).
  one <- function(i) {
    id <- nn$root_id[i]; reg <- if (ty$where[i] == "nerve cord") "vnc" else "brain"
    rot <- ds$rotations[[reg]]
    project <- function(v) t(rot[1:3, 1:3] %*% t(as.matrix(v)))
    # in micrometres
    msh <- ds$read_mesh(id, savedir = tempdir())   # streamed, not cached in the repo
    if (is.null(msh) || !length(msh)) stop("panel_sensory_examples: no mesh for ", id, " -- not falling back to the vertex cloud")
    nat::xyzmatrix(msh[[1]]) <- project(nat::xyzmatrix(msh[[1]])) / 1000
    v <- nat::xyzmatrix(msh[[1]])
    q <- dcv[dcv$root_id == id, ]
    p <- project(q[, c("x", "y", "z")]) / 1000
    dp <- data.frame(X = p[, 1], Y = p[, 2])
    pre_xy <- project(presyn[presyn$root_id == id, c("x", "y", "z")]) / 1000
    pre_dots <- data.frame(X = pre_xy[, 1], Y = pre_xy[, 2])
    # The view: the mesh window is the neuron's own extent plus 4% each side, scaled by k saved inches per um so it
    # fills the view's width unless that would make it taller than the mesh box (SB_HCAP_IN). The view's data frame is
    # the whole view at that scale: name band, mesh box, then the disc, each centred on the view.
    W_view <- .hx_w(SB_SLOT * PAGE_W) / SB_N_VIEWS - sum(SB_MARGIN_PT[c("l", "r")]) / 72
    xr <- range(v[, 1]); yr <- range(v[, 2]); Sx <- 1.08 * diff(xr); Sy <- 1.08 * diff(yr)
    k <- min(W_view / Sx, SB_HCAP_IN / Sy)
    band <- SB_BAND_IN / k; Wb <- W_view / k; dE <- SB_EM_IN / k; Wv <- Wb
    H_in <- SB_BAND_IN + SB_HCAP_IN + SB_GAP_IN + SB_EM_IN        # the same for every view
    Hv <- H_in / k
    x0 <- mean(xr) - Wb / 2                                       # the mesh centred in its box
    y_band <- mean(yr) + SB_HCAP_IN / k / 2                       # the band's floor = the mesh box's top
    y_top_view <- y_band + band
    xl <- c(x0, x0 + Wv); yl <- c(y_top_view - Hv, y_top_view)
    # a round length near a quarter of the mesh window, chosen per neuron (an independent bar each)
    steps <- c(5, 10, 20, 50, 100, 200)
    um <- steps[max(1, findInterval(Sx / 4, steps))]
    # One marker size per view, smaller in wider views so the dots do not fuse along the axon.
    dcv_size <- min(0.2, max(0.05, 0.15 * 20 / um))
    bx <- x0 + Wb - 0.02 * Wb; by <- y_band + band * 0.15        # bar low in the band at the box's right, label above it
    # The EM inset: a zoom into one bouton of each neuron, under the mesh, with a
    # leader from the bouton's ring to the disc's rim.
    site <- bouton[bouton$root_id == id & bouton$mark == "site", ]
    stopifnot(nrow(site) == 1)
    sxy <- project(site[, c("x_nm", "y_nm", "z_nm")]) / 1000
    best <- list(c = c(mean(xl), yl[1] + dE / 2), r = dE / 2)
    em <- png::readPNG(file.path(SENS_EX_EM, sprintf("em_inset_%s.png", ty$cell_type[i])), native = TRUE)
    # the leader runs from the bouton's ring to the disc's rim
    u <- (best$c - sxy[1, ]) / sqrt(sum((best$c - sxy[1, ])^2))
    rim <- best$c - u * best$r * 0.98
    g <- ggplot() +
      # the mesh in dark grey, so it still reads where the NP-DCVs are dense
      ggrastr::rasterise(nat.ggplot::geom_neuron(x = msh, cols = rep(house_col("mark_dark"), 2),
                                                 rotation_matrix = diag(4), alpha = 1, show.legend = FALSE), dpi = 300) +
      ggrastr::rasterise(geom_point(data = dp, aes(X, Y), colour = paper_col("dcv_em"), alpha = 0.6, stroke = 0,
                                    shape = 16, size = dcv_size, show.legend = FALSE), dpi = 300) +
      ggrastr::rasterise(geom_point(data = pre_dots, aes(X, Y), colour = paper_col("presynapse"), stroke = 0,
                                    shape = 16, size = dcv_size, show.legend = FALSE), dpi = 300) +
      annotate("segment", x = sxy[1, 1], xend = rim[1], y = sxy[1, 2], yend = rim[2], colour = house_col("ink"), linewidth = 0.25) +
      annotate("point", x = sxy[1, 1], y = sxy[1, 2], shape = 1, size = 1.6, stroke = 0.35, colour = house_col("ink")) +
      annotation_raster(em, xmin = best$c[1] - best$r, xmax = best$c[1] + best$r, ymin = best$c[2] - best$r, ymax = best$c[2] + best$r) +
      annotate("segment", x = bx - um, xend = bx, y = by, yend = by, colour = house_col("ink"), linewidth = 0.6,
               lineend = "butt") +
      annotate("text", x = bx, y = y_band + band * 0.40, label = paste0(um, "\u00a0\u03bcm"), hjust = 1, vjust = 0,
               size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")) +
      # the type name drawn IN the view: a title is stripped from the `_main` asset
      annotate("text", x = x0, y = y_top_view, label = sprintf("%s\n%s", ty$cell_type[i], ty$where[i]), lineheight = 0.9,
               hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")) +
      coord_equal(xlim = xl, ylim = yl, expand = FALSE) +
      theme_void(base_family = "Helvetica") + theme(legend.position = "none")
    attr(g, "h_in") <- H_in
    attr(g, "mesh_in") <- c(w = Sx * k, h = Sy * k)
    g
  }
  # One row, brain types first, then nerve cord (each region in rank order); the views share one height
  ord <- c(which(ty$where == "central brain"), which(ty$where == "nerve cord"))
  SB_N_VIEWS <- length(ord)
  views <- lapply(ord, one)
  h_in <- vapply(views, attr, 0, "h_in")
  p <- patchwork::wrap_plots(views, nrow = 1) &
    ggplot2::theme(plot.margin = do.call(ggplot2::margin, as.list(unname(SB_MARGIN_PT))))
  attr(p, "h_in") <- max(h_in) + sum(SB_MARGIN_PT[c("t", "b")]) / 72
  message("panel_sensory_examples: mesh boxes (saved in) ", paste(sprintf("%s %.2f x %.2f", ty$cell_type[ord],
          vapply(views, function(g) attr(g, "mesh_in")[["w"]], 0), vapply(views, function(g) attr(g, "mesh_in")[["h"]], 0)), collapse = "; "))
  attr(p, "examples") <- cbind(ty, nn[, c("root_id", "n_syn", "n_type")], n_np_dcv = as.integer(table(dcv$root_id)[nn$root_id]))
  p
}

# Figure 5b: the top cell_sub_class
# entries with the highest median DCV density scores, and show their distributions, i.e. a violin plot with points
# shown"). Replaces the stream lollipop. Unit of the violin: the individual sensory neuron's axonal DCV density
# (same quantity and threshold as (a)); one violin per BANC cell_sub_class, the top `top_n` by median among
# sub-classes with >= `min_n` neurons; points are neurons (jittered, thinned to `max_pts` per violin so a sub-class
# of thousands stays readable; the violin and the median use all of them). Colour: the sub-class's cell function.
panel_sensory_subclass <- function(pt, min_n = 10, top_n = 12, max_pts = 150) {
  nn <- attr(pt, "neurons"); stopifnot(!is.null(nn))
  t <- cell_dcv_sensory_threshold("banc")
  m <- banc.meta.all
  idc <- intersect(c("banc_888_id", "root_id", "banc_root_id", "id"), names(m))
  if (!"cell_sub_class" %in% names(m)) stop("panel_sensory_subclass: banc.meta.all has no cell_sub_class")
  hit <- vapply(idc, function(cn) sum(as.character(m[[cn]]) %in% nn$id), 0)
  jc <- names(which.max(hit)); message("panel_sensory_subclass: ", sum(nn$id %in% as.character(m[[jc]])), " of ", nrow(nn), " neurons joined on ", jc)
  if (max(hit) < 0.9 * nrow(nn)) warning("panel_sensory_subclass: only ", max(hit), " of ", nrow(nn), " neurons matched the meta on ", jc)
  nn$sub <- as.character(m$cell_sub_class[match(nn$id, as.character(m[[jc]]))])
  nn$cls <- as.character(m$cell_class[match(nn$id, as.character(m[[jc]]))])
  nn$cf <- as.character(m$cell_function[match(nn$id, as.character(m[[jc]]))])
  nn <- nn[!is.na(nn$sub) & nzchar(nn$sub) & is.finite(nn$f) & nn$f > 0, ]
  g <- nn %>% dplyr::group_by(sub) %>%
    dplyr::summarise(med = stats::median(f), n = dplyr::n(), cls = names(sort(table(cls), decreasing = TRUE))[1],
                     cf = { v <- cf[!is.na(cf) & nzchar(cf)]; if (length(v)) names(sort(table(v), decreasing = TRUE))[1] else NA_character_ },
                     .groups = "drop") %>%
    dplyr::filter(n >= min_n) %>% dplyr::arrange(dplyr::desc(med)) %>% utils::head(top_n)
  d <- nn[nn$sub %in% g$sub, ]
  # Readable names: BANC's raw sub-class strings carried jargon ("md", "orphan", "ppk") and
  # one repeated itself ("thorax thoracic abdominal segmental sensory"). Spelled out here; n in house spacing.
  .sub_name <- function(x) {
    x <- gsub("_", " ", x); x <- sub(" neurons?$", "", x)
    x <- sub("^thorax thoracic abdominal segmental sensory$", "thoracic-abdominal segmental", x)
    x <- gsub("\\bppk\\b", "ppk+ multidendritic", x); x <- gsub("\\bmd\\b", "multidendritic", x)
    x <- gsub("\\borphan\\b", "unclassified", x)
    x <- sub("^hind leg taste bristle tactile$", "hind leg taste bristle (tactile)", x)
    x
  }
  lv <- rev(g$sub); nice <- .sub_name(g$sub)
  # non-breaking spaces inside "(n = k)" so a wrap never splits it
  lab <- setNames(stringr::str_wrap(sprintf("%s (n\u00a0=\u00a0%s)", nice, format(g$n, big.mark = ",", trim = TRUE)), 26), g$sub)
  d$sub <- factor(d$sub, lv)
  set.seed(1)
  pts <- do.call(rbind, lapply(split(d, d$sub), function(z) z[sample(nrow(z), min(nrow(z), max_pts)), ]))
  # Fill = modality, the grouping of (a) and (d). The fill does not look cell_class up in
  # the palette, where no class matched, so every violin fell back to grey without a word while the sidecar said
  # "Colour = the sub-class's cell class". The sub-class's commonest cell_function, grouped by .aw_group().
  if (!exists(".aw_group")) source("R/figures/panels_afferent_wiring.R")
  g$grp <- .aw_group(g$cf)
  if (any(is.na(g$cf))) warning("panel_sensory_subclass: no cell_function for ", paste(g$sub[is.na(g$cf)], collapse = ", "),
                                " -- filled as 'other'", call. = FALSE)
  keys <- setNames(.aw_cols()[g$grp], g$sub)
  message("panel_sensory_subclass modalities: ", paste(sprintf("%s = %s", g$sub, g$grp), collapse = " | "))
  p <- ggplot(d, aes(f, sub, fill = sub)) +
    # percentile guides of the per-neuron sensory distribution (as (a)), only those inside the drawn range, and the
    # house threshold line (as (a): dashed gold-brown)
    percentile_layers(nn$f[nn$f > 0], pcts = PCTS[dplyr::between(stats::quantile(nn$f[nn$f > 0], PCTS / 100, names = FALSE),
                                                                min(d$f), max(d$f))], size = pt_size(HOUSE_PT$dense)) +
    threshold_vline(t$threshold) +
    geom_violin(alpha = 0.6, scale = "width", linewidth = 0.25, colour = house_col("ink")) +
    geom_point(data = pts, aes(f, sub), position = position_jitter(height = 0.18, width = 0, seed = 1), size = 0.5, alpha = 0.55,
               colour = house_col("ink"), inherit.aes = FALSE, stroke = 0) +
    stat_summary(fun = stats::median, geom = "point", shape = 21, size = 1.6, fill = "white", colour = house_col("ink"), stroke = 0.4) +
    scale_fill_manual(values = keys, guide = "none") +
    scale_y_discrete(labels = lab) +
    scale_x_log10(expand = expansion(mult = c(0.02, 0.05)), labels = .hx_log_labels) + logticks_paper("b") +
    labs(x = "axonal DCVs per \u03bcm\u00b3", y = NULL,
         title = sprintf("Sensory sub-classes with the most DCV-dense afferents (top %d, >= %d neurons)", nrow(g), min_n),
         subtitle = paste("One violin per BANC cell sub-class: the distribution of its neurons' axonal DCV density, with a sample of neurons as points",
                          sprintf("(at most %d per sub-class); white dot, median; dashed, the DCV-rich threshold; dotted, percentiles of all sensory neurons. Colour = the sub-class's modality, as in (a).", max_pts))) +
    theme_house(legend = "none")
  attr(p, "stats") <- list(title = "Sensory cell sub-classes ranked by median neuron axonal DCV density, BANC",
    lines = c(sprintf("Sub-classes with >= %d neurons: %d; top %d drawn.", min_n, sum(table(nn$sub) >= min_n), nrow(g)),
              sprintf("Threshold %.3f. Points thinned to %d per sub-class; violins and medians use every neuron.", t$threshold, max_pts)),
    table = as.data.frame(g))
  p
}

# The afferent type distribution's saved height: the names stand above the curve as a rotated row, and the panel
# shares its row with the afferent wiring scatter, so it takes that panel's height (AW_H, ~1.7 in drawn). The names
# are set at the dense 5 pt so their row is narrow enough to stand over the tail of the curve, not its shoulder.
if (!exists("AW_H")) source("R/figures/panels_afferent_wiring.R")
SENSORY_TYPES_BANC_H <- AW_H
SENSORY_TYPES_BANC_HEADROOM <- 1.12
SENSORY_TYPES_BANC_NAME_PT <- HOUSE_PT$dense
SENSORY_PCTS <- c(50, 75, 95, 99)   # percentile guides (house brackets; 1st-25th sit off the drawn axis or crowd it)
SENSORY_TYPES_BANC_SLOT <- 8 / 12 * PAGE_W   # shares its row with the afferent wiring scatter at 4/12

#' Save (b) so its x axis meets (a)'s: (a) carries its key under the axis and (b) none, so at one h_main (b)'s plot area
#' ran ~14 pt lower. (b) is saved once, its plot-area bottom read from the _geom.json
#' sidecar, and re-saved shorter by the difference.
.save_subclass_aligned <- function(ps, h_a) {
  geo <- function(nm) jsonlite::read_json(file.path("figures", "figure_1", "links", paste0(nm, "_main_geom.json")))
  ga <- geo("cell_dcv_sensory_peptidergic_types_banc")
  save_panel(ps, "cell_dcv_sensory_subclass_banc", .hx_w(4 / 12 * PAGE_W), h_a + 1, fig = "figure_1", h_main = h_a)
  gb <- geo("cell_dcv_sensory_subclass_banc")
  h_b <- h_a - (ga$h_in - ga$bottom) + (gb$h_in - gb$bottom)
  save_panel(ps, "cell_dcv_sensory_subclass_banc", .hx_w(4 / 12 * PAGE_W), h_b + 1, fig = "figure_1", h_main = h_b)
  invisible(h_b)
}

build_sensory_examples_panel <- function() {
  # The strip of four example afferents, saved for a full-width row. The neurons are those recorded in SENS_EX_DCV
  # (panel_sensory_examples).
  pe <- panel_sensory_examples()
  # one row of four views; the height is the views' common height (panel_sensory_examples)
  w <- .hx_w(SB_SLOT * PAGE_W)
  h <- attr(pe, "h_in")
  save_panel(pe, "cell_dcv_sensory_examples_banc", w, h, fig = "figure_1", h_main = h)
  write_stat_sidecar(file.path("figures", "figure_1", "links", "cell_dcv_sensory_examples_banc"),
                     "Example neurons of the most DCV-rich brain and nerve-cord afferent types, with an EM inset at one bouton",
                     c("Types ranked on the BANC axonal cut's type medians (data/thresholds/cell_dcv_threshold_banc.rds), all detections per um3 of axon.",
                       "Neuron: right side, most input + output connections. Dots: every NP whole-cell detection (fig3final flags), one glyph size per view (not to scale).",
                       "Inset: the axonal NP-DCV with a presynapse within 1 um and the most axonal NP-DCVs within 1 um (3D); the section near it holding a presynapse with the most NP-DCV profiles; 2 um field (O2 script fig5_bouton_insets.py).",
                       "Inset masks: filled, NP-DCV profiles on the drawn section; dashed outlines, the neuron's NP-DCVs on the sections immediately above and below that the drawn section does not cut (ASB 2026-11-09)."),
                     attr(pe, "examples"))
  invisible(pe)
}

build_figure5_sensory_row <- function(with_subclass = FALSE) {
  # (a) only, without the rest of build_peptidergic_class_panels. The sub-class violins are not on figure 5;
  # `with_subclass = TRUE` still writes their assets, which no page draws.
  pt <- panel_sensory_peptidergic("banc", slot_in = SENSORY_TYPES_BANC_SLOT, y_headroom = SENSORY_TYPES_BANC_HEADROOM,
                                  name_pt = SENSORY_TYPES_BANC_NAME_PT)
  save_panel(pt, "cell_dcv_sensory_peptidergic_types_banc", .hx_w(SENSORY_TYPES_BANC_SLOT), SENSORY_TYPES_BANC_H + 1,
             fig = "figure_1", h_main = SENSORY_TYPES_BANC_H)
  st <- attr(pt, "stats")
  write_stat_sidecar(file.path("figures", "figure_1", "links", "cell_dcv_sensory_peptidergic_types_banc"), st$title, st$lines, st$table)
  if (!with_subclass) return(invisible(list(pt)))
  ps <- panel_sensory_subclass(pt)
  .save_subclass_aligned(ps, SENSORY_TYPES_BANC_H)
  st <- attr(ps, "stats")
  write_stat_sidecar(file.path("figures", "figure_1", "links", "cell_dcv_sensory_subclass_banc"), st$title, st$lines, st$table)
  invisible(list(pt, ps))
}

# Trio and amon rho over the 30 thinning draws, read from the table so the text cannot drift from it. The last
# line of the return says whether the two rules' ranges overlap, computed rather than asserted.
.thinning_range_lines <- function(f = "data/derived/single_cell/trio_thinning_stability.csv") {
  draws <- read.csv(f, stringsAsFactors = FALSE)
  one_rule <- function(region, rule) draws[draws$region == region & draws$rule == rule, ]
  regions <- c("nerve cord", "central brain", "optic lobe")
  lines <- vapply(regions, function(region) {
    trio <- one_rule(region, "trio >=2"); amon <- one_rule(region, "amon")
    sprintf("  %-13s trio %+.3f [%+.3f,%+.3f]   amon %+.3f [%+.3f,%+.3f]", region,
            trio$rho_median, trio$rho_min, trio$rho_max, amon$rho_median, amon$rho_min, amon$rho_max)
  }, character(1), USE.NAMES = FALSE)
  separated <- vapply(regions, function(region)
    one_rule(region, "trio >=2")$rho_min > one_rule(region, "amon")$rho_max, logical(1))
  c(lines, sprintf("The trio's range lies above amon's in %d of %d regions.", sum(separated), length(regions)))
}

build_peptidergic_class_panels <- function() {
  # Figure 2(a), the merged region panel, built here so a rebuild regenerates the asset rather than
  # keeping a hand-made one
  # old file. Full-page slot, so the PANEL_SCALE contract fixes the width at PAGE_W / 0.625;
  # h_main is the stripped height the page draws (the draft keeps title + subtitle above it).
  # Half width (fig 2, a and b in one row). The PANEL_SCALE contract
  # fixes the saved width at slot / 0.625, so a slot change is a RE-save, never a re-slot --
  # re-slotted alone it would draw at 10.96 x 0.625 inside a 3.42 in box. h_main 2.7 -> 2.6 so
  # this panel does not set the shared row's height: the cachero scatter beside it needs the
  # room more, having 32 repelled labels.
  # Twelve bars in three facets do not need much depth, and row one is what pays for the bottom of the page.
  p0 <- panel_dcv_rich_by_region()
  if (!is.null(p0)) {
    # axis_one_line: "DCV-rich (%)" wrapped to two lines on the `_main` asset, which at this
    # height left the rotated title taller than the plot area it labels.
    # Height matches its row neighbour (a has the space): row 1's
    # height is max() over the row, so matching uses space the row already occupies. Four bars per
    # facet with the numbers printed above them lose whitespace, not resolution, when shorter.
    save_panel(p0, "soma_dcv_rich_by_region_combined", .hx_w(PAGE_W / 2), 4.25,
               fig = "figure_1", h_main = 2.85, axis_one_line = TRUE)   # 2.85: x-axis line level with S5(c)'s
    # The sidecar carries the numbers the legend quotes, and it is built from the objects the
    # panel drew rather than re-read, so a drawn bar and a quoted number cannot drift apart.
    s0 <- attr(p0, "stats")
    .g <- function(reg, meas) {
      v <- s0$d$pct[as.character(s0$d$region) == reg & as.character(s0$d$measure) == meas]
      if (!length(v) || is.na(v[1])) NA_real_ else v[1]
    }
    .rho <- function(reg) {
      v <- s0$rho$rho[as.character(s0$rho$region) == reg]
      if (!length(v)) NA_real_ else v[1]
    }
    .cens <- function(reg_key, ds) {
      v <- s0$rr$frac_rich_celltype_median[s0$rr$region == reg_key & s0$rr$dataset == ds]
      if (!length(v)) NA_real_ else 100 * v[1]
    }
    write_stat_sidecar(
      file.path("figures", "figure_1", "links", "soma_dcv_rich_by_region_combined"),
      "DCV-rich rate by region: two connectomes, the afferent cell model, and the dimm-switch rule",
      c("THE RULE is the SWITCH TERM (amon alone and the processing trio are the alternatives)",
        "-- Nplp1 detected after thinning every atlas",
        "to a common 2,817 UMI. The trio is still computed and its best form travels in",
        "data/derived/single_cell/cord_rule_transfer.csv as an unchosen audit row, because the comparison",
        "between the two IS the argument.",
        "",
        "WHY. The trio measures CAPACITY, and capacity is regionally flat -- 7B2 is detected in",
        "88.7% of adult central-brain cells and 79.2% of optic cells at matched depth -- so it",
        "cannot explain a regional difference. Nplp1 measures whether the dimm-driven regulated-secretory",
        "programme is RUNNING: it is a direct dimm target (col > ap/eya > dimm > Nplp1; Gabilondo",
        "2016 PMID 27148744, Stratmann 2017 PMID 28414802), and dimm is near-absent in the adult",
        "optic lobe and sufficient, when misexpressed, to build dense-core vesicles in",
        "photoreceptors that have none.",
        "",
        "VINTAGE WARNING: the EM percentages typed into the prose below (24.7, 18.7, 6.4 and the",
        "mean |error| figures) are the pre-pin rates. The table further down is the pin (BANC 18.6, 13.1, 2.5). Do not quote the prose.",
        "",
        "THE HONEST TRADE, because it goes both ways. Against the trio at the same depth and the",
        "same populations, the switch term wins on LEVEL and loses on RANK in every region",
        "(pre-pin values, see the vintage warning; quote no fold from them):",
        "  level, mean |error| vs EM   trio 11.16 pts  ->  Nplp1 1.54 pts",
        "  rank agreement  cord  +0.772 -> +0.727 | brain +0.377 -> +0.349 | optic +0.500 -> +0.400",
        "That is the expected shape and not a defect: rank within a region is a CAPACITY gradient,",
        "which the trio measures better, while the level between regions is set by the SWITCH.",
        "Per-region level comparisons are deliberately not printed: write",
        "Nplp1 against the trio on level only, never as a regional readout or a fold.",
        "",
        "WHAT THIS RULE IS NOT. Nplp1 does NOT mark peptidergic cell types. Of 196 transcriptome",
        "cell types expressing another neuropeptide only 43% express Nplp1, all 20 ORN types",
        "express neuropeptides and none is Nplp1-positive, and across the 106 types with both an",
        "EM measure and a transcriptome its rank agreement with DCV density is Z +0.22, p 0.83",
        "(positive in 2 of 5 atlas arms, against the trio's 5 of 5 at p 0.0025). This bar is a",
        "REGIONAL rate from a switch reporter; the cell-type question is a different one and this",
        "panel does not answer it.",
        "",
        sprintf("%-14s %11s %11s %11s %13s %8s", "region", "FAFB cell body", "FAFB aff.",
                "BANC cell body", "transcriptome", "rho"),
        # Every region the panel drew, taken from the data rather than hardcoded -- otherwise a
        # new facet is absent from the file that documents the panel, which is how the larval arm
        # would go unrecorded once the NA case above is handled.
        #
        # s0$d, not d. This runs inside build_peptidergic_class_panels(), where the panel's data
        # is reachable only as attr(p0, "stats")$d -- there is no local `d` here, and referring to
        # one gives "$ operator is invalid for atomic vectors" (it resolves to the `d` in
        # save_panel's caller chain or fails). Using the carried attribute is also the point of
        # the convention: the sidecar documents what the panel drew, not what a re-read produces.
        paste(vapply(levels(droplevels(factor(s0$d$region))), function(r)
          # Every cell NA-guarded: the BANC-soma, transcriptome and rho fields can be NA, so
          # because the three original regions always have them; the larval arm has a
          # transcriptome bar only, so unguarded they print "NA%" and "%+8.2f" on an NA rho is
          # not a number at all. "--" is the file's existing convention for a measure a region
          # does not have.
          sprintf("%-14s %10s %10s %10s %12s %8s",
                  r,
                  ifelse(is.na(.g(r, "FAFB cell body")), "--", sprintf("%.1f%%", .g(r, "FAFB cell body"))),
                  ifelse(is.na(.g(r, "FAFB afferent")), "--", sprintf("%.1f%%", .g(r, "FAFB afferent"))),
                  ifelse(is.na(.g(r, "BANC cell body")), "--", sprintf("%.1f%%", .g(r, "BANC cell body"))),
                  ifelse(is.na(.g(r, "transcriptome")), "--", sprintf("%.1f%%", .g(r, "transcriptome"))),
                  if (length(.rho(r)) != 1 || is.na(.rho(r))) "--" else sprintf("%+.2f", .rho(r))),
          character(1)), collapse = "\n"),
        "",
        "HISTORICAL, the amon -> trio step (2026-09-21), kept because it is why the trio was",
        "adopted and therefore why its failure is informative. Neither rule is drawn now.",
        "  rank agreement  cord +0.62 -> +0.77 | central brain +0.20 -> +0.38 | optic +0.13 -> +0.50",
        "  level           cord 15.6% -> 12.2% | central brain 20.8% -> 24.8% | optic 32.9% -> 33.3%",
        "The ORDERING improved in all three regions, which is what recommended the trio. The",
        "LEVEL improved only in the central brain, got worse in the cord, and left the optic-lobe",
        "level error unrepaired -- and that residual is what the switch term addresses.",
        "",
        "IS THAT THE THINNING DRAW? For the TRIO and amon, no -- measured below. For Nplp1 the",
        "30-draw sweep has NOT been run, so its drawn rho is a single seed-1 draw and its",
        "stability is UNMEASURED rather than established. Its LEVEL is stable to +/-0.05 pts over",
        "20 draws; the rank agreement is the untested quantity.",
        "The trio/amon comparison that follows: the rho drawn is the seed-1 draw; over 30 draws",
        "(data/derived/single_cell/trio_thinning_stability.csv) the medians and ranges are",
        .thinning_range_lines(),
        "The drawn cord rho is at the top of its range and the drawn brain rho is near its median.",
        "amon's optic-lobe rho crosses zero across draws; the trio's does not cross zero anywhere.",
        "",
        "ONE OPTIC RATE (ASB, 2026-09-21). The optic DCV-rich rate existed in this pipeline as",
        "four numbers -- 0.8% (FAFB census rule), 5.1% (BANC census rule), 6.1% (neuron-weighted",
        "over 525 named BANC types) and 9.2% (unweighted over the 40 types the transcriptome",
        "covers). The bar drawn and the rho printed under it were computed against different",
        "observed sets. Both cell body bars are now the PER-NEURON rate on each connectome's own",
        "threshold, from data/derived/single_cell/dcv_rich_region_rates.csv, which is the same quantity",
        "the rho's target uses. BANC is the reference connectome because it is the only one",
        "carrying all three regions, so brain, cord and optic share one threshold.",
        sprintf("  BANC thresholds: one value, %.6g. FAFB: %.6g.",
                s0$rr$threshold[s0$rr$dataset == "BANC"][1],
                s0$rr$threshold[s0$rr$dataset == "FAFB"][1]),
        "  For reference, the paper's CELL-TYPE-MEDIAN census rule on the same neurons:",
        sprintf("    BANC optic %.1f%% | central brain %.1f%% | nerve cord %.1f%%",
                .cens("optic_lobe", "BANC"), .cens("central_brain", "BANC"),
                .cens("ventral_nerve_cord", "BANC")),
        sprintf("    FAFB optic %.1f%% | central brain %.1f%%",
                .cens("optic_lobe", "FAFB"), .cens("central_brain", "FAFB")),
        "  The census rule runs LOWER in every region, by 1.1-1.5 points across BANC's three",
        "  and by 2.5 (central brain) and 0.5 (optic) in FAFB. Its denominator is a DIFFERENT",
        "  set rather than a subset -- BANC's annotated counts sit below the scored-soma counts",
        "  and FAFB's sit above them -- which is why it is not the bar here.",
        "",
        "DENOMINATORS. Cell body bars: neurons with a scored cell body DCV density in that region",
        paste0("  (", paste(sprintf("%s %s n=%s", s0$rr$dataset, s0$rr$region,
                                    format(s0$rr$n_neurons, big.mark = ",")),
                            collapse = "; "), ")."),
        "  Afferent bar: an UNWEIGHTED rate over sensory cell types -- an afferent cell body is",
        "  peripheral, so the cell model calls a type rich, never an individual neuron.",
        "  Transcriptome bar: cell-weighted over the cells deep enough to thin.",
        "",
        "Sources: data/derived/single_cell/dcv_rich_region_rates.csv (R/analysis/population_dcv_rich_fraction.R)",
        "         data/derived/single_cell/cord_rule_transfer.csv (python/single_cell/three_region_rule_calibration.py)",
        "         data/derived/single_cell/trio_rule_forms.csv -- the two rejected detection forms",
        "         data/derived/single_cell/trio_thinning_stability.csv -- rho across 30 thinning draws"),
      table = as.data.frame(s0$tr[, c("apply_region", "rule_gene", "n_populations", "n_cells",
                                      "predicted_frac_cellweighted", "predicted_frac_pooled",
                                      "observed_frac_pooled", "observed_frac_neuronweighted",
                                      "observed_region_rate", "rho_pred_vs_observed",
                                      "mean_abs_error")]))
  }
  # Both connectomes; placement of the BANC one is an editorial call (BANC main,
  # FAFB supplement is the house default), so both assets are written and the page picks.
  p2s <- lapply(c(fafb = "fafb", banc = "banc"), function(ds)
    tryCatch(panel_sensory_peptidergic(ds), error = function(e) {
      warning("panel_sensory_peptidergic(", ds, ") FAILED, asset not written: ", conditionMessage(e),
              call. = FALSE); NULL }))
  # Label spacing is panel height / number of names. The stagger (`step`) is in data units and
  # the y scale is free, so the lollipop band always fills the panel: more names need more
  # height (or a second label column), not a smaller `step`.
  for (ds in names(p2s)) if (!is.null(p2 <- p2s[[ds]])) {
    # h_main 2.5: the panel names only ~14 types, stacked in the right third.
    nm <- paste0("cell_dcv_sensory_peptidergic_types_", ds)
    # BANC is figure 5(a), 8/12 of row 1 beside (c) (build_figure5_sensory_row() is its producer)
    if (ds == "banc") { build_figure5_sensory_row(); next }
    save_panel(p2, nm, .hx_w(PAGE_W), 4.0, fig = "figure_1", h_main = 2.5)
    st <- attr(p2, "stats")   # save_panel does not carry the stats sidecar
    if (!is.null(st))
      write_stat_sidecar(file.path("figures", "figure_1", "links", nm), st$title, st$lines, st$table)
  }
  if (!is.null(p2s$banc)) tryCatch(build_sensory_examples_panel(),
    error = function(e) warning("S4(h) example neurons NOT written: ", conditionMessage(e), call. = FALSE))
  invisible(p2s)
}
