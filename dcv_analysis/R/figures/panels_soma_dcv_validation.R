########################################################################
#### Figure 1 / supplement panels: validation of soma DCV predictions ####
########################################################################
# Soma DCV density distributions by super class, the fold-over-cut distribution,
# left-right and FAFB-BANC correlations, known-peptidergic dot plots and the
# DCV-rich threshold calibration (ROC, separation violins). Every panel is written
# once and parameterised over dataset (FAFB / BANC).
# Inputs: fafb.meta, banc.dcv (load_meta.R), data/thresholds/peptidergic_threshold.rds.
# Outputs: panel assets via save_panel() under figures/figure_N/links/.
# Usage:
#   source("R/startup/startup.R"); source("R/startup/load_meta.R")
#   source("R/figures/panels_soma_dcv_validation.R"); build_figure_2_panels()

suppressMessages({
  library(ggplot2); library(dplyr); library(scales)
})
if (!exists(".hx_scatter_box")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers


#' Standard dataset handle: one place that knows the FAFB/BANC column differences.
#' `density` is SOMA NP-DCV DENSITY, the metric the DCV-rich threshold is fitted on (thr$density_col_*), so
#' every panel here that draws the cut draws it on its own metric; `density_all` is the all-DCV soma density.
dcv_dataset <- function(which = c("fafb", "banc")) {
  which <- match.arg(which)
  if (which == "fafb") {
    if (!exists("fafb.meta")) stop("fafb.meta not loaded; source R/startup/load_meta.R first")
    list(name = "fafb", label = "FAFB", colour = unname(paper.cols[["fafb"]]),
         data = fafb.meta, density = dcv_rich_density_col("fafb"), density_all = "soma_dcv_density", id = "root_783")
  } else {
    if (!exists("banc.dcv")) stop("banc.dcv not loaded; source R/startup/load_meta.R first")
    list(name = "banc", label = "BANC", colour = unname(paper.cols[["banc"]]),
         data = banc.dcv, density = dcv_rich_density_col("banc"), density_all = "banc_soma_dcv_density", id = "banc_id")
  }
}

# PCTS, percentile_layers() and save_panel() live in R/startup/theme.R.

#' BANC glia with a scored nucleus: super_class "glia" rows shaped like banc.dcv.
.banc_glia_dcv <- function() {
  # The v2 soma export the BANC loader reads (banc.dcv.cache, R/startup/banc_load_meta.R), so glia
  # sit on the same metric as every neuron curve.
  if (!exists("banc.dcv.cache") || !file.exists(banc.dcv.cache))
    stop("the BANC v2 soma DCV export is not cached (banc.dcv.cache); source R/startup/load_meta.R")
  bg <- banc.meta.all %>%
    dplyr::filter(super_class %in% "glia") %>%
    dplyr::transmute(nuc = as.character(nucleus_id)) %>%
    dplyr::filter(!is.na(nuc), nuc != "", nuc != "0")
  pq <- .read_banc_dcv(banc.dcv.cache) %>%
    dplyr::transmute(nuc = nucleus_id, dens = dcv_density_score)
  g <- bg %>% dplyr::inner_join(pq, by = "nuc") %>%
    dplyr::filter(is.finite(dens), dens > 0)
  data.frame(super_class = "glia", dens = g$dens,
             banc_soma_dcv_density = g$dens)
}

# ---------------------------------------------------------------------------
# Panel: soma DCV density distribution by super_class (poster panel 4)
# ---------------------------------------------------------------------------
#' Soma DCV density per scored neuron, one row each, with a `super_class` and a `dens` column:
#' the population every super-class distribution draws (classes with fewer than 30 neurons
#' dropped, BANC glia added). Shared by panel_density_by_superclass() and
#' panel_fold_over_cut_distribution(), so the two cannot disagree on who is in a curve.
.sc_density_rows <- function(ds) {
  d <- ds$data
  d$dens <- d[[ds$density]]
  d <- d %>%
    filter(!is.na(dens), dens > 0, !is.na(super_class)) %>%
    # ascending_visceral_circulatory folds into visceral_circulatory (claude.md convention)
    mutate(super_class = sub("^ascending_visceral_circulatory$", "visceral_circulatory", super_class))

  # BANC only: add glia as a low-DCV contrast class (ASB, 2026-08-10). The loaders drop
  # glia, so they are joined from the raw per-nucleus parquet (nucleus ids as strings:
  # 17 digits lose precision as doubles). FAFB's exported meta has no glia rows.
  # Glia have no NP share (the triage network scored neuron DCVs only), so on the NP-DCV metric they cannot be drawn.
  if (identical(ds$name, "banc") && !identical(ds$density, ds$density_all)) {
    warning(".sc_density_rows(banc): glia have no NP-DCV share (np_dcv_soma_density_banc.csv.gz holds neurons only) -- ",
            "the glia curve is OMITTED from the soma NP-DCV density panels.", call. = FALSE)
  } else if (identical(ds$name, "banc")) {
    gl <- tryCatch(.banc_glia_dcv(), error = function(e) {
      warning("glia join FAILED (", conditionMessage(e), ") -- the glia curve is OMITTED.",
              call. = FALSE); NULL })
    if (!is.null(gl) && nrow(gl)) d <- dplyr::bind_rows(d, gl)
  }

  keep <- names(which(table(d$super_class) >= 30))
  d %>% filter(super_class %in% keep)
}

.seg_pts <- function(x0, y0, x1, y1, n = 25) cbind(seq(x0, x1, length.out = n), seq(y0, y1, length.out = n))

#' Place one text label per KDE curve so that no label box overlaps ANY curve or another label.
#' kd_grid: log10 x grid; kd: matrix (grid x class) of curve heights. Plot geometry in inches (at
#' saved size) converts text extents into data units. Classes are placed tallest-peak first; each
#' searches boxes above the curve envelope near its own curve and takes the one nearest a point of
#' its own curve. A label touching its own curve's anchor needs no leader; otherwise `leader` is
#' TRUE and the segment runs from the anchor (x, y) to the box's nearest bottom corner.
#' Returns x, y (anchor), lx, ly (box bottom-left), lx_seg, ly_seg, leader, lab -- with x/lx on
#' the raw (not log10) scale.
.kde_label_place <- function(kd_grid, kd, labels, plot_w_in, plot_h_in, y_max, text_pt,
                             pad_in = 0.04, header_frac = 1, header_x = numeric(0), header_lab = character(0),
                             thr_x = NA_real_, tag_in = c(0.55, 0.2), max_leader_in = 0.15,
                             keep_unplaced = FALSE) {
  # REWRITTEN 2026-11-09 (style review, figure 1 m: "optic lobe" and "nerve cord" hung 0.4 in leaders across three
  # curves; "descending" and "visual centrifugal" touched the threshold). A label box may now sit ANYWHERE clear of
  # every curve -- in a gap beside or under the envelope, not only above it -- and a leader longer than
  # max_leader_in is taken only when no box within that reach exists (then it warns). Obstacles: the horizontal
  # percentile labels at the top (each just right of its line), the dataset tag, and the DCV-rich threshold line.
  x_span <- diff(range(kd_grid))
  xin <- x_span / plot_w_in; yin <- y_max / plot_h_in          # data units per inch
  char_w <- 0.52 * text_pt / 72 * xin; h <- 0.95 * text_pt / 72 * yin
  pad_x <- pad_in * xin; pad_y <- pad_in * yin
  y_cap <- header_frac * y_max
  hl <- if (length(header_lab)) header_lab else rep("99th", length(header_x))
  placed <- c(lapply(seq_along(header_x), function(i) {
                hx <- log10(header_x[i]); c(hx, hx + (nchar(hl[i]) + 1.5) * char_w, y_max - 1.5 * h, y_max) }),
              list(c(max(kd_grid) - tag_in[1] * xin, max(kd_grid), y_max - tag_in[2] * yin, y_max)),
              if (is.finite(thr_x)) list(c(log10(thr_x) - 0.01 * xin, log10(thr_x) + 0.01 * xin, -Inf, Inf)))
  out <- vector("list", ncol(kd)); segs <- list()
  ord <- order(-apply(kd, 2, max, na.rm = TRUE))
  ys <- seq(0.04 * y_max, y_cap - h, by = 0.25 * h)
  for (k in ord) {
    yk <- kd[, k]; w <- nchar(labels[k]) * char_w
    best <- NULL
    for (cap in if (keep_unplaced) max_leader_in else c(max_leader_in, Inf)) {
      best_cost <- Inf
      for (i in seq(1, length(kd_grid), by = 3)) {
        x0 <- kd_grid[i]; x1 <- x0 + w
        if (x1 > max(kd_grid) - pad_x) break
        in_x <- kd_grid >= x0 - pad_x & kd_grid <= x1 + pad_x
        kin <- kd[in_x, , drop = FALSE]
        for (y0 in ys) {
          y1 <- y0 + h
          # clear of every curve: no curve point inside the padded box
          if (any(kin > y0 - pad_y & kin < y1 + pad_y, na.rm = TRUE)) next
          if (any(vapply(placed, function(b) x0 < b[2] + pad_x && x1 > b[1] - pad_x &&
                                                y0 < b[4] + pad_y && y1 > b[3] - pad_y, logical(1)))) next
          if (any(vapply(segs, function(sg) any(sg[, 1] > x0 - pad_x & sg[, 1] < x1 + pad_x &
                                                  sg[, 2] > y0 - pad_y & sg[, 2] < y1 + pad_y), logical(1)))) next
          # distance (inches) from each point of its own curve to the nearest point of the box
          cx <- pmin(pmax(kd_grid, x0), x1); cy <- pmin(pmax(yk, y0), y1)
          dist <- sqrt(((kd_grid - cx) / xin)^2 + ((yk - cy) / yin)^2)
          dist[yk < 0.15 * max(yk)] <- Inf                          # point at the body of the curve, not its tail
          if (min(dist) >= best_cost || min(dist) > cap) next
          for (j in order(dist)[seq_len(min(8, sum(is.finite(dist))))]) {
            if (dist[j] > cap) next
            ey <- if (yk[j] < y0) y0 else y1
            sg <- .seg_pts(kd_grid[j], yk[j], cx[j], ey)
            n_cross <- if (dist[j] > 0.03) sum(vapply(setdiff(seq_len(ncol(kd)), k), function(o) {
              yo <- stats::approx(kd_grid, kd[, o], sg[-1, 1], rule = 2)$y
              sum(abs(diff(sign(sg[-1, 2] - yo))) > 0) }, numeric(1))) else 0
            cost <- dist[j] + 0.6 * n_cross
            if (cost >= best_cost) next
            hit <- dist[j] > 0.03 && any(vapply(placed, function(b) any(sg[, 1] > b[1] & sg[, 1] < b[2] &
                                                                          sg[, 2] > b[3] & sg[, 2] < b[4]), logical(1)))
            if (!hit) { best_cost <- cost; best <- c(x0, x1, y0, y1, j, dist[j], cx[j], ey) }
          }
        }
      }
      if (!is.null(best)) break
      if (!keep_unplaced) warning(".kde_label_place: no box within ", max_leader_in, " in of '", labels[k],
                                  "' -- a longer leader is used", call. = FALSE)
    }
    # keep_unplaced: a curve with no box within reach is returned UNPLACED (lx = NA) for the caller to key instead
    if (is.null(best) && keep_unplaced) {
      out[[k]] <- data.frame(super_class = colnames(kd)[k], lab = labels[k], x = NA_real_, y = NA_real_,
                             lx = NA_real_, ly = NA_real_, lx_seg = NA_real_, ly_seg = NA_real_, leader = FALSE)
      next
    }
    if (is.null(best)) {
      warning(".kde_label_place: no clear position for '", labels[k], "' -- drawn at its peak, OVER the curves",
              call. = FALSE)
      j <- which.max(yk); best <- c(kd_grid[j], kd_grid[j] + w, yk[j], yk[j] + h, j, 0, kd_grid[j], yk[j])
    }
    placed[[length(placed) + 1]] <- best[1:4]
    j <- best[5]
    lead <- best[6] > 0.03
    if (lead) segs[[length(segs) + 1]] <- .seg_pts(kd_grid[j], yk[j], best[7], best[8])
    out[[k]] <- data.frame(super_class = colnames(kd)[k], lab = labels[k],
                           x = 10 ^ kd_grid[j], y = yk[j], lx = 10 ^ best[1], ly = best[3],
                           lx_seg = 10 ^ best[7], ly_seg = best[8], leader = lead)
  }
  do.call(rbind, out)
}

panel_density_by_superclass <- function(ds) {
  d <- .sc_density_rows(ds)

  # Order classes by median density, ascending.
  ord <- d %>% group_by(super_class) %>% summarise(m = median(dens), .groups = "drop") %>% arrange(m)
  d$super_class <- factor(d$super_class, levels = ord$super_class)

  # Split classes into two groups at the median of the class medians (low-DCV classes,
  # incl. glia, vs high-DCV). The panel is no longer faceted, but `grp` still places the
  # dataset tag and labels. Every class keeps its own palette colour.
  lv <- levels(d$super_class)
  cols <- sapply(lv, function(sc)
    if (!is.na(paper.cols[sc])) unname(paper.cols[sc]) else unname(paper.cols[["mid_grey"]]))
  med <- ord$m; names(med) <- as.character(ord$super_class)
  hi <- names(med)[med >= stats::median(med)]
  d$grp <- factor(ifelse(as.character(d$super_class) %in% hi,
                         "higher somatic DCV", "lower somatic DCV"),
                  levels = c("higher somatic DCV", "lower somatic DCV"))

  # Clip the display (not the data) to the 0.5th-99.9th percentiles, so a few extreme
  # somata do not stretch the axis; coord_cartesian leaves KDEs and percentile lines
  # computed on the full data.
  x_lo <- as.numeric(quantile(d$dens, 0.005, na.rm = TRUE))
  x_hi <- as.numeric(quantile(d$dens, 0.999, na.rm = TRUE))
  # ...but never short of where any class's KDE falls to a tenth of its own peak (review 2026-11-04: at the pooled
  # 99.9th, ~0.06 on BANC, the visceral / circulatory curve was still at half height where the axis ended; the class's
  # own 99.9th percentile, ~0.25, still left the curve at a sixth of its peak).
  x_hi <- max(x_hi, vapply(split(d$dens, d$super_class), function(v) {
    if (length(v) < 2) return(0)
    dd <- stats::density(log10(v), adjust = 1.1); 10 ^ max(dd$x[dd$y > 0.1 * max(dd$y)]) }, 0))
  # The paper-wide DCV-rich threshold, drawn as a reference line.
  thr_v <- tryCatch({
    th <- readRDS("data/thresholds/peptidergic_threshold.rds")
    if (identical(ds$name, "banc")) th$banc_threshold else th$threshold
  }, error = function(e) { warning("no threshold RDS -- the red cut line is OMITTED from ",
                                   "density_by_superclass, so the panel loses its reference."); NA_real_ })

  # Dataset tag, top-right in the dataset colour (the _main asset has no title, so the
  # dataset must be named on the panel). A one-row data frame, not annotate(), so it
  # survives faceting.
  tag_ymax <- max(vapply(split(log10(d$dens), d$super_class),
                         function(v) if (length(v) >= 2) max(stats::density(v, adjust = 1.1)$y) else 0,
                         numeric(1)))
  tag_df <- data.frame(grp = factor("higher somatic DCV", levels = levels(d$grp)),
                       x = x_hi, y = tag_ymax)

  # One colour-matched label per curve (ASB 2026-10-30: "organise the labels on the m panel
  # better"; "words should not overlap each other nor the density lines"). KDEs are computed as
  # geom_density does them (log10 x, adjust 1.1) on one shared grid, and .kde_label_place() searches
  # for each label a box clear of every curve and of the labels already placed.
  kd_grid <- seq(log10(x_lo), log10(x_hi), length.out = 512)
  kd <- sapply(levels(d$super_class), function(sc) {
    v <- log10(d$dens[d$super_class == sc])
    if (length(v) < 2) return(rep(NA_real_, length(kd_grid)))
    dd <- stats::density(v, adjust = 1.1); stats::approx(dd$x, dd$y, kd_grid, rule = 2)$y
  })
  kd <- kd[, colSums(!is.na(kd)) > 0, drop = FALSE]
  y_top <- max(kd, na.rm = TRUE)
  # full class names (review 2026-11-04), not the .sc_short() abbreviations
  # Percentile guides, labelled HORIZONTALLY at the top just right of each line (style spec 2026-11-09; they were
  # rotated 90 degrees). All four are named, the 1st included.
  pct_q <- as.numeric(quantile(d$dens, c(.01, .5, .95, .99), na.rm = TRUE))
  pct_df <- data.frame(q = pct_q, lab = c("1st", "50th", "95th", "99th"))
  lab_df <- .kde_label_place(kd_grid, kd, labels = .sc_full(colnames(kd)),
                             plot_w_in = SC_SLOT_IN / 0.625 - 0.75, plot_h_in = (if (ds$name == "banc") FIG1_MN_HM else SC_HM) - 0.55,
                             y_max = y_top * 1.30, text_pt = pt_size(HOUSE_PT$text) * ggplot2::.pt,
                             header_x = pct_q, header_lab = pct_df$lab, thr_x = thr_v, keep_unplaced = TRUE,
                             tag_in = c(1.15, 1.0))   # the dataset tag AND the buried-class word stack below it
  lab_df$col <- unname(.label_ink(cols[colnames(kd)]))
  # A curve buried in the bundle (no label box within 0.15 in of it) is NAMED IN A SHORT COLOURED-WORD STACK in the empty
  # upper right, under the dataset tag, in order of class median, instead of by a long leader across other curves (style
  # review 2026-11-09: "optic lobe" and "nerve cord" hung ~0.4 in leaders across three curves).
  key_df <- lab_df[is.na(lab_df$lx), , drop = FALSE]
  key_df <- key_df[order(match(key_df$super_class, levels(d$super_class)), decreasing = TRUE), , drop = FALSE]
  if (nrow(key_df)) key_df$ky <- 0.84 - 0.085 * (seq_len(nrow(key_df)) - 1)
  lab_df <- lab_df[!is.na(lab_df$lx), , drop = FALSE]

  # Title names the two highest classes.
  top2 <- rev(tail(lv, 2))
  # Every class in its palette colour (ASB, 2026-10-16); curves are labelled at their peaks.
  ggplot() +
    # dataset tag at the very top-right (y = Inf)
    geom_text(data = tag_df, aes(x = x), y = Inf, label = ds$label, hjust = 1, vjust = 1.3,
              size = pt_size(HOUSE_PT$title), fontface = "bold", family = "Helvetica", colour = ds$colour, inherit.aes = FALSE) +
    { if (!is.na(thr_v)) threshold_vline(thr_v) } +
    # Percentile guides thinned to 1st/50th/95th/99th: all seven collide at this width. Dotted grey, labels 6 pt
    # grey35, horizontal, at the top just right of the line (style spec 2026-11-09).
    ref_vline(pct_q, "guide") +
    geom_text(data = pct_df, aes(x = q * 1.04, label = lab), y = Inf, hjust = 0, vjust = 1.3,
              size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "grey35", inherit.aes = FALSE) +
    geom_density(data = d, aes(x = dens, colour = super_class),
                 linewidth = 0.45, adjust = 1.1, show.legend = FALSE) +
    # Each curve labelled at its peak, so no legend is needed.
    # Labels at the searched positions (.kde_label_place): no label box touches a curve or another
    # label; a leader in the class colour joins a label to its curve when it could not sit on it.
    { ld <- lab_df[lab_df$leader, , drop = FALSE]
      if (nrow(ld)) geom_segment(data = ld, aes(x = x, y = y, xend = lx_seg, yend = ly_seg),
                                 colour = ld$col, linewidth = 0.25, inherit.aes = FALSE) } +
    geom_text(data = lab_df, aes(x = lx, y = ly, label = lab), colour = lab_df$col, hjust = 0, vjust = 0,
              size = pt_size(HOUSE_PT$text), family = "Helvetica", inherit.aes = FALSE) +
    { if (nrow(key_df)) lapply(seq_len(nrow(key_df)), function(i)
        annotate("text", x = I(0.985), y = I(key_df$ky[i]), label = key_df$lab[i], colour = key_df$col[i], hjust = 1,
                 vjust = 1, size = pt_size(HOUSE_PT$text), family = "Helvetica")) } +
    scale_x_log10(labels = log_labels_plain) +
    logticks_paper("b") +
    # No legend (ASB): the class -> colour key is in the figure legend text.
    scale_colour_manual(values = cols, labels = .sc_short, name = NULL) +
    coord_cartesian(xlim = c(x_lo, x_hi)) +
    # 30% headroom above the tallest curve for the rotated percentile headers. FIXED limits: the
    # label placer computes in these units, and a label high in the headroom must not stretch them.
    scale_y_continuous(limits = c(-0.02 * y_top, 1.30 * y_top), expand = expansion(0)) +
    labs(
      title = paste0(ds$label, ": ", .sc_short(top2[1]), " and ", .sc_short(top2[2]),
                     " neurons carry the most somatic DCV"),
      subtitle = paste("Kernel density estimate per super class, over soma NP-DCV density (NP-DCV volume per soma",
                       "volume: soma DCV density times the neuron's triage NP share), one curve per super class.",
                       "Dotted lines mark the 1st, 50th, 95th and 99th percentiles of the whole distribution.",
                       "Colour encodes super class (settings/paper_colours.csv; key on the panel).",
                       "The colored tag top right names the dataset.",
                       "Dashed: the NP-DCV threshold (the DCV-rich cut)."),
      # Short axis titles (units in the subtitle) so the x title is not clipped.
      # "probability density" (style spec 2026-11-09: no scale note in an axis title); the legend says the KDE is
      # taken over log10 soma DCV density.
      x = AXIS_SOMA_NP_DCV, y = expression("probability density")   # expression(): the wrapper split it though it fits
    ) +
    theme_house(legend = "none")
}

# ---------------------------------------------------------------------------
# Panel: soma and cell DCV on one axis, each as a multiple of its own DCV-rich cut
# ---------------------------------------------------------------------------
# Afferents have no in-volume soma, so their DCV comes from the cell model (axonal detections
# per cubic micrometre), a different measurement from the soma model's voxel fraction (ASB,
# 2026-10-23). The shared axis is density / each model's own DCV-rich cut, so 1 is the cut for
# every curve; afferents draw black and dotted. Soma percentile lines are omitted because they
# do not describe the afferent curve. Curves are per neuron; the sidecar also gives the
# per-cell-type DCV-rich share (the paper's unit). Returns a ggplot with attr "fold_stats".
panel_fold_over_cut_distribution <- function(ds) {
  soma_cut <- {
    th <- readRDS("data/thresholds/peptidergic_threshold.rds")
    if (identical(ds$name, "banc")) th$banc_threshold else th$threshold
  }
  cell_t <- cell_dcv_sensory_threshold(ds$name)
  den_path <- if (identical(ds$name, "banc")) CDT_DENSITY_BANC else CDT_DENSITY
  den <- readr::read_csv(den_path, show_col_types = FALSE,
                         col_types = readr::cols(id = readr::col_character(), .default = readr::col_guess()))
  aff <- den[den$id %in% cell_t$sensory_ids, c("id", "cell_type", cell_t$metric)]
  names(aff)[3] <- "dens"
  n_aff_zero <- sum(aff$dens <= 0 | !is.finite(aff$dens))
  if (n_aff_zero > 0)
    warning(sprintf("fold_over_cut %s: %d of %d afferents have no axonal DCV (density 0) and cannot ",
                    ds$name, n_aff_zero, nrow(aff)), "sit on a log axis -- they are left out of the curve, ",
            "and counted in the stats sidecar.", call. = FALSE)
  aff <- aff[is.finite(aff$dens) & aff$dens > 0, ]

  d <- .sc_density_rows(ds)
  d$fold <- d$dens / soma_cut
  ord <- d %>% group_by(super_class) %>% summarise(m = median(fold), .groups = "drop") %>% arrange(m)
  lv <- as.character(ord$super_class)
  d$super_class <- factor(d$super_class, levels = lv)
  cols <- sapply(lv, function(sc)
    if (!is.na(paper.cols[sc])) unname(paper.cols[sc]) else unname(paper.cols[["mid_grey"]]))
  aff_lab <- "afferents (cell model)"
  aff_col <- unname(paper.cols[["cell_dcv_afferent"]])
  a <- data.frame(fold = aff$dens / cell_t$threshold)

  # x view: 0.5th-99.9th percentile of everything drawn (display only; KDEs use full data).
  allf <- c(d$fold, a$fold)
  peak <- function(v) { dd <- stats::density(log10(v), adjust = 1.1)
                        c(x = 10 ^ dd$x[which.max(dd$y)], y = max(dd$y)) }
  # ...but never right of a curve's own peak (FAFB visceral peaks beyond the pooled 99.9th).
  pk_max <- max(vapply(lv, function(sc) peak(d$fold[d$super_class == sc])[["x"]], numeric(1)))
  x_lo <- as.numeric(quantile(allf, 0.005))
  x_hi <- max(as.numeric(quantile(allf, 0.999)), 3 * pk_max)
  lab_df <- do.call(rbind, c(lapply(lv, function(sc) {
    pk <- peak(d$fold[d$super_class == sc])
    data.frame(x = pk[["x"]], y = pk[["y"]], lab = .sc_short(sc), col = unname(.label_ink(cols[[sc]])))
  }), list({ pk <- peak(a$fold)
             data.frame(x = pk[["x"]], y = pk[["y"]], lab = aff_lab, col = aff_col) })))

  # Stats for the sidecar: share of neurons above the cut, and share of cell types whose median
  # is above it (the paper's DCV-rich unit; types with >= 2 scored neurons).
  type_share <- function(v, ct) {
    t <- tapply(v, ct, function(x) if (length(x) >= 2) median(x) else NA_real_)
    t <- t[is.finite(t)]; c(n = length(t), rich = sum(t > 1))
  }
  st <- do.call(rbind, c(lapply(lv, function(sc) {
    k <- d$super_class == sc
    ts <- if ("cell_type" %in% names(d)) type_share(d$fold[k], d$cell_type[k]) else c(n = NA, rich = NA)
    data.frame(curve = sc, model = "soma", n_neurons = sum(k),
               pct_neurons_above_cut = round(100 * mean(d$fold[k] > 1), 1),
               n_types = ts[["n"]], n_types_rich = ts[["rich"]])  # glia carry no cell_type: 0 types
  }), list(data.frame(curve = "afferent", model = "cell (axon)", n_neurons = nrow(a),
                      pct_neurons_above_cut = round(100 * mean(a$fold > 1), 1),
                      n_types = cell_t$n_sensory_types, n_types_rich = cell_t$n_sensory_rich))))
  st$pct_types_rich <- round(100 * st$n_types_rich / st$n_types, 1)
  attr(st, "notes") <- c(
    sprintf("Soma cut: %.5g DCV voxels per soma voxel (data/thresholds/peptidergic_threshold.rds).", soma_cut),
    sprintf("Cell cut: %.4g %s (%s, AUC %.3f, fitted %s).", cell_t$threshold, cell_t$metric,
            if (identical(ds$name, "banc")) "data/thresholds/cell_dcv_threshold_banc.rds" else "data/thresholds/cell_dcv_threshold.rds",
            cell_t$auc, cell_t$fitted_at),
    sprintf("Afferents with no axonal DCV (density 0, off the log axis): %d.", n_aff_zero),
    "Afferent type counts are the threshold fit's own (n >= 2 neurons per type, median above the cut).")

  p <- ggplot() +
    geom_text(aes(x = x_hi), y = Inf, label = ds$label, hjust = 1, vjust = 1.3,
              size = pt_size(HOUSE_PT$title), fontface = "bold", family = "Helvetica",
              colour = ds$colour, inherit.aes = FALSE) +
    threshold_vline(1) +
    geom_density(data = d, aes(x = fold, colour = super_class),
                 linewidth = 0.45, adjust = 1.1, show.legend = FALSE) +
    geom_density(data = a, aes(x = fold), colour = aff_col, linetype = "dotted",
                 linewidth = 0.8, adjust = 1.1) +
    house_labels(data = lab_df, aes(x, y, label = lab), colour = lab_df$col, inherit.aes = FALSE,
                 nudge_y = 0.04 * max(lab_df$y), direction = "both", min.segment.length = 0.3) +
    scale_x_log10(labels = log_labels_plain) +
    logticks_paper("b") +
    scale_colour_manual(values = cols, name = NULL) +
    coord_cartesian(xlim = c(x_lo, x_hi)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
    labs(title = sprintf("%s: %.0f%% of afferent cell types are DCV-rich under the cell model",
                         ds$label, st$pct_types_rich[st$curve == "afferent"]),
         subtitle = paste(
           "Kernel density estimate per super class of somatic DCV density divided by the soma-model",
           "DCV-rich cut, and (black, dotted) of afferent axonal DCV density divided by the cell-model cut.",
           "The dashed line at 1 is each model's own cut, so a neuron right of it is DCV-rich under the model that",
           "measured it. Afferents have no in-volume soma, which is why they come from the cell model."),
         x = "DCV density / DCV-rich cut", y = "density") +
    theme_house(legend = "none")
  attr(p, "fold_stats") <- st
  p
}

#' Build the fold-over-cut panels (supplement candidates, figure_1 links) and their stats sidecars.
build_fold_over_cut_panels <- function(datasets = c("fafb", "banc")) {
  if (!exists("cell_dcv_sensory_threshold")) source("R/startup/cell_dcv_source.R")
  if (!exists("CDT_DENSITY_BANC")) {
    # take only the path-constant assignments: running the whole script would refit
    ex <- parse("R/process/cell_dcv_threshold.R")
    for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) &&
                      as.character(e[[2]]) %in% c("CDT_DENSITY", "CDT_DENSITY_BANC")) eval(e, globalenv())
  }
  for (w in datasets) tryCatch({
    p <- panel_fold_over_cut_distribution(dcv_dataset(w))
    nm <- paste0("soma_dcv_and_cell_dcv_fold_over_cut_", w)
    save_panel(p, nm, PAGE_W / 0.625, SC_H, fig = "figure_1", h_main = SC_HM)
    st <- attr(p, "fold_stats")
    write_stat_sidecar(file.path("figures/figure_1/links", nm),
                       paste0(nm, ": share of neurons and cell types above each model's own DCV-rich cut"),
                       lines = attr(st, "notes"), table = st)
  }, error = function(e) warning("fold_over_cut ", w, " SKIPPED: ", conditionMessage(e), call. = FALSE))
}


# ---------------------------------------------------------------------------
# Panel: known neuropeptidergic cell types (poster panel 5)
# ---------------------------------------------------------------------------
#' Spearman rho of known-neuropeptidergic cell-type median soma DCV, FAFB vs BANC.
#' Joins on BANC's `fafb_cell_type` (100% agreement with per-neuron fafb_match; BANC's own
#' `cell_type` only 91.3%, so never join on it). Returns list(rho, n), or NULL on error.
kp_cross_dataset_rho <- function() {
  tryCatch({
    f <- dcv_dataset("fafb")$data %>%
      filter(!is.na(soma_dcv_density), soma_dcv_density > 0, !grepl("^KC", cell_type),
             known_peptides_evidence %in% "protein_expression",
             !is.na(known_peptides), known_peptides != "") %>%
      group_by(cell_type) %>% summarise(fafb = median(soma_dcv_density), .groups = "drop")
    b <- dcv_dataset("banc")$data %>%
      filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0,
             !is.na(fafb_cell_type), fafb_cell_type != "") %>%
      group_by(fafb_cell_type) %>%
      summarise(banc = median(banc_soma_dcv_density), .groups = "drop") %>%
      rename(cell_type = fafb_cell_type)
    j <- inner_join(f, b, by = "cell_type")
    list(rho = cor(j$fafb, j$banc, method = "spearman"), n = nrow(j))
  }, error = function(e) NULL)
}


#' Known-neuropeptidergic dot plot (poster panel 5): per-neuron soma DCV for cell types with
#' protein-level peptide evidence, black median +/- IQR.
#' @param top_n cap on types drawn. Default Inf draws ALL: ranking by density and showing
#'   only the top would make "dense above the 99th percentile" true by construction, whereas
#'   all types make the panel a sensitivity measurement.
#' Display form of the truth's lower-case peptide gene symbols (the Zandawala 2024 spellings).
.np_display <- function(x) {
  disp <- c(amn = "Amn", arc1 = "Arc1", asta = "AstA", astc = "AstC", burs = "Burs", capa = "Capa",
            ccap = "CCAP", ccha1 = "CCHa1", ccha2 = "CCHa2", cnma = "CNMa", crz = "Crz", dh31 = "DH31",
            dh44 = "DH44", dsk = "DSK", eh = "EH", fmrfa = "FMRFa", gpb5 = "GPB5", hug = "Hug",
            ilp2 = "Ilp2", ilp3 = "Ilp3", ilp5 = "Ilp5", itp = "ITP", lk = "Lk", mip = "MIP", ms = "MS",
            natalisin = "Ntl", npf = "NPF", nplp1 = "Nplp1", orcokinin = "Orcokinin", pdf = "PDF",
            proc = "Proc", sifa = "SIFa", snpf = "sNPF", spab = "SPab", tk = "Tk", trissin = "Trissin")
  out <- unname(disp[tolower(x)])
  if (anyNA(out)) warning(".np_display: no display form for ", paste(x[is.na(out)], collapse = ", "),
                          " -- printed as stored", call. = FALSE)
  ifelse(is.na(out), x, out)
}

# colour_by = "super_class" (figure 1l) or "cluster" (figure 2, ASB 2026-11-28 re-organisation): the
# second colours each neuron by the appearance cluster (A1-An) of its cell type on the all-cell-types map of figure 2
# (O2 script fig2_redirect/panels_rd.py DCV_RD_TYPE_POP=all; a copy of its type_clusters.parquet is `cluster_file`), in the
# simclust_* colours the map uses. Cell types not on the map (fewer than two mapped neurons) are grey. The cluster
# version writes none of figure 1's exports (the _types/_neurons CSVs below belong to the super-class panel).
panel_known_peptidergic <- function(ds, top_n = Inf, colour_by = c("super_class", "cluster"),
                                    cluster_file = file.path("data", "derived", "dcv_calls", paste0("triage_type_clusters_", ds$name, ".csv"))) {
  colour_by <- match.arg(colour_by)
  d <- ds$data
  d$dens <- d[[ds$density]]; d$dens_all <- d[[ds$density_all]]
  if (!"known_peptides" %in% colnames(d)) stop("no known_peptides column for ", ds$label)

  # Same filter that calibrates the threshold (R/process/compute_threshold.R).
  kp <- d %>%
    filter(!is.na(dens), dens > 0,
           known_peptides_evidence %in% "protein_expression",
           !is.na(known_peptides), known_peptides != "",
           !is.na(cell_type), cell_type != "",
           !grepl("^KC", cell_type))          # KCs excluded (claude.md convention)
  if (nrow(kp) == 0) stop("no known-neuropeptidergic neurons for ", ds$label)

  # Points coloured by super class; colour is not the sole encoding (the x axis names each
  # type), so a key is fine. Group on CELL types, not connectivity types (ASB): LNd_a and
  # LNd_c would otherwise draw as two types. Reducing here keeps medians, n and labels aligned.
  kp <- kp %>% mutate(cell_type = cell_type_from_connectivity(cell_type))
  .sc_fix <- function(x) x %>% mutate(
    super_class = sub("^ascending_visceral_circulatory$", "visceral_circulatory", super_class),
    super_class = ifelse(is.na(super_class) | super_class == "", "unannotated", super_class))
  kp <- .sc_fix(kp)
  # KNOWN NEGATIVES (ASB 2026-10-24): cell types the ground truth marks as expressing no
  # neuropeptide (data/reference/np_negative_types.csv, written by R/process/build_np_labels.R; C3 and Dm2
  # from type-level scRNA-seq only; the central-complex EASI-FISH negatives were dropped, ASB
  # 2026-10-30). Drawn right of the positives, after a rule, as a negative control.
  # They never enter the ordering, the hit rate or the exported positive set.
  neg_types <- readr::read_csv("data/reference/np_negative_types.csv", show_col_types = FALSE)$cell_type
  ng <- d %>%
    filter(!is.na(dens), dens > 0, !is.na(cell_type)) %>%
    mutate(cell_type = cell_type_from_connectivity(cell_type)) %>%
    filter(cell_type %in% neg_types) %>% .sc_fix()
  if (!nrow(ng)) warning("panel_known_peptidergic(", ds$name, "): no neuron of the known-negative types ",
                         paste(neg_types, collapse = ", "), " is scored -- negatives OMITTED", call. = FALSE)
  sc_lev  <- sort(unique(c(kp$super_class, ng$super_class)))
  # a class with no paper.cols entry goes grey rather than inventing a hex
  sc_cols <- sapply(sc_lev, function(s) if (!is.na(paper.cols[s])) unname(paper.cols[s]) else unname(paper.cols[["mid_grey"]]))
  sc_labs <- .sc_full
  NO_CL <- "not on the map"
  if (colour_by == "cluster") {
    # The colour column stays `super_class` so the drawing code below is shared; it holds the cluster label here.
    if (!file.exists(cluster_file)) stop("panel_known_peptidergic(colour_by = 'cluster'): no ", cluster_file)
    cl <- readr::read_csv(cluster_file, col_types = readr::cols(.default = "c"))
    if (!all(c("cell_type", "cluster") %in% colnames(cl))) stop(cluster_file, " lacks cell_type / cluster columns")
    to_cl <- function(x) { y <- cl$cluster[match(as.character(x), cl$cell_type)]; ifelse(is.na(y), NO_CL, y) }
    kp$super_class <- to_cl(kp$cell_type); ng$super_class <- to_cl(ng$cell_type)
    cl_lev <- unique(cl$cluster[order(as.integer(sub("^\\D+", "", cl$cluster)))])
    sc_lev <- c(cl_lev, if (any(c(kp$super_class, ng$super_class) == NO_CL)) NO_CL)
    # A<k> takes simclust_<k>, as on the map (panels_rd.py) and the profile panel (panels.py)
    sc_cols <- stats::setNames(sapply(sc_lev, function(s) if (s == NO_CL) unname(paper.cols[["mid_grey"]]) else
      unname(paper.cols[[sprintf("simclust_%02d", as.integer(sub("^\\D+", "", s)))]])), sc_lev)
    sc_labs <- function(x) x
    n_types_nocl <- dplyr::n_distinct(kp$cell_type[kp$super_class == NO_CL])
    if (n_types_nocl > 0)
      message("  panel_known_peptidergic(cluster): ", n_types_nocl, " known-peptide cell type(s) are not on the type map (grey): ",
              paste(sort(unique(as.character(kp$cell_type[kp$super_class == NO_CL]))), collapse = ", "))
    cl_tab <- kp %>% distinct(cell_type, super_class) %>% count(super_class) %>%
      mutate(super_class = factor(super_class, levels = sc_lev)) %>% arrange(super_class)
  }

  ord <- kp %>% group_by(cell_type) %>%
    summarise(m = median(dens), n = n(), .groups = "drop") %>%
    arrange(desc(m)) %>% head(min(top_n, nrow(.)))
  kp <- kp %>% filter(cell_type %in% ord$cell_type) %>%
    mutate(cell_type = factor(cell_type, levels = ord$cell_type))
  .rich_style <- dcv_rich_label_style(levels(kp$cell_type), ds$name)

  # Single-neuron types are kept but drawn hollow: they cannot be checked for within-type
  # consistency, and a lone extreme neuron can float to the left of the median ordering.
  stats <- kp %>% group_by(cell_type) %>%
    summarise(md = median(dens), lo = quantile(dens, .25), hi = quantile(dens, .75),
              n = n(), .groups = "drop") %>%
    mutate(single = n == 1)

  # Export the exact set this panel draws, for figure 5's peptide-type panel. It cannot be
  # re-derived from the CSVs alone (VNC types reach it via manc_cell_type, and connectivity
  # types are merged), so figure 5 reads these files.
  .kp_types <- kp %>% group_by(cell_type) %>%
    # all-DCV median under its old name (figure 5 and numbers.R read it), the NP-DCV median the panel draws beside it
    summarise(n_neurons = n(), median_soma_dcv_density = median(dens_all), median_soma_np_dcv_density = median(dens),
              peptides = paste(sort(unique(known_peptides)), collapse = "|"),
              super_class = paste(sort(unique(as.character(super_class))), collapse = "|"),
              .groups = "drop") %>%
    arrange(desc(median_soma_dcv_density))
  .kp_out <- file.path("figures", "figure_2", "links",
                       paste0("soma_dcv_known_peptides_", ds$name, "_types.csv"))
  .kpn_out <- sub("_types\\.csv$", "_neurons.csv", .kp_out)
  if (colour_by == "super_class") {
  dir.create(dirname(.kp_out), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(.kp_types, .kp_out)
  # Also export the neurons by id: type names are post-merge, so joining names back onto the
  # raw annotation would miss merged types.
  .kp_neurons <- kp %>%
    dplyr::transmute(id = .data[[ds$id]], cell_type = as.character(cell_type),
                     soma_dcv_density = dens_all, soma_np_dcv_density = dens, known_peptides, super_class)
  readr::write_csv(.kp_neurons, .kpn_out)
  message(sprintf("  wrote %s (%d neurons)", .kpn_out, nrow(.kp_neurons)))
  message(sprintf("  wrote %s (%d cell types, %d neurons)", .kp_out,
                  nrow(.kp_types), sum(.kp_types$n_neurons)))
  }

  thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
  thr_v <- if (ds$name == "banc") thr$banc_threshold else thr$threshold
  hit <- mean(stats$md > thr_v)

  qs <- quantile(d$dens, c(.5, .75, .95, .99), na.rm = TRUE)
  ref <- data.frame(q = as.numeric(qs), lab = c("50th", "75th", "95th", "99th"))
  # Thin crowded HORIZONTAL percentile labels (they collide when two percentiles are close in
  # log space). Priority: median, then extremes, then quartile. The 0.25-of-span cut was
  # measured on BANC (50th-75th gap 0.20 of span; others >= 0.39); it differs from
  # percentile_layers()' 0.11 because a horizontal label's footprint is its text height.
  .lg   <- log10(pmax(ref$q, .Machine$double.eps))
  .span <- diff(range(.lg))
  .keep <- integer(0)
  for (i in order(match(ref$lab, c("50th", "99th", "95th", "75th")))) {
    # 0.25 -> 0.40 (review 2026-11-04): on BANC the 95th-99th gap is 0.37 of the span, about one text height on
    # this 1 in data box, and the two labels overprinted. Now the 95th label drops (its line stays; the legend says).
    if (!length(.keep) || all(abs(.lg[i] - .lg[.keep]) > 0.40 * .span)) .keep <- c(.keep, i)
  }
  ref_lab <- ref[sort(.keep), , drop = FALSE]
  if (nrow(ref_lab) < nrow(ref))
    message("  percentile labels thinned for ", ds$name, ": dropped ",
            paste(setdiff(ref$lab, ref_lab$lab), collapse = ", "),
            " (line kept; the label would have overprinted a neighbour)")
  xr <- kp_cross_dataset_rho()

  # positives, then the known negatives (ordered by their own medians) after a rule
  n_pos   <- nlevels(kp$cell_type)
  neg_ord <- ng %>% group_by(cell_type) %>% summarise(m = median(dens), .groups = "drop") %>%
    arrange(desc(m)) %>% pull(cell_type)
  lev_all <- c(levels(kp$cell_type), neg_ord)
  stats_neg <- ng %>% group_by(cell_type) %>%
    summarise(md = median(dens), lo = quantile(dens, .25), hi = quantile(dens, .75),
              n = n(), .groups = "drop") %>% mutate(single = n == 1)
  kp_draw <- dplyr::bind_rows(kp %>% transmute(cell_type = as.character(cell_type), dens, super_class),
                              ng %>% transmute(cell_type, dens, super_class)) %>%
    mutate(cell_type = factor(cell_type, levels = lev_all), super_class = factor(super_class, levels = sc_lev))
  stats_draw <- dplyr::bind_rows(stats %>% mutate(cell_type = as.character(cell_type)), stats_neg) %>%
    mutate(cell_type = factor(cell_type, levels = lev_all))
  face_all <- c(.rich_style$face, if (length(neg_ord)) dcv_rich_label_style(neg_ord, ds$name)$face)
  # Each positive type's name carries its PROTEIN-LEVEL peptides in brackets (ASB 2026-10-30), from
  # the map's protein_peptides column (build_np_labels.R); a merged type pools its members' sets.
  if (!"protein_peptides" %in% colnames(kp))
    stop("panel_known_peptidergic: no protein_peptides column -- re-run R/process/build_np_labels.R ",
         "and reload; the loader passes it through with the other peptide columns.")
  pp <- kp %>% group_by(cell_type) %>%
    summarise(p = paste(.np_display(sort(unique(unlist(strsplit(stats::na.omit(protein_peptides), ",\\s*"))))),
                        collapse = ", "), .groups = "drop")
  if (any(pp$p == ""))
    warning("panel_known_peptidergic: ", sum(pp$p == ""), " protein-evidence type(s) have no protein-level ",
            "peptide to name, drawn without brackets: ", paste(pp$cell_type[pp$p == ""], collapse = ", "),
            call. = FALSE)
  x_labs <- stats::setNames(lev_all, lev_all)
  x_labs[as.character(pp$cell_type)] <- ifelse(pp$p == "", as.character(pp$cell_type),
                                               paste0(pp$cell_type, " (", pp$p, ")"))

  .ref_xend <- if (length(neg_ord)) n_pos + 0.5 else Inf
  ggplot(kp_draw, aes(x = cell_type, y = dens)) +
    # Only labelled percentile lines are drawn, in dark grey so they stay readable. They and the threshold stop at the
    # negatives rule (style review 2026-11-09: they ran through the rotated "known negatives" label and the Dm2 column).
    annotate("segment", x = -Inf, xend = .ref_xend, y = ref_lab$q, yend = ref_lab$q,
             linetype = "dotted", colour = "grey60", linewidth = 0.3) +
    # x = 1.5, not < 1: left of the first category the axis clips the label's leading digits
    # ("99th" printed as "9th"); at exactly 1 the axis ticks overprint them.
    # Review 2026-11-04: the 95th label ran up through the 99th line and the two overprinted (the 95th-99th gap is
    # about one text height), and the threshold label hung across the 50th line. Now the 95th label is thinned
    # (above), the 99th sits above its line, and the 50th sits BELOW its line -- the band between the threshold and
    # the 50th line is too narrow for text, so both the 50th label and the threshold label go under the 50th line.
    house_text(data = dplyr::mutate(ref_lab, vj = ifelse(lab == "50th", 1.3, -0.4)),
               aes(y = q, label = lab, vjust = vj), x = 1.5, hjust = 0,
               colour = unname(paper.cols[["dark_grey"]]), inherit.aes = FALSE) +
    annotate("segment", x = -Inf, xend = .ref_xend, y = thr_v, yend = thr_v,
             linetype = "dashed", colour = house_col("accent"), linewidth = 0.5) +
    # Super class in its palette colour (ASB, 2026-10-16); key sits inside, top-right.
    # cluster version: the cluster is a CELL-TYPE property, so it fills the type's median (below) and the neurons stay grey
    { if (colour_by == "cluster")
        geom_point(colour = unname(paper.cols[["mid_grey"]]), position = position_jitter(width = 0.22, seed = 42),
                   alpha = 0.45, size = 0.8, stroke = 0)
      else geom_point(aes(colour = super_class), position = position_jitter(width = 0.22, seed = 42),
                      alpha = 0.55, size = 0.9, stroke = 0) } +
    # The in-plot sentence "DCV-rich threshold. Bold: type median (all neurons) above threshold" is gone (review
    # 2026-11-04: coloured explanatory prose inside the plot); the dashed line is the house threshold style and the
    # subtitle (the legend) says what bold means.
    { if (length(neg_ord)) list(
        geom_vline(xintercept = n_pos + 0.5, colour = house_col("ink"), linewidth = 0.3),
        # One rotated line in a strip right of the last column. With only C3 and Dm2 left (ASB
        # 2026-10-30) the two columns are too narrow for a horizontal label: at the floor it fell off
        # the right edge, above the clouds it ran into the key.
        # 2026-11-01: it printed "wn negatives" on the page. Now TWO rotated lines (half the length), centred
        # on the middle of the log y range, in a strip widened to 2.4 columns so neither line meets Dm2.
        annotate("text", x = length(lev_all) + 1.35, y = exp(mean(log(range(kp_draw$dens)))), angle = 90, hjust = 0.5,
                 # two lines (2026-11-01): one rotated line is longer than the 3.5 in panel is tall
                 label = "known\nnegatives", lineheight = 0.85, size = pt_size(HOUSE_PT$text),
                 family = "Helvetica", colour = house_col("ink"))) } +
    # dataset tag left of the negatives rule, so it never meets the rotated "known negatives" line
    annotate("text", x = n_pos + 0.2, y = max(kp_draw$dens), hjust = 1, vjust = 1,
             label = ds$label, size = pt_size(HOUSE_PT$title), family = "Helvetica", fontface = "bold", colour = ds$colour) +
    { if (colour_by == "cluster") {
        # black IQR bar, median a black-ringed disc filled with the cell type's cluster colour; a diamond, one neuron
        sd_cl <- dplyr::left_join(stats_draw, dplyr::distinct(kp_draw, cell_type, cl = super_class), by = "cell_type") %>%
          dplyr::mutate(cl = factor(as.character(cl), levels = intersect(sc_lev, unique(as.character(cl)))))
        list(geom_linerange(data = sd_cl, aes(x = cell_type, ymin = lo, ymax = hi), colour = "black", linewidth = 0.4,
                            inherit.aes = FALSE),
             geom_point(data = sd_cl, aes(x = cell_type, y = md, fill = cl, shape = single), colour = "black",
                        size = 1.7, stroke = 0.35, inherit.aes = FALSE),
             scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 23),
                                labels = c(`FALSE` = "cell-type median \u00b1 IQR", `TRUE` = "single neuron"), name = NULL),
             scale_fill_manual(values = sc_cols, name = NULL, drop = TRUE),
             guides(fill = guide_house_keys(nrow = 1, order = 1, override.aes = list(shape = 21, size = 2, colour = "black")),
                    shape = guide_house_keys(nrow = 1, order = 2, override.aes = list(fill = "white"))))
      } else list(
        geom_pointrange(data = stats_draw, aes(x = cell_type, y = md, ymin = lo, ymax = hi, shape = single),
                        colour = "black", size = 0.22, linewidth = 0.4, inherit.aes = FALSE),
        # super_class keys always go through .sc_short(), as elsewhere in the paper.
        scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21),
                           # short labels keep the one-row key from clipping at the right edge
                           labels = c(`FALSE` = "median \u00b1 IQR", `TRUE` = "single neuron"),
                           name = NULL),
        # One-row keys (ASB, 2026-09-01).
        scale_colour_manual(values = sc_cols, name = NULL, drop = FALSE, labels = sc_labs),
        guides(colour = guide_house_keys(nrow = 1, order = 1, override.aes = list(alpha = 1, size = 1.6)),
               shape  = guide_house_keys(nrow = 1, order = 2))) } +
    # ONE key row INSIDE the plot, along the empty bottom of the data band (review 2026-11-04: above the plot it cost
    # a line of height and read as a title). The corner under the right-hand type labels was tried first: the last
    # labels ("LMTe01 (DH44)", "DPM (Amn)") leave too little room, and the key overprinted them.
    # Decade ticks with house log ticks (every log axis carries log ticks).
    # right expansion leaves a strip for the rotated "known negatives" label
    scale_x_discrete(labels = x_labs, expand = expansion(add = c(0.6, if (length(neg_ord)) 2.4 else 0.6))) +
    scale_y_log10(breaks = 10^(-4:-1), labels = .hx_log_labels) +
    .hx_logticks("l") +
    labs(
      title = paste0(ds$label, ": cell types with protein-level evidence of neuropeptide expression",
                     if (colour_by == "cluster") ", by appearance cluster" else ""),
      subtitle = paste0(
        "All ", nrow(stats), " such cell types (", nrow(kp), " neurons; no Kenyon cells), ordered by median soma NP-DCV density; points are neurons, ",
        if (colour_by == "cluster")
          paste0("grey; each cell type's median is filled with the colour of its appearance cluster on the all-cell-types map ",
                 "(Figure 2 type map; ", paste0(cl_tab$super_class, " ", cl_tab$n, collapse = ", "),
                 " cell types; grey fill, not on the map, which needs two mapped neurons; a diamond marks a single-neuron type), ")
        else "coloured by super class (settings/paper_colours.csv; key on the panel), ",
        if (colour_by == "cluster") "bars are the IQR. " else "black is median ± IQR; a HOLLOW median marks a type resting on a single neuron. ",
        # only the LABELLED lines are drawn (ref_hline(ref_lab$q)), so the sentence names those
        "Dotted lines are the ", paste(ref_lab$lab, collapse = " and "), " percentiles of all scored neurons.\n",
      # Hit rate is IN-SAMPLE (the cut was fitted on these types), so the cross-validated
      # sensitivity is quoted beside it.
        sprintf("%.0f%% are above the NP-DCV threshold (gold-brown dashed). NB that is IN-SAMPLE -- the cut was fitted on these types -- and the cross-validated sensitivity is %s. ",
                100 * hit,
                { cvs <- tryCatch(readRDS("data/thresholds/peptidergic_threshold.rds")[[paste0(ds$name, "_cv_sens")]], error = function(e) { warning("panels_soma_dcv_validation.R: ", conditionMessage(e), " -- using NA_real_", call. = FALSE); NA_real_ })
                  if (is.na(cvs)) "not available (rebuild data/thresholds/peptidergic_threshold.rds)" else sprintf("%.2f", cvs) }),
        sprintf(paste0("%d of %d rest on one neuron (", if (colour_by == "cluster") "diamond" else "hollow", "). Density is NP-DCV volume per soma volume. Cell types named in BOLD are DCV-rich (type median soma NP-DCV density, over ALL the type's scored neurons, above the dataset threshold); %d of %d here.\n"),
                sum(stats$single), nrow(stats), .rich_style$n_rich, .rich_style$n),
        if (length(neg_ord)) sprintf("Right of the rule: the %d known-negative cell types (no neuropeptide by type-level scRNA-seq; data/reference/np_negative_types.csv), %d of them above the threshold. ",
                                     length(neg_ord), sum(stats_neg$md > thr_v)) else "",
        if (!is.null(xr)) sprintf("Ranking agrees between connectomes: Spearman %.2f over %d cell types shared with %s.",
                                  xr$rho, xr$n, if (ds$name == "banc") "FAFB" else "BANC") else ""
      ),
    # One-line y title (ASB); units are in the subtitle, which reaches the legend.
      # NOT AXIS_SOMA_DCV here (O2, 2026-11-01 late): at h_main 3.5 the data region is ~1 in tall, and a
      # bracket line of either 26 or 19 characters ran past the canvas top (read off two rebuilt PNGs). One
      # line, units in the legend, until the panel gets more height -- which figure 1 (8.98 of 9.0 in) has not.
      # Units back on the axis (review 2026-11-04: (m) and (n) give them, (l) did not), as a SECOND line, and the
      # title TOP-aligned (hjust = 1 below) so it runs down beside the type names instead of past the canvas top.
      # The bracket goes to line 2 (wrap_axis_titles); the title is placed by hjust below.
      x = NULL, y = AXIS_SOMA_NP_DCV
    ) +
  # theme_house(): 6 pt type names fit ~67 rotated labels across the page width
    theme_house(legend = "inside") +
  # DCV-rich types in bold (paper-wide convention), all labels black (ASB, 2026-09-01). The
  # face vector is aligned to levels(kp$cell_type), the draw order.
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                     colour = "black", face = face_all),
          # Top-aligned, so "soma DCV density" sits on the axis and only the unit line overhangs below it (review
          # 2026-11-04 asked for centred: the unit line is longer than the ~1.2 in band, so centred it ran off the
          # canvas top -- tried and read off the render; h_main 3.8 shortened the overhang instead).
          axis.title.y = element_text(hjust = 1)) +
    house_legend("inside", pos = c(0.005, 0.01)) + theme(legend.box.just = "bottom")
}

# ---------------------------------------------------------------------------
# Cross-dataset agreement: ONE computation, three consumers
# ---------------------------------------------------------------------------
# Three cross-dataset R-squareds, computed together so they cannot drift apart:
#   ct_r2     cell-type medians over EVERY shared type (the panel the paper draws)
#   pn_r2     the same identified neuron, matched on fafb_match (the stricter test)
#   pn_ct_r2  cell-type medians restricted to the matched subset (like-for-like control:
#             shows pn_r2 is lower because type medians average noise away)
# The per-type value is the MEDIAN of positive soma densities (log-space statistic, rules 14 and 16), the same
# statistic R/process/compute_threshold.R fits the DCV-rich cut on; until the 2026-11-27 release review it was the
# arithmetic mean, which a few very dense neurons pull up.
# Returns a list of the three with their n, plus super-class and per-neuron tables.
cross_dataset_stats <- function() {
  stopifnot(exists("fafb.meta"), exists("banc.dcv"))
  # soma NP-DCV density, the DCV-rich threshold's metric: figure 1 (i) draws the cut on these axes
  fcol <- dcv_rich_density_col("fafb"); bcol <- dcv_rich_density_col("banc")
  fafb.meta <- fafb.meta %>% dplyr::mutate(soma_dcv_density = .data[[fcol]])
  banc.dcv  <- banc.dcv  %>% dplyr::mutate(banc_soma_dcv_density = .data[[bcol]])
  fold <- function(s) sub("^ascending_visceral_circulatory$", "visceral_circulatory", s)

  bkey <- if ("fafb_cell_type" %in% colnames(banc.dcv)) "fafb_cell_type" else "cell_type"
  if (bkey != "fafb_cell_type")
    warning("cross_dataset_stats(): banc.dcv has NO `fafb_cell_type` column -- FALLING BACK to ",
            "BANC's own `cell_type`, which agrees with the per-neuron ground truth only 91.3% ",
            "of the time and collides with FAFB names on optic-lobe types. The cell-type R2 ",
            "returned here is NOT the paper's number. Refresh the BANC annotation cache.")

  # --- cell-type level, every shared type ---
  fm <- fafb.meta %>%
    filter(!is.na(soma_dcv_density), soma_dcv_density > 0, !is.na(cell_type), cell_type != "") %>%
    group_by(cell_type) %>% summarise(fafb = median(soma_dcv_density), .groups = "drop")
  bm <- banc.dcv %>%
    filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0,
           !is.na(.data[[bkey]]), .data[[bkey]] != "") %>%
    group_by(cell_type = .data[[bkey]]) %>%
    summarise(banc = median(banc_soma_dcv_density), .groups = "drop")
  ct <- inner_join(fm, bm, by = "cell_type")
  if (nrow(ct) < 10) stop("only ", nrow(ct), " shared cell types -- check cell_type harmonisation")
  ct_r2 <- summary(lm(log2(banc) ~ log2(fafb), data = ct))$r.squared
  ct_rho <- suppressWarnings(cor(ct$fafb, ct$banc, method = "spearman"))

  # --- super-class level ---
  fs <- fafb.meta %>% filter(!is.na(soma_dcv_density), soma_dcv_density > 0, !is.na(super_class)) %>%
    mutate(super_class = fold(super_class)) %>%
    group_by(super_class) %>% summarise(fafb = median(soma_dcv_density), nf = n(), .groups = "drop")
  bs <- banc.dcv %>% filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0, !is.na(super_class)) %>%
    mutate(super_class = fold(super_class)) %>%
    group_by(super_class) %>% summarise(banc = median(banc_soma_dcv_density), nb = n(), .groups = "drop")
  sc <- inner_join(fs, bs, by = "super_class") %>% filter(nf >= 30, nb >= 30)
  sc_rho <- suppressWarnings(cor(sc$fafb, sc$banc, method = "spearman"))

  # --- per neuron, matched on fafb_match ---
  pn <- NULL; pn_r2 <- pn_rho <- pn_ct_r2 <- ratio <- NA_real_
  if (!"fafb_match" %in% names(banc.dcv)) {
    warning("cross_dataset_stats(): banc.dcv lacks `fafb_match` -- the PER-NEURON cross-dataset ",
            "validation is SKIPPED entirely and its numbers return NA. This is the paper's ",
            "strongest reproducibility test; refresh the annotation cache rather than quoting ",
            "the cell-type number in its place.")
  } else {
    b <- banc.dcv %>%
      filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0,
             !is.na(fafb_match), nchar(as.character(fafb_match)) > 3) %>%
      transmute(fafb_id = as.character(fafb_match), banc = banc_soma_dcv_density,
                cell_type = as.character(.data[[bkey]]))
    f <- fafb.meta %>% filter(!is.na(soma_dcv_density), soma_dcv_density > 0) %>%
      transmute(fafb_id = as.character(root_783), fafb = soma_dcv_density)
    pn <- inner_join(b, f, by = "fafb_id")
    pn_r2 <- summary(lm(log10(banc) ~ log10(fafb), data = pn))$r.squared
    pn_rho <- suppressWarnings(cor(pn$banc, pn$fafb, method = "spearman"))
    ratio <- median(pn$banc / pn$fafb)
    ctm <- pn %>% filter(!is.na(cell_type), cell_type != "") %>% group_by(cell_type) %>%
      summarise(banc = median(banc), fafb = median(fafb), .groups = "drop")
    pn_ct_r2 <- summary(lm(log10(banc) ~ log10(fafb), data = ctm))$r.squared
  }

  list(ct = ct, ct_r2 = ct_r2, ct_rho = ct_rho, ct_n = nrow(ct),
       sc = sc, sc_rho = sc_rho, sc_n = nrow(sc),
       pn = pn, pn_r2 = pn_r2, pn_rho = pn_rho, pn_n = if (is.null(pn)) 0L else nrow(pn),
       pn_ct_r2 = pn_ct_r2, ratio = ratio)
}


# ---------------------------------------------------------------------------
# Panel: FAFB vs BANC cross-dataset overlay, one point per shared cell type (main panel).
# ---------------------------------------------------------------------------
#' Short display names for super classes (raw names are too wide for 4-column slots and
#' panel keys; full names stay in the data and legend). Unlisted names lose underscores.
.sc_short <- function(x) {
  m <- c(central_brain_intrinsic = "cen. brain", optic_lobe_intrinsic = "optic lobe",
           # "vis." shortening keeps the super-class KDE key from clipping
         ventral_nerve_cord_intrinsic = "n. cord", visual_projection = "vis. proj.",
         visual_centrifugal = "vis. centr.", visceral_circulatory = "visceral / circulatory",
         # never "visceral" alone (ASB 2026-10-30)
         ascending_visceral_circulatory = "visceral / circulatory (asc.)")
  out <- unname(m[x]); ifelse(is.na(out), gsub("_", " ", x), out)
}

#' FULL display names for super classes, for figure 1's (l) key and (m) curve labels (review 2026-11-04: "cen.
#' brain", "vis. proj." and "n. cord" are abbreviations a reader must decode). .sc_short() stays for the narrow
#' panels elsewhere in the paper.
.sc_full <- function(x) {
  m <- c(central_brain_intrinsic = "central brain", optic_lobe_intrinsic = "optic lobe",
         ventral_nerve_cord_intrinsic = "nerve cord", visual_projection = "visual projection",
         visual_centrifugal = "visual centrifugal", visceral_circulatory = "visceral / circulatory",
         ascending_visceral_circulatory = "visceral / circulatory (ascending)")
  out <- unname(m[x]); ifelse(is.na(out), gsub("_", " ", x), out)
}

#' Darkened label ink for pale class colours (e.g. visceral beige, motor pink): RGB is
#' scaled down until relative luminance < 0.52; dark colours are untouched. Dots keep the
#' palette colour; only label text uses this.
.label_ink <- function(cols) {
  vapply(cols, function(cl) {
    v <- as.numeric(grDevices::col2rgb(cl)) / 255
    lum <- function(x) sum(c(0.2126, 0.7152, 0.0722) * x)
    while (lum(v) > 0.52) v <- v * 0.85
    grDevices::rgb(v[1], v[2], v[3])
  }, "")
}

panel_cross_dataset_overlay <- function(st = cross_dataset_stats()) {
  ct <- st$ct; r2 <- st$ct_r2; rho_ct <- st$ct_rho
  # Super-class medians are no longer drawn (ASB, 2026-10-15); st$sc stays in the sidecar.

  rng <- range(c(quantile(ct$fafb, c(.005, .995)), quantile(ct$banc, c(.005, .995))))

  ggplot(ct, aes(x = fafb, y = banc)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = unname(paper.cols[["line_grey"]]), linewidth = 0.4) +
    # grey marks, near-black fit, the statistic top-left (stat_note)
    geom_point(alpha = 0.35, size = 0.85, colour = house_col("mark"), stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = house_col("ink"), linewidth = 0.6) +
    # Print the rank statistic over cell types first: it is the one the legend says to
    # quote (scales differ, so agreement is rank-order only).
    # the FAFB (x) and BANC (y) DCV-rich thresholds, and each axis's 50th and 99th percentile of scored neurons
    # (review 2026-11-04: the soma-density scatters carried no reference)
    .hx_soma_refs(x = "fafb", y = "banc") +
    # NO STATISTICS ON THE PANEL (ASB 2026-11-09 panel rules): rho, R-squared and n are in the stats sidecar
    # (soma_dcv_fafb_vs_banc_overlay_stats.txt, build_figure_2_panels) and numbers.R.
    # decimal tick labels, as on the L-R pair beside it
    scale_x_log10(breaks = c(0.001, 0.01, 0.1), labels = .hx_log_labels) +
    scale_y_log10(breaks = 10^(-4:-1), labels = .hx_log_labels) +
    .hx_logticks() +
    # 1.9x headroom on both axes: rng is the central 99% span, so without it the top cell
    # types draw past the axes.
    # x reaches at least 0.14 so the 0.1 tick's LABEL lies inside the asset: at rng[2] * 1.9 alone (~0.11)
    # the tick sits on the panel's right edge and the device cuts "0.1" in half.
    coord_cartesian(xlim = c(rng[1], max(rng[2] * 1.9, 0.14)), ylim = c(rng[1], rng[2] * 1.9), clip = "on") +
    labs(
      title = "Soma NP-DCV density agrees across two connectomes",
    # paste(), not paste0(): paste0 ran the wrapped words together in the legend.
      subtitle = paste("One point per shared cell type, its median in each connectome.",
                       "Dashed y = x; the scales differ and the slope is below 1, so agreement is",
                       "RANK-ORDER only -- which is why the panel prints the rank statistic",
                       "(Spearman's rho over the shared cell types) above the R-squared.",
                       "Axes are soma NP-DCV density (NP-DCV volume / soma volume).",
                       "Dashed: the FAFB (vertical) and BANC (horizontal) NP-DCV thresholds; dotted: the 50th and",
                       "99th percentiles of scored neurons in each connectome."),
    # "soma" dropped from axis titles to fit (ASB, 2026-10-15); the legend says soma.
      # REJECTED (style review 2026-11-09, "give the y title its unit line"): tried and rendered -- at this 2.41 in canvas
      # the 2.0 in unit line runs past the 1.65 in box and was cut at the canvas top, and the extra title width pushed
      # the x title off the right edge. Same quantity as x, whose title carries the unit; the legend says so.
      x = axis_soma_np_dcv("FAFB"), y = gsub(" ", "\u00a0", sub("\n.*", "", axis_soma_np_dcv("BANC")))   # x the shared two-line title (2026-11-29); y line 1 only: rendered two-line on 2026-11-29, the y unit line pushed the box right and the x title off the canvas edge (17/72 slot). Older notes follow   # no-break spaces, as (j): the wrapper's estimate split it; y ONE line since the 17/72 slot (2026-11-09): two lines clipped both titles at 2.41 in; the x title carries the shared unit   # y ONE line: these pinned-width scatters have no left gutter for a second line (it was cut at the canvas edge); the x title carries the units. Meaning + units (ASB 2026-11-01); shortened on O2 2026-11-01: the 48-character form clipped on both axes at this 2.38 in slot (about 20 characters fit a line)
    ) +
  # Fixed panel box shared with the other scatters (theme.R).
    theme_house(legend = "none") + .hx_scatter_box() + .hx_unit_titles()
}

# ---------------------------------------------------------------------------
# DCV-rich threshold calibration and its separation panel.
# The threshold is a cell-type-level ROC (Youden's J) separating cell types with
# protein-level neuropeptide evidence from the rest, per dataset (shared calibration is why
# the DCV-rich fractions are comparable).
#
# Landmark cell types named on the separation panels:
#  * The two brain panels name the SAME types, present in both connectomes (matched on
#    BANC's fafb_cell_type). Dropped for this reason: m_NSC_DH44, DNc01/02 (FAFB only),
#    m_NSC_CRZ and AstA1-4 (absent under those names), L1 (FAFB only), Tm3 (3 BANC
#    neurons, cannot be checked within type).
#  * The nerve cord has its own call-outs (FAFB is brain only): MNad03/MNad13 (abdominal
#    Dh44/leucokinin), EN27X010 (FMRFa), IN13B029 (DCV-richest cord type with no peptide
#    record) and IN10B057 (largest low-density type).
# Nerve-cord peptide records come from MANC without evidence levels, so the strict
# protein-level positive set is empty there: .threshold_calibration() falls back to "any
# peptide annotation" when the strict set is too small, and the panel says which rule ran.
# ---------------------------------------------------------------------------

#' Per-cell-type median soma DCV density, n, and peptidergic flag (KCs excluded).
#' `type_col`: `cell_type`, or `fafb_cell_type` to address BANC types by FAFB names.
#' `strict = TRUE`: protein-level evidence only (the paper's positive set, as in
#' R/process/compute_threshold.R); FALSE: any peptide annotation.
.ct_medians <- function(d, dens_col, type_col, strict = TRUE) {
  has_pep <- !is.na(d$known_peptides) & d$known_peptides != ""
  pos <- if (strict) has_pep & d$known_peptides_evidence %in% "protein_expression" else has_pep
  data.frame(cell_type = as.character(d[[type_col]]), dens = as.numeric(d[[dens_col]]),
             pos = pos, stringsAsFactors = FALSE) %>%
    dplyr::filter(!is.na(dens), dens > 0, !is.na(cell_type), cell_type != "",
                  !grepl("^KC", cell_type)) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(med = median(dens), n = dplyr::n(),
                     is_pep = as.integer(any(pos)), .groups = "drop")
}

.threshold_calibration <- function() {
  suppressMessages({ library(pROC); library(tidyr); library(ggrepel) })
  # Brain landmarks: matched in both connectomes; short names so labels fit the facet.
  # Peptide names in FlyBase case ("Ilp2", not "DILP"; review 2026-11-04). REJECTED from the same review: "label
  # every point with its cell type (m_NSC_DILP ...)" -- the facets are ~1 in wide at saved size and m_NSC_DILP alone
  # is 0.7 in, so cell-type names either clip at the facet edge or squeeze the violins to slivers (tried and read off
  # the render). Known types keep their peptide, the rest their cell type; the legend maps each name to its type.
  LAND_BRAIN <- c(m_NSC_DILP = "Ilp2", `l-LNv` = "PDF", DSKMP3 = "DSK", DN1pA = "DN1p",
                  Mi1 = "Mi1", T4a = "T4")
  LAND_VNC   <- c(EN27X010 = "FMRFa", MNad03 = "Dh44/Lk", MNad13 = "Dh44/Lk",
                  IN13B029 = "IN13B029", IN10B057 = "IN10B057")
  LAB <- c("FAFB brain", "BANC brain", "BANC cord")
  thr_all <- readRDS("data/thresholds/peptidergic_threshold.rds")

  # ROC per connectome over the rows the threshold was FITTED on: BANC is calibrated on
  # brain types only (`banc_calibration` in the RDS), so its curve is brain-only. Warns if
  # the drawn AUC differs from the stored one. The single CNS-wide BANC cut is drawn on both
  # BANC separation panels.
  calc <- function(ds, thr, stored_auc = NA_real_) {
    dd <- ds$data
    if (identical(ds$name, "banc") && identical(thr_all$banc_calibration, "brain only")) {
      if (!"banc_region" %in% names(dd))
        stop("threshold ROC: BANC is calibrated brain-only but banc.dcv has no banc_region ",
             "column -- refusing to draw a CNS-wide curve under a brain-only label.")
      dd <- dd %>% dplyr::filter(!(banc_region %in% "ventral_nerve_cord"))
    }
    ct <- .ct_medians(dd, ds$density, "cell_type")
    r <- pROC::roc(ct$is_pep, ct$med, direction = "<", quiet = TRUE)
    if (is.finite(stored_auc) && abs(as.numeric(pROC::auc(r)) - stored_auc) > 0.005)
      warning(sprintf("threshold ROC (%s): drawn AUC %.3f differs from data/thresholds/peptidergic_threshold.rds (%.3f) -- the curve and the stored calibration are not the same fit. Rebuild the RDS or fix the row filter.",
                      ds$label, as.numeric(pROC::auc(r)), stored_auc), call. = FALSE)
    yc <- pROC::coords(r, thr, input = "threshold", ret = c("specificity", "sensitivity"))
    list(label = ds$label, colour = ds$colour, thr = thr, auc = as.numeric(pROC::auc(r)),
         roc_df = data.frame(fpr = 1 - r$specificities, tpr = r$sensitivities, label = ds$label),
         youden = data.frame(fpr = 1 - yc$specificity[1], tpr = yc$sensitivity[1], label = ds$label),
         ct = ct)
  }
  f <- calc(dcv_dataset("fafb"), thr_all$threshold, thr_all$fafb_auc)
  b <- calc(dcv_dataset("banc"), thr_all$banc_threshold, thr_all$banc_auc)

  # Brain = everything not in the nerve cord, which keeps the optic lobes.
  bd    <- dcv_dataset("banc")$data
  brain <- bd %>% dplyr::filter(!is.na(banc_region), banc_region != "ventral_nerve_cord")
  vnc   <- bd %>% dplyr::filter(banc_region %in% "ventral_nerve_cord")

  bb_ct     <- .ct_medians(brain, dcv_rich_density_col("banc"), "cell_type")
  vn_strict <- .ct_medians(vnc,   dcv_rich_density_col("banc"), "cell_type")
  strict_ok <- sum(vn_strict$is_pep) >= 3
  vn_ct     <- if (strict_ok) vn_strict else
    .ct_medians(vnc, dcv_rich_density_col("banc"), "cell_type", strict = FALSE)

  tag <- function(x, lab) dplyr::mutate(x, label = lab,
    grp = ifelse(is_pep == 1, "known neuropeptidergic", "other cell types"))
  sep_ct <- dplyr::bind_rows(tag(f$ct, LAB[1]), tag(bb_ct, LAB[2]), tag(vn_ct, LAB[3]))
  sep_ct$label <- factor(sep_ct$label, levels = LAB)

  # BANC brain call-outs addressed by fafb_cell_type, so they are the same types as FAFB's.
  bb_key <- .ct_medians(brain, dcv_rich_density_col("banc"), "fafb_cell_type")
  matched <- intersect(f$ct$cell_type, bb_key$cell_type)
  miss <- setdiff(names(LAND_BRAIN), matched)
  if (length(miss))
    warning("brain call-outs not matched across datasets and therefore not drawn: ",
            paste(miss, collapse = ", "), call. = FALSE, immediate. = TRUE)
  LAND_BRAIN <- LAND_BRAIN[names(LAND_BRAIN) %in% matched]

  pick <- function(x, lab, land) x %>%
    dplyr::filter(cell_type %in% names(land)) %>%
    dplyr::transmute(label = lab, med = med, n = n, nm = unname(land[cell_type]),
                     grp = ifelse(is_pep == 1, "known neuropeptidergic", "other cell types"))
  land_df <- dplyr::bind_rows(pick(f$ct, LAB[1], LAND_BRAIN),
                              pick(bb_key, LAB[2], LAND_BRAIN),
                              pick(vn_ct, LAB[3], LAND_VNC))
  land_df$label <- factor(land_df$label, levels = LAB)

  thr_df <- data.frame(label = factor(LAB, levels = LAB), thr = c(f$thr, b$thr, b$thr))

  list(f = f, b = b, cols = c(FAFB = f$colour, BANC = b$colour), thr_all = thr_all,
       sep = list(ct = sep_ct, land = land_df, thr = thr_df, labs = LAB,
                  n_brain_land = length(LAND_BRAIN), vnc_strict = strict_ok,
                  n_vnc_pos = sum(vn_ct$is_pep)))
}


#' The part of the "other cell types" violin above the DCV-rich cut, as polygons (drawn red:
#' these unlabelled types are likely peptidergic too; grey is not a known-negative set; ASB,
#' 2026-09-01). Geometry is read from ggplot's own violin layer so the overlay matches the
#' violin exactly. Returns NULL with a warning if the layer cannot be read.
.violin_above <- function(p, thr_by_panel, grp_level = "other cell types") {
  b <- tryCatch(ggplot2::ggplot_build(p), error = function(e) NULL)
  if (is.null(b)) {
    warning("panel_threshold_separation: could not build the plot to extract violin geometry -- ",
            "the above-threshold overlay is OMITTED and the gray violin will read as though it ",
            "were a known-negative set. Fix rather than ship.", call. = FALSE)
    return(NULL)
  }
  vi <- which(vapply(b$plot$layers, function(l) inherits(l$geom, "GeomViolin"), logical(1)))[1]
  if (is.na(vi)) { warning("panel_threshold_separation: no violin layer found.", call. = FALSE); return(NULL) }
  d <- b$data[[vi]]
  need <- c("x", "y", "violinwidth", "PANEL", "group")
  if (!all(need %in% names(d))) {
    warning("panel_threshold_separation: the violin layer lacks ", 
            paste(setdiff(need, names(d)), collapse = ", "),
            " -- ggplot2's internals changed; overlay OMITTED.", call. = FALSE)
    return(NULL)
  }
  wd <- if ("width" %in% names(d)) d$width else 0.9
  lv <- levels(droplevels(factor(b$plot$data$grp)))
  keep <- which(lv == grp_level)
  out <- list()
  for (pan in unique(d$PANEL)) {
    lab <- levels(b$plot$data$label)[as.integer(pan)]
    ythr <- log10(thr_by_panel$thr[match(lab, thr_by_panel$label)])
    if (!is.finite(ythr)) next
    dd <- d[d$PANEL == pan, , drop = FALSE]
    # the violin group whose x sits at the "other cell types" tick
    gx <- unique(dd$x)[order(unique(dd$x))]
    if (length(gx) < keep) next
    dd <- dd[abs(dd$x - gx[keep]) < 1e-8 & dd$y >= ythr, , drop = FALSE]
    if (nrow(dd) < 3) next
    dd <- dd[order(dd$y), , drop = FALSE]
    w <- (if (length(wd) > 1) wd[1] else wd)
    left  <- data.frame(x = dd$x - dd$violinwidth * w / 2, y = dd$y)
    right <- data.frame(x = dd$x + dd$violinwidth * w / 2, y = dd$y)
    poly <- rbind(left, right[rev(seq_len(nrow(right))), ])
    poly$label <- lab
    poly$piece <- paste0(pan, "_", keep)
    out[[length(out) + 1]] <- poly
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

#' Separation panel: per-cell-type median soma DCV, known-peptidergic vs other, in the FAFB
#' brain, BANC brain and BANC nerve cord, with the threshold and landmark types (see the note
#' above .ct_medians()).
#: Right-hand expansion of the separation panel's discrete x axis (room for call-outs and the percentile labels).
# Every call-out sits in ONE right-hand column clear of both violins (review 2026-11-04: names stacked against the
# known violin, over the other violin and on the y axis line); the violins are wider than before (0.65 -> 0.85).
# A left gutter for the known group's names was tried and failed: each facet's own y tick labels sit there.
SEP_LEFT_ADD <- 0.4
SEP_RIGHT_ADD <- 2.0
SEP_VIOLIN_W <- 0.9
#: The one facet whose percentile lines carry their names (see panel_threshold_separation).
SEP_PCT_LABEL_FACET <- "BANC cord"

panel_threshold_separation <- function(cal = .threshold_calibration()) {
  s <- cal$sep
  base <- ggplot(s$ct, aes(grp, med, fill = grp)) +
    geom_violin(alpha = 0.6, scale = "width", colour = NA, width = SEP_VIOLIN_W) +
    facet_wrap(~ label, nrow = 1) + scale_y_log10()
  above <- .violin_above(base, s$thr)
  # REJECTED (review 2026-11-04, "show the jittered points in all three facets"): these dots are the FAFB manual
  # review's outcome, not the cell types; there is no BANC review, so dots in the BANC facets would mean something else.
  # Manually reviewed FAFB cell types as dots, coloured by the review outcome (ASB,
  # 2026-09-01). Position is this panel's per-type median over all its neurons (so the dot
  # sits on the violin); only the colour comes from the review. FAFB brain facet only: there
  # is no BANC review.
  rev_dots <- tryCatch({
    if (!exists("review_roc_data")) source("R/figures/panels_manual_review.R")
    rt <- review_roc_data()$type
    dd <- merge(s$ct[s$ct$label == "FAFB brain", c("cell_type", "med", "grp", "label")],
                data.frame(cell_type = rt$cell_type,
                           seen = ifelse(rt$pos, "reviewer saw DCVs", "reviewer saw none")),
                by = "cell_type")
    if (nrow(dd)) dd else NULL
  }, error = function(e) {
    warning("panel_threshold_separation: the human review could not be loaded (", 
            conditionMessage(e), ") -- the reviewed-type DOTS are OMITTED. The panel still ",
            "draws, so check for this warning rather than assuming the review is absent.",
            call. = FALSE)
    NULL
  })
  # PERCENTILE LINES ARE LABELLED IN ONE FACET ONLY. Flush right in every facet, the
  # labels shared one band with the call-outs, which are nudged right and repelled only vertically: "DN1p" printed
  # into "99th" in both brain facets and "DSK" into FAFB's "99th". Three fixes were tried on the render and failed:
  # a wider right gutter (3.3 units still abutted), the labels as repel obstacles (three labels fill most of the
  # gutter's height, so a call-out pushed off one landed on the next, or on the threshold), and the labels in a left
  # gutter (they overprinted the "known" violins, and the narrowed right gutter clipped the gold key). The lines are
  # the same three percentiles in the same order in every facet, so they are named once, in SEP_PCT_LABEL_FACET --
  # the nerve cord, whose right side has no call-outs at those heights -- and the legend says so.
  pct_lab <- dplyr::mutate(.pct_h_labels_by(s$ct, "label", "med"),
                           vj = 1.4) |>
    # every name BELOW its line, and a line within 0.27 decades of the threshold unnamed (style review 2026-11-09: on
    # the shared y scale the nerve-cord 95th name sat on the threshold and the 50th on the 75th line)
    dplyr::filter(abs(log10(q) - log10(s$thr$thr[match(label, s$thr$label)])) > 0.27)
  if (!SEP_PCT_LABEL_FACET %in% pct_lab$label)
    warning("panel_threshold_separation: facet '", SEP_PCT_LABEL_FACET, "' is absent, so the percentile lines are ",
            "UNLabeled in every facet (fell back FROM one labeled facet TO none).", call. = FALSE)
  pct_lab <- pct_lab[pct_lab$label == SEP_PCT_LABEL_FACET, , drop = FALSE]
  # 95th / 99th start further right (laptop1 review 2026-11-29): at x = 2.55 they sat on the "other" violin's gold tail.
  pct_lab$x <- ifelse(pct_lab$lab %in% c("95th", "99th"), 2.85, 2.55)
  rep_dat <- rbind(data.frame(label = s$land$label, med = s$land$med,
                              x = match(as.character(s$land$grp), c("known neuropeptidergic", "other cell types")),
                              nm = s$land$nm, ps = 1.3))
  # Per-name vertical start offsets, log10 decades (style review 2026-11-09, on the shared y scale): BANC cord IN10B057
  # down, off the "50th" name now drawn under its line. BANC brain DN1p was tried at +0.12 and +0.3 and did not move (it is
  # held under DSK by the repel); it sits clear of the threshold on a white halo over the 95th line.
  .sep_ny <- c(`BANC cord|IN10B057` = -0.22)
  rep_dat$ny <- unname(ifelse(paste(rep_dat$label, rep_dat$nm, sep = "|") %in% names(.sep_ny),
                              .sep_ny[paste(rep_dat$label, rep_dat$nm, sep = "|")], 0))
  ggplot(s$ct, aes(grp, med, fill = grp)) +
    # `base` uses the same width so the gold-brown overlay matches.
    geom_violin(alpha = 0.6, scale = "width", colour = NA, width = SEP_VIOLIN_W) +
    { if (!is.null(above))
        geom_polygon(data = above, aes(x = x, y = 10^y, group = piece),
                     inherit.aes = FALSE, fill = house_col("accent"),
                     alpha = 0.75, colour = NA) } +
    { if (!is.null(rev_dots))
        # No legend (a bottom legend collapsed the plot region to a zero viewport); the dot
        # colours are named in the subtitle. Two greys: black = vesicles seen, grey = none.
        scale_colour_manual(values = c(`reviewer saw DCVs` = house_col("ink"),
                                       `reviewer saw none` = house_col("mark")),
                            name = NULL, guide = "none") } +
    geom_boxplot(width = 0.12, fill = "white", alpha = 0.5, outlier.shape = NA) +
    # Drawn after the boxplot and jittered wider than it, or the white fill hides them.
    { if (!is.null(rev_dots))
        geom_point(data = rev_dots, aes(x = grp, y = med, colour = seen),
                   inherit.aes = FALSE,
                   position = position_jitter(width = 0.26, height = 0, seed = 1),
                   size = 1.0, alpha = 0.9, stroke = 0) } +
    # Percentile lines per facet (within-dataset, never pooled; ASB, 2026-09-16), drawn under
    # the threshold and landmarks.
    percentile_layers_h_by(s$ct, "label", "med", label = FALSE) +
    # Labels drawn here, flush right, in one facet (see pct_lab): 95th/99th below their line, the rest above;
    # a label within 0.12 decades of the threshold is dropped.
    ggplot2::geom_text(data = pct_lab,
                       ggplot2::aes(x = x, y = q, label = lab, vjust = vj),
                       # left-aligned just past the "other" violin, not flush right (review 2026-11-04, second pass: with the
                       # wider facet spacing the flush-right names slid onto the violin and its box)
                       hjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                       colour = unname(paper.cols[["dark_grey"]]), inherit.aes = FALSE) +
    geom_hline(data = s$thr, aes(yintercept = thr), linetype = "dashed",
               colour = house_col("accent"), linewidth = 0.5) +
    # No "gold: above cut" key on the panel (ASB 2026-10-30): the legend says it.
    geom_point(data = s$land, aes(grp, med), inherit.aes = FALSE, colour = "black", size = 1.3) +
    # Call-outs move only vertically, into one column right of the "other" violin (xlim), with a wider box padding.
    house_labels(data = rep_dat, aes(x, med, label = nm, point.size = ps), inherit.aes = FALSE,
                 # column starts at x 2.6, past the "other" violin's half-width (0.45) and the review dots' jitter (0.26)
                 # (review 2026-11-04, second pass: "DN1p" and "Mi1" sat on FAFB's dark review dots); gray leaders, so the
                 # known-group leaders that must cross the "other" violin to reach the column read as leaders, not data
                 # REJECTED in part (review 2026-11-04, second pass): "widen the facets" -- the panel is pinned to its
                 # 10/24 page slot (a wider slot is a layout change), so violin width trades 1:1 against the call-out
                 # column; and a known-group leader must cross the "other" violin to reach a right-hand column (a left
                 # column collides with the facet's own y tick labels, see SEP_LEFT_ADD). White halo: the threshold
                 # line runs on through the column and under "DN1p".
                 colour = "black", bg.colour = "white", bg.r = 0.12,
                 # column 2.6 -> 2.8 (style review 2026-11-09: FAFB's "Mi1" and "T4" began on the review dots' edge)
                 box.padding = 0.35, nudge_x = 0.8, nudge_y = rep_dat$ny, hjust = 0, xlim = c(2.8, Inf),
                 min.segment.length = 0, direction = "y", point.padding = 0.15,
                 segment.colour = "grey40", max.overlaps = 30, seed = 1) +
    # ONE y scale across the facets (style review 2026-11-09): with free scales a decade spanned 0.64-0.93 in by facet,
    # so the threshold could not be compared by eye across them.
    facet_wrap(~ label, nrow = 1) +
    # One plain-decimal label format across facets; top headroom for IN13B029's call-out.
    scale_y_log10(labels = .hx_log_labels, expand = expansion(mult = c(0.05, 0.14))) +
    .hx_logticks("l") +
    # Fills: `known_peptidergic` for known types, pale grey for the others (`highlight` is
    # reserved for above-threshold); the above-cut part of the others is the gold accent.
    scale_fill_manual(values = c(`known neuropeptidergic` = unname(paper.cols[["known_peptidergic"]]),
                                 `other cell types` = house_col("context")), guide = "none") +
    # One word per group so the labels do not overprint; the legend says what each is.
    scale_x_discrete(labels = c(`known neuropeptidergic` = "known",
                                `other cell types` = "other"),
                     # asymmetric: left gutter for percentile labels, right room for call-outs
                     expand = expansion(add = c(SEP_LEFT_ADD, SEP_RIGHT_ADD))) +   # percentile labels sit flush right (see above)
    labs(title = "The separation the threshold achieves, in each part of the nervous system",
         subtitle = paste(
           "Median soma NP-DCV density per cell type, either side of the dashed NP-DCV threshold, for cell types",
           "with protein-level neuropeptide evidence and for every other type.",
           # Keep the subtitle short: a longer one collapsed the plot to a zero viewport.
           "The right-hand group is UNLabeled, not negative; gold-brown marks the part above the cut,",
           "which the threshold calls neuropeptidergic. Dots (FAFB only): black = a reviewer saw vesicles, gray = none.",
           sprintf("The two BRAIN panels name the SAME %d cell types (Ilp2 = m_NSC_DILP insulin cells, PDF = l-LNv, DSK = DSKMP3, DN1p = clock DN1pA, Mi1 and T4 = T4a visual; nerve cord: FMRFa = EN27X010, Dh44/Lk = MNad03 and MNad13, IN13B029, IN10B057)", s$n_brain_land),
           "-- matched between the connectomes on BANC's `fafb_cell_type`, the key that agrees 100% with",
           "the per-neuron `fafb_match` ground truth -- so they read against each other.",
           "BANC's threshold is a single CNS-wide value, so the same line is drawn on both BANC panels.",
           "FAFB is brain only, so the nerve cord carries its own call-outs and no FAFB counterpart.",
           if (s$vnc_strict)
             sprintf("(%d nerve-cord types are protein-level positives.)", s$n_vnc_pos)
           else
             sprintf(paste("Nerve-cord neuropeptide records are ported from MANC without an evidence level, so",
                           "its positive set is every type carrying ANY neuropeptide annotation (%d types),",
                           "a looser rule than the brain panels use."), s$n_vnc_pos)),
         # quantity with its ratio in brackets (ASB 2026-11-01), two lines allowed; the log ticks say it is log
         # three lines (2026-11-28): the NP-DCV unit line is longer than this 2.2 in panel and was cut at the canvas edge
         x = NULL, y = AXIS_SOMA_NP_DCV) +   # the shared two-line title (2026-11-29): the shorter unit line fits
    # Narrow facets: strip.clip = "off" so dataset names are never cut ("ANC brai" is wrong,
    # not short); x labels vertical so "known"/"other" do not overprint.
    # strip titles plain, not bold (review 2026-11-04)
    # clip off + wider facet spacing and right margin: a call-out may run past its facet's right edge into the gap
    # (review 2026-11-04: "IN13B029", "FMRFa", "DN1p" were cut at the facet edge)
    # the shared view is 0.0007-0.2 (style review 2026-11-09): the full shared range ran from FAFB's lowest whisker,
    # ~0.0004, and left the decade too short for the nerve-cord percentile names; ylim only clips the view
    coord_cartesian(ylim = c(7e-4, 0.2), clip = "off") +
    # strips are the house 7 pt bold, left-aligned (style spec 2026-11-09; were plain and centred)
    theme_house(legend = "none") + theme(strip.clip = "off",
                                         # 0.42 -> 0.55 in (review 2026-11-04, second pass: FAFB's "0.001" butted on "IN10B057")
                                         panel.spacing.x = grid::unit(0.55, "in"),
                                         plot.margin = ggplot2::margin(2, 0.3 * 72, 2, 2),
                                         axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
                                         # the two-line y title is longer than the FIG1_MN_HM panel: shift it down so it
                                         # runs beside the rotated x labels, where the gutter is empty (centred it ran
                                         # past the canvas top and lost its ")"; at hjust 1 the "(" was cut at the bottom)
                                         # hjust 1 (top-aligned) since the NP-DCV title (2026-11-28): its longer unit line was
                                         # cut at the canvas bottom at 0.8
                                         axis.title.y = element_text(hjust = 0.5, lineheight = 0.9))
}


# Save sizes. Panels are saved at slot width / 0.625 (the figure build contract), so
# text lands at ~7 pt on the page; change a slot in assemble_manuscript.R and move the size
# here with it. h_main is pinned so the _main assets of panels sharing a row have identical
# plot boxes.
# 2.384 -> 2.562 in (review 2026-11-04): the cell less the 8 pt tag gutter, not 16 pt, so the two-line axis titles
# (quantity, then UNIT_SOMA_DCV) fit beside the unchanged 1.65 in box. The assembler's f1_row4 moved with it.
# 17/72 of the page (ASB: "h slightly wider"): (h) takes 7/24 and (i-k) share the rest, 17/72 each.
ROW4_W <- .hx_w(17 / 72 * PAGE_W)   # the assembler's f1_row4 slot for (i-k)
LR_W <- .hx_w(7 / 24 * PAGE_W)      # (h), soma_dcv_lr_hemisphere_combined
# (h)'s data box is SQUARE again (style review 2026-11-09: an x = y comparison needs its diagonal at 45 degrees; the
# widened 2.0 x 1.65 in box read left/right agreement as a skew). The 7/24 cell keeps the extra width as gutter; the
# box cannot grow taller without raising the row, and figure 1 is at the 9 in cap.
LR_BOX_W <- get0("FIG1_SCATTER_PANEL_IN", ifnotfound = 1.65)
# shorter than square: the scatter box is not square (theme.R), and a taller asset would drive
# the row height (ASB, 2026-09-16: "Plots should loose some height")
ROW4_HM <- 2.45
TRIO_W <- 3 / 12 * PAGE_W / 0.625   # a 3-column slot (2.74 in)
TRIO_H <- 7.0     # draft asset: plot + title block (less left the overlay a zero viewport)

# Super-class KDE: full page width. SC_H is generous because the BANC subtitle wraps to
# ~13 lines and the KDE needs its full height under it (less gave a zero viewport).
SC_H <- 7.7   # draft asset: the KDE plus its title block
# (m) 13/24 and (n) 11/24 of the page (ASB: "m slightly thinner")
SC_SLOT_IN <- 13 / 24 * PAGE_W
SEP_SLOT_IN <- 11 / 24 * PAGE_W
SC_HM <- 2.4  # `_main` asset: the KDE alone (ASB, 2026-10-21: "m and n can lose height"; 2.7 -> 2.4 on
              # 2026-10-30 to pay for (l)'s taller peptide labels)
# Figure 1 (m, n) only: 2.4 -> 2.2 (style review 2026-11-09) to pay for the section key band under (f), which put the
# page at ~9.1 in (2.25 still left it at 9.01). SC_HM stays 2.4 for figure 2's FAFB twin of (m) and the fold-over-cut
# panels.
FIG1_MN_HM <- 2.2

build_figure_2_panels <- function() {
  message("Building Figure 2 panels...")
  build_fold_over_cut_panels()
  ok <- function(nm, expr) tryCatch(expr, error = function(e) message("  SKIP ", nm, ": ", e$message))

  for (w in c("fafb", "banc")) {
    ds <- dcv_dataset(w)
    ok(paste0("density_by_superclass_", w),                # 4-col slot (BANC version is fig 2f)
       # 5.48 for the widened 6/12 slot (see the separation panel below): TRIO_W is the
       # 4-column width this panel had before the legend arrived.
       save_panel(panel_density_by_superclass(ds), paste0("soma_dcv_density_by_superclass_", w),
               # 14/24 of the page (ASB, 2026-09-21); re-measure the key if the width moves.
                  # BANC: Figure 2 (c), 0.56 of the python assembler's row (5.58 in saved)
                  if (w == "banc") 5.58 else .hx_w(SC_SLOT_IN), SC_H, h_main = if (w == "banc") FIG1_MN_HM else SC_HM,   # less the 8 pt tag gutter (O2 2026-11-01: drew at 0.620, PANEL SHRUNK)
               # Both in figure_2/links: BANC is Figure 2 (c)
                  fig = "figure_2"))   # shares a row with (b)
    # BANC: the super-class version (old 1l) is off the page; it is still built for its _types/_neurons
    # exports (figure 5, numbers.R), and Figure 2 (a) draws the cluster-coloured version instead
    if (w == "banc") {
      ok("known_peptides_banc_exports", invisible(panel_known_peptidergic(ds)))
      ok("known_peptides_cluster_banc",
         save_panel(panel_known_peptidergic(ds, colour_by = "cluster"), "soma_dcv_known_peptides_cluster_banc",
                    10.45, 6.6, h_main = 4.0, axis_one_line = TRUE, fig = "figure_2"))
      next
    }
    ok(paste0("known_peptides_", w),
           # axis_one_line: keep "somatic DCV density" on one line (ASB, 2026-09-21).
       save_panel(panel_known_peptidergic(ds), paste0("soma_dcv_known_peptides_", w),
               # Full page width (67 rotated type labels). Check the last type label and the
               # key are not clipped after every rebuild.
                  # The names carry their protein-level peptides (ASB); the key sits in ONE row and the y title is
                  # the short "soma DCV density" (a longer one clips) so the page stays under the 9 in cap.
                  # BANC 3.75 gives a ~0.77 in data band on the page with the key inside it; FAFB keeps 3.5.
                  .hx_w(PAGE_W), 6.2, h_main = if (w == "banc") 3.75 else 3.5, axis_one_line = TRUE,
               # BANC version is figure 1 (j): written to figure_1/links.
                  fig = if (w == "banc") "figure_1" else "figure_2"))
  }
  # Both cross-dataset panels read one calculation, so their numbers come from the same join.
  xd <- cross_dataset_stats()
  ok("cross_dataset_overlay", {                           # figure 1 (i)
     save_panel(panel_cross_dataset_overlay(xd), "soma_dcv_fafb_vs_banc_overlay",
                ROW4_W, TRIO_H, h_main = ROW4_HM, fig = "figure_1")
     write_stat_sidecar(file.path("figures", "figure_1", "links", "soma_dcv_fafb_vs_banc_overlay"),
                        "Soma DCV density per shared cell type, FAFB against BANC (figure 1 i)",
                        c(sprintf("Shared cell types: %s", format(nrow(xd$ct), big.mark = ",")),
                          sprintf("Spearman rho over cell types: %.2f", xd$ct_rho),
                          sprintf("log-log lm R2: %.2f", xd$ct_r2)))
  })
  # Figure 1 combined L-R panel, at the same w/h_main as its row-mates.
  ok("lr_combined", {                                     # figure 1 (h), wider than its row-mates (ASB 2026-11-09)
     .lr <- panel_lr_correlation_combined()
     save_panel(.lr, "soma_dcv_lr_hemisphere_combined", LR_W, TRIO_H, h_main = ROW4_HM, fig = "figure_1")
     write_stat_sidecar(file.path("figures", "figure_1", "links", "soma_dcv_lr_hemisphere_combined"),
                        "Left against right soma DCV density per cell type, FAFB and BANC (figure 1 h)",
                        with(attr(.lr, "stats"), sprintf("%s: lm on log2, R2 = %.2f, n = %s cell types with both hemispheres",
                                                         dataset, r2, format(n, big.mark = ","))))
  })
  ok("threshold_calibration", {
    cal <- .threshold_calibration()
    # Draft height is DERIVED: h_main + the measured title/subtitle block. A hand-set height
    # is only right at one width; too little collapsed the plot to a zero viewport.
    .sep <- panel_threshold_separation(cal)
    # 10/24 of the page (ASB, 2026-09-21), so call-outs clear the percentile labels.
    .sep_w <- 2.70 / 0.625   # Figure 2 (b): the python assembler draws it 2.70 in wide (python/page_assembly/assemble_pages.py, row b-c), saved at slot / 0.625
    save_panel(.sep, "soma_dcv_threshold_separation",
                 # axis_one_line: keep "cell-type median" on one line (ASB).
               .sep_w, FIG1_MN_HM + label_block_height(plot_label_text(.sep), .sep_w),
               h_main = FIG1_MN_HM, axis_one_line = TRUE, fig = "figure_2")
  })
  message("Figure 2 panels done.")
}


# ---------------------------------------------------------------------------
# The two L-R panels overlaid in one frame (ASB, 2026-08-25), one colour per connectome.
# ---------------------------------------------------------------------------
panel_lr_correlation_combined <- function(datasets = c("fafb", "banc")) {
  get_lr <- function(w) {
    ds <- dcv_dataset(w)
    d <- ds$data; d$dens <- d[[ds$density]]
    if (!"side" %in% colnames(d)) stop("no side column for ", ds$label)
    d %>%
      dplyr::filter(!is.na(dens), dens > 0, side %in% c("left", "right"),
                    !is.na(cell_type), cell_type != "") %>%
      dplyr::group_by(cell_type, side) %>%
      # Per-type MEDIAN of positive densities (rules 14, 16), the statistic compute_threshold.R fits the DCV-rich
      # cut on; until the 2026-11-27 release review this was the arithmetic mean, which a few dense neurons pull up.
      dplyr::summarise(m = median(dens), .groups = "drop") %>%
      tidyr::pivot_wider(names_from = side, values_from = m) %>%
      dplyr::filter(!is.na(left), !is.na(right)) %>%
      dplyr::mutate(dataset = ds$label, .colour = ds$colour)
  }
  lr <- dplyr::bind_rows(lapply(datasets, get_lr))
  lvl <- unique(lr$dataset)
  lr$dataset <- factor(lr$dataset, levels = lvl)
  cols <- vapply(split(lr$.colour, lr$dataset), function(v) v[1], "")

  # R^2 per connectome, on logs -- the metric spans orders of magnitude
  stat <- lr %>% dplyr::group_by(dataset) %>%
    dplyr::summarise(r2 = summary(lm(log2(right) ~ log2(left)))$r.squared,
                     n = dplyr::n(), .groups = "drop")
  rng <- range(c(stats::quantile(lr$left, c(.001, .999)),
                 stats::quantile(lr$right, c(.001, .999))))
  lab <- stat %>% dplyr::mutate(
    label = sprintf("%s  R\u00b2 = %.2f", dataset, r2))
  # n goes to the subtitle (legend): with it the label overran the plot.
  .n_txt <- paste(sprintf("%s n = %s cell types", stat$dataset, format(stat$n, big.mark = ",")),
                  collapse = "; ")
  # The R^2 notes double as the key: top-left, in the dataset colours. Two short lines, not one long one (review
  # 2026-11-04 asked for one line "rho, R2, n" in every scatter: REJECTED -- at this 1.65 in box such a line spans the
  # whole box top and runs into the top-right data; top-left, at most two lines, is the row's shared placement).
  # NO STATISTICS ON THE PANEL (ASB 2026-11-09 panel rules): the R-squared notes are now the key alone -- the dataset
  # names in their colours, top-left -- and R-squared and n go to the stats sidecar (attr "stats").
  .notes <- .hx_word_key(stats::setNames(unname(cols[as.character(lab$dataset)]), as.character(lab$dataset)),
                         panel_in = LR_BOX_W)
  # Each connectome's DCV-rich threshold on both axes, dashed in that connectome's colour (review 2026-11-04: the
  # soma-density scatters carried no reference). Two thresholds, so the dataset colour, not the single gold-brown.
  thr_all <- readRDS("data/thresholds/peptidergic_threshold.rds")   # cuts on soma NP-DCV density, the metric get_lr() draws
  thr_df <- data.frame(dataset = factor(lvl, levels = lvl),
                       thr = vapply(lvl, function(l) if (l == "BANC") thr_all$banc_threshold else thr_all$threshold, 0))

  p <- ggplot(lr, aes(x = left, y = right, colour = dataset)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = unname(paper.cols[["line_grey"]]), linewidth = 0.4) +
    geom_vline(data = thr_df, aes(xintercept = thr, colour = dataset), linetype = "dashed", linewidth = 0.35) +
    geom_hline(data = thr_df, aes(yintercept = thr, colour = dataset), linetype = "dashed", linewidth = 0.35) +
    geom_point(alpha = 0.25, size = 0.85, stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.6) +
    .notes +
    scale_colour_manual(name = NULL, values = cols) +
    # three labelled decades, horizontal ticks; every decade keeps its log tick
    scale_x_log10(breaks = c(0.001, 0.01, 0.1), labels = .hx_log_labels) +
    scale_y_log10(breaks = 10^(-4:-1), labels = .hx_log_labels) +
    .hx_logticks() +
    coord_cartesian(xlim = rng, ylim = rng) +
    labs(title = "Soma NP-DCV density agrees between hemispheres, in both connectomes",
         subtitle = paste0(
           "One point per cell type: median soma NP-DCV density (NP-DCV volume / soma volume) of its left members against its ",
           "right. Gray dashed diagonal, y = x; solid lines, the per-connectome fits. Axes zoomed to ",
           "the central 99.8% of cell types, which only clips the view -- the fits ",
           "use every type. Dashed vertical and horizontal lines, each connectome's NP-DCV threshold in ",
           "its color (no percentile lines here: two datasets' would crowd the box). ", .n_txt, "."),
         # one-line axis titles (ASB, 2026-10-15); the title and subtitle say soma, left, right
         # quantity on line 1, the paper-wide unit on line 2 (review 2026-11-04)
         # "left-hemisphere soma DCV density" (2.4 in at saved size) is wider than this 2.38 in asset, so the side
         # word stays short and the legend says hemisphere. Both titles align to the box's far end (hjust 1), the
         # only alignment at which the 2.0 in unit line stays inside the canvas.
         x = axis_soma_np_dcv("left"),
         # y ONE line since the NP-DCV axis (2026-11-28): the longer two-line title ran below the box into the x unit line
         y = axis_soma_np_dcv("right")) +   # the shared two-line title (laptop1 review 2026-11-29); older notes follow   # y ONE line (no left gutter for two on this pinned-width scatter; x carries the units); meaning + units (ASB 2026-11-01); shortened on O2: the long form clipped at 2.38 in
    # house theme and the shared fixed panel box, so it matches its row-mates
    theme_house(legend = "none") + .hx_scatter_box() + .hx_unit_titles() +
    ggplot2::theme(panel.widths = grid::unit(LR_BOX_W, "in"))
  structure(p, stats = as.data.frame(stat))
}
