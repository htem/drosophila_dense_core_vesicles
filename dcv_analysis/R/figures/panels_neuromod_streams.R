# ---- (k) WHICH sensory -> effector STREAMS move most, and WHICH DCV-rich cluster moves them -------
#
# ASB 2026-10-12: "a new plot that helps us understand which sensory sub class to effector sub class
# streams are most affected, by which DCV-rich clusters?" Panel (j) is cluster x effector with the
# sensory side summed away; this panel keeps the stream (sensory body part -> effector body part) as
# the unit. For every stream, every cluster's log2(flow after / flow before) is a small grey point; the
# cluster with the largest |log2| is the labelled coloured point. Streams are ranked by that maximum
# and the top F6ST_N are drawn. Same table as (j): data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv
# (unsigned, silenced per sensory body part, gain x1.3416 on the cluster's partners, pin 0.8517).

F6ST_FLOW <- "data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv"
F6ST_N <- 18




# ---- OPTION B: the SENSORY MARGIN of (j) -- per effector, which sensor is promoted, and by whom -----
#
# ASB 2026-10-12: "how sensors are re-ranked for effectors, by DCV-rich cluster". Option A above ranks
# streams by raw flow change, which a uniform gain rise inflates for every stream into an effector and
# which four clusters dominate. This draws SHARE change instead: for each effector body part, the
# share of its summed sensory drive coming from each sensory body part, after minus before, in
# percentage points. The uniform component cancels; what remains is re-weighting -- the sensor that
# moves up the effector's list. Grey = every (sensory body part x cluster) share change for that
# effector; coloured + labelled = the largest promotion, "sensory . cluster".

build_f7st_margin <- function(slot_in = PAGE_W * 4.5 / 12, min_share = 0.02) {
  # B+ (ASB 2026-10-12: "Some run negative, aren't those also interesting? Can we highlight the lead
  # negative and the lead positive nodes?"): per effector, the largest PROMOTION (dcv colour, label to
  # the right) and the largest DEMOTION (banc colour, label to the left). Each row then reads
  # "cluster X shifts this effector's drive from sensor A toward sensor B".
  f <- read.csv(F6ST_FLOW, stringsAsFactors = FALSE)
  # share_in_effector_*: the fraction of the EFFECTOR's summed drive from each sensory body part (the
  # first draft read share_of_sensor_outflow_* -- a sensor's outflow split over effectors -- and
  # mislabelled it; caught in audit 2026-10-12).
  if ("readout_kind" %in% names(f)) f <- f[f$readout_kind %in% c("effector body part", "body_part_effector", "motor", "visceral_circulatory"), ]   # pools are a different unit; (j) stays on body parts
  f <- f[f$status == "ok" & is.finite(f$share_in_effector_change), ]
  f <- f[pmax(f$share_in_effector_baseline, f$share_in_effector_perturbed) >= min_share, ]
  f$pp <- 100 * f$share_in_effector_change
  f$eff <- gsub("_", " ", f$effector_body_part); f$sen <- gsub("_", " ", f$sensory_body_part)
  # MOTOR / VISCERAL AS TWO ROW GROUPS, not a "(motor)" suffix on every label (2026-10-16):
  # the suffix made the row labels the widest thing in a 1/3-page panel, which is why they had been set at
  # 3.4 pt drawn. The group strip carries it once, and the labels and call-outs can sit at the 5 pt floor.
  # never "visceral" alone (ASB 2026-10-30)
  f$kind <- factor(ifelse(f$readout_kind == "visceral_circulatory", "visceral / circulatory", "motor"),
                   c("motor", "visceral / circulatory"))
  # ABBREVIATIONS KEPT (2026-11-04 review asked for (i)'s full names): with the labels in fixed columns the full
  # "anterior digestive tract" / "reproductive tract" take 1.39 / 1.15 in of the 2.5 in plot width and leave the
  # dots about 0.2 in; abbreviated they leave about 0.7 in.
  f$sen <- sub("anterior digestive tract", "ant. dig. tract", f$sen)   # the long name clipped at the left edge
  f$sen <- sub("^reproductive tract$", "repr. tract", f$sen)   # likewise at 5 pt (2026-10-16)
  up <- do.call(rbind, lapply(split(f, f$eff), function(g) g[which.max(g$pp), ]))
  dn <- do.call(rbind, lapply(split(f, f$eff), function(g) g[which.min(g$pp), ]))
  # rows ordered by the total re-weighting (promotion minus demotion), largest at the top
  ordr <- up$eff[order(up$pp - dn$pp[match(up$eff, dn$eff)])]
  f$eff <- factor(f$eff, levels = ordr); up$eff <- factor(up$eff, levels = ordr); dn$eff <- factor(dn$eff, levels = ordr)
  up$lab <- sprintf("%s \u00b7 %s", up$sen, up$cluster); dn$lab <- sprintf("%s \u00b7 %s", dn$cluster, dn$sen)
  up$kind <- f$kind[match(up$eff, f$eff)]; dn$kind <- f$kind[match(dn$eff, f$eff)]
  xr <- range(c(f$pp, 0))
  # LABELS IN TWO FIXED TEXT COLUMNS beside the dots (aesthetic review 2026-11-04): demotions right-aligned in a
  # column left of the data, promotions left-aligned in a column right of it, and x cropped to the dots. Before,
  # each label hung off its own dot, so x ran -90..+65 pp to hold them, the dots packed into the middle fifth and
  # the longest left label crossed the y-axis line. The column widths are measured from the strings (5 pt printed)
  # and turned into data units against the plot width at the saved size.
  D <- max(abs(xr)) * 1.08
  pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  sw <- function(x) max(vapply(x, function(z) grid::convertWidth(grid::grobWidth(grid::textGrob(z,
          gp = grid::gpar(fontsize = HOUSE_PT$dense / 0.625, fontfamily = "Helvetica"))), "in", TRUE), 0))
  save_w <- house_w(slot_in)
  rown <- sub(" \\((motor|visceral)\\)$", "", levels(f$eff))   # as the y scale prints them
  plot_in <- save_w - sw(rown) - 0.40   # minus row names, the group strip, ticks and margins
  gap_in <- 0.04
  data_in <- plot_in - sw(dn$lab) - sw(up$lab) - 6 * gap_in
  message(sprintf("f7st_margin columns: plot %.2f, rows %.2f, left %.2f, right %.2f, data %.2f in", plot_in, sw(rown), sw(dn$lab), sw(up$lab), data_in))
  if (data_in < 0.3) warning("build_f7st_margin: label columns leave only ", round(data_in, 2), " in for the dots")
  u <- 2 * D / max(data_in, 0.3)   # pp per inch
  # left column 4 gaps from the axis line, not 2 (review 2026-11-09: "C19 · abdominal wall" met the y-axis line)
  xlim <- c(-D - (sw(dn$lab) + 4 * gap_in) * u, D + (sw(up$lab) + 2 * gap_in) * u)
  dn$xl <- -D - gap_in * u; up$xl <- D + gap_in * u
  ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = 0, colour = paper_col("mid_grey"), linewidth = 0.3) +
    ggplot2::geom_point(data = f, ggplot2::aes(x = pp, y = eff), colour = paper_col("pale_grey"), size = 0.45, alpha = 0.8) +
    # PROMOTION RED, DEMOTION BLUE since 2026-10-16 (662e): the house diverging pair, the signed-change meaning
    # those two hues carry on every page. They were the DCV accent and the BANC dataset blue.
    ggplot2::geom_point(data = dn, ggplot2::aes(x = pp, y = eff), colour = house_col("div_low"), size = 1.3) +
    ggplot2::geom_point(data = up, ggplot2::aes(x = pp, y = eff), colour = house_col("div_high"), size = 1.3) +
    # HOUSE LADDER (2026-10-21): call-outs at the dense 5 pt (one per row, > 20 rows; were 4.6 pt), and the two hues
    # KEYED at the top of the first group (aesthetic review: nothing said which side lost and which gained).
    house_text(data = up, ggplot2::aes(x = xl, y = eff, label = lab), colour = house_col("div_high"),
               pt = HOUSE_PT$dense, hjust = 0, vjust = 0.45) +
    house_text(data = dn, ggplot2::aes(x = xl, y = eff, label = lab), colour = house_col("div_low"),
               pt = HOUSE_PT$dense, hjust = 1, vjust = 0.45) +
    house_text(data = data.frame(kind = factor("motor", levels(f$kind)), x = c(-Inf, Inf), y = Inf,
                                 # no arrow glyphs (aesthetic review 2026-11-29): the embedded Helvetica has no U+2190/2192,
                                 # so the page PNG drew them as boxes; the side and the hue already say which is which
                                 lab = c("share lost", "share gained"), h = c(-0.05, 1.05)),
               ggplot2::aes(x = x, y = y, label = lab, hjust = h), vjust = -0.5,
               colour = c(house_col("div_low"), house_col("div_high"))) +
    ggplot2::coord_cartesian(xlim = xlim, expand = c(TRUE, FALSE, TRUE, FALSE), clip = "off") +   # x exact (top, right, bottom, left)
    # 0 is the grey line; only the outer ticks are numbered: a "0" label was tried 2026-11-09 and overprinted "−10 10"
    # in the ~0.3 in between the outer ticks
    ggplot2::scale_x_continuous(breaks = function(l) { b <- pretty(c(-D, D), 3); b[abs(b) <= D] },
                                labels = function(b) ifelse(b == 0, "", house_minus(b))) +
    ggplot2::facet_grid(kind ~ ., scales = "free_y", space = "free_y", switch = "y") +
    ggplot2::scale_y_discrete(labels = function(x) sub(" \\((motor|visceral)\\)$", "", x)) +
    ggplot2::labs(x = "share of drive, change (percentage points)", y = NULL) +   # unit spelled out (review 2026-11-09)
    # row names at the dense 5 pt and the group strips at 7 pt (plain since 2026-11-04) from theme_house(dense = TRUE)
    theme_house(dense = TRUE, legend = "none") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = pt_theme(HOUSE_PT$text)),
                   strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 90, hjust = 0.5, face = "plain"),   # plain (ASB 2026-11-12: no bold titles on plots)
                   panel.spacing.y = grid::unit(0.06, "in"), plot.margin = ggplot2::margin(.pu(9), 4, 4, 4))
}

f7st_margin_sidecar <- function() {
  f <- read.csv(F6ST_FLOW, stringsAsFactors = FALSE)
  if ("readout_kind" %in% names(f)) f <- f[f$readout_kind %in% c("effector body part", "body_part_effector", "motor", "visceral_circulatory"), ]
  f <- f[f$status == "ok" & is.finite(f$share_in_effector_change) & pmax(f$share_in_effector_baseline, f$share_in_effector_perturbed) >= 0.02, ]
  up <- do.call(rbind, lapply(split(f, f$effector_body_part), function(g) g[which.max(g$share_in_effector_change), ]))
  dn <- do.call(rbind, lapply(split(f, f$effector_body_part), function(g) g[which.min(g$share_in_effector_change), ]))
  lines <- c("Panel (k): for each effector body part on BANC, the SHARE of its summed sensory drive coming from",
             "each sensory body part, after minus before a DCV-rich cluster's partners have their gain raised",
             sprintf("x1.3416 (unsigned, silenced per sensory body part, pin 0.8517; all %d clusters stable). Share, not", length(unique(f$cluster))),
             "flow, so a uniform rise cancels and only re-weighting remains. Gray = every (sensory, cluster)",
             "pair; colored = the largest promotion (right label: sensor . cluster) and the largest demotion",
             "(left label: cluster . sensor). Pairs with share < 2% both before and after are excluded.",
             f7_efferent_line(F6ST_FLOW), "",
             sprintf("  %-22s  up: %-24s %-4s %+5.1f pp   down: %-24s %-4s %+5.1f pp", up$effector_body_part,
                     up$sensory_body_part, up$cluster, 100*up$share_in_effector_change,
                     dn$sensory_body_part[match(up$effector_body_part, dn$effector_body_part)],
                     dn$cluster[match(up$effector_body_part, dn$effector_body_part)],
                     100*dn$share_in_effector_change[match(up$effector_body_part, dn$effector_body_part)]))
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7st_margin"), lines)
}
