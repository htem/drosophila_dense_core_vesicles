#### Are our DCV detections electron dense? ####
# ASB, 2026-10-20: a figure-1 / S1 sanity check that the detections are "dense core" -- darker than
# the surrounding cytoplasm. ASB's first definition of the cytoplasm was the brightest 5% of the
# pixels just outside the boundary; the panels now use a rank AUC instead, and score the LUMEN
# rather than the whole mask, because the whole mask's darkness is mostly the vesicle MEMBRANE
# (darkest 4-12 nm inside the boundary), which a clear vesicle also has. Reasoning in the
# producer's docstring.
#
# Producer: O2 script dense_core_check.py (O2; the crops and the GCS export are read there).
#   soma_dcv_dense_core_banc               pixel mode, BANC crop store: per detection,
#       data/derived/dcv_appearance/dense_core_check_banc_merged700vv.parquet       P(lumen pixel darker than a
#                                          ring pixel), lumen >= 12 nm inside the boundary; for the
#                                          segmented object, a disc of its own diameter, and the
#                                          same mask moved onto plain cytoplasm.
#   soma_dcv_dense_core_by_percentile_combined   corpus mode, EVERY soma detection in both
#       data/derived/dcv_appearance/dense_core_corpus_{fafb,banc}_hist.csv          datasets: KMD's core (mask
#                                          eroded) / his ring mean, by soma DCV percentile bracket.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_dense_core.R")
#   build_dense_core_banc(); build_dense_core_by_percentile()
suppressMessages({ library(dplyr); library(ggplot2); library(tidyr) })

if (!exists(".hx_w")) source("R/figures/house_track_fig1_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
build_dense_core_banc <- function(src = "data/derived/dcv_appearance/dense_core_check_banc_merged700vv.parquet") {
  d <- arrow::read_parquet(src)
  if (!"lumen_auc" %in% names(d))
    stop(src, " has no lumen_auc: it predates the lumen metric -- re-run dense_core_check.py on O2")
  lv <- c("DCV lumen", "disc of same diameter", "matched cytoplasm")
  long <- bind_rows(
    tibble(set = lv[1], x = d$lumen_auc),
    tibble(set = lv[2], x = d$lumen_auc_disc),
    tibble(set = lv[3], x = d$null_lumen_auc)) %>%
    filter(is.finite(x)) %>%
    mutate(set = factor(set, lv))
  cols <- setNames(unname(c(paper_col("banc"), paper_col("banc"), paper_col("matched_null"))), lv)
  ltys <- setNames(c("solid", "dashed", "solid"), lv)
  med <- long %>% group_by(set) %>% summarise(m = median(x), n = n(), .groups = "drop")
  # CUMULATIVE, not a density: the detection curve piles up against the bound at 1, which a KDE
  # draws as a spike that hides the shape (first render, 2026-10-20). Labels sit in the open space
  # beside each curve; positions checked against the rendered PNG.
  # The disc label is TWO lines at (0.03, 0.27): on one line it would run into the grey cytoplasm curve at x ~0.4;
  # two lines end near x 0.23, above the dashed curve and clear of the grey one.
  pk <- tibble(set = factor(lv, lv), lx = c(0.93, 0.03, 0.44), ly = c(0.22, 0.27, 0.80),
               hjust = c(1, 0, 1), lab = c("DCV lumen", "disc of same\ndiameter", "matched cytoplasm"))
  p <- ggplot(long, aes(x, colour = set, linetype = set)) +
    geom_vline(xintercept = 0.5, linetype = "dotted", colour = "grey40", linewidth = 0.4) +
    stat_ecdf(linewidth = 0.6, pad = FALSE, show.legend = FALSE) +
    # direct curve labels at the 7 pt series step; the 0.5-line note at the 6 pt annotation step (review must-fix
    # S1 l: it printed at 4.6 pt, below the floor)
    house_text(data = pk, aes(lx, ly, label = lab, colour = set, hjust = hjust), lineheight = 0.9,
               pt = HOUSE_PT$title, inherit.aes = FALSE, show.legend = FALSE) +
    # The "no darker than cytoplasm" note on the dotted 0.5 line is DROPPED (ASB 2026-11-09 panel rules: no explanatory
    # text on panels); the legend says what the dotted line means.
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.5", "0.75", "1"),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_colour_manual(values = cols) + scale_linetype_manual(values = ltys) +
    # tick labels in x's format, "0" not "0.00" (aesthetic review 2026-11-04)
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.5", "0.75", "1"),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(title = "The lumen of BANC somatic DCVs is darker than the cytoplasm around them",
         subtitle = paste("P(a lumen pixel, >= 12 nm inside the boundary so the membrane is excluded,",
                          "is darker than a pixel 8-32 nm outside it); dashed, a disc of the",
                          "detection's diameter; gray, the same mask moved onto vesicle-free cytoplasm"),
         # words, not a formula; y says of what (aesthetic review 2026-11-04)
         # ONE LINE EACH (aesthetic review 2026-11-04, second pass): wrap_axis_titles() budgets 0.127 in/char at 11 pt, ~1.7x
         # the measured Helvetica width, so it broke both titles though each fits its run (x 42 chars ~3.1 of 5.3 in; y 27
         # chars ~2.0 in). expression() is a non-character label, which the wrapper leaves as written.
         x = expression("probability lumen is darker than cytoplasm"),
         y = expression("cumulative fraction of DCVs")) +   # lower case, as every other panel
    theme_house(legend = "none")
  # h_main 3.0 -> 2.97 and (k) 3.0 -> 2.8 (aesthetic review 2026-11-04): the worded x title takes two lines, so this
  # panel is the taller of S1's last row by one title line; with (k) 0.17 in shorter the two x axes meet with no pad
  # and S1 keeps inside 9.0 in.
  # h_main 2.97 -> 2.833 (second pass): the x title is one line now; 2.833 puts this x axis at (k)'s, 2.278 in from the top (_main_geom.json).
  save_panel(p, "soma_dcv_dense_core_banc", .hx_w(PAGE_W / 2), 3.6, fig = "figure_1", h_main = 2.833)
  nn <- d %>% filter(is.finite(null_lumen_auc), is.finite(lumen_auc))
  write_stat_sidecar(file.path("figures", "figure_1", "links", "soma_dcv_dense_core_banc"),
    "Dense-core sanity check, BANC crop store (pixel mode, lumen)",
    lines = c(sprintf("n = %s detections from %s neurons, %s with a measurable lumen; %s with a matched-cytoplasm null",
                      format(nrow(d), big.mark = ","), n_distinct(d$neuron_id),
                      format(sum(is.finite(d$lumen_auc)), big.mark = ","), format(nrow(nn), big.mark = ",")),
              sprintf("median lumen AUC: detections %.3f, disc %.3f, null %.3f (0.5 = no darker than cytoplasm)",
                      med$m[1], med$m[2], med$m[3]),
              sprintf("lumen AUC > 0.7: detections %.1f%%, disc %.1f%%, null %.1f%%",
                      100 * mean(d$lumen_auc > 0.7, na.rm = TRUE), 100 * mean(d$lumen_auc_disc > 0.7, na.rm = TRUE),
                      100 * mean(nn$null_lumen_auc > 0.7)),
              sprintf("lumen LIGHTER than cytoplasm (AUC < 0.5): %.1f%% of detections",
                      100 * mean(d$lumen_auc < 0.5, na.rm = TRUE)),
              sprintf("detection lumen darker than its own crop's null: %.1f%% (paired)",
                      100 * mean(nn$lumen_auc > nn$null_lumen_auc)),
              sprintf("whole mask incl. membrane, for comparison: median AUC %.3f (null %.3f)",
                      median(d$whole_auc), median(d$null_whole_auc, na.rm = TRUE)),
              sprintf("ASB's literal criterion (any interior pixel below the ring's brightest 5%%): %.2f%% of detections, %.2f%% of nulls",
                      100 * mean(d$any_below_ref), 100 * mean(d$null_any_below_ref > 0.5, na.rm = TRUE)),
              paste("Source:", src, "(O2 script dense_core_check.py)")),
    table = med)
  invisible(p)
}

build_dense_core_by_percentile <- function(dir = "data/derived/dcv_appearance") {
  h <- bind_rows(lapply(c(FAFB = "fafb", BANC = "banc"), function(ds)
    read.csv(file.path(dir, sprintf("dense_core_corpus_%s_hist.csv", ds))) %>%
      mutate(dataset = toupper(ds))))
  if (!"metric" %in% names(h))
    stop("hist CSVs have no `metric` column: they predate the core metric -- re-run --corpus on O2")
  h <- h %>% filter(metric == "core")
  # quantiles of log2(ratio) from the binned histogram: linear interpolation within the bin
  qs <- function(lo, hi, n, p) {
    cdf <- cumsum(n) / sum(n)
    sapply(p, function(pp) { i <- which(cdf >= pp)[1]
      prev <- if (i == 1) 0 else cdf[i - 1]
      lo[i] + (hi[i] - lo[i]) * (pp - prev) / (cdf[i] - prev) })
  }
  br <- c("(0, 1]", "(1, 5]", "(5, 25]", "(25, 50]", "(50, 75]", "(75, 95]", "(95, 99]", "(99, 100]")
  lab <- c("<1", "1\u20135", "5\u201325", "25\u201350", "50\u201375", "75\u201395", "95\u201399", ">99")   # en-dash ranges (house notation)
  if (!all(br %in% h$bracket))
    stop("bracket labels missing from the hist CSVs: ", paste(setdiff(br, h$bracket), collapse = " "))
  s <- h %>% filter(bracket %in% br) %>% group_by(dataset, bracket) %>%
    summarise(q = list(2 ^ qs(log2_lo, log2_hi, n, c(0.25, 0.5, 0.75))),
              frac_darker = sum(n[log2_hi <= 0]) / sum(n), n = sum(n), .groups = "drop") %>%
    mutate(q25 = sapply(q, `[`, 1), q50 = sapply(q, `[`, 2), q75 = sapply(q, `[`, 3),
           bracket = factor(bracket, br, lab), dataset = factor(dataset, c("FAFB", "BANC")))
  pd <- position_dodge(width = 0.5)
  p <- ggplot(s, aes(bracket, q50, colour = dataset)) +
    geom_hline(yintercept = 1, linetype = "dotted", colour = "grey40", linewidth = 0.4) +
    geom_linerange(aes(ymin = q25, ymax = q75), position = pd, linewidth = 0.6) +
    geom_point(position = pd, size = 1.6) +
    # ratio axis, log scale, plain ratio ticks; the log-tick barcode is dropped (house migration 2026-10-21)
    # LOG TICKS REJECTED (aesthetic review 2026-11-04): the axis spans 0.55-1.2, under one doubling, so base-2 log ticks
    # mark only y = 1 (already the dotted line) and base-10 ticks (logticks_paper) land at wrong values on a log2 axis;
    # the unevenly spaced 0.1-step labels already show the scale is log.
    # finer ticks so the IQRs can be read
    scale_y_continuous(trans = "log2", breaks = c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25), labels = house_minus) +
    scale_colour_manual(values = c(FAFB = unname(paper_col("fafb")), BANC = unname(paper_col("banc"))),
                        name = NULL, guide = guide_house_keys(nrow = 1)) +
    # BANC's two lowest brackets are 69% and 73% darker, and the weakest BANC bracket is the TOP one (>99th, 63%).
    # Every bracket median stays below parity in both connectomes.
    labs(title = "Detection cores are darker than their surround in every DCV percentile bracket of both connectomes",
         subtitle = paste("Every soma detection (best plane): core (the mask eroded, sparing most of",
                          "the membrane) / mean of the adjacent ring; median and IQR per",
                          "soma DCV percentile bracket"),
         x = "soma DCV percentile", y = "core / ring intensity") +   # lower case (review polish S1 m)
    # FAFB / BANC key INSIDE, top-right, where the plot is empty (review polish S1 m)
    # key BOTTOM-left: the BANC >99th IQR reaches the top, so a top-right key would cross it; the bottom-left, below
    # the <1 brackets' IQRs, is empty
    theme_house(legend = "inside") + house_legend("inside", pos = c(0.02, 0.02))
  save_panel(p, "soma_dcv_dense_core_by_percentile_combined", .hx_w(PAGE_W / 2), 3.6, fig = "figure_1", h_main = 2.8)
  write_stat_sidecar(file.path("figures", "figure_1", "links", "soma_dcv_dense_core_by_percentile_combined"),
    "Dense-core check across DCV percentile, every soma detection (corpus mode, KMD's core)",
    lines = c(sprintf("%s: %s vesicles with a core, %.1f%% of cores darker than their ring", levels(s$dataset),
                      sapply(levels(s$dataset), function(x) format(sum(s$n[s$dataset == x]), big.mark = ",")),
                      sapply(levels(s$dataset), function(x)
                        100 * sum(s$frac_darker[s$dataset == x] * s$n[s$dataset == x]) / sum(s$n[s$dataset == x]))),
              paste("Source:", file.path(dir, "dense_core_corpus_{fafb,banc}_hist.csv"),
                    "(O2 script dense_core_check.py --corpus)")),
    table = s %>% select(dataset, bracket, n, q25, q50, q75, frac_darker))
  invisible(p)
}
