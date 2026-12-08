#### Are our DCV detections electron dense? ####
# Figure 1 / S1 check that the detections are "dense core", i.e. darker than the surrounding cytoplasm.
# The panel scores the core (the mask eroded) rather than the whole mask, because the whole mask's darkness is
# mostly the vesicle membrane (darkest 4-12 nm inside the boundary), which a clear vesicle also has. Reasoning in
# the producer's docstring.
#
# Producer: O2 script dense_core_check.py (O2; the crops and the GCS export are read there).
#   soma_dcv_dense_core_by_percentile_combined   corpus mode, every soma detection in both
#   data/derived/dcv_appearance/dense_core_corpus_{fafb,banc}_hist.csv          datasets: the core (mask
#                                               eroded) / ring mean, by soma DCV percentile bracket.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_dense_core.R")
#   build_dense_core_by_percentile()
suppressMessages({ library(dplyr); library(ggplot2); library(tidyr) })

if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # local house helpers (.hx_w: gutter-net saved width)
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
    # ratio axis, log scale, plain ratio ticks. No log ticks: the axis spans 0.55-1.2, under one doubling, so
    # base-2 log ticks mark only y = 1 (already the dotted line) and base-10 ticks (logticks_paper) land at wrong
    # values on a log2 axis; the unevenly spaced 0.1-step labels already show the scale is log.
    # finer ticks so the IQRs can be read
    scale_y_continuous(trans = "log2", breaks = c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25), labels = house_minus) +
    scale_colour_manual(values = c(FAFB = unname(paper_col("fafb")), BANC = unname(paper_col("banc"))),
                        name = NULL, guide = guide_house_keys(nrow = 1)) +
    # BANC's two lowest brackets are 69% and 73% darker, and the weakest BANC bracket is the top one (>99th, 63%).
    # Every bracket median stays below parity in both connectomes.
    labs(title = "Detection cores are darker than their surround in every DCV percentile bracket of both connectomes",
         subtitle = paste("Every cell body detection (best plane): core (the mask eroded, sparing most of",
                          "the membrane) / mean of the adjacent ring; median and IQR per",
                          "cell body DCV percentile bracket"),
         x = "cell body DCV percentile", y = "core / ring intensity") +   # lower case
    # FAFB / BANC key bottom-left: the BANC >99th IQR reaches the top, so a top-right key would cross it; the
    # bottom-left, below the <1 brackets' IQRs, is empty
    theme_house(legend = "inside") + house_legend("inside", pos = c(0.02, 0.02))
  # Full-width slot on S1 (the only panel of its row); h_main 2.6 is 1.63 in on the page.
  save_panel(p, "soma_dcv_dense_core_by_percentile_combined", .hx_w(PAGE_W), 3.4, fig = "figure_1", h_main = 2.6)
  write_stat_sidecar(file.path("figures", "figure_1", "links", "soma_dcv_dense_core_by_percentile_combined"),
    "Dense-core check across DCV percentile, every cell body detection (corpus mode, KMD's core)",
    lines = c(sprintf("%s: %s vesicles with a core, %.1f%% of cores darker than their ring", levels(s$dataset),
                      sapply(levels(s$dataset), function(x) format(sum(s$n[s$dataset == x]), big.mark = ",")),
                      sapply(levels(s$dataset), function(x)
                        100 * sum(s$frac_darker[s$dataset == x] * s$n[s$dataset == x]) / sum(s$n[s$dataset == x]))),
              paste("Source:", file.path(dir, "dense_core_corpus_{fafb,banc}_hist.csv"),
                    "(O2 script dense_core_check.py --corpus)")),
    table = s %>% select(dataset, bracket, n, q25, q50, q75, frac_darker))
  invisible(p)
}
