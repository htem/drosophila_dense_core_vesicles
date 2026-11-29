# =============================================================================
# Neuropeptide precursor genes per neuron, adult central brain (figure S5j)
# -----------------------------------------------------------------------------
# Of the adult central-brain neurons with a neuropeptide transcript, how many different neuropeptide
# precursor genes each expresses (ASB 2026-11-22: "S5, bottom row, as a new panel j"). One series, the
# main arm of python/single_cell/np_multiplicity_allen.py: Allen et al. 2026 adult central brain, 52 precursor
# genes, a gene counts in a neuron at >= 2 reads. The sensitivity arms of that producer are not drawn.
# Bars: neurons with 1, 2, 3, 4 and 5 or more genes, as a share of the neurons with at least one.
# The bracket over bars 2 to >= 5 carries the share with two or more.
# Input:  data/derived/np_multiplicity/np_multiplicity_hist.csv (arm == "main"; n_genes 0..10, 10 = 10+),
#         checked against np_multiplicity_summary.csv (n_np, n_multi, frac_multi_of_np). Read, never recomputed.
# Output: figures/<fig>/links/np_genes_per_neuron_singlecell.* and its stats sidecar.
#   source("R/startup/load_light.R"); source("R/figures/panels_np_multiplicity.R"); build_np_multiplicity()
# =============================================================================
suppressMessages({ library(ggplot2); library(dplyr); library(readr) })
if (!exists("theme_paper")) {
  source("R/startup/get_colours.R"); source("R/startup/theme.R"); source("R/startup/stats_sidecar.R")
}

#' Build `np_genes_per_neuron_singlecell` and its stats sidecar.
#' @param fig output figure directory; must be where assemble_manuscript.R reads it (figure_1).
#' @param slot_in the width of the panel's cell on the page (S5: 5 of 24 columns).
build_np_multiplicity <- function(fig = "figure_1", name = "np_genes_per_neuron_singlecell",
                                  slot_in = 5 / 24 * PAGE_W) {
  dir_in <- "data/derived/np_multiplicity"
  hist_path <- file.path(dir_in, "np_multiplicity_hist.csv")
  summ_path <- file.path(dir_in, "np_multiplicity_summary.csv")
  for (f in c(hist_path, summ_path))
    if (!file.exists(f)) stop("panels_np_multiplicity: ", f, " absent -- run python/single_cell/np_multiplicity_allen.py.")
  arm_drawn <- "main"
  h <- read_csv(hist_path, show_col_types = FALSE) %>% filter(arm == arm_drawn, n_genes >= 1)
  s_all <- read_csv(summ_path, show_col_types = FALSE)
  s <- s_all %>% filter(arm == arm_drawn)
  if (nrow(s) != 1 || !nrow(h)) stop("panels_np_multiplicity: arm '", arm_drawn, "' absent from ", dir_in)

  # 5..10 (10 = ten or more) collapse into one bar; shares are of the neurons with >= 1 gene.
  cap <- 5L
  lev <- c(as.character(seq_len(cap - 1L)), paste0("\u2265", cap))
  d <- h %>% mutate(bin = factor(ifelse(n_genes >= cap, lev[cap], as.character(n_genes)), levels = lev)) %>%
    group_by(bin) %>% summarise(neurons = sum(neurons), .groups = "drop") %>%
    mutate(share = neurons / sum(neurons), pct = 100 * share)
  n_np <- sum(d$neurons)
  n_multi <- sum(d$neurons[d$bin != "1"])
  frac_multi <- n_multi / n_np
  # The producer's own totals are the reference: a histogram that does not add up to them is a misread input.
  if (n_np != s$n_np || n_multi != s$n_multi || abs(frac_multi - s$frac_multi_of_np) > 1e-9)
    stop(sprintf(paste("panels_np_multiplicity: the histogram gives %d neurons with >= 1 gene and %d with >= 2 (%.4f),",
                       "the summary %d and %d (%.4f) -- not drawn."),
                 n_np, n_multi, frac_multi, s$n_np, s$n_multi, s$frac_multi_of_np))

  # Bracket over bars 2 to >= 5, above the tallest of them, with the pooled share above it.
  y_br <- max(d$pct[d$bin != "1"]) + 3.5
  tick <- 1.6
  br <- data.frame(x = c(1.65, 1.65, cap + 0.35), xend = c(cap + 0.35, 1.65, cap + 0.35),
                   y = c(y_br, y_br, y_br), yend = c(y_br, y_br - tick, y_br - tick))
  p <- house_bar(d, bin, pct, horizontal = FALSE, colour = paper_col("central_brain"), legend = "none") +
    geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
                 colour = house_col("ink"), linewidth = 0.4) +
    annotate("text", x = (1.65 + cap + 0.35) / 2, y = y_br + 1.5, label = paste0("\u22652: ", fmt_pct(frac_multi)),
             hjust = 0.5, vjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")) +
    stat_note("central brain", x = 0.98, y = 0.99, hjust = 1) +
    # bare numbers on the ticks, "(%)" in the title
    scale_y_continuous(limits = c(0, 60), breaks = seq(0, 60, 20), expand = expansion(mult = c(0, 0))) +
    # short title and subtitle: the draft asset is 2.1 in wide, so each wraps at about 18 characters
    labs(title = "Neuropeptide genes per neuron",
         subtitle = sprintf("Adult central brain (Allen et al. 2026): n = %s neurons with >= 1 of %d precursor genes; a gene counts at >= 2 reads.",
                            format(n_np, big.mark = ","), s$n_genes_panel),
         x = "neuropeptide genes per neuron", y = "neurons (%)")
  # h_main 2.297: the x axis sits on the S5 bottom row's common line, 1.58 in (saved) below the row's top
  # (see panels_np_machinery_landscape.R; the key under panel (h) sets the row height). Read the page's ALIGN REPORT
  # after changing it: a pad on this panel means the axis is off the line.
  save_panel(p, name, w = house_w(slot_in), h = 5.0, fig = fig, h_main = 2.297, axis_one_line = TRUE)

  write_stat_sidecar(
    file.path("figures", fig, "links", name),
    "Neuropeptide precursor genes per neuron, adult central brain (Allen et al. 2026)",
    c(sprintf("Population: neurons with >= 1 of %d neuropeptide precursor genes, n = %s of %s neurons (%.1f%%).",
              s$n_genes_panel, format(n_np, big.mark = ","), format(s$n_neurons, big.mark = ","), 100 * s$frac_np),
      "Rule: a precursor gene counts in a neuron at >= 2 reads (arm 'main' of python/single_cell/np_multiplicity_allen.py).",
      sprintf("Bars: neurons with 1, 2, 3, 4 and >= %d different precursor genes, as a share of the %s.",
              cap, format(n_np, big.mark = ",")),
      sprintf("Two or more genes: %s of %s neurons = %.1f%% (summary frac_multi_of_np = %.4f).",
              format(n_multi, big.mark = ","), format(n_np, big.mark = ","), 100 * frac_multi, s$frac_multi_of_np),
      sprintf("The producer's other arms (%s) are not drawn.", paste(setdiff(s_all$arm, arm_drawn), collapse = ", ")),
      sprintf("Source: %s and %s, read as written; nothing is recomputed here.", hist_path, summ_path)),
    table = d %>% transmute(genes_per_neuron = sub("\u2265", ">= ", as.character(bin)), neurons, share_pct = round(pct, 1)) %>% as.data.frame())

  invisible(d)
}

if (identical(environment(), globalenv()) && !interactive()) build_np_multiplicity()
