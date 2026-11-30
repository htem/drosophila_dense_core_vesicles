# =============================================================================
# The NP-rich fraction across development: embryo -> pupa -> adult (figure S6h)
# -----------------------------------------------------------------------------
# One rule at one depth, the rule of S6e and S6i (ASB 2026-11-12): a cell is NP-rich when it has
# >= 1 Nplp1 read after binomial thinning to 2,817 UMI; cells below that depth are excluded.
# Arms: whole embryos at stages 12/14/16 (Seroka et al. 2022, elav+ cells), the pupal nerve cord
# (Cachero et al. 2026, 6/24/36/48 h APF), the optic lobe (Kurmangaliyev et al. 2020, W1118
# and DGRP pooled, 24-96 h APF in 12 h steps) and the adult central brain (Allen et al. 2026). One point per stage.
# Region is confounded with stage across datasets; only the within-region series isolate stage.
# Input: data/derived/single_cell/np_rich_trajectory.csv (R/analysis/np_rich_developmental_trajectory.R).
# Output: figures/<fig>/links/np_rich_stage_trajectory_singlecell_stages.* and its stats sidecar.
#   source("R/figures/panels_np_rich_trajectory.R"); build_np_rich_trajectory()
# =============================================================================
suppressMessages({ library(ggplot2); library(dplyr); library(readr) })
if (!exists("theme_paper")) {
  source("R/startup/get_colours.R"); source("R/startup/theme.R"); source("R/startup/stats_sidecar.R")
}

#' Build the single-panel trajectory `<name>_stages` and its stats sidecar.
#' @param fig output figure directory; must be where assemble_manuscript.R reads it (figure_1).
build_np_rich_trajectory <- function(fig = "figure_1", name = "np_rich_stage_trajectory_singlecell") {
  traj_path <- "data/derived/single_cell/np_rich_trajectory.csv"
  if (!file.exists(traj_path)) {
    message("run Rscript R/analysis/np_rich_developmental_trajectory.R first"); return(invisible()) }
  traj <- read_csv(traj_path, show_col_types = FALSE)
  if (length(unique(traj$rule)) != 1)
    stop("np_rich trajectory: ", traj_path, " mixes rules (", paste(unique(traj$rule), collapse = "; "),
         ") -- S6h draws one rule; rerun R/analysis/np_rich_developmental_trajectory.R")
  pct <- function(x) sprintf("%.1f%%", 100 * x)

  # Region colours from settings/paper_colours.csv; the embryo takes its S5d colour.
  region_keys <- c("whole embryo (elav+)" = "fly_arm_embryo", "ventral nerve cord" = "vnc",
                   "optic lobe" = "optic_lobe", "central brain" = "central_brain")
  region_labels <- c("whole embryo (elav+)" = "embryo", "ventral nerve cord" = "nerve cord",
                     "optic lobe" = "optic lobe", "central brain" = "central brain")
  missing_regions <- setdiff(unique(traj$region), names(region_keys))
  if (length(missing_regions))
    stop("np_rich trajectory: no colour key for region(s) ", paste(missing_regions, collapse = ", "))
  region_cols <- vapply(region_keys, function(k) unname(paper.cols[[k]]), "")

  # x is an ORDERED CATEGORY, not a time axis. Stages shared by two regions share a position.
  lev <- unique(traj$point[order(traj$order)])
  d <- traj %>% mutate(point = factor(point, levels = lev),
                       region = factor(region, levels = names(region_keys)))
  p <- ggplot(d, aes(point, frac_np_rich, colour = region, group = region)) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 2.6) +
    # Embryo ticks read "stage 12" etc.; the colour key says embryo.
    scale_x_discrete(limits = lev, labels = function(x) sub("^embryo ", "", x)) +
    # bare numbers on the ticks, "(%)" in the title (style spec 2026-11-09: not both)
    scale_y_log10(labels = function(x) format(100 * x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE),
                  limits = c(0.002, 0.3)) +
    # house rule: every log axis carries log tick marks
    logticks_paper("l") +
    scale_colour_manual(values = region_cols, breaks = names(region_keys), labels = region_labels,
                        name = NULL) +
    labs(title = "Cells with Nplp1 across development (2,817 UMI)", x = NULL,
         y = expression("Cells with" ~ italic("Nplp1") ~ "(%)"),   # italic gene name (ASB 2026-11-28); was "NP-rich cells" (Meet 2026-11-23: the readout is Nplp1 detection)
         subtitle = paste("One rule at every stage: >= 1 Nplp1 read after thinning each cell to 2,817 UMI;",
                          "shallower cells excluded. Embryo: elav+ cells of whole embryos (Seroka et al. 2022).",
                          "Nerve cord: Cachero et al. 2026. Optic lobe: Kurmangaliyev et al. 2020 (W1118 and DGRP).",
                          "Adult central brain: Allen et al. 2026. Region changes with stage across datasets.")) +
    theme_house(legend = "bottom") +
    # category labels at 90 degrees, never 45 (style spec 2026-11-09)
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          legend.direction = "horizontal", legend.justification = "left", legend.location = "plot",
          legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = grid::unit(2, "pt")) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(size = 1.8)))
  # saved at house_w(6/24 page): S6's bottom row is g, h, i, j at 8/6/5/5 of 24 (j =
  # np_genes_per_neuron_singlecell)
  save_panel(p, paste0(name, "_stages"), w = house_w(6 / 24 * PAGE_W), h = 4.55, fig = fig,
             h_main = 2.671, axis_one_line = TRUE)   # x axis on the S6 bottom row's common line (see panels_np_machinery_landscape.R)

  # --- sidecar ----------------------------------------------------------------
  # Within-region change, on the cells actually scored at depth.
  .test <- function(reg, a, b) {
    x <- traj %>% filter(region == reg, point %in% c(a, b))
    if (nrow(x) != 2) return(sprintf("%s %s vs %s: rows absent.", reg, a, b))
    x <- x[match(c(a, b), x$point), ]
    t <- stats::prop.test(round(x$frac_np_rich * x$n_cells), x$n_cells)
    sprintf("%s: %s %s (n = %d) -> %s %s (n = %d); prop.test chi2 = %.1f, p = %s.",
            reg, a, pct(x$frac_np_rich[1]), x$n_cells[1], b, pct(x$frac_np_rich[2]), x$n_cells[2],
            t$statistic, format.pval(t$p.value, digits = 3))
  }
  tbl <- traj %>% transmute(point, region, dataset, n_cells_total, n_cells_kept, n_cells,
                            frac_np_rich = round(frac_np_rich, 4))
  write_stat_sidecar(
    file.path("figures", fig, "links", paste0(name, "_stages")),
    "NP-rich fraction across development, Nplp1 at 2,817 UMI (the S6e / S6i rule)",
    c("Rule: >= 1 Nplp1 read after binomial thinning to 2,817 UMI; cells below 2,817 UMI excluded,",
      "never counted as negatives. n_cells_kept = cells at depth; n_cells = the scored set.",
      "Embryo rows are the S6e embryo arm (elav+ on thinned counts; stage 16 = the S6e bar).",
      "Nerve-cord rows are the S6i per-cell calls. Optic lobe: W1118 and DGRP samples pooled per stage,",
      "staged by the authors' time column of GSE156455_metadata_main.tsv.gz (the W1118 'Adult' sample is 96 h).",
      "",
      .test("whole embryo (elav+)", "embryo stage 12", "embryo stage 16"),
      .test("ventral nerve cord", "6 h APF", "48 h APF"),
      .test("optic lobe", "24 h APF", "96 h APF"),
      "",
      "LIMITATION: region changes with stage across datasets (whole embryo, nerve cord, optic lobe,",
      "brain); only the within-region series isolate stage. The embryo keeps few cells at 2,817 UMI",
      "(see n_cells_kept against n_cells_total)."),
    table = tbl)

  invisible(traj)
}

if (identical(environment(), globalenv()) && !interactive()) build_np_rich_trajectory()
