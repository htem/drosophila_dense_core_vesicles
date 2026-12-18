# =============================================================================
# Figure 1b: the detection pipeline, as a flowchart read left to right
# -----------------------------------------------------------------------------
# Stages from the detection pipeline (dcv_segmentation/ in the public repository: README + train/README): raw EM -> 2D U-Net within cell
# masks -> instance segmentation -> 3D stitching -> per-vesicle metrics -> per-neuron
# aggregates. Text-only boxes drawn with ggplot so the panel re-renders with the house
# theme; no artwork dependency.
#
# The pipeline ends in the products, stated per dataset: the paper has three detection sets
# (soma-DCV in FAFB and BANC; cell-DCV in FAFB only), so the shared stages fork into two product boxes.
#
# The six stages run in two rows of three, each read left to right with an elbow from the end of one row to
# the start of the next, and the two products sit beneath. Each stage is cut to three short lines so the type
# stays at 6 pt in a 0.6 in box; "(union-find)" is left to the Methods.
#
#   Rscript R/figures/panels_pipeline_schematic.R
source("R/startup/load_light.R")
suppressMessages({ library(ggplot2); library(dplyr) })

if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # local house helpers (.hx_w: gutter-net saved width)
PIPELINE_H_DRAWN <- 0.95   # in, on the page (60/144 slot); figure_1() lowers it onto (d, e)
build_pipeline_schematic <- function() {
  # Schematic layout: 2.5D U-Net (z_context 3, inference/configs/*_v6.yaml), and watershed + stitching as one
  # "instance segmentation" stage. It forks by dataset, one model per connectome. "Whole-cell" is the paper's term;
  # every stage on two lines and each model's detail on one, to fit the band; the model names in their dataset
  # colours; boxed stages.
  stages <- data.frame(
    step = c("EM sub-volumes\n(8 nm)", "ground truth:\nhuman labels", "2.5D U-Net:\nDCV probability",
             "instance\nsegmentation", "vesicle metrics"),
    x = c(1, 2, 3, 1, 2), y = c(3, 3, 3, 2, 2))
  models <- data.frame(name = c("FAFB model", "BANC model"), dataset = c("fafb", "banc"), x = c(1.28, 2.72), y = 1,
                       detail = "cell body + whole-cell DCVs")
  box_w <- 0.90; model_w <- 1.36
  # half-heights in data units; one unit is one row pitch. Every box holds two lines of type.
  half_h <- c(`3` = 0.355, `2` = 0.355, `1` = 0.355)

  col_of <- function(k) {
    v <- unname(paper.cols[[k]])
    if (is.null(v) || is.na(v))
      stop("panels_pipeline_schematic: ", k, " is missing from settings/paper_colours.csv -- REFUSING to fall back.")
    v
  }
  stage_fill <- col_of("schematic_stage_fill"); model_fill <- col_of("schematic_product_fill")
  model_line <- col_of("schematic_product_line"); arrw <- col_of("schematic_arrow"); txt <- col_of("schematic_text")

  arr <- arrow(length = unit(3.2, "pt"), type = "closed")
  # within a row, from one box's right edge to the next one's left
  within <- data.frame(x = c(1, 2, 1) + box_w / 2, xend = c(2, 3, 2) - box_w / 2, y = c(3, 3, 2))
  # the elbow from the end of row 1 to the start of row 2: down, across, then an arrow into the box
  mid_a <- 2.5
  elbow <- data.frame(x = c(3, 3), xend = c(3, 1), y = c(3 - half_h[["3"]], mid_a), yend = c(mid_a, mid_a))
  # the fork from "vesicle metrics" to the two models
  mid_b <- 1.5
  fork <- data.frame(x = c(2, models$x[1]), xend = c(2, models$x[2]), y = c(2 - half_h[["2"]], mid_b), yend = c(mid_b, mid_b))

  p <- ggplot(stages) +
    geom_rect(aes(xmin = x - box_w / 2, xmax = x + box_w / 2, ymin = y - half_h[as.character(y)], ymax = y + half_h[as.character(y)]),
              fill = stage_fill, colour = NA) +
    geom_rect(data = models, aes(xmin = x - model_w / 2, xmax = x + model_w / 2, ymin = y - half_h[["1"]], ymax = y + half_h[["1"]]),
              fill = model_fill, colour = model_line, linewidth = 0.3) +
    geom_segment(data = within, aes(x = x, xend = xend, y = y, yend = y), arrow = arr, colour = arrw, linewidth = 0.4) +
    geom_segment(data = elbow, aes(x = x, xend = xend, y = y, yend = yend), colour = arrw, linewidth = 0.4) +
    annotate("segment", x = 1, xend = 1, y = mid_a, yend = 2 + half_h[["2"]], arrow = arr, colour = arrw, linewidth = 0.4) +
    geom_segment(data = fork, aes(x = x, xend = xend, y = y, yend = yend), colour = arrw, linewidth = 0.4) +
    geom_segment(data = models, aes(x = x, xend = x, y = mid_b, yend = y + half_h[["1"]]), arrow = arr, colour = arrw, linewidth = 0.4) +
    house_text(aes(x = x, y = y, label = step), lineheight = 0.95, colour = txt) +
    # the model name in its dataset colour (paper_colours.csv `fafb`/`banc`); the name also says it, so colour is not the
    # only channel
    house_text(data = models, aes(x = x, y = y + 0.13, label = name), fontface = "bold", colour = unname(paper.cols[models$dataset])) +
    house_text(data = models, aes(x = x, y = y - 0.14, label = detail), colour = txt) +
    scale_x_continuous(limits = c(0.53, 3.47), expand = c(0, 0)) +
    scale_y_continuous(limits = c(1 - half_h[["1"]] - 0.02, 3 + half_h[["3"]] + 0.02), expand = c(0, 0)) +
    labs(title = "The detection pipeline",
         subtitle = paste("One vesicle pipeline, one model per connectome: each yields cell body and whole-cell DCV density",
                          "(dcv_segmentation/ in github.com/htem/drosophila_dense_core_vesicles). The U-Net is trained on human-annotated vesicles in EM",
                          "sub-volumes (ground truth in Figure S1).")) +
    theme_void() +
    theme(text = ggplot2::element_text(family = "Helvetica"),
          plot.title = ggplot2::element_text(size = pt_theme(HOUSE_PT$title), face = "bold"),
          plot.subtitle = ggplot2::element_text(size = pt_theme(HOUSE_PT$text), colour = "black"),
          plot.margin = ggplot2::margin(1, 1, 1, 1))
  # The slot is 60/144 of the page (figure_1()), saved at .hx_w() of it.
  save_panel(p, "pipeline_schematic", w = .hx_w(60 / 144 * PAGE_W), h = 2.6, fig = "figure_1", h_main = PIPELINE_H_DRAWN / 0.625)
  invisible(p)
}

if (sys.nframe() == 0) build_pipeline_schematic()
