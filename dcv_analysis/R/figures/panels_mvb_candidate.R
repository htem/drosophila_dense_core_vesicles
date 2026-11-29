# =============================================================================
# panels_mvb_candidate.R -- a candidate multivesicular body (MVB) in a neurosecretory cell that the BANC mitochondria model labels
# as a mitochondrion; the legend gives the speculation that it is an MVB and its BANC location.
#
#   cell_dcv_s11_mvb_candidate_banc   supplement 11, half width: top row, ASB's seed in six consecutive 45 nm sections; bottom row,
#                                     six of ASB's further candidates (one section each). BANC EM 8 nm (native 4 nm, 2 x 2 mean), 800 nm
#                                     field; host outline faint (amber), mitochondria-model outline (cyan); arrow from the upper right = the
#                                     candidate MVB, arrow from the lower left = a model-labelled mitochondrion beside the seed.
#
# INPUTS data/derived/mvb_candidate/seed_tiles/ (python/presynapse/mvb_seed_tiles.py, from O2 script mvb_mito_pool.py seed_crop.npz)
#   Rscript R/figures/panels_mvb_candidate.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
source("R/startup/stats_sidecar.R")
FIG <- "figure_3"; OUTDIR <- file.path("figures", FIG, "links"); DER <- "data/derived/mvb_candidate"
TXT <- pt_size(HOUSE_PT$text); INK <- house_col("ink")

panel_mvb_candidate <- function(stem = "cell_dcv_s11_mvb_candidate_banc", slot_w = PAGE_W) {   # full width: S12e, its own row since the 2026-11-28 re-letter
  tl <- utils::read.csv(file.path(DER, "seed_tiles", "seed_tiles.csv"), stringsAsFactors = FALSE, colClasses = c(state = "character"))
  s1 <- tl[tl$row == 1, ]; stopifnot(nrow(s1) %in% 5:6, all(diff(s1$z) == 1))
  rd <- function(f) { a <- png::readPNG(file.path(DER, "seed_tiles", f)); if (length(dim(a)) == 3) a[, , 1] else a }
  edge <- function(f, col, alpha) { e <- rd(f) > 0.5; m <- matrix(grDevices::adjustcolor(col, alpha.f = alpha), nrow(e), ncol(e)); m[!e] <- "#00000000"; m }
  GAP <- 0.04; RGAP <- 0.12; ncol <- max(tl$col); nr <- max(tl$row)
  p <- ggplot() + theme_void(base_family = "Helvetica")
  lab <- list(); arrb <- list(); arrm <- list()
  for (k in seq_len(nrow(tl))) {
    x0 <- (tl$col[k] - 1) * (1 + GAP); y1 <- -(tl$row[k] - 1) * (1 + RGAP); y0 <- y1 - 1
    p <- p + annotation_raster(grDevices::as.raster(rd(tl$em[k])), x0, x0 + 1, y0, y1)
    p <- p + annotation_raster(edge(tl$host[k], paper_col("dcv_em"), 0.45), x0, x0 + 1, y0, y1, interpolate = FALSE)
    if (isTRUE(as.logical(tl$mito_any[k]))) p <- p + annotation_raster(edge(tl$mito[k], paper_col("mito_model_em"), 0.9), x0, x0 + 1, y0, y1, interpolate = FALSE)
    if (tl$row[k] == 1) lab[[k]] <- data.frame(x = x0 + 0.5, y = y1 + 0.03, lab = tl$label[k])
    if (!is.na(tl$body_x[k])) {         # arrow (closed head) from the upper right onto the body's edge
      bx <- x0 + tl$body_x[k]; by <- y1 - tl$body_y[k]; o <- tl$body_r[k] / sqrt(2) + 0.02
      arrb[[k]] <- data.frame(x = bx + o + 0.17, y = by + o + 0.17, xend = bx + o, yend = by + o)
    }
    if (!is.na(tl$mito_x[k])) {         # arrow (open head) from the lower left onto the mitochondrion
      mx <- x0 + tl$mito_x[k]; my <- y1 - tl$mito_y[k]; o <- tl$mito_r[k] / sqrt(2) + 0.02
      arrm[[k]] <- data.frame(x = mx - o - 0.12, y = my - o - 0.12, xend = mx - o, yend = my - o)
    }
  }
  L <- do.call(rbind, lab); AB <- do.call(rbind, arrb); AM <- do.call(rbind, arrm)
  W_U <- ncol * (1 + GAP) - GAP; H_U <- nr * (1 + RGAP) - RGAP
  fld <- tl$field_nm[1]; TOP <- 0.2
  bar <- data.frame(x = W_U - 0.06 - 200 / fld, xend = W_U - 0.06, y = -H_U + 0.08, yt = -H_U + 0.13, xt = W_U - 0.06)
  p <- p +
    geom_segment(data = AB, aes(x, y, xend = xend, yend = yend), colour = INK, linewidth = 0.45,
                 arrow = grid::arrow(length = unit(2.6, "pt"), type = "closed")) +
    geom_segment(data = AM, aes(x, y, xend = xend, yend = yend), colour = INK, linewidth = 0.45,
                 arrow = grid::arrow(length = unit(2.6, "pt"), type = "open")) +
    geom_segment(data = bar, aes(x = x, xend = xend, y = y, yend = y), colour = INK, linewidth = 0.8, lineend = "butt") +
    geom_text(data = bar, aes(x = xt, y = yt, label = "200 nm"), hjust = 1, vjust = 0, colour = INK, size = TXT, family = "Helvetica") +
    geom_text(data = L, aes(x, y, label = lab), hjust = 0.5, vjust = 0, colour = INK, size = TXT, family = "Helvetica") +
    coord_equal(xlim = c(0, W_U), ylim = c(-H_U, TOP), expand = FALSE, clip = "off") +
    theme(plot.margin = margin(1, 1, 1, 1, "pt"))
  w_in <- house_w(slot_w); h_in <- w_in * (H_U + TOP) / W_U
  sub <- paste(sprintf("BANC EM, 8 nm px (native 4 nm, 2 x 2 mean), %d nm field. Top: ASB's seed in m_NSC_DMS, six consecutive 45 nm sections (z %d-%d).", fld, min(s1$z), max(s1$z)),
               "Bottom: six further candidates (ASB), one section each, five in one IPC and one in a second IPC (m_NSC_DILP).",
               "Amber: host outline (BANC v888 flat segmentation, 16 nm). Cyan: mitochondria-model label (250423_mito, 16 nm); the bottom-right body has none.",
               "Arrows from the upper right: candidate MVB (each is its own segment); arrows from the lower left: a model-labelled mitochondrion beside the seed.")
  p_draft <- p + labs(title = "Candidate multivesicular bodies labelled as mitochondria (BANC neurosecretory cells)", subtitle = sub) +
    theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold"), plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text)))
  save_panel(p_draft, stem, w_in, h_in + 1.0, fig = FIG, h_main = h_in, p_main = p)
  write_stat_sidecar(file.path(OUTDIR, stem), "Candidate MVBs labelled as mitochondria (BANC)", c(
    "Producer: R/figures/panels_mvb_candidate.R; tiles python/presynapse/mvb_seed_tiles.py; crops O2 script mvb_mito_pool.py (O2 job 125d0d2c; data/derived/mvb_candidate/o2_pool).",
    "Seed: ASB state 5089650457182208; BANC voxel (122894, 18141, 3840) at 4 x 4 x 45 nm; host m_NSC_DMS 720575941470714891; body segment 720575941473426967; model object 25938780.",
    readLines(file.path(DER, "seed_tiles", "seed_summary.txt"))))
  invisible(p)
}

if (sys.nframe() == 0) panel_mvb_candidate()
