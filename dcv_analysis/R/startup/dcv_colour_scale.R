# R/startup/dcv_colour_scale.R -- The paper's one DCV colour scale: magma on the within-dataset percentile.
# theme.R sources this file, so source theme.R, not this.

# ---------------------------------------------------------------------------
# THE DCV COLOUR SCALE -- ONE definition for the whole paper
# ---------------------------------------------------------------------------
# ASB, 2026-08-28: "Through the whole paper, the DCV color bar goes from, in magma, yellow meaning
# low to dark purple meaning high. I think we need to reverse it, which is more standard anyway.
# ... Also we should make sure that it's the SAME color scaling applied, so the colours basically
# comport with the DCV density percentile the same way between figures. This will make it easier
# to compare data by eye."
#
# Two separate things are fixed here, and the second is the one that makes panels comparable:
#
#  1. DIRECTION. Standard magma -- dark = LOW, bright yellow = HIGH. This is the viridis family's
#     own convention and the one a reader arrives with.
#  2. DOMAIN. Colour maps from the WITHIN-DATASET PERCENTILE, not from raw density. FAFB and BANC
#     soma DCV densities are different measurements on scales that differ several-fold (and the
#     S1 volume calibration puts whole-neuron volume at ~7.7x between them), so a shared RAW
#     scale would make a brain panel and a cord panel look comparable when they are not. A
#     percentile of each dataset's own distribution is the same statement in both, which is what
#     lets one key serve every figure.
DCV_MAGMA_DIRECTION <- 1     # 1 = standard magma (dark low, yellow high); -1 was the old paper
# The ramp does not use its extreme dark end. At 0 magma is near-black, and a page of low-DCV
# neurons drawn in near-black reads as heavy ink rather than as "little here" -- the mirror of the
# problem ASB flagged on the old scale ("don't allow the colour scale to start at white").
DCV_RAMP_FLOOR <- 0.10
DCV_RAMP_CEIL  <- 1.00

#' The paper's DCV colour ramp, `n` colours from low to high.
dcv_ramp <- function(n = 256) {
  v <- viridisLite::viridis(n, option = "magma", direction = DCV_MAGMA_DIRECTION)
  i <- round(seq(DCV_RAMP_FLOOR * n, DCV_RAMP_CEIL * n, length.out = n))
  v[pmin(n, pmax(1, i))]
}

#' Percentile (0-100) of x within its own non-missing, positive values.
#'
#' This is the domain every DCV colour scale in the paper maps from. NA in, NA out -- an unscored
#' neuron must stay unscored rather than becoming a 0th-percentile one, which would draw it at the
#' dark end and make "not measured" indistinguishable from "no vesicles".
dcv_pct <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  ok <- is.finite(x) & x > 0
  out <- rep(NA_real_, length(x))
  if (any(ok)) out[ok] <- 100 * stats::ecdf(x[ok])(x[ok])
  out
}

#' Fill/colour scales on the shared 0-100 percentile domain.
#'
#' `thr` optionally marks the DCV-rich cut as a labelled break, so a reader can see where it falls
#' on the same bar in every figure that has one.
.dcv_pct_scale <- function(aes_fn, name = "soma DCV percentile", thr = NULL,
                           na.value = "grey85", ...) {
  # THREE BREAKS, not five. These bars are narrow -- the spatial maps give theirs about 20 mm --
  # and five labels print as "0  25 50 75100". Six colour bars in this review failed exactly that
  # way before being fixed one at a time; having the DCV scale in ONE place means it is fixed once
  # here for every panel that uses it.
  br <- c(0, 50, 100)
  lb <- c("0", "50", "100")
  if (!is.null(thr) && is.finite(thr) && thr > 2 && thr < 98) {
    # a round break within 15 percentiles of the cut is dropped: at the BANC cut (88.9th) the "100"
    # and "cut" labels stacked touching and read "100 cut" on S11(a)'s ~15 mm key (design review
    # 2026-09-08; an 8-percentile window, tried first, left them touching -- 11 percentiles of a
    # 15 mm bar is 1.7 mm, less than one line of 6 pt type)
    br <- sort(c(setdiff(c(0, 50, 100), c(0, 50, 100)[abs(c(0, 50, 100) - thr) < 15]), thr))
    lb <- ifelse(abs(br - thr) < 1e-9, "cut", as.character(round(br)))
  }
  aes_fn(name = name, colours = dcv_ramp(256), limits = c(0, 100),
         breaks = br, labels = lb, na.value = na.value, oob = scales::squish, ...)
}
dcv_pct_fill   <- function(...) .dcv_pct_scale(ggplot2::scale_fill_gradientn, ...)
dcv_pct_colour <- function(...) .dcv_pct_scale(ggplot2::scale_colour_gradientn, ...)
