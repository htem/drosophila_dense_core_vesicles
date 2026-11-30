# The DCV-rich call and the percentile colour domain: the definitions the paper's numbers rest on.
suppressMessages({ library(dplyr) })
source(file.path(REPO, "R/startup/dcv_colour_scale.R"))
source(file.path(REPO, "R/figures/panels_dcv_rich_counts.R"))

test_that("dcv_pct is the within-dataset percentile and NA for unscored or zero", {
  x <- c(1, 2, 3, 4, NA, 0, -1)
  p <- dcv_pct(x)
  expect_equal(p[1:4], c(25, 50, 75, 100))
  expect_true(all(is.na(p[5:7])))            # "not measured" and "no vesicles" are not a colour
})

test_that("a cell type is DCV-rich on its MEDIAN, not its mean", {
  d <- data.frame(
    cell_type = rep(c("A", "B"), each = 5),
    dens = c(0.001, 0.002, 0.003, 0.004, 1.0,     # A: one outlier, median below the cut
             0.02, 0.02, 0.03, 0.001, 0.001))     # B: median above the cut
  ct <- dcv_rich_celltypes(d, "dens", threshold = 0.01, group_cols = character(0))
  expect_equal(ct$dcv_rich[ct$cell_type == "A"], FALSE)
  expect_equal(ct$dcv_rich[ct$cell_type == "B"], TRUE)
  expect_equal(ct$n[ct$cell_type == "A"], 5L)
})

test_that("unscored neurons and unnamed types are excluded before the call", {
  d <- data.frame(cell_type = c("A", "A", "A", "", NA), dens = c(0.02, NA, 0, 0.5, 0.5))
  ct <- dcv_rich_celltypes(d, "dens", threshold = 0.01, group_cols = character(0))
  expect_equal(nrow(ct), 1L)
  expect_equal(ct$n, 1L)
})

test_that("the committed threshold file carries the fields the paper uses", {
  th <- readRDS(file.path(REPO, "data/thresholds/peptidergic_threshold.rds"))
  for (k in c("threshold", "banc_threshold")) {
    expect_true(is.numeric(th[[k]]) && length(th[[k]]) == 1, info = k)
    expect_gt(th[[k]], 0)
  }
  expect_equal(th$log2_threshold, log2(th$threshold), tolerance = 1e-6)
  # the cut is fitted on soma NP-DCV density; the all-DCV fit is kept for the Methods comparison only
  expect_equal(th$density_col_fafb, "soma_np_dcv_density")
  expect_equal(th$density_col_banc, "banc_soma_np_dcv_density")
  expect_true(is.numeric(th$all_dcv$banc_threshold) && th$all_dcv$banc_threshold > 0)
})

test_that("dcv_rich_cut() pairs the cut with the NP-DCV column and refuses an RDS fitted on all-DCV density", {
  # take only the helper's definition from theme.R (sourcing the whole theme pulls the plotting stack)
  ex <- parse(file.path(REPO, "R/startup/theme.R"))
  e <- new.env()
  for (x in ex) if (is.call(x) && identical(x[[1]], as.name("<-")) && identical(as.character(x[[2]]), "dcv_rich_cut")) eval(x, e)
  expect_true(exists("dcv_rich_cut", envir = e, inherits = FALSE))
  th <- readRDS(file.path(REPO, "data/thresholds/peptidergic_threshold.rds"))
  rb <- e$dcv_rich_cut("banc", th); rf <- e$dcv_rich_cut("fafb", th)
  expect_equal(rb$cut, th$banc_threshold); expect_equal(rb$col, th$density_col_banc)
  expect_equal(rf$cut, th$threshold);      expect_equal(rf$col, th$density_col_fafb)
  old <- th; old$density_col_banc <- NULL
  expect_error(e$dcv_rich_cut("banc", old), "predates")
})
