# The partition helpers behind the clustering robustness numbers (R/startup/cluster_utils.R).
source(file.path(REPO, "R/startup/cluster_utils.R"))

test_that("ch2 counts unordered pairs", {
  expect_equal(ch2(c(0, 1, 2, 3, 10)), 0 + 0 + 1 + 3 + 45)
})

test_that("ari is 1 for identical partitions and invariant to relabelling", {
  a <- rep(1:4, each = 25)
  expect_equal(ari(a, a), 1)
  expect_equal(ari(a, c(4, 3, 2, 1)[a]), 1)
})

test_that("ari matches a hand-computed value", {
  # By hand: index sum C(n_ij,2) = 2; row pairs 6, column pairs 3, C(6,2) = 15;
  # expected 6 * 3 / 15 = 1.2, maximum (6 + 3) / 2 = 4.5, so ARI = 0.8 / 3.3 = 0.242424
  a <- c(1, 1, 1, 2, 2, 2)
  b <- c(1, 1, 2, 2, 3, 3)
  expect_equal(round(ari(a, b), 6), round(0.2424242, 6))
})

test_that("ari is near 0 for independent random partitions", {
  set.seed(1)
  a <- sample(1:5, 2000, TRUE); b <- sample(1:5, 2000, TRUE)
  expect_lt(abs(ari(a, b)), 0.01)
})

test_that("ari returns NA in the degenerate case instead of dividing by zero", {
  expect_true(is.na(ari(rep(1, 10), rep(1, 10))))
})

test_that("pair_keep is 1 when the alternative keeps every same-cluster pair", {
  ref <- rep(1:3, each = 4)
  expect_equal(pair_keep(ref, ref), 1)
  expect_equal(pair_keep(ref, rep(1, 12)), 1)              # merging everything keeps every pair
  expect_equal(pair_keep(ref, seq_along(ref)), 0)          # singletons keep none
})

test_that("modal ignores NA and empty strings", {
  expect_equal(modal(c("a", "b", "b", NA, "", "c")), "b")
  expect_true(is.na(modal(c(NA, ""))))
})

test_that("leiden is reproducible for a fixed seed", {
  skip_if_not_installed("igraph"); skip_if_not_installed("RANN")
  set.seed(3); M <- matrix(rnorm(200 * 5), 200)
  g <- knn_graph(M)
  expect_identical(leiden(g, 1), leiden(g, 1))
  expect_equal(igraph::vcount(g), 200)
})
