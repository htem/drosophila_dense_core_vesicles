########################################################################
#### Influence for many seed sets at once, without an LU factorisation ####
########################################################################
# Same result as `influencer::influence_calculator_r()$calculate_influence()`, for many seed sets
# at once. The package's R backend runs Matrix::lu on the whole BANC graph on its first call,
# which does not finish in practice.
# The steady state solves (I - alpha*W) r = s, so r = sum_k (alpha*W)^k s: a Neumann series of
# sparse matrix products, with one column of S per seed set and no factorisation. Exact up to
# `tol`. The rescale fixes the largest REAL eigenvalue, not the spectral radius, so convergence is
# checked and the function stops rather than return an unconverged answer.
# Validate against influencer on a small random graph:
#   source("R/process/influence_multi_rhs.R"); validate_influence_neumann()

suppressMessages({ library(Matrix) })

#' Influence for several seed sets at once, by Neumann series.
#'
#' @param W sparse connectivity matrix, UNnormalised (the calculator's `$W`)
#' @param seed_sets list of integer index vectors, one per seed set (1-based matrix indices)
#' @param const the calculator's `const`, for `adjusted_influence` (default 24)
#' @param max_eigenvalue optional precomputed largest real eigenvalue; computed if absent
#' @param tol,max_iter convergence tolerance on the largest series term, and iteration cap
#' @param silenced_sets optional list, one entry per seed set, of indices to silence for that set.
#'   Silencing removes a neuron's OUTGOING edges (zeroing W's columns, as influencer does). Zeroing
#'   column j of aW equals zeroing row j of the iterate, so one shared W serves every seed set
#'   and silencing is a mask per iteration. Seeds are never silenced.
#' @return list(influence = n x K, adjusted = n x K, iters, residual, alpha, max_eigenvalue)
influence_neumann <- function(W, seed_sets, const = 24,
                              max_eigenvalue = NULL, tol = 1e-10, max_iter = 20000,
                              silenced_sets = NULL) {
  n <- nrow(W); K <- length(seed_sets)
  if (!K) stop("no seed sets given")
  if (!is.null(silenced_sets) && length(silenced_sets) != K)
    stop("silenced_sets must have one entry per seed set (", length(silenced_sets), " vs ", K, ")")

  if (is.null(max_eigenvalue)) {
    message("Computing the largest real eigenvalue (RSpectra, iterative -- this is bounded, ",
            "unlike the LU) ...")
    max_eigenvalue <- Re(RSpectra::eigs(W, k = 1, which = "LR")$values[1])
  }
  # Mirror the INSTALLED influencer's normalise_W: rescale only if the largest real eigenvalue
  # exceeds 0.99 (the development checkout differs; match the installed version).
  if (max_eigenvalue > 0.99) {
    alpha <- 0.99 / max_eigenvalue
  } else {
    alpha <- 1
  }
  aW <- W * alpha

  # S: one column per seed set (dense n x K).
  S <- matrix(0, nrow = n, ncol = K)
  for (k in seq_len(K)) {
    idx <- seed_sets[[k]]
    idx <- idx[!is.na(idx) & idx >= 1 & idx <= n]
    if (!length(idx)) warning("seed set ", k, " has no valid indices -- its column will be zero.")
    S[idx, k] <- 1
  }

  # Silencing mask: M[j, k] = 0 when neuron j is silenced for seed set k (seeds excluded, as in
  # the package).
  M <- NULL
  if (!is.null(silenced_sets)) {
    M <- matrix(1, nrow = n, ncol = K)
    for (k in seq_len(K)) {
      sil <- silenced_sets[[k]]
      sil <- sil[!is.na(sil) & sil >= 1 & sil <= n]
      sil <- setdiff(sil, seed_sets[[k]])
      if (length(sil)) M[sil, k] <- 0
    }
  }
  .mask <- function(X) if (is.null(M)) X else X * M

  # r = sum_k (alpha*W)^k s, accumulated by repeated matvec.
  R <- S
  term <- S
  it <- 0L
  repeat {
    it <- it + 1L
    term <- as.matrix(aW %*% .mask(term))
    R <- R + term
    mx <- max(abs(term))
    if (!is.finite(mx)) stop("Neumann series diverged at iteration ", it,
                             " -- the spectral radius exceeds 1, so this method does not apply ",
                             "to this matrix. NOT returning a result.")
    if (mx < tol) break
    if (it >= max_iter) {
      stop("Neumann series did not converge in ", max_iter, " iterations (last term ",
           signif(mx, 3), "). NOT returning an unconverged result.")
    }
    if (it %% 500 == 0) message(sprintf("  iter %d, max term %.3g", it, mx))
  }

  # Residual of the (silenced) system actually solved, as an independent check on the series.
  resid <- max(abs(S - (R - as.matrix(aW %*% .mask(R)))))
  message(sprintf("converged in %d iterations; max residual %.3g", it, resid))

  # As the installed build_influence_dataframe: magnitude, then log + const clipped at zero.
  infl <- abs(Re(R))
  adj <- log(infl) + const
  adj[adj < 0] <- 0

  list(influence = infl, adjusted = adj, iters = it, residual = resid, alpha = alpha,
       max_eigenvalue = max_eigenvalue)
}

#' Check the Neumann solver against `influencer` itself on a small random graph, unsilenced and
#' silenced (with a negative control that silencing changes the answer). Stops on disagreement.
validate_influence_neumann <- function(n = 400, density = 0.01, seed = 42, tol = 1e-8) {
  set.seed(seed)
  nnz <- max(1, round(n * n * density))
  i <- sample.int(n, nnz, replace = TRUE); j <- sample.int(n, nnz, replace = TRUE)
  keep <- i != j
  i <- i[keep]; j <- j[keep]
  el <- data.frame(pre = as.character(j), post = as.character(i),
                   count = sample(5:50, length(i), replace = TRUE), stringsAsFactors = FALSE)
  el <- el[!duplicated(el[c("pre", "post")]), ]
  el$norm <- ave(el$count, el$post, FUN = function(z) z / sum(z))
  ids <- as.character(seq_len(n))
  meta <- data.frame(root_id = ids, id = ids, cell_type = "x",
                     neurotransmitter = "acetylcholine", stringsAsFactors = FALSE)
  meta <- meta[meta$root_id %in% unique(c(el$pre, el$post)), ]
  el <- el[el$pre %in% meta$root_id & el$post %in% meta$root_id, ]

  calc <- influencer::influence_calculator_r(edgelist_simple = el, meta = meta, count_thresh = 5)

  seeds_a <- meta$root_id[1:5]
  seeds_b <- meta$root_id[10:20]
  ref_a <- calc$calculate_influence(seeds_a)
  ref_b <- calc$calculate_influence(seeds_b)

  idx <- function(z) unname(calc$id_to_index[as.character(z)])
  got <- influence_neumann(calc$W, list(idx(seeds_a), idx(seeds_b)),
                           const = calc$const, max_eigenvalue = calc$max_eigenvalue)

  # Silenced arm, plus a negative control: a mask that did nothing would also "agree".
  sil_a <- meta$root_id[100:160]; sil_b <- meta$root_id[161:240]
  ref_sa <- calc$calculate_influence(seeds_a, silenced_neurons = sil_a)
  ref_sb <- calc$calculate_influence(seeds_b, silenced_neurons = sil_b)
  got_s <- influence_neumann(calc$W, list(idx(seeds_a), idx(seeds_b)),
                             const = calc$const, max_eigenvalue = calc$max_eigenvalue,
                             silenced_sets = list(idx(sil_a), idx(sil_b)))
  s1 <- max(abs(ref_sa$adjusted_influence - got_s$adjusted[, 1]))
  s2 <- max(abs(ref_sb$adjusted_influence - got_s$adjusted[, 2]))
  neg <- max(abs(ref_sa$adjusted_influence - got$adjusted[, 1]))
  message(sprintf("  SILENCED arm: %.3g / %.3g (tol %.0e); negative control %.3g (must exceed tol)",
                  s1, s2, tol, neg))
  if (s1 > tol || s2 > tol)
    stop("the silenced Neumann solve disagrees with influencer's own silenced result")
  if (neg <= tol)
    stop("the silencing mask changed nothing -- unsilenced and silenced results are identical")

  sc <- grep("^Influence_score", names(ref_a), value = TRUE)[1]
  d1 <- max(abs(ref_a[[sc]] - got$influence[, 1]))
  d2 <- max(abs(ref_b[[sc]] - got$influence[, 2]))
  a1 <- max(abs(ref_a$adjusted_influence - got$adjusted[, 1]))
  a2 <- max(abs(ref_b$adjusted_influence - got$adjusted[, 2]))
  message(sprintf("max |influence| difference: %.3g / %.3g", d1, d2))
  message(sprintf("max |adjusted|   difference: %.3g / %.3g", a1, a2))
  ok <- max(d1, d2, a1, a2) < tol
  if (!ok) stop("Neumann solver DISAGREES with influencer beyond ", tol,
                " -- do not use it on the real graph.")
  message("PASS: the Neumann multi-RHS solver reproduces influencer exactly on this graph.")
  invisible(list(ok = ok, diffs = c(d1, d2, a1, a2)))
}

if (sys.nframe() == 0) validate_influence_neumann()
