###########################################################################
####  BACKWARD influence onto each efferent class: which neurons drive  ####
####  each motor / neurosecretory output, and are they DCV-rich?        ####
###########################################################################
# Influence run backwards from efferent cell_sub_classes, the opposite perspective to figure 6d. The mirror of
# sensory_modality_rank_influence.R
# (DCV_MODALITY_GROUPING=function_region): there, influence FROM a sensory channel onto every target; here,
# influence of every neuron ONTO an efferent class.
#
# ORIENTATION (checked on three edgelist edges, count 1051 / 226 / 48): the calculator's W is
# W[post, pre] (rows sum to 1 = normalised by the postsynaptic neuron's input; W[post, pre] > 0 for every edge, and
# W[pre, post] was 0 for the count-48 edge). The forward solve r = sum_k (aW)^k s therefore moves DOWNSTREAM, and
# influence_neumann()'s silencing zeroes W's COLUMNS = a neuron's outgoing edges.
# BACKWARD. With F = (I - aW_k)^-1 (W_k = W with the silenced neurons' columns zeroed), F[i, j] = influence of j on
# i. The influence of neuron j on class E is sum_{e in E} F[e, j] = [(I - aW_k^T)^-1 1_E]_j: a solve on the
# TRANSPOSED operator. W_k^T is t(W) with the silenced neurons' ROWS zeroed, so the per-iteration mask is applied
# AFTER the product (term <- M * (a t(W) term)), not before it as in influence_neumann() -- which on t(W) would
# zero incoming edges instead. validate_backward() below checks this against a dense solve of the silenced
# forward system, with a negative control.
# SEEDS. BANC neurons with flow == "efferent", grouped by cell_sub_class; where cell_sub_class is NA (171 abdomen,
# 35 proboscis, 22 pharynx, 18 spiracle motor neurons ...) the cell_class stands in, so those outputs are not lost;
# "unknown_*" classes dropped. A cell_sub_class that spans several NEUROSECRETORY cell_classes (retrocerebral-complex
# NSCs of the PI, PL and SEZ; digestive-tract NSCs of the PI and SEZ) is split by cell_class. Every class with >= 1 neuron in the graph is solved.
# SILENCING (the paper-wide rule's mirror): for each efferent class every OTHER efferent neuron in the graph has its
# outgoing edges zeroed, so a path that reaches E only through another output neuron does not count.
# TARGETS: written for every neuron in the graph; the readout (panels_efferent_rank_dcv.R) keeps intrinsic
# neurons (neither afferent nor efferent, no sensory super_class) with a soma DCV score.
# Same rescale as the forward runs (alpha = 0.99 / largest real eigenvalue of W -- t(W) has the same spectrum) and
# const 24; adjusted = log(raw / n_seed) + 24 (0 where raw = 0).
#
#   Rscript R/process/efferent_class_backward_influence.R
#   -> data/banc/efferent_subclass_backward_influence_silenced.parquet
#      (root_id, efferent_class, family, n_seed, influence_raw, influence_per_seed, adjusted_influence)
#      data/derived/influence/efferent_subclass_backward_seeds.csv (class, family, n_labelled, n_in_graph, cell_class, super_class)
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr); library(arrow); library(Matrix) })

CALC  <- "data/banc/banc_influence_calculator.rds"
ANN   <- "data/banc/banc_888_annotations_cache.feather"
OUT   <- "data/banc/efferent_subclass_backward_influence_silenced.parquet"   # gitignored (deposited); its _run.csv is tracked
RUN   <- "data/derived/influence/efferent_subclass_backward_influence_silenced_run.csv"
SEEDS <- "data/derived/influence/efferent_subclass_backward_seeds.csv"
CONST <- 24

# Short cell_class tags, used only to split a cell_sub_class shared by several cell_classes.
.EFF_CLASS_TAG <- c(pars_intercerebralis_neurosecretory_cell = "PI", pars_lateralis_neurosecretory_cell = "PL",
                    subesophageal_zone_neurosecretory_cell = "SEZ", ventral_nerve_cord_neurosecretory_cell = "VNC",
                    abdomen_motor_neuron = "abdominal MN class", haltere_motor_neuron = "haltere MN class",
                    leg_motor_neuron = "leg MN class", hind_leg_motor_neuron = "hind-leg MN class")
# Family for colour: neurosecretory (any NSC / neurohaemal class), visceral motor (gut, glands, reproductive tract),
# skeletal motor (everything else in super_class motor), other.
VISCERAL_MOTOR <- c("crop_motor_neuron", "pharynx_motor_neuron", "salivary_motor_neuron", "uterus_motor_neuron")
efferent_family <- function(group, cell_class, super_class) dplyr::case_when(
  grepl("neurosecretory|neurohemal|ab-PDF|abd_Dsx_OA", group) | grepl("visceral_circulatory", super_class) ~ "neurosecretory",
  cell_class %in% VISCERAL_MOTOR ~ "visceral motor",
  super_class == "motor" ~ "skeletal motor",
  TRUE ~ "other")

efferent_groups <- function(ann, ids) {
  ef <- ann %>% dplyr::filter(.data$flow %in% "efferent") %>%
    dplyr::mutate(sub = ifelse(is.na(.data$cell_sub_class) | .data$cell_sub_class == "", .data$cell_class, .data$cell_sub_class),
                  in_graph = .data$root_id %in% ids) %>%
    dplyr::filter(!is.na(.data$sub), .data$sub != "", !grepl("^unknown", .data$sub))
  # split only where the cell_classes are all neurosecretory-cell classes (PI / PL / SEZ / VNC): elsewhere a second
  # cell_class is an annotation inconsistency (hind_leg_motor_neuron under haltere_motor_neuron, 2 of 130)
  multi <- ef %>% dplyr::distinct(.data$sub, .data$cell_class) %>% dplyr::group_by(.data$sub) %>%
    dplyr::summarise(n = dplyr::n(), nsc = all(grepl("_neurosecretory_cell$", .data$cell_class)), .groups = "drop") %>%
    dplyr::filter(.data$n > 1, .data$nsc)
  ef %>% dplyr::mutate(
    tag = unname(.EFF_CLASS_TAG[.data$cell_class]), tag = ifelse(is.na(.data$tag), .data$cell_class, .data$tag),
    efferent_class = ifelse(.data$sub %in% multi$sub, paste0(.data$sub, " (", .data$tag, ")"), .data$sub),
    family = efferent_family(.data$sub, .data$cell_class, .data$super_class))
}

#' Backward influence, many efferent classes at once, by Neumann series on t(W) with a post-multiply mask.
#' @param Wt t(W) as a dgCMatrix; seed_sets / silenced_sets: lists of 1-based indices; alpha as the forward run.
influence_neumann_backward <- function(Wt, seed_sets, silenced_sets, alpha, tol = 1e-10, max_iter = 20000) {
  n <- nrow(Wt); K <- length(seed_sets); aWt <- Wt * alpha
  S <- matrix(0, n, K); M <- matrix(1, n, K)
  for (k in seq_len(K)) {
    S[seed_sets[[k]], k] <- 1
    sil <- setdiff(silenced_sets[[k]], seed_sets[[k]]); if (length(sil)) M[sil, k] <- 0
  }
  R <- S; term <- S; it <- 0L
  repeat {
    it <- it + 1L
    term <- M * as.matrix(aWt %*% term)
    R <- R + term; mx <- max(abs(term))
    if (!is.finite(mx)) stop("backward Neumann series diverged at iteration ", it)
    if (mx < tol) break
    if (it >= max_iter) stop("backward Neumann series did not converge (last term ", signif(mx, 3), ")")
    if (it %% 500 == 0) message(sprintf("  iter %d, max term %.3g", it, mx))
  }
  resid <- max(abs(S - (R - M * as.matrix(aWt %*% R))))
  message(sprintf("converged in %d iterations; max residual %.3g", it, resid))
  list(influence = abs(R), iters = it, residual = resid)
}

#' Check the backward solver against a DENSE solve of the silenced forward system on a small random graph:
#' sum over E of rows of (I - aW_k)^-1, W_k = W with the silenced columns zeroed. Negative control: the
#' pre-multiply mask (influence_neumann's, wrong here) must disagree.
validate_backward <- function(n = 300, density = 0.02, seed = 7, tol = 1e-8) {
  set.seed(seed)
  W <- Matrix::rsparsematrix(n, n, density, rand.x = function(k) stats::runif(k))
  W <- abs(W); diag(W) <- 0; rs <- Matrix::rowSums(W); rs[rs == 0] <- 1; W <- Matrix::Diagonal(x = 1 / rs) %*% W
  W <- methods::as(W, "CsparseMatrix")
  alpha <- 0.99 / max(Re(eigen(as.matrix(W), only.values = TRUE)$values))
  E <- list(1:5, 40:52); SIL <- list(60:90, c(1:5, 100:130))
  got <- influence_neumann_backward(Matrix::t(W), E, SIL, alpha, tol = 1e-13)$influence
  for (k in seq_along(E)) {
    Wk <- as.matrix(W); Wk[, setdiff(SIL[[k]], E[[k]])] <- 0
    Fk <- solve(diag(n) - alpha * Wk)
    ref <- colSums(Fk[E[[k]], , drop = FALSE])
    ref[setdiff(SIL[[k]], E[[k]])] <- 0      # a silenced neuron has no outgoing edges, so no influence
    d <- max(abs(ref - got[, k])); message(sprintf("  validate_backward set %d: max |diff| %.3g", k, d))
    if (d > tol) stop("backward solver disagrees with the dense silenced solve")
  }
  # negative control: the forward solver's PRE-multiply mask on t(W) answers a different question
  Mk <- matrix(1, n, 1); Mk[setdiff(SIL[[1]], E[[1]]), 1] <- 0
  S <- matrix(0, n, 1); S[E[[1]], 1] <- 1; R <- S; term <- S
  for (i in 1:5000) { term <- as.matrix(alpha * Matrix::t(W) %*% (Mk * term)); R <- R + term; if (max(abs(term)) < 1e-13) break }
  neg <- max(abs(R[, 1] - got[, 1])); message(sprintf("  negative control (pre-multiply mask) differs by %.3g", neg))
  if (neg <= tol) stop("negative control failed: the mask placement made no difference")
  invisible(TRUE)
}

main <- function() {
  for (p in c(CALC, ANN)) if (!file.exists(p)) stop("missing ", p)
  validate_backward()
  calc <- readRDS(pinned_input(CALC)); ids <- as.character(calc$index_to_id)
  ann <- arrow::read_feather(ANN, col_select = c("root_id", "flow", "super_class", "cell_class", "cell_sub_class")) %>%
    dplyr::mutate(root_id = as.character(.data$root_id))
  # orientation check on the real graph (see header): W[post, pre] carries every edge
  el <- arrow::read_feather(pinned_input("data/banc/banc_888_edgelist_simple_v3.feather"), col_select = c("pre", "post", "count")) %>%
    dplyr::mutate(pre = as.character(.data$pre), post = as.character(.data$post)) %>%
    dplyr::filter(.data$count >= 50, .data$pre %in% ids, .data$post %in% ids) %>% dplyr::slice_sample(n = 200)
  w_pp <- calc$W[cbind(calc$id_to_index[el$post], calc$id_to_index[el$pre])]
  if (!all(w_pp > 0)) stop("orientation check failed: W[post, pre] is zero for an edge with count >= 50")
  message(sprintf("orientation: W[post, pre] > 0 for all %d sampled edges (count >= 50)", length(w_pp)))

  ef <- efferent_groups(ann, ids)
  seeds_tab <- ef %>% dplyr::group_by(.data$efferent_class, .data$family) %>%
    dplyr::summarise(n_labelled = dplyr::n(), n_in_graph = sum(.data$in_graph),
                     cell_class = paste(sort(unique(.data$cell_class)), collapse = ";"),
                     super_class = paste(sort(unique(.data$super_class)), collapse = ";"), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(.data$n_in_graph))
  utils::write.csv(seeds_tab, SEEDS, row.names = FALSE)
  cls <- seeds_tab %>% dplyr::filter(.data$n_in_graph >= 1)
  message(sprintf("%d efferent classes (>= 1 neuron in the graph); %d labelled classes absent: %s", nrow(cls),
                  sum(seeds_tab$n_in_graph == 0), paste(seeds_tab$efferent_class[seeds_tab$n_in_graph == 0], collapse = ", ")))
  # silence every efferent neuron of another class, including those whose class was dropped as unknown
  universe <- unique(ann$root_id[ann$flow %in% "efferent" & ann$root_id %in% ids])
  sets <- lapply(cls$efferent_class, function(e) unique(ef$root_id[ef$efferent_class == e & ef$in_graph]))
  seed_sets <- lapply(sets, function(v) unname(calc$id_to_index[v]))
  sil_sets  <- lapply(sets, function(v) unname(calc$id_to_index[setdiff(universe, v)]))
  stopifnot(all(lengths(seed_sets) == cls$n_in_graph), !anyNA(unlist(seed_sets)), !anyNA(unlist(sil_sets)))

  lam <- calc$max_eigenvalue
  if (is.null(lam) || !length(lam)) {
    message("largest real eigenvalue of W (RSpectra; as influence_neumann does for the forward runs) ...")
    lam <- Re(RSpectra::eigs(calc$W, k = 1, which = "LR")$values[1])
  }
  alpha <- if (lam > 0.99) 0.99 / lam else 1
  message(sprintf("max real eigenvalue %.6f -> alpha %.6f", lam, alpha))
  t0 <- Sys.time()
  sol <- influence_neumann_backward(Matrix::t(calc$W), seed_sets, sil_sets, alpha)
  message(sprintf("solved %d classes: %d iterations, residual %.2e, %.1f min", length(sets), sol$iters, sol$residual,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  raw <- sol$influence
  res <- data.frame(root_id = rep(ids, times = ncol(raw)), efferent_class = rep(cls$efferent_class, each = length(ids)),
                    family = rep(cls$family, each = length(ids)), n_seed = rep(cls$n_in_graph, each = length(ids)),
                    influence_raw = as.vector(raw), stringsAsFactors = FALSE)
  res <- res[!(res$root_id %in% universe), ]   # efferent neurons are seeds or silenced: not targets
  res$influence_per_seed <- res$influence_raw / res$n_seed
  res$adjusted_influence <- ifelse(res$influence_per_seed > 0, log(res$influence_per_seed) + CONST, 0)
  if (any(!is.finite(res$influence_raw))) stop("non-finite influence -- refusing to write ", OUT)
  attr_df <- data.frame(max_eigenvalue = lam, alpha = alpha, iters = sol$iters, residual = sol$residual)
  utils::write.csv(attr_df, RUN, row.names = FALSE)
  arrow::write_parquet(res, OUT)
  message(sprintf("wrote %s: %s rows (%d targets x %d classes)", OUT, format(nrow(res), big.mark = ","),
                  dplyr::n_distinct(res$root_id), nrow(cls)))
}

if (!interactive()) main()
