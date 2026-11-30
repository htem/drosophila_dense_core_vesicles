#### Threshold propagation (b): do the connectivity clusters of DCV-rich types survive a threshold shift? ####
# Review check (2026-10-19). Re-draws the DCV-rich set feeding Figure 4b at the 95% bootstrap interval ends
# of the threshold (data/derived/dcv_calls/dcv_rich_prevalence_bootstrap.csv; the cut is refitted per resample) and at BANC's own
# Youden cut, then re-runs the paper's embedding + clustering (.dcv_umap_embed() on
# .dcv_umap_features_joint(), with only its threshold line swapped -- asserted). A type's feature row does
# not depend on which other types are in the set, so features are built ONCE at the loosest cuts and rows
# are subset per scenario.
#
# Compared with the paper's cached clustering (data/banc/banc_dcv_connectivity_umap_joint.rds) on common
# rows: ARI, and per paper cluster the share of its members landing in one new cluster. Noise floors: the
# same threshold at other seeds, and the cached feature-bootstrap ARI (u$stability).
#
#   Rscript R/analysis/threshold_propagation_clusters.R      (~30-60 min)
# -> data/derived/influence/threshold_propagation_clusters.csv, data/derived/influence/threshold_propagation_clusters_bestmatch.csv
suppressMessages({ source("R/startup/load_light.R"); library(dplyr) })
source("R/figures/panels_dcv_connectivity_umap.R")

th0 <- readRDS("data/thresholds/peptidergic_threshold.rds")
bs <- utils::read.csv("data/derived/dcv_calls/dcv_rich_prevalence_bootstrap.csv", stringsAsFactors = FALSE)
g <- function(q, col) { x <- bs[[col]][bs$quantity == q]; stopifnot(length(x) == 1); x }
scen <- data.frame(
  scenario = c("paper", "cut_low", "cut_high", "banc_own_youden"),
  fafb_cut = c(th0$threshold, g("fafb_cut", "lo95"), g("fafb_cut", "hi95"), th0$threshold),
  banc_cut = c(th0$banc_threshold, g("banc_cut", "lo95"), g("banc_cut", "hi95"), th0$banc_threshold_youden),
  stringsAsFactors = FALSE)
SEEDS <- c(42L, 43L, 44L)   # 42 is the paper's UMAP_SEED

# ---- features once, at the loosest cuts (asserted single-line swap of the threshold source) ----------
src <- deparse(.dcv_umap_features_joint, width.cutoff = 500L)
i <- grep('th <- readRDS("data/thresholds/peptidergic_threshold.rds")', src, fixed = TRUE)
stopifnot(length(i) == 1)
src[i] <- "th <- .THR_OVERRIDE"
feat_fun <- eval(parse(text = src))
# the override carries the threshold file's density columns too (the call reads soma NP-DCV density);
# without them .dcv_umap_features_joint() would stop rather than call on the all-DCV density
.THR_OVERRIDE <- list(threshold = min(scen$fafb_cut), banc_threshold = min(scen$banc_cut),
                      density_col_fafb = th0$density_col_fafb, density_col_banc = th0$density_col_banc)
stopifnot(!is.null(.THR_OVERRIDE$density_col_fafb), !is.null(.THR_OVERRIDE$density_col_banc))
f <- feat_fun(vocab = "union")
stopifnot(!is.null(f))

# "dataset|type" rows of DCV-rich types (median of the CALL density, `dens_call` = the threshold's own column, above the cut, >= UMAP_MIN_N neurons)
rich_rows <- function(fc, bc) {
  r <- function(d, thr, tag) d %>% dplyr::filter(!is.na(dens_call), dens_call > 0) %>% dplyr::group_by(ct) %>%
    dplyr::summarise(md = stats::median(dens_call), n = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(md > thr, n >= UMAP_MIN_N) %>% dplyr::transmute(row = paste0(tag, "|", ct))
  c(r(f$bm, bc, "BANC")$row, r(f$fm, fc, "FAFB")$row)
}

u0 <- readRDS("data/banc/banc_dcv_connectivity_umap_joint.rds")
ref <- data.frame(row = u0$df$row, cl = as.character(u0$df$cluster), stringsAsFactors = FALSE)

# adjusted Rand index of two labelings
ari <- function(a, b) {
  t <- table(a, b); n <- sum(t); ch2 <- function(x) sum(x * (x - 1) / 2)
  i <- ch2(t); e <- ch2(rowSums(t)) * ch2(colSums(t)) / ch2(n); m <- (ch2(rowSums(t)) + ch2(colSums(t))) / 2
  (i - e) / (m - e)
}
# per reference cluster: share of its members in the single best-matching new cluster
best_match <- function(ref_cl, new_cl) {
  t <- table(ref_cl, new_cl)
  data.frame(ref_cluster = rownames(t), n_common = rowSums(t), best_share = apply(t, 1, max) / rowSums(t),
             stringsAsFactors = FALSE)
}

res <- list(); bm <- list()
for (k in seq_len(nrow(scen))) {
  rows <- intersect(rich_rows(scen$fafb_cut[k], scen$banc_cut[k]), rownames(f$feat))
  X <- f$feat[rows, , drop = FALSE]
  for (sd in SEEDS) {
    t0 <- Sys.time()
    e <- .dcv_umap_embed(X, seed = sd)
    new <- data.frame(row = rows, cl = as.character(e$df$cluster), stringsAsFactors = FALSE)
    m <- dplyr::inner_join(ref, new, by = "row", suffix = c("_ref", "_new"))
    b <- best_match(m$cl_ref, m$cl_new) %>% dplyr::filter(ref_cluster != "other")
    res[[length(res) + 1]] <- data.frame(
      scenario = scen$scenario[k], seed = sd, fafb_cut = scen$fafb_cut[k], banc_cut = scen$banc_cut[k],
      n_rows = length(rows), n_banc = sum(startsWith(rows, "BANC|")), n_fafb = sum(startsWith(rows, "FAFB|")),
      n_ref_rows = nrow(ref), n_common = nrow(m), n_ref_lost = nrow(ref) - nrow(m), n_new_added = length(rows) - nrow(m),
      n_clusters = e$n_clusters, ari_vs_paper = ari(m$cl_ref, m$cl_new),
      bestmatch_median = stats::median(b$best_share),
      bestmatch_weighted = sum(b$best_share * b$n_common) / sum(b$n_common),
      n_ref_clusters_half_kept = sum(b$best_share >= 0.5), stringsAsFactors = FALSE)
    bm[[length(bm) + 1]] <- cbind(scenario = scen$scenario[k], seed = sd, b)
    message(sprintf("%s seed %d: %d rows, %d clusters, ARI %.3f (%.0fs)", scen$scenario[k], sd, length(rows),
                    e$n_clusters, tail(res, 1)[[1]]$ari_vs_paper, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}
# SIZE CONTROL. A stricter cut leaves fewer types, and clustering fewer types alone changes the partition.
# So random subsets of the paper's rows, matched to each stricter scenario's size, are re-embedded (seed 42,
# three draws); the gap to the scenario is the effect of the threshold beyond shrinking the set.
paper_rows <- intersect(rich_rows(scen$fafb_cut[1], scen$banc_cut[1]), rownames(f$feat))
for (k in which(scen$scenario %in% c("cut_high", "banc_own_youden"))) {
  m_k <- length(intersect(rich_rows(scen$fafb_cut[k], scen$banc_cut[k]), rownames(f$feat)))
  for (dr in 1:3) {
    set.seed(500 + dr); rows <- sample(paper_rows, m_k)
    e <- .dcv_umap_embed(f$feat[rows, , drop = FALSE], seed = 42L)
    new <- data.frame(row = rows, cl = as.character(e$df$cluster), stringsAsFactors = FALSE)
    m <- dplyr::inner_join(ref, new, by = "row", suffix = c("_ref", "_new"))
    b <- best_match(m$cl_ref, m$cl_new) %>% dplyr::filter(ref_cluster != "other")
    res[[length(res) + 1]] <- data.frame(
      scenario = paste0("random_subset_size_of_", scen$scenario[k]), seed = 500L + dr,
      fafb_cut = NA_real_, banc_cut = NA_real_, n_rows = length(rows), n_banc = sum(startsWith(rows, "BANC|")),
      n_fafb = sum(startsWith(rows, "FAFB|")), n_ref_rows = nrow(ref), n_common = nrow(m),
      n_ref_lost = nrow(ref) - nrow(m), n_new_added = length(rows) - nrow(m), n_clusters = e$n_clusters,
      ari_vs_paper = ari(m$cl_ref, m$cl_new), bestmatch_median = stats::median(b$best_share),
      bestmatch_weighted = sum(b$best_share * b$n_common) / sum(b$n_common),
      n_ref_clusters_half_kept = sum(b$best_share >= 0.5), stringsAsFactors = FALSE)
    message(sprintf("random subset (%s size) draw %d: ARI %.3f", scen$scenario[k], dr, tail(res, 1)[[1]]$ari_vs_paper))
  }
}
out <- do.call(rbind, res)
out$feature_bootstrap_ari_median <- stats::median(u0$stability)   # the panel's own noise floor, same set
utils::write.csv(out, "data/derived/influence/threshold_propagation_clusters.csv", row.names = FALSE)
utils::write.csv(do.call(rbind, bm), "data/derived/influence/threshold_propagation_clusters_bestmatch.csv", row.names = FALSE)
print(out, digits = 3)
