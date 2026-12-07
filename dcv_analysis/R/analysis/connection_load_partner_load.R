########################################################################
#### connection_load_partner_load.R -- does cell type X connect to Y with    ####
#### NP-DCVs and to Z with far fewer? (continuous load, fig 3)      ####
########################################################################
# Inputs  data/derived/connection_load/connection_load_{connections,neuron_comp,status}_{fafb,banc}.csv.gz (R/process/connection_load_measure.R)
#         data/derived/presynapse/presyn_pools_cohort.csv (cohort, dcv_rich_type TRUE)
# Run     Rscript R/analysis/connection_load_partner_load.R          (forks up to 8 cores)
# Outputs data/derived/connection_load/connection_load_{neuron_tests,type_targeting,type_matrix_<ds>,cross_dataset,split_by_neuron,
#         split_by_type,band_split,sensitivity,exemplar,parity}.csv(.gz) and connection_load_stats.txt (every number of the report)
#
# MEASURE: site load = sum exp(-d / 250 nm) over own NP-DCVs at the T-bar site medoid
#   (load_250); connection load = mean over the connection's sites (>= 5); X -> Y load = median over X's neurons.
#   Sensitivities l500, l1000, n1um (count within 1 um); n200 (count <= 0.2 um) links to the cns_partner_load band-1 result.
# (1) NEURON  permutation test of partner spread within compartment (axon, dendrite) and over the whole neuron
#     (R/process/connection_load_measure.R; 999 permutations of the neuron's own site loads among its sites); BH over tests.
# (2) TYPE    y = log2(connection load / the neuron x compartment's mean over identified-partner sites). Levels:
#     `within` arm = compartment:partner (axon and dendrite targets never share a level; compartment level is centred
#     out); `whole` arm = partner over the whole neuron (centred on the whole-neuron mean; carries any compartment
#     difference). Kruskal-Wallis across levels reached by >= 2 copies (>= 3 levels); random-effects tau, ICC, de-noised
#     p10-p90 fold 2^(2 * 1.2816 * tau). LEFT-RIGHT Spearman of side profiles (>= 5 shared levels) against a flat-profile
#     null, an upper ceiling (every copy given the pooled profile) and an empirical-Bayes ceiling (pooled profile shrunk
#     to its copy-reproducible part), each 200 Gamma draws of connection means (mean n sites, site variance-to-mean phi of
#     the neuron x compartment). One-sided P = z of observed rho against the null draws; BH over types.
# (3) FAFB-BANC  per shared type (BANC neurons pooled by fafb_cell_type), Spearman of level means over shared levels.
# (4) AXON-DENDRITE SPLIT vs PARTNER PREFERENCE. For each neuron's whole-neuron connection to Y:
#     d_Y = log2(L_Y / mu_whole) = c_Y + w_Y, with c_Y = log2(E_Y / mu_whole), E_Y = (n_ax,Y mu_ax + n_de,Y mu_de) / n_Y the
#     load expected from where Y is contacted alone, and w_Y the within-compartment remainder. A contrast X->Y vs X->Z
#     (delta = d_Y - d_Z = dc + dw) is an AXON-DENDRITE SPLIT when |dc| > |dw| and dc has delta's sign, else a
#     WITHIN-COMPARTMENT (partner) contrast. Counted over contrasts with |delta| >= log2(1.5), per neuron and on type
#     medians over copies.
# (5) BAND SPLIT  for the reproducible preferences, how much of each X->Y vs X->Z load difference comes from DCVs
#     <= 0.2 um (l250_b1), 0.2-1 um (l250_b2) and > 1 um (l250_b3); these three sum to load_250 per site.
# No positional null and no neuropil control (a network-level question).
suppressPackageStartupMessages({ library(data.table) })
IN <- Sys.getenv("F3R_CONN_IN", "data/derived/connection_load"); OUT <- Sys.getenv("F3R_CONN_OUT", "data/derived/connection_load")
DSETS <- strsplit(Sys.getenv("F3R_CONN_DATASETS", "fafb,banc"), ",")[[1]]
COHORT <- Sys.getenv("F3R_COHORT", "data/derived/presynapse/presyn_pools_cohort.csv")
NCORE <- as.integer(Sys.getenv("F3R_CORES", "8"))
MEAS <- c("l250", "l500", "l1000", "n1um", "n200"); PRIMARY <- "l250"
MIN_COPIES <- 2L; MIN_LEVELS <- 3L; MIN_SHARED <- 5L; MIN_K_NEURON <- 3L; NSIM <- 200L; Z90 <- stats::qnorm(0.9)
SPLIT_MIN <- log2(1.5)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
STATS <- file.path(OUT, "connection_load_stats.txt")
cat(sprintf("connection_load_partner_load.R  %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), file = STATS)
say <- function(...) { s <- sprintf(...); cat(s, "\n", sep = "", file = STATS, append = TRUE); message(s) }
source("R/startup/skeleton_source.R")
for (.l in banc_label_line()) say("%s", .l)
bh <- function(p) stats::p.adjust(p, "BH")
fmtp <- function(p) formatC(p, format = "g", digits = 2)
pool <- function(x) sub("_[a-z]$", "", x)
co <- data.table::fread(COHORT, colClasses = c(id = "character"))[dcv_rich_type == TRUE]
co[, fafb_type := pool(fafb_cell_type)]
mode1 <- function(v) { v <- v[!is.na(v) & nzchar(v)]; if (!length(v)) NA_character_ else names(sort(table(v), decreasing = TRUE))[1] }
type_sc <- co[, .(super_class = mode1(super_class)), by = .(dataset, cell_type)]

rd <- function(nm, ds) data.table::fread(file.path(IN, sprintf("connection_load_%s_%s.csv.gz", nm, ds)), colClasses = c(pre = "character"),
                                         na.strings = c("", "NA"))
DAT <- lapply(setNames(DSETS, DSETS), function(ds) list(C = rd("connections", ds), N = rd("neuron_comp", ds), S = rd("status", ds)))

# connection table for one measure and arm, centred
conn_arm <- function(ds, m, arm) {
  C <- DAT[[ds]]$C; N <- DAT[[ds]]$N
  cps <- if (arm == "within") c("axon", "dendrite") else "whole"
  x <- C[comp %in% cps, c("pre", "comp", "key", "n_sites", m), with = FALSE]; setnames(x, m, "L")
  ref <- N[comp %in% cps, c("pre", "comp", paste0("mean_", m), paste0("var_", m)), with = FALSE]
  setnames(ref, c("pre", "comp", "mu", "v"))
  x <- ref[x, on = .(pre, comp)]
  x <- x[is.finite(mu) & mu > 0]
  x[, phi := pmax(v / mu, 1e-6)][!is.finite(phi), phi := 1]
  x[, y := log2(pmax(L, 1e-3 * mu) / mu)]
  x[, level := if (arm == "within") paste(comp, key, sep = ":") else key]
  x
}

type_target <- function(x, typemap, sides) {
  x <- copy(x); x[, ptype := typemap[pre]][, side := sides[pre]]
  x <- x[!is.na(ptype)]
  x[, ncopy := data.table::uniqueN(pre), by = .(ptype, level)]
  x <- x[ncopy >= MIN_COPIES]
  res <- x[, {
    nn <- data.table::uniqueN(pre); lm_ <- .SD[, .(c = .N, my = mean(y), ssw = sum((y - mean(y))^2)), by = level]
    if (nrow(lm_) < MIN_LEVELS || nn < MIN_COPIES) NULL else {
      kw <- tryCatch(stats::kruskal.test(y, factor(level)), error = function(e) NULL)
      N <- sum(lm_$c); K <- nrow(lm_); g <- sum(lm_$c * lm_$my) / N
      msb <- sum(lm_$c * (lm_$my - g)^2) / (K - 1); msw <- sum(lm_$ssw) / (N - K)
      n0 <- (N - sum(lm_$c^2) / N) / (K - 1); tau2 <- if (is.finite(msw)) max(0, (msb - msw) / n0) else NA_real_
      qq <- stats::quantile(lm_$my, c(0.1, 0.9), names = FALSE)
      sd_ <- .SD[side %in% c("left", "right"), .(my = mean(y)), by = .(level, side)]
      w <- data.table::dcast(sd_, level ~ side, value.var = "my")
      rho <- p_null <- ceil <- ceil_eb <- nmean <- NA_real_; nsh <- 0L
      if (all(c("left", "right") %in% names(w)) && sum(stats::complete.cases(w)) >= MIN_SHARED) {
        w <- w[stats::complete.cases(w)]; nsh <- nrow(w)
        rho <- suppressWarnings(stats::cor(w$left, w$right, method = "spearman"))
        cc <- .SD[side %in% c("left", "right") & level %in% w$level]
        rl <- if (isTRUE(tau2 > 0)) tau2 / (tau2 + msw / lm_$c) else rep(0, nrow(lm_))
        tr_up <- 2^lm_$my[match(cc$level, lm_$level)]
        tr_eb <- 2^((g + rl * (lm_$my - g))[match(cc$level, lm_$level)])
        sim <- function(m) vapply(seq_len(NSIM), function(i) {
          E <- cc$mu * m
          Ls <- stats::rgamma(nrow(cc), shape = pmax(cc$n_sites * E / cc$phi, 1e-6), scale = cc$phi / cc$n_sites)
          ys <- log2(pmax(Ls, 1e-3 * cc$mu) / cc$mu)
          a <- tapply(ys[cc$side == "left"], cc$level[cc$side == "left"], mean)
          b <- tapply(ys[cc$side == "right"], cc$level[cc$side == "right"], mean)
          l <- intersect(names(a), names(b)); suppressWarnings(stats::cor(a[l], b[l], method = "spearman"))
        }, 0)
        ns <- sim(rep(1, nrow(cc))); nmean <- mean(ns, na.rm = TRUE); nsd <- stats::sd(ns, na.rm = TRUE)
        p_null <- if (isTRUE(nsd > 0)) stats::pnorm((rho - nmean) / nsd, lower.tail = FALSE) else NA_real_
        ceil <- stats::median(sim(tr_up), na.rm = TRUE); ceil_eb <- stats::median(sim(tr_eb), na.rm = TRUE)
      }
      .(n_copies = nn, n_left = data.table::uniqueN(pre[side == "left"]), n_right = data.table::uniqueN(pre[side == "right"]),
        n_levels = K, n_conn = N, kw_p = if (is.null(kw)) NA_real_ else kw$p.value, tau_log2 = sqrt(tau2),
        icc = if (isTRUE((tau2 + msw) > 0)) tau2 / (tau2 + msw) else NA_real_,
        fold_raw = 2^(qq[2] - qq[1]), fold_true = 2^(2 * Z90 * sqrt(tau2)),
        top_level = lm_$level[which.max(lm_$my)], bottom_level = lm_$level[which.min(lm_$my)],
        n_shared_lr = nsh, rho_lr = rho, null_mean = nmean, ceiling_up = ceil, ceiling_eb = ceil_eb, p_lr = p_null)
    }
  }, by = ptype]
  if (nrow(res)) { res[, kw_q := bh(kw_p)]; res[, lr_q := bh(p_lr)] }
  res
}

# ================================================================== (1)+(2) all datasets x measures x arms, in parallel
jobs <- CJ(ds = DSETS, m = MEAS, arm = c("within", "whole"), tk = c("native", "fafb_type"))[!(ds == "fafb" & tk == "fafb_type")]
RUN <- parallel::mclapply(seq_len(nrow(jobs)), function(r) {
  j <- jobs[r]; set.seed(20261109 + r)
  cods <- co[dataset == j$ds]
  tm <- if (j$tk == "native") setNames(cods$cell_type, cods$id) else setNames(ifelse(nzchar(cods$fafb_type), cods$fafb_type, NA), cods$id)
  tt <- type_target(conn_arm(j$ds, j$m, j$arm), tm, setNames(cods$side, cods$id))
  if (nrow(tt)) tt[, `:=`(dataset = j$ds, measure = j$m, arm = j$arm, type_key = j$tk)]
  tt
}, mc.cores = NCORE)
TT <- rbindlist(RUN, fill = TRUE)
TT <- type_sc[TT, on = .(dataset, cell_type = ptype)]
setnames(TT, "cell_type", "cell_type")

SENS <- list(); NT <- list()
for (ds in DSETS) {
  say("\n==================== %s ====================", toupper(ds))
  S <- DAT[[ds]]$S; N <- DAT[[ds]]$N; C <- DAT[[ds]]$C
  ok <- S[status == "ok"]
  say("cohort neurons %d; measured %d (status: %s); T-bar sites (axon/dendrite) %s; rows onto identified partners %.1f%%",
      nrow(S), nrow(ok), paste(names(table(S$status)), table(S$status), collapse = "; "), format(sum(ok$n_sites_axdend), big.mark = ","),
      100 * stats::weighted.mean(ok$share_rows_ident, ok$n_rows))
  wn <- N[comp == "whole"]
  say("site load_250 (identified-partner sites), median over neurons of the neuron mean %.2f; sites with > 256 NP-DCVs within 1 um %.2f%%; median distance of the 256th NP-DCV %.0f nm",
      stats::median(wn$mean_l250, na.rm = TRUE), 100 * stats::weighted.mean(wn$share_trunc1um, wn$n_sites, na.rm = TRUE), stats::median(wn$median_trunc_nm, na.rm = TRUE))
  say("load_250 composition (whole-neuron means): band 1 (<= 0.2 um) %.1f%%, band 2 (0.2-1 um) %.1f%%, > 1 um %.1f%% (medians over neurons of each share)",
      100 * stats::median(wn$mean_l250_b1 / wn$mean_l250, na.rm = TRUE), 100 * stats::median(wn$mean_l250_b2 / wn$mean_l250, na.rm = TRUE),
      100 * stats::median(wn$mean_l250_b3 / wn$mean_l250, na.rm = TRUE))
  say("connections (>= 5 sites): axon %s, dendrite %s, whole %s; neuron x compartments with >= %d partner types tested: axon %d, dendrite %d, whole %d",
      format(sum(C$comp == "axon"), big.mark = ","), format(sum(C$comp == "dendrite"), big.mark = ","), format(sum(C$comp == "whole"), big.mark = ","),
      MIN_K_NEURON, sum(N$comp == "axon" & N$k_tested >= MIN_K_NEURON), sum(N$comp == "dendrite" & N$k_tested >= MIN_K_NEURON), sum(N$comp == "whole" & N$k_tested >= MIN_K_NEURON))
  # (1) neuron level
  for (m in MEAS) {
    z <- N[k_tested >= MIN_K_NEURON & is.finite(get(paste0("p_perm_", m)))]
    z <- z[, .(pre, comp, p = get(paste0("p_perm_", m)), cv = get(paste0("cv_true_", m)), fo = get(paste0("fold_obs_", m)),
               fn = get(paste0("fold_null_", m)))]
    z[, q := bh(p), by = comp]; z[, `:=`(dataset = ds, measure = m)]
    NT[[paste(ds, m)]] <- z
    for (cp in c("axon", "dendrite", "whole")) {
      u <- z[comp == cp]
      say("(1) %s %s %s: %d tested; permutation BH q < 0.05 in %.1f%%; median true CV of partner means %.3f; median p10-p90 fold observed %.2f vs permuted %.2f",
          ds, m, cp, nrow(u), 100 * mean(u$q < 0.05), stats::median(u$cv, na.rm = TRUE), stats::median(u$fo, na.rm = TRUE), stats::median(u$fn, na.rm = TRUE))
    }
    wc <- z[comp != "whole", .(within = any(q < 0.05)), by = pre][z[comp == "whole", .(pre, whole = q < 0.05)], on = "pre"][!is.na(within)]
    say("(1) %s %s neurons tested both ways (%d): within-compartment q < 0.05 %.1f%%; whole-neuron only (compartment-driven candidates) %.1f%%; both %.1f%%; whole-neuron q < 0.05 overall %.1f%%",
        ds, m, nrow(wc), 100 * mean(wc$within), 100 * mean(!wc$within & wc$whole), 100 * mean(wc$within & wc$whole), 100 * mean(wc$whole))
  }
  # (2) type level summary per measure and arm
  for (m in MEAS) for (aa in c("within", "whole")) {
    tt <- TT[dataset == ds & measure == m & arm == aa & type_key == "native"]
    lr <- tt[is.finite(rho_lr)]
    say("(2) %s %s %s: %d testable types; KW q < 0.05 %d (%.1f%%); median de-noised fold %.2f (all) / %.2f (KW q < 0.05); median ICC %.3f. L-R: %d types, median rho %.3f, mean excess over null %.3f (Wilcoxon P %s), EB ceiling mean %.3f, upper ceiling mean %.3f; L-R q < 0.05 %d; KW and L-R q < 0.05 %d (%.1f%%)",
        ds, m, aa, nrow(tt), sum(tt$kw_q < 0.05, na.rm = TRUE), 100 * mean(tt$kw_q < 0.05, na.rm = TRUE), stats::median(tt$fold_true, na.rm = TRUE),
        stats::median(tt[kw_q < 0.05]$fold_true), stats::median(tt$icc, na.rm = TRUE), nrow(lr), stats::median(lr$rho_lr),
        mean(lr$rho_lr - lr$null_mean, na.rm = TRUE), fmtp(suppressWarnings(stats::wilcox.test(lr$rho_lr - lr$null_mean)$p.value)),
        mean(lr$ceiling_eb, na.rm = TRUE), mean(lr$ceiling_up, na.rm = TRUE), sum(lr$lr_q < 0.05, na.rm = TRUE),
        sum(tt$kw_q < 0.05 & tt$lr_q < 0.05, na.rm = TRUE), 100 * mean(tt$kw_q < 0.05 & tt$lr_q < 0.05, na.rm = TRUE))
  }
  tp <- TT[dataset == ds & measure == PRIMARY & arm == "within" & type_key == "native"]
  bysc <- tp[, .(types = .N, kw = sum(kw_q < 0.05, na.rm = TRUE), lr_testable = sum(is.finite(rho_lr)), both = sum(kw_q < 0.05 & lr_q < 0.05, na.rm = TRUE),
                 fold_true = stats::median(fold_true, na.rm = TRUE)), by = super_class][order(-types)]
  for (i in seq_len(nrow(bysc))) say("(2) %s l250 within by super class: %s", ds, paste(names(bysc), unlist(lapply(bysc[i], function(v) if (is.integer(v) || (is.numeric(v) && isTRUE(v == round(v)))) format(v) else if (is.numeric(v)) signif(v, 3) else v)), sep = "=", collapse = " "))
  rp <- tp[kw_q < 0.05 & lr_q < 0.05][order(-fold_true)]
  say("(2) %s l250 within, reproducible within type and L-R (%d): %s", ds, nrow(rp),
      paste(sprintf("%s (n %d, fold %.2f, rho %.2f, top %s, bottom %s)", rp$cell_type, rp$n_copies, rp$fold_true, rp$rho_lr, rp$top_level, rp$bottom_level), collapse = "; "))
  # type matrix X -> Y (median over X's neurons), primary + sensitivities
  cods <- co[dataset == ds]; tmap <- setNames(cods$cell_type, cods$id)
  Cm <- copy(C)[, X := tmap[pre]][!is.na(X)]
  mat <- Cm[, c(list(n_neurons = data.table::uniqueN(pre), n_sites = sum(n_sites)), lapply(.SD, stats::median)), by = .(X, comp, Y = key), .SDcols = MEAS]
  data.table::fwrite(mat[, lapply(.SD, function(v) if (is.double(v)) signif(v, 4) else v)], file.path(OUT, sprintf("connection_load_type_matrix_%s.csv.gz", ds)))
  say("(2) %s type matrix X -> Y: %s rows (%s type x compartment x partner pairs with >= 2 neurons)", ds, format(nrow(mat), big.mark = ","), format(sum(mat$n_neurons >= 2), big.mark = ","))

  # (4) axon-dendrite split decomposition, primary and sensitivities
  for (m in MEAS) {
    W <- C[comp == "whole", c("pre", "key", "n_sites", "n_ax", "n_de", m), with = FALSE]; setnames(W, m, "L")
    mu <- dcast(N[, c("pre", "comp", paste0("mean_", m)), with = FALSE], pre ~ comp, value.var = paste0("mean_", m))
    W <- mu[W, on = "pre"]
    W[, E := (n_ax * fifelse(is.na(axon), 0, axon) + n_de * fifelse(is.na(dendrite), 0, dendrite)) / (n_ax + n_de)]
    W <- W[is.finite(whole) & whole > 0 & E > 0]
    W[, `:=`(d = log2(pmax(L, 1e-3 * whole) / whole), c = log2(E / whole))][, w := d - c]
    W[, k := .N, by = pre]; W <- W[k >= 2]
    pr <- W[, { if (.N < 2) NULL else { cb <- utils::combn(.N, 2)
      .(Y = key[cb[1, ]], Z = key[cb[2, ]], delta = d[cb[1, ]] - d[cb[2, ]], dc = c[cb[1, ]] - c[cb[2, ]], dw = w[cb[1, ]] - w[cb[2, ]],
        mixedY = n_ax[cb[1, ]] > 0 & n_de[cb[1, ]] > 0) } }, by = pre]
    pr <- pr[abs(delta) >= SPLIT_MIN]
    pr[, kind := fifelse(abs(dc) > abs(dw) & sign(dc) == sign(delta), "axon-dendrite split", "within-compartment")]
    vshare <- W[, .(vc = stats::var(c), vw = stats::var(w)), by = pre][is.finite(vc) & is.finite(vw) & (vc + vw) > 0, stats::median(vc / (vc + vw))]
    if (m == PRIMARY) { pr[, dataset := ds]; SPL <- if (exists("SPL")) rbind(SPL, pr) else pr
      WW <- if (exists("WW")) rbind(WW, W[, dataset := ds], fill = TRUE) else W[, dataset := ds] }
    say("(4) %s %s neuron-level contrasts with |delta| >= log2(1.5): %s over %d neurons; axon-dendrite split %.1f%%, within-compartment %.1f%%; median share of across-partner variance of d carried by the compartment term %.3f",
        ds, m, format(nrow(pr), big.mark = ","), data.table::uniqueN(pr$pre), 100 * mean(pr$kind == "axon-dendrite split"), 100 * mean(pr$kind == "within-compartment"), vshare)
  }
}

# type-level split classification on medians over copies (primary measure)
TSPL <- list()
for (ds in DSETS) {
  W <- WW[dataset == ds]; cods <- co[dataset == ds]; W[, X := setNames(cods$cell_type, cods$id)[pre]]
  tm <- W[, .(n = data.table::uniqueN(pre), d = stats::median(d), c = stats::median(c), w = stats::median(w)), by = .(X, key)][n >= 2]
  tp <- tm[, { if (.N < 2) NULL else { cb <- utils::combn(.N, 2)
    .(Y = key[cb[1, ]], Z = key[cb[2, ]], delta = d[cb[1, ]] - d[cb[2, ]], dc = c[cb[1, ]] - c[cb[2, ]], dw = w[cb[1, ]] - w[cb[2, ]]) } }, by = X]
  tp <- tp[abs(delta) >= SPLIT_MIN]
  tp[, kind := fifelse(abs(dc) > abs(dw) & sign(dc) == sign(delta), "axon-dendrite split", "within-compartment")][, dataset := ds]
  # restrict to types whose whole-neuron profile is reproducible L-R
  rw <- TT[dataset == ds & measure == PRIMARY & arm == "whole" & type_key == "native" & kw_q < 0.05 & lr_q < 0.05]$cell_type
  tp[, X_reproducible_whole := X %in% rw]
  TSPL[[ds]] <- tp
  say("(4) %s type-level contrasts (medians over >= 2 copies) with |delta| >= log2(1.5): %s in %d types; axon-dendrite split %.1f%%. In the %d types with a reproducible whole-neuron profile: %s contrasts, split %.1f%%, within-compartment %.1f%%",
      ds, format(nrow(tp), big.mark = ","), data.table::uniqueN(tp$X), 100 * mean(tp$kind == "axon-dendrite split"), length(rw),
      format(sum(tp$X_reproducible_whole), big.mark = ","), 100 * mean(tp[X_reproducible_whole == TRUE]$kind == "axon-dendrite split"),
      100 * mean(tp[X_reproducible_whole == TRUE]$kind == "within-compartment"))
}
TSPL <- rbindlist(TSPL)

# ================================================================== (3) FAFB-BANC
CROSS <- NULL
if (all(c("fafb", "banc") %in% DSETS)) {
  say("\n==================== FAFB vs BANC ====================")
  lev <- function(ds, m, arm, tk) {
    cods <- co[dataset == ds]
    tm <- if (tk == "native") setNames(cods$cell_type, cods$id) else setNames(ifelse(nzchar(cods$fafb_type), cods$fafb_type, NA), cods$id)
    x <- conn_arm(ds, m, arm)[, ptype := tm[pre]][!is.na(ptype)]
    x[, .(my = mean(y), nc = data.table::uniqueN(pre)), by = .(ptype, level)]
  }
  for (m in MEAS) for (aa in c("within", "whole")) {
    pr <- merge(lev("fafb", m, aa, "native"), lev("banc", m, aa, "fafb_type"), by = c("ptype", "level"), suffixes = c("_f", "_b"))
    pr <- pr[, .(n_shared = .N, rho_fb = if (.N >= MIN_SHARED) suppressWarnings(stats::cor(my_f, my_b, method = "spearman")) else NA_real_,
                 p_fb = if (.N >= MIN_SHARED) suppressWarnings(stats::cor.test(my_f, my_b, method = "spearman", alternative = "greater", exact = FALSE)$p.value) else NA_real_), by = ptype]
    pr <- pr[is.finite(rho_fb)][, q_fb := bh(p_fb)][, `:=`(measure = m, arm = aa)]
    CROSS <- rbind(CROSS, pr)
    f <- TT[dataset == "fafb" & measure == m & arm == aa & type_key == "native"]
    b <- TT[dataset == "banc" & measure == m & arm == aa & type_key == "fafb_type"]
    j <- merge(f[, .(cell_type, f_fold = fold_true)], b[, .(cell_type, b_fold = fold_true)], by = "cell_type")
    rr <- suppressWarnings(stats::cor.test(j$f_fold, j$b_fold, method = "spearman", exact = FALSE))
    say("(3) %s %s: %d types with >= %d shared levels; median FAFB-BANC profile rho %.3f; > 0 in %.1f%%; BH q < 0.05 %d. De-noised fold rank agreement %.3f (P %s, %d types)",
        m, aa, nrow(pr), MIN_SHARED, stats::median(pr$rho_fb), 100 * mean(pr$rho_fb > 0), sum(pr$q_fb < 0.05), rr$estimate, fmtp(rr$p.value), nrow(j))
  }
}

# ================================================================== reproducibility funnel, exemplar, band split
FUN <- list()
for (ds in DSETS) for (m in MEAS) for (aa in c("within", "whole")) {
  tt <- TT[dataset == ds & measure == m & arm == aa & type_key == "native"]
  cr <- if (is.null(CROSS)) NULL else CROSS[measure == m & arm == aa]
  fb_ok <- if (is.null(cr)) character(0) else cr[q_fb < 0.05]$ptype
  fb_test <- if (is.null(cr)) character(0) else cr$ptype
  FUN[[paste(ds, m, aa)]] <- data.table(dataset = ds, measure = m, arm = aa, testable = nrow(tt), kw = sum(tt$kw_q < 0.05, na.rm = TRUE),
    lr_testable = sum(is.finite(tt$rho_lr)), kw_lr = sum(tt$kw_q < 0.05 & tt$lr_q < 0.05, na.rm = TRUE),
    fb_testable = sum(tt$cell_type %in% fb_test), kw_lr_fb = sum(tt$kw_q < 0.05 & tt$lr_q < 0.05 & tt$cell_type %in% fb_ok, na.rm = TRUE),
    lr_fb = sum(tt$lr_q < 0.05 & tt$cell_type %in% fb_ok, na.rm = TRUE),
    fold_true_median = stats::median(tt$fold_true, na.rm = TRUE),
    fold_true_median_reproducible = stats::median(tt[kw_q < 0.05 & lr_q < 0.05]$fold_true, na.rm = TRUE),
    lr_excess = mean(tt$rho_lr - tt$null_mean, na.rm = TRUE))
}
FUN <- rbindlist(FUN)
for (i in seq_len(nrow(FUN))) say("(funnel) %s", paste(names(FUN), unlist(lapply(FUN[i], function(v) if (is.integer(v) || (is.numeric(v) && isTRUE(v == round(v)))) format(v) else if (is.numeric(v)) signif(v, 3) else v)), sep = "=", collapse = " "))

# exemplar rule (stated): FAFB type, within-compartment arm, load_250: KW q < 0.05, L-R q < 0.05, FAFB-BANC q_fb < 0.05,
# >= 3 partner levels, left and right copies in both datasets; ranked by de-noised within-compartment fold.
ex <- NULL
if (!is.null(CROSS)) {
  f <- TT[dataset == "fafb" & measure == PRIMARY & arm == "within" & type_key == "native"]
  b <- TT[dataset == "banc" & measure == PRIMARY & arm == "within" & type_key == "fafb_type"]
  cr <- CROSS[measure == PRIMARY & arm == "within"]
  ex <- merge(f[, .(cell_type, super_class, f_n = n_copies, f_left = n_left, f_right = n_right, f_levels = n_levels, f_kw_q = kw_q, f_lr_q = lr_q,
                    f_rho_lr = rho_lr, f_fold = fold_true, f_top = top_level, f_bottom = bottom_level)],
              b[, .(cell_type, b_n = n_copies, b_left = n_left, b_right = n_right, b_kw_q = kw_q, b_lr_q = lr_q, b_rho_lr = rho_lr, b_fold = fold_true)],
              by = "cell_type", all.x = TRUE)
  ex <- merge(ex, cr[, .(cell_type = ptype, rho_fb, q_fb, n_shared)], by = "cell_type", all.x = TRUE)
  ex[, eligible := f_kw_q < 0.05 & f_lr_q < 0.05 & q_fb < 0.05 & f_levels >= 3 & f_left >= 1 & f_right >= 1 & b_left >= 1 & b_right >= 1]
  ex <- ex[order(-eligible, -f_fold)]
  e <- ex[eligible %in% TRUE]
  say("\n(exemplar) rule: FAFB within-compartment load_250 KW q < 0.05, L-R q < 0.05, FAFB-BANC profile q < 0.05, >= 3 levels, both sides in both datasets; rank by de-noised fold. Eligible %d: %s",
      nrow(e), paste(sprintf("%s (fold %.2f, L-R %.2f, FAFB-BANC %.2f over %d, BANC L-R %s)", e$cell_type, e$f_fold, e$f_rho_lr, e$rho_fb, e$n_shared,
                             ifelse(is.finite(e$b_rho_lr), sprintf("%.2f", e$b_rho_lr), "NA")), collapse = "; "))
}

# band split of the reproducible within-compartment preferences (primary measure; FAFB and BANC)
BS <- list()
for (ds in DSETS) {
  C <- DAT[[ds]]$C; N <- DAT[[ds]]$N; cods <- co[dataset == ds]; tmap <- setNames(cods$cell_type, cods$id)
  rt <- TT[dataset == ds & measure == PRIMARY & arm == "within" & type_key == "native" & kw_q < 0.05 & lr_q < 0.05]$cell_type
  x <- C[comp %in% c("axon", "dendrite")][, X := tmap[pre]][X %in% rt]
  x <- N[, .(pre, comp, mu = mean_l250)][x, on = .(pre, comp)]
  x[, level := paste(comp, key, sep = ":")]
  for (b in c("l250", "l250_b1", "l250_b2", "l250_b3")) set(x, j = paste0("r_", b), value = x[[b]] / x$mu)
  lv <- x[, .(n = data.table::uniqueN(pre), r = mean(r_l250), r1 = mean(r_l250_b1), r2 = mean(r_l250_b2), r3 = mean(r_l250_b3)), by = .(X, level)][n >= 2]
  bs <- lv[, { if (.N < 2) NULL else { cb <- utils::combn(.N, 2)
    hi <- ifelse(r[cb[1, ]] >= r[cb[2, ]], cb[1, ], cb[2, ]); lo <- ifelse(r[cb[1, ]] >= r[cb[2, ]], cb[2, ], cb[1, ])
    .(Y = level[hi], Z = level[lo], ratio = r[hi] / r[lo], dr = r[hi] - r[lo], d1 = r1[hi] - r1[lo], d2 = r2[hi] - r2[lo], d3 = r3[hi] - r3[lo]) } }, by = X]
  bs <- bs[ratio >= 1.5][, `:=`(s1 = d1 / dr, s2 = d2 / dr, s3 = d3 / dr, dataset = ds)]
  BS[[ds]] <- bs
  say("(5) %s band split, reproducible within-compartment types (%d), level contrasts >= 1.5-fold (%d): share of the load difference from <= 0.2 um median %.3f [IQR %.3f-%.3f], 0.2-1 um %.3f [%.3f-%.3f], > 1 um %.3f; share of the base load from <= 0.2 um (median over levels) %.3f",
      ds, length(rt), nrow(bs), stats::median(bs$s1), stats::quantile(bs$s1, 0.25), stats::quantile(bs$s1, 0.75), stats::median(bs$s2),
      stats::quantile(bs$s2, 0.25), stats::quantile(bs$s2, 0.75), stats::median(bs$s3), stats::median(lv$r1 / lv$r, na.rm = TRUE))
}
BS <- rbindlist(BS)

# parity
PAR <- rbindlist(lapply(DSETS, function(ds) { S <- DAT[[ds]]$S[status == "ok"]; N <- DAT[[ds]]$N[comp == "whole"]
  data.table(dataset = ds, neurons = nrow(S), sites_axdend = sum(S$n_sites_axdend), share_rows_identified = stats::weighted.mean(S$share_rows_ident, S$n_rows),
             median_neuron_mean_l250 = stats::median(N$mean_l250, na.rm = TRUE), median_share_l250_b1 = stats::median(N$mean_l250_b1 / N$mean_l250, na.rm = TRUE),
             share_sites_trunc1um = stats::weighted.mean(N$share_trunc1um, N$n_sites, na.rm = TRUE), median_trunc_nm = stats::median(N$median_trunc_nm, na.rm = TRUE)) }))

w <- function(x, nm, gz = FALSE) data.table::fwrite(x[, lapply(.SD, function(v) if (is.double(v)) signif(v, 4) else v)],
                                                    file.path(OUT, sprintf("connection_load_%s.csv%s", nm, if (gz) ".gz" else "")))
w(rbindlist(NT), "neuron_tests", gz = TRUE); w(TT, "type_targeting", gz = TRUE); if (!is.null(CROSS)) w(CROSS, "cross_dataset")
# neuron-level contrasts are summarised per neuron (the full table is ~1.6 M rows)
w(SPL[, .(n_contrasts = .N, n_split = sum(kind == "axon-dendrite split"), median_abs_delta = stats::median(abs(delta))), by = .(dataset, pre)],
  "split_by_neuron", gz = TRUE)
w(TSPL, "split_by_type", gz = TRUE); w(BS, "band_split", gz = TRUE); w(FUN, "sensitivity"); w(PAR, "parity")
if (!is.null(ex)) w(ex, "exemplar")
say("\nwritten to %s", OUT)
