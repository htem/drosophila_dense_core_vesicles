########################################################################
#### connection_load_measure.R -- continuous NP-DCV load of every T-bar site ####
#### and of every connection (neuron x compartment x partner type)   ####
#### (figure 3)                                                      ####
########################################################################
#
# BINDING DEFINITION:
#   SITE   a presynaptic T-bar site = al_tbar_sites() (complete-linkage 200 nm cluster of the neuron's presynapse rows),
#          scored at its MEDOID row point (the row minimizing summed distance to the site's other rows; 1- and 2-row sites
#          take their first row). Compartment = the synapse-table pre_label (axon / dendrite) held by >= half its rows.
#   LOAD   load_s = sum_j exp(-d_sj / 250 nm) over the neuron's OWN NP-DCVs j (final cut033 fafbcellcore3 / banccellcore3
#          call), the k = 256 nearest: synapse_dcv_load() (R/process/synapse_dcv_load.R, unchanged), column
#          load_250. Sensitivities: load_500, load_1000 and the count within 1 um (n1um). Also kept, for the restricted
#          active-zone / perisynaptic follow-up: n200 (count <= 0.2 um) and load_250 split by distance band,
#          l250_b1 (d <= 200 nm), l250_b2 (200 < d <= 1000 nm), l250_b3 (> 1000 nm) -- these three sum to load_250.
#   CONNECTION  presynaptic neuron x compartment (axon / dendrite; `whole` = axon + dendrite sites pooled) x partner CELL
#          type (connectivity types pooled; FAFB key pooled cell_type, BANC pooled fafb_cell_type else pooled cell_type;
#          data/derived/cns_partner_load/cns_partner_load_lookup_<ds>.csv.gz). A polyadic site counts once for each partner cell type it
#          contacts. Connection load = mean of load_s over its sites; kept with >= 5 sites.
#   PARTNER-PREFERENCE TEST (per neuron x compartment, and per neuron for `whole`)  statistic T = sum_p n_p (m_p - m)^2,
#          the site-weighted between-partner spread of connection means over the partners kept (>= 5 sites);
#          null = the neuron's own site loads permuted among its sites that contact a kept partner (within compartment;
#          within the whole neuron for `whole`), i.e. partner labels exchangeable among the neuron's own sites. 999
#          permutations, the same permutations for every measure. Also tau^2 = (T - mean T_null) / (N - sum n_p^2 / N), the
#          moment estimate of the between-partner variance of TRUE connection means, and the p10-p90 fold of the connection
#          means observed and under the null (median). NOTHING POSITIONAL IS PERMUTED OR MATCHED.
#
# STAGES (O2; run from a directory holding R/process/ and data/derived/ copies)
#   (inputs) Rscript R/process/presyn_pools_measure.R prep <ds>  -> $F3R_WORK/<ds>_det.parquet   (unchanged; NP positions)
#            Rscript R/process/cns_partner_load_measure.R  prep <ds>  -> $F3R_WORK/<ds>_syn.parquet   (unchanged; pre rows + post)
#   measure  Rscript R/process/connection_load_measure.R measure <ds> <task> <ntask> -> $F3R_WORK/<ds>_conn{,nc,status}_<task>.csv.gz
#   merge    Rscript R/process/connection_load_measure.R merge <ds> -> $F3R_WORK/connection_load_{connections,neuron_comp,status}_<ds>.csv.gz
#
# OUTPUTS
#   connections  pre, comp, key, n_sites, (whole) n_ax, n_de, mean of each measure (MEASURES, band components), npart
#   neuron_comp  pre, comp: sites (all / identified), mean and var of each measure over identified-partner sites, k partners
#                tested, and per measure: T, null mean / sd, permutation P, tau2, cv_true, fold_obs, fold_null; truncation
#   status       one row per cohort neuron
# COHORT: data/derived/presynapse/presyn_pools_cohort.csv rows with dcv_rich_type TRUE (as cns_partner_load); >= 20 presynapse rows.

args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else ""
WORK <- Sys.getenv("F3R_WORK", "f3r_work")
COHORT <- Sys.getenv("F3R_COHORT", "data/derived/presynapse/presyn_pools_cohort.csv")
LOOKUP_DIR <- Sys.getenv("F3R_CNS_LOOKUP", "data/derived/cns_partner_load")
HELPER <- Sys.getenv("F3R_HELPER", "R/process/synapse_dcv_load.R")
NPERM <- as.integer(Sys.getenv("F3R_NPERM", "999"))
# F3R_NULLDRAWS = K > 0 also writes, per neuron x compartment, the first K permutation values of T for load_250 (the null
# behind panel 3h's shuffled-label distribution; added 2026-11-09). It consumes no extra random numbers, so with the same
# seed, task split and inputs the permutations -- and every other output -- are identical to the run without it.
NULLDRAWS <- as.integer(Sys.getenv("F3R_NULLDRAWS", "0"))
# F3R_SITES = 1 (added 2026-11-09 for R/analysis/connection_load_class_pair.R) writes the SITE level instead of the connection
# level: <ds>_sites_<task> (pre, tbar_id, comp, l250, l250_b1, l250_b2, l250_b3, n200; axon/dendrite T-bar sites) and
# <ds>_incp_<task> (pre, tbar_id, post: each identified partner neuron of the site, i.e. post ids with a lookup key, as
# the connection tables use). No permutation test and no connections / neuron_comp in this mode.
SITES <- identical(Sys.getenv("F3R_SITES", "0"), "1")
MIN_SITES <- 5L; K_NN <- 256L
MEASURES <- c("l250", "l500", "l1000", "n1um", "n200")
EXTRA <- c("l250_b1", "l250_b2", "l250_b3")
suppressPackageStartupMessages({ library(data.table); library(arrow) })
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
cohort_ids <- function(ds) {
  co <- data.table::fread(COHORT, colClasses = c(id = "character"))
  sort(unique(co[dataset == ds & dcv_rich_type == TRUE]$id))
}

medoid_rows <- function(s) {
  # s: data.table with tbar_id, x, y, z, i (row index); returns the row index of each site's medoid
  s[, nr := .N, by = tbar_id]
  first <- s[nr <= 2, .(i = i[1]), by = tbar_id]
  m <- s[nr > 2, .(tbar_id, i, x, y, z)]
  if (nrow(m)) {
    cj <- m[m, on = "tbar_id", allow.cartesian = TRUE]
    cj[, d := sqrt((x - i.x)^2 + (y - i.y)^2 + (z - i.z)^2)]
    sm <- cj[, .(sd = sum(d)), by = .(tbar_id, i)]
    med <- sm[sm[, .I[which.min(sd)], by = tbar_id]$V1, .(tbar_id, i)]
    first <- rbind(first, med)
  }
  first
}

perm_test <- function(V, si, ki, nperm = NPERM) {
  # V: S x M matrix of site values (M measures) for the S sites entering the test; incidence (si site, ki partner)
  S <- nrow(V); K <- max(ki)
  A <- Matrix::sparseMatrix(i = ki, j = si, x = 1, dims = c(K, S))
  n <- Matrix::rowSums(A); N <- sum(n); den <- N - sum(n^2) / N
  idx <- vapply(seq_len(nperm), function(b) sample.int(S), integer(S))
  out <- vector("list", ncol(V))
  for (mm in seq_len(ncol(V))) {
    v <- V[, mm]
    stat <- function(M) {
      sums <- as.matrix(A %*% M); m <- sums / n
      g <- colSums(sums) / N
      list(T = colSums(n * sweep(m, 2, g)^2), m = m, g = g)
    }
    o <- stat(matrix(v, ncol = 1)); P <- stat(matrix(v[idx], S, nperm))
    fq <- function(m) { q <- stats::quantile(m, c(0.1, 0.9), names = FALSE); if (q[1] > 0) q[2] / q[1] else NA_real_ }
    tau2 <- max(0, (o$T - mean(P$T)) / den)
    out[[mm]] <- c(T = o$T, T_null_mean = mean(P$T), T_null_sd = stats::sd(P$T),
                   p_perm = (1 + sum(P$T >= o$T)) / (1 + nperm), tau2 = tau2,
                   cv_true = if (o$g > 0) sqrt(tau2) / o$g else NA_real_, fold_obs = fq(o$m[, 1]),
                   fold_null = stats::median(apply(P$m, 2, fq), na.rm = TRUE))
    if (mm == 1L && NULLDRAWS > 0L) attr(out, "nulldraws") <- P$T[seq_len(min(NULLDRAWS, nperm))]
  }
  names(out) <- colnames(V)
  out
}

if (stage == "measure") {
  suppressPackageStartupMessages({ library(nabor); library(igraph); library(Matrix) })
  source(HELPER)
  ds <- args[2]; task <- as.integer(args[3]); ntask <- as.integer(args[4])
  ids <- cohort_ids(ds); ids <- ids[(seq_along(ids) - 1L) %% ntask == task - 1L]
  lim <- as.integer(Sys.getenv("F3R_LIMIT", "0")); if (lim > 0) ids <- head(ids, lim)
  lk <- data.table::fread(file.path(LOOKUP_DIR, sprintf("cns_partner_load_lookup_%s.csv.gz", ds)), colClasses = c(id = "character"),
                          na.strings = c("", "NA"))
  data.table::setkey(lk, id)
  det <- arrow::open_dataset(file.path(WORK, sprintf("%s_det.parquet", ds))) |> dplyr::filter(root %in% ids) |>
    dplyr::select(root, x, y, z) |> dplyr::collect() |> data.table::as.data.table()
  det[, root := as.character(root)]
  syn <- arrow::open_dataset(file.path(WORK, sprintf("%s_syn.parquet", ds))) |> dplyr::filter(pre %in% ids) |>
    dplyr::collect() |> data.table::as.data.table()
  message(sprintf("measure %s task %d/%d: %d neurons, %s NP-DCVs, %s rows", ds, task, ntask, length(ids),
                  format(nrow(det), big.mark = ","), format(nrow(syn), big.mark = ",")))
  dsplit <- split(seq_len(nrow(det)), det$root); ssplit <- split(seq_len(nrow(syn)), syn$pre)
  CO <- vector("list", length(ids)); NC <- CO; ST <- CO; maxdiff <- 0; ND <- list(); SI <- list(); IP <- list()
  set.seed(20261109 + task)
  t0 <- Sys.time()
  for (ii in seq_along(ids)) {
    rid <- ids[ii]; si <- ssplit[[rid]]; di <- dsplit[[rid]]
    st <- data.table::data.table(pre = rid, n_det = length(di), n_rows = length(si), status = "ok")
    if (is.null(si) || length(si) < 20) { st$status <- "lt20 presynapse rows"; ST[[ii]] <- st; next }
    if (is.null(di) || !length(di)) { st$status <- "no dcv"; ST[[ii]] <- st; next }
    s <- al_tbar_sites(as.data.frame(syn[si]), cut_nm = 200)
    s <- data.table::as.data.table(s)[, i := .I]
    med <- medoid_rows(s)
    sites <- s[, .(fa = mean(pre_label %chin% "axon"), fd = mean(pre_label %chin% "dendrite"), npart = tbar_n_partners[1],
                   nrows = .N), by = tbar_id]
    sites <- sites[med, on = "tbar_id"]
    sites[, `:=`(x = s$x[i], y = s$y[i], z = s$z[i], pre = rid)]
    sites[, comp := data.table::fifelse(fa >= 0.5, "axon", data.table::fifelse(fd >= 0.5, "dendrite", "other"))]
    d <- as.data.frame(det[di])
    sc <- synapse_dcv_load(as.data.frame(sites[, .(pre, x, y, z)]), d, lambda_nm = c(250, 500, 1000), radius_nm = 200,
                               k = K_NN, count_nm = c(200, 1000))
    sites[, `:=`(l250 = sc$load_250, l500 = sc$load_500, l1000 = sc$load_1000, n1um = sc$n_within_1000,
                 n200 = sc$n_within_200, trunc_nm = sc$trunc_nm, trunc1um = sc$band_truncated)]
    # load_250 by distance band (same k nearest as the helper)
    D <- as.matrix(d[, c("x", "y", "z")]); kk <- min(K_NN, nrow(D))
    nn <- nabor::knn(D, as.matrix(sites[, .(x, y, z)]), k = kk); w <- exp(-nn$nn.dists / 250)
    sites[, `:=`(l250_b1 = rowSums(w * (nn$nn.dists <= 200)), l250_b2 = rowSums(w * (nn$nn.dists > 200 & nn$nn.dists <= 1000)),
                 l250_b3 = rowSums(w * (nn$nn.dists > 1000)))]
    maxdiff <- max(maxdiff, max(abs(sites$l250_b1 + sites$l250_b2 + sites$l250_b3 - sites$l250)))
    sites <- sites[comp != "other"]
    if (!nrow(sites)) { st$status <- "no axon/dendrite sites"; ST[[ii]] <- st; next }
    pkeys <- lk[J(s$post)]$key
    if (SITES) {
      # F3R_SITES_ALLPOST = 1: keep every partner id (typed or not), for class maps that cover untyped neurons (AL circuit)
      ip <- data.table::data.table(tbar_id = s$tbar_id, post = as.character(s$post))
      ip <- unique(if (identical(Sys.getenv("F3R_SITES_ALLPOST", "0"), "1")) ip else ip[!is.na(pkeys)])
      ip <- ip[tbar_id %chin% sites$tbar_id][, pre := rid]
      sv <- sites[, .(pre, tbar_id, comp, l250, l250_b1, l250_b2, l250_b3, n200)]
      if ("neuropil" %in% names(s)) {   # the site's majority neuropil label (prep with F3R_NEUROPIL=1)
        npl <- s[, .(neuropil = names(which.max(table(neuropil, useNA = "ifany")))), by = tbar_id]
        sv <- npl[sv, on = "tbar_id"]
      }
      SI[[ii]] <- sv; IP[[ii]] <- ip
      ST[[ii]] <- st; next
    }
    inc <- data.table::data.table(tbar_id = s$tbar_id, pkey = pkeys); data.table::setnames(inc, "pkey", "key")
    inc <- unique(inc[!is.na(key)])
    inc <- inc[tbar_id %chin% sites$tbar_id]
    inc <- sites[, .(tbar_id, comp)][inc, on = "tbar_id"]
    allc <- c("axon", "dendrite", "whole"); colsV <- c(MEASURES, EXTRA)
    co_l <- list(); nc_l <- list()
    for (cp in allc) {
      sc_ <- if (cp == "whole") sites else sites[comp == cp]
      ic <- if (cp == "whole") inc else inc[comp == cp]
      if (!nrow(sc_)) next
      ic[, n := .N, by = "key"]; kept <- ic[n >= MIN_SITES]
      idv <- sc_[tbar_id %chin% unique(ic$tbar_id)]
      ncr <- data.table::data.table(pre = rid, comp = cp, n_sites = nrow(sc_), n_sites_ident = nrow(idv),
                                    share_trunc1um = mean(sc_$trunc1um), median_trunc_nm = stats::median(sc_$trunc_nm),
                                    k_tested = data.table::uniqueN(kept$key))
      for (m in colsV) { ncr[[paste0("mean_", m)]] <- mean(idv[[m]]); ncr[[paste0("var_", m)]] <- if (nrow(idv) > 1) stats::var(idv[[m]]) else NA_real_ }
      if (nrow(kept)) {
        cv <- sites[, c("tbar_id", colsV, "npart", "comp"), with = FALSE][kept[, .(tbar_id, key)], on = "tbar_id"]
        cr <- cv[, c(list(n_sites = .N, npart = mean(npart), n_ax = sum(comp == "axon"), n_de = sum(comp == "dendrite")),
                     lapply(.SD, mean)), by = "key", .SDcols = colsV]
        cr[, `:=`(pre = rid, comp = cp)]
        co_l[[cp]] <- cr
        if (data.table::uniqueN(kept$key) >= 2) {
          ts <- unique(kept$tbar_id); kk2 <- sort(unique(kept$key))
          V <- as.matrix(sites[match(ts, tbar_id), MEASURES, with = FALSE])
          pt <- perm_test(V, match(kept$tbar_id, ts), match(kept$key, kk2))
          for (m in MEASURES) for (nm in names(pt[[m]])) ncr[[paste0(nm, "_", m)]] <- pt[[m]][[nm]]
          if (NULLDRAWS > 0L) ND[[length(ND) + 1L]] <- data.table::data.table(pre = rid, comp = cp, draw = seq_along(attr(pt, "nulldraws")),
                                                                              T_obs = pt[[MEASURES[1]]][["T"]], T_null_mean = pt[[MEASURES[1]]][["T_null_mean"]],
                                                                              T_perm = attr(pt, "nulldraws"))
        }
      }
      nc_l[[cp]] <- ncr
    }
    CO[[ii]] <- data.table::rbindlist(co_l, fill = TRUE); NC[[ii]] <- data.table::rbindlist(nc_l, fill = TRUE)
    st[, `:=`(n_sites_axdend = nrow(sites), n_sites_all = nrow(med), share_rows_ident = mean(!is.na(pkeys)))]
    ST[[ii]] <- st
    if (ii %% 100 == 0) message(sprintf("  %d / %d neurons, %.1f min", ii, length(ids), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  sig <- function(x) { for (j in names(x)) if (is.double(x[[j]])) data.table::set(x, j = j, value = signif(x[[j]], 5)); x }
  w <- function(x, nm) data.table::fwrite(sig(data.table::rbindlist(x, fill = TRUE)), file.path(WORK, sprintf("%s_%s_%03d.csv.gz", ds, nm, task)))
  if (SITES) { w(SI, "sites"); w(IP, "incp"); w(ST, "status") } else {
    w(CO, "conn"); w(NC, "nc"); w(ST, "status"); if (NULLDRAWS > 0L) w(ND, "nulld") }
  message(sprintf("measure %s task %d done in %.1f min; max |l250 band sum - load_250| = %.3g", ds, task,
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), maxdiff))
  quit(save = "no")
}

if (stage == "merge") {
  ds <- args[2]
  map <- c(conn = "connections", nc = "neuron_comp", status = "status", nulld = "nulldraws", sites = "sites", incp = "incp")
  for (k in names(map)) {
    f <- sort(Sys.glob(file.path(WORK, sprintf("%s_%s_[0-9][0-9][0-9].csv.gz", ds, k))))
    if (!length(f)) next   # nulld exists only for an F3R_NULLDRAWS run
    x <- data.table::rbindlist(lapply(f, data.table::fread, colClasses = c(pre = "character")), fill = TRUE)
    data.table::fwrite(x, file.path(WORK, sprintf("connection_load_%s_%s.csv.gz", map[[k]], ds)))
    message(sprintf("merge %s %s: %d files, %s rows", ds, map[[k]], length(f), format(nrow(x), big.mark = ",")))
  }
  quit(save = "no")
}
stop("stage must be one of measure, merge (inputs: presyn_pools_measure.R prep, cns_partner_load_measure.R prep)")
