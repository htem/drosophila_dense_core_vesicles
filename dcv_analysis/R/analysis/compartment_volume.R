########################################################################
#### Cell volume by compartment beside NP-DCVs by compartment       ####
#### (Figure 3c): how cell volume is partitioned between compartments ####
########################################################################
# 3c is BANC only, volume share -> NP-DCV share by compartment, with alluvial ribbons; FAFB goes to the sidecar.
#
# VOLUME PER NEURON AND COMPARTMENT
#   soma            soma_vol_nm3 of the soma export (cytoplasm mask with the nucleus PUNCHED OUT: nucleus excluded).
#                   BANC data/banc/banc_888_soma_dcv_density_scores_v2.parquet (banc_888_id); FAFB
#                   data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet (fafb_783_id).
#   neurite         cable_c x pi x r_c^2 per compartment c, cable from data/derived/compartment/compartment_measure_{ds}.csv.gz
#                   (the 3c split, R/process/compartment_shares_measure.R) and r_c = the compartment's MEDIAN skeleton
#                   node radius from data/derived/presynapse/presyn_pools_measures_{ds}.csv.gz (R/process/presyn_pools_measure.R; comps axon,
#                   dendrite, pnl = primary neurite + linker, arbour = all). Primary neurite and linker share the pnl radius;
#                   undetermined (unlabelled cable) takes the arbour radius; a compartment with cable but no radius takes the
#                   arbour radius. This approximation (the exact truncated-cone sum needs every split SWC, on O2 / GCS):
#                   pi r_med^2 L under-counts a compartment whose calibre varies (mean r^2 > r_med^2), most for the
#                   primary neurite, which tapers. The cable-length shares are written beside it as the radius-free check.
#   no L2-cache volume per compartment exists in the repo.
#   BANC neurite volume is EXACT -- the truncated-cone sum over every edge of the split skeleton
#                   (R/process/compartment_cone_volume.R on O2 -> data/derived/compartment/compartment_cone_volume_banc.csv.gz), same keep
#                   mask and labels as the cable; the r_med^2 estimate is kept beside it (volume_est_*). FAFB stays the estimate.
# COHORT   neurons in all three tables: the presyn_pools (two-pools) cohort with a soma volume -- not 3c's every-neuron-with-an-
#          NP-DCV cohort (radii exist only for the presyn_pools cohort). NP-DCV shares are computed on the SAME neurons (the
#          drawn right bar), and 3c's all-neuron shares are written beside them.
# OUTPUT   data/derived/compartment/compartment_volume.csv   dataset x category: volume, cable, NP-DCVs (matched cohort), shares,
#          enrichment = NP-DCV share / volume share, and 3c's all-neuron NP-DCV share
#   Rscript R/analysis/compartment_volume.R    (repo root; ~20 s)
suppressPackageStartupMessages(library(data.table))
CV_DIR <- "data/derived/compartment"
CV_OUT <- file.path(CV_DIR, "compartment_volume.csv")
# DCV_VOLUME_PUBLISHED_SPLIT=banc (the default, data/derived/npdcv_run/run_settings.sh): BANC volumes from compartment_volume_inputs_banc.csv.gz
# (O2 script npdcv/laptop_split_decisions.py --write-3g; a held input) instead of the rerun's tables; empty = one skeleton set for every
# panel. The choice is written to the table
# (radius_split: published / rerun) and R/startup/skeleton_source.R banc_volume_line() states it in the sidecar.
source("R/startup/skeleton_source.R")
CV_PUBLISHED_SPLIT <- volume_published_split()   # env, else the default of data/derived/npdcv_run/run_settings.sh
message("compartment_volume: published split skeletons for ", if (length(CV_PUBLISHED_SPLIT)) paste(CV_PUBLISHED_SPLIT, collapse = ", ") else "no dataset")
# the tables a dataset's volumes are made from (R/figures/compartment_panels.R refuses a compartment_volume.csv older than any of them)
cv_inputs <- function(ds) c(
  if (ds %in% CV_PUBLISHED_SPLIT) file.path(CV_DIR, sprintf("compartment_volume_inputs_%s.csv.gz", ds)) else
    c(sprintf("data/derived/presynapse/presyn_pools_measures_%s.csv.gz", ds), file.path(CV_DIR, sprintf("compartment_measure_%s.csv.gz", ds))),
  file.path(CV_DIR, "compartment_pooled.csv"))
CV_CATS <- c("soma", "primary_neurite", "linker", "dendrite", "axon", "undetermined")

.cv_one <- function(ds) {
  if (ds %in% CV_PUBLISHED_SPLIT) {
    cm <- fread(file.path(CV_DIR, sprintf("compartment_volume_inputs_%s.csv.gz", ds)), colClasses = c(id = "character"))
    r <- cm[, c("id", grep("^r_med_nm_", names(cm), value = TRUE)), with = FALSE]; setnames(r, sub("^r_med_nm_", "", names(r)))
    cm <- cm[, grep("^r_med_nm_", names(cm), invert = TRUE), with = FALSE]
  } else {
    pm <- fread(sprintf("data/derived/presynapse/presyn_pools_measures_%s.csv.gz", ds), colClasses = c(id = "character"))
    r <- dcast(pm, id ~ comp, value.var = "r_med_nm")
    cm <- fread(file.path(CV_DIR, sprintf("compartment_measure_%s.csv.gz", ds)), colClasses = c(id = "character"))
    # skeleton use rule, per-cable scope: volumes along the run's skeletons (the published-split branch above has no such flag)
    cm <- skeleton_use_drop(cm, "per_cable", dataset = ds, what = paste("compartment_volume", ds))
  }
  # ids cast to text inside arrow (uint64 through double loses digits)
  f <- if (ds == "banc") c("data/banc/banc_888_soma_dcv_density_scores_v2.parquet", "banc_888_id") else
    c("data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet", "fafb_783_id")
  tb <- arrow::read_parquet(f[1], col_select = c(f[2], "soma_vol_nm3"), as_data_frame = FALSE)
  sv <- data.table(id = as.character(tb[[f[2]]]$cast(arrow::utf8())), soma_vol_nm3 = as.numeric(tb$soma_vol_nm3))
  sv <- sv[is.finite(soma_vol_nm3) & soma_vol_nm3 > 0, .(soma_vol_nm3 = max(soma_vol_nm3)), by = id]
  m <- merge(merge(cm[status == "ok"], r, by = "id"), sv, by = "id")
  stopifnot(nrow(m) > 1000, all(nchar(m$id) == 18))
  rr <- function(a) fifelse(is.finite(a) & a > 0, a, m$arbour)
  um3 <- function(len_um, r_nm) len_um * pi * (r_nm / 1000)^2
  V <- m[, .(soma = soma_vol_nm3 / 1e9, primary_neurite = um3(cable_pn_um, rr(pnl)), linker = um3(cable_linker_um, rr(pnl)),
             dendrite = um3(cable_dendrite_um, rr(dendrite)), axon = um3(cable_axon_um, rr(axon)),
             undetermined = um3(cable_other_um, arbour))]
  V_est <- V; method <- "estimate (cable x pi x r_med^2)"
  # Exact neurite volume where the truncated-cone sum exists (BANC; R/process/compartment_cone_volume.R): the frustum
  # sum over every 0.5 um piece of the split skeleton, same keep mask and labels as the cable above (cable agrees to 1e-6)
  cf <- file.path(CV_DIR, sprintf("compartment_cone_volume_%s.csv.gz", ds))
  if (file.exists(cf)) {
    cv <- fread(cf, colClasses = c(id = "character"))[status == "ok"]
    j <- match(m$id, cv$id); stopifnot(!anyNA(j))
    stopifnot(isTRUE(all.equal(sum(cv$cable_axon_um[j]), sum(m$cable_axon_um), tolerance = 1e-6)))
    V <- data.table(soma = V$soma, primary_neurite = cv$vol_primary_neurite_um3[j], linker = cv$vol_linker_um3[j],
                    dendrite = cv$vol_dendrite_um3[j], axon = cv$vol_axon_um3[j], undetermined = cv$vol_undetermined_um3[j])
    stopifnot(!anyNA(as.matrix(V)))
    method <- "exact (truncated-cone sum over skeleton edges)"
  } else if (ds == "banc") {
    warning("compartment_volume: ", cf, " ABSENT -- BANC neurite volume FALLS BACK from the exact truncated-cone sum to the ",
            "cable x pi r_med^2 estimate (Figure 3c's text says truncated-cone)")
  }
  C <- m[, .(soma = 0, primary_neurite = cable_pn_um, linker = cable_linker_um, dendrite = cable_dendrite_um, axon = cable_axon_um,
             undetermined = cable_other_um)]
  N <- m[, .(soma = n_soma, primary_neurite = n_primary_neurite, linker = n_linker, dendrite = n_dendrite, axon = n_axon,
             undetermined = n_unsplit + n_unsplit_node)]
  stopifnot(all(rowSums(N) == m$n_np))
  # 3c's all-neuron pooled shares (arm main), for the comparison column
  pl <- fread(file.path(CV_DIR, "compartment_pooled.csv"))[arm == "main" & dataset == ds]
  pl[category %in% c("unsplit", "no_skeleton"), category := "undetermined"]
  pl <- pl[, .(share = sum(share)), by = category]
  out <- data.table(dataset = ds, category = CV_CATS, radius_split = if (ds %in% CV_PUBLISHED_SPLIT) "published" else "rerun",
                    volume_method = method, volume_um3 = colSums(V)[CV_CATS],
                    volume_est_um3 = colSums(V_est)[CV_CATS], cable_um = colSums(C)[CV_CATS],
                    n_np = colSums(N)[CV_CATS], n_neurons = nrow(m))
  out[, `:=`(volume_share = volume_um3 / sum(volume_um3), volume_est_share = volume_est_um3 / sum(volume_est_um3),
             cable_share = cable_um / sum(cable_um), np_share = n_np / sum(n_np))]
  out[, enrichment := np_share / volume_share]
  out[, np_share_all_neurons := pl$share[match(category, pl$category)]]
  out[, n_neurons_all := fread(file.path(CV_DIR, "compartment_pooled.csv"))[arm == "main" & dataset == ds, n_roots[1]]]
  # bootstrap over neurons: 95% CI of the volume share, NP-DCV share and enrichment (1,000 resamples, seed 20261119)
  set.seed(20261119); B <- 1000; Vm <- as.matrix(V); Nm <- as.matrix(N)
  bs <- replicate(B, { i <- sample.int(nrow(Vm), replace = TRUE); v <- colSums(Vm[i, , drop = FALSE]); n <- colSums(Nm[i, , drop = FALSE])
                       c(v / sum(v), n / sum(n), (n / sum(n)) / (v / sum(v))) })
  q <- function(k, p) apply(bs[(k - 1) * 6 + 1:6, ], 1, stats::quantile, p, na.rm = TRUE)
  out[, `:=`(volume_share_lo = q(1, 0.025), volume_share_hi = q(1, 0.975), np_share_lo = q(2, 0.025), np_share_hi = q(2, 0.975),
             enrichment_lo = q(3, 0.025), enrichment_hi = q(3, 0.975))]
  out[]
}

build_comp_volume <- function(write = TRUE) {
  out <- rbindlist(lapply(c("banc", "fafb"), .cv_one))
  if (write) { fwrite(out[, lapply(.SD, function(x) if (is.double(x)) signif(x, 6) else x)], CV_OUT); message("compartment_volume: wrote ", CV_OUT) }
  invisible(out)
}

if (sys.nframe() == 0) print(build_comp_volume()[, .(dataset, category, volume_share, cable_share, np_share, enrichment, np_share_all_neurons, n_neurons)])
