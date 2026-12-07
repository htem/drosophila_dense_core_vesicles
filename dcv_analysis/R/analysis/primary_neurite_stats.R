########################################################################
#### primary_neurite_stats.R -- figure 3 row 2: NP-DCVs on the PRIMARY   ####
#### NEURITE: transit load, packet geometry along the neurite,        ####
#### packets at cable features, within-packet appearance similarity   ####
########################################################################
#
# Static EM: every quantity is a position or an appearance, never a motion. "Packet" = a spatial clump (the primary
# packet rule of R/analysis/neurite_trunk_waves.R: Gaussian KDE SD 0.5 um, peak >= 3x the neurite mean, >= 5 NP-DCVs).
# Primary neurite = main path from the soma edge to the first branch point beyond the soma zone whose side subtree
# holds >= X_pn = 0.03 of total cable (python/presynapse/neurite_trunk.py; data/derived/neurite_trunk/pn_x_choice.csv). One code path,
# `ds` a parameter; NP-DCVs only (final-chain NP tables).
#
# 1 TRANSIT LOAD (per neuron, then per cell type, >= 3 neurons; geometric means)
#     pn_density     NP-DCVs per um of primary neurite
#     arbor_density  NP-DCVs outside the cell-body zone and primary neurite / cable outside both (cable_um_arbor - PN;
#                    R/startup/arbor_cable.R). arbor_density_whole and turnover_whole use the whole-skeleton cable instead.
#     turnover       pn_density / arbor_density (relative transit load per unit of arbour stock; a static count is
#                    flux x residence time, so this is RELATIVE across types, not a rate)
#     demand         own presynapse rows (n_pre) and n_pre per um of cable outside the cell-body zone; neurons with 0 rows dropped (FAFB gap)
#   Spearman across types: pn vs arbor density; turnover vs demand (count, density); partial on log10 of that cable.
#   Reproducibility: FAFB vs BANC type medians matched on fafb_cell_type; left vs right within each dataset.
# 2 PACKET GEOMETRY ALONG THE NEURITE (packets of trunk_pn_packets_<ds>.csv.gz)
#   Within neuron (>= 4 packets): Spearman of extent, NP-DCVs per packet and successive spacing with distance from the
#   soma edge; cohort sign tests. Batch dispersion predicts extent rising and NP-DCVs per packet constant with distance.
# 3 PACKETS AT CABLE FEATURES (per packet span [lo - 0.25, hi + 0.25] um)
#   branch   a side-branch node (any size) in the span;  mito  a piece flagged mito in the span;  presyn  own presynapse
#   row within 1 um of a piece in the span;  calibre  mean SWC radius in the span / mean within +- 5 um.
#   Null A (local shift): the same span moved by a uniform offset in +- 10 um (kept inside [0, L]), 50 draws per packet;
#   keeps the soma-to-arbour gradient of every feature. Null B (calibre-conditioned, for mito; co-supply of DCVs and
#   mitochondria makes co-residence the default): offsets restricted to positions whose span calibre falls in the same
#   within-neuron tercile as the packet's. O/E = observed share / null share, 95% CI from 200 bootstraps over neurons.
# 4 WITHIN-PACKET APPEARANCE (pn_appearance_<ds>.csv.gz, R/process/primary_neurite_appearance.R; size = log equivalent
#   diameter, darkness = -mean intensity, each z-scored within the neuron's primary-neurite NP-DCVs)
#   Adjacent packets (k, k+1): mean |dz| over within-packet pairs vs over cross pairs; log ratio > 0 = packets internally
#   alike; label permutation between the two packets (99 draws) gives p; packets > 60 NP-DCVs contribute 60 random members. Imaging controls: (a) the same contrast within
#   EM-section-distance bins (|d section| 0, 1-2, >= 3: darkness is section-dependent), (b) within-packet pairs vs pairs of
#   unpacketed NP-DCVs of the same neuron <= 1.2 um apart.
# 5 CONTINUUM REPRODUCIBILITY (R/analysis/primary_neurite_groups.R outputs): BANC type profiles (fafb_cell_type, >= 3
#   neurons) standardised with BANC's own type-profile centre / scale (within-dataset, rule 27) and projected on the FAFB
#   principal components;
# 6 MITOCHONDRIA QC (FAFB mitochondrion table is error-prone): (a) shift control, R/analysis/primary_neurite_mito_qc.R on O2: share of
#   primary-neurite pieces flagged with boxes as they are vs shifted 1-4 um; (b) own mitochondria per 100 um of cable
#   (prep candidates; FAFB all rows of mito_table_all, BANC high-confidence hosts), per type FAFB vs BANC on fafb_cell_type;
#   (c) blind EM spot check (O2 script f3r_mito_spotcheck.py; 40 table boxes on primary-neurite cable + 20 decoys, scored
#   by eye before unblinding; mito_spotcheck_fafb_key.csv, column call Y / N / U). Pass: >= 70% of the 40 called Y. Spearman of PC1 and
#   PC2 FAFB vs BANC and left vs right (types with >= 2 neurons a side). Per-type rule labels (placement, gradient; modal
#   value if >= 60% of neurons, else mixed) FAFB vs BANC: share agreeing and Cohen's kappa; the named types listed.
#
#   Rscript R/analysis/primary_neurite_stats.R
# Inputs: data/derived/compartment/compartment_measure_<ds>.csv.gz (cable outside the cell-body zone); (data/derived/neurite_trunk/): trunk_neurons_pn_<ds>.csv, trunk_waves_pn_<ds>.csv, trunk_pn_packets_<ds>.csv.gz,
#   trunk_waves_packets_pn_<ds>.csv.gz; data/cache/primary_neurite/<ds>/trunk_cable_<ds>.parquet and pn_appearance_<ds>.csv.gz
#   (O2 copies; regenerate from $DCV_SSL_DATA1/f3r_trunk/<ds>_pn); data/banc/banc_888_annotations_cache.feather.
# Writes data/derived/neurite_trunk/pn_*.csv and pn_packet_stats.txt.

suppressPackageStartupMessages({ library(data.table); library(arrow) })
source("R/startup/arbor_cable.R")
source("R/startup/skeleton_source.R")
set.seed(20261110)
DER <- "data/derived/neurite_trunk"; CACHE <- "data/cache/primary_neurite"
DSS <- c("fafb", "banc"); MIN_TYPE <- 3L; MIN_TYPE_TRANSIT <- 1L   # transit: no type floor
SHIFT_UM <- 10; N_SHIFT <- 50L; N_BOOT <- 200L; N_PERM <- 99L; CAP_N <- 60L
SEC_NM <- c(fafb = 40, banc = 45)
NAMED <- c("m_NSC_DILP", "m_NSC_DH44", "l_NSC_CRZ", "l_NSC_DH31", "DNc01", "DNc02", "s-LNv_b", "l-LNv", "DN1a", "EPG",
           "lLN1_bc", "lLN2X12", "Dm3q")
gm <- function(v) { v <- v[is.finite(v) & v > 0]; if (length(v)) exp(mean(log(v))) else NA_real_ }
rho <- function(a, b) suppressWarnings(stats::cor(a, b, method = "spearman", use = "complete.obs"))
sgn <- function(k, n) if (n > 0) stats::binom.test(k, n, 0.5)$p.value else NA_real_
# PACKET CALLER SWITCH: F3R_PACKETS=v2 reads the Poisson-scan caller's packets
# (python/presynapse/primary_neurite_packets2.py, Poisson scan W 10 um, alpha 1e-4, >= 5 NP-DCVs) for sections 2-4 and writes every
# output with the suffix _pk2; the default reads the window caller.
PKV <- Sys.getenv("F3R_PACKETS", ""); SFX <- if (PKV == "v2") "_pk2" else ""
outp <- function(f) file.path(DER, sub("(\\.csv\\.gz|\\.csv|\\.txt)$", paste0(SFX, "\\1"), f))
pk_file <- function(ds, old) if (PKV == "v2") sprintf("trunk_pn_packets_v2_%s.csv.gz", ds) else sprintf(old, ds)
ST <- list(); put <- function(section, item, value, note = "") ST[[length(ST) + 1L]] <<- data.table(section, item, value = as.character(value), note)
fmt <- function(x, d = 3) formatC(x, digits = d, format = "g")

AB <- as.data.table(arrow::read_feather("data/banc/banc_888_annotations_cache.feather", col_select = c("root_id", "fafb_cell_type")))
AB[, id := as.character(root_id)]; AB <- unique(AB[, .(id, fafb_cell_type)], by = "id")
type_key <- function(N, ds) {
  if (ds == "banc") { N <- merge(N, AB, by = "id", all.x = TRUE)
    N[, type := fifelse(!is.na(fafb_cell_type) & fafb_cell_type != "", fafb_cell_type, cell_type)] } else N[, type := cell_type]
  N[!is.na(type) & type != ""]
}

# ============================================================================================ 1. transit load
NEU <- rbindlist(lapply(DSS, function(ds) {
  N <- fread(file.path(DER, sprintf("trunk_neurons_pn_%s.csv", ds)), colClasses = c(id = "character"))[cohort == TRUE]
  # arbour density over cable outside the cell-body zone (R/startup/arbor_cable.R); n_np_arbour and the trunk already are outside it.
  # The whole-skeleton versions stay beside them (arbor_density_whole, turnover_whole).
  N <- arbor_join(N, ds, "primary-neurite cohort neurons")
  N[, `:=`(dataset = ds, pn_density = density_per_um,
           arbor_density = (n_np_arbour - n_np_trunk) / (cable_um_arbor - trunk_len_um),
           arbor_density_whole = (n_np_arbour - n_np_trunk) / (total_cable_um - trunk_len_um),
           pre_density = n_pre / cable_um_arbor)]
  N[!(cable_um_arbor - trunk_len_um > 0), arbor_density := NA_real_]
  N[, `:=`(turnover = pn_density / arbor_density, turnover_whole = pn_density / arbor_density_whole)]
  N <- type_key(N, ds)
  N[, .(dataset, id, type, super_class, side, trunk_len_um, cable_um_arbor, total_cable_um, n_np_trunk, n_np_arbour, n_pre, pn_density,
        arbor_density, turnover, pre_density, arbor_density_whole, turnover_whole)]
}), fill = TRUE)
# SKELETON USE RULE (R/startup/skeleton_source.R): turnover and arbour density are whole-cable measures, so BANC neurons whose
# skeleton is for cell-body / whole-cell measures only, or whose cable is more than 5x the L2 cable (comb fill), leave here.
NEU <- skeleton_use_drop(NEU, "whole_cable", type_col = "type", what = "primary-neurite transit")
put("transit", "banc_skeleton_use_excluded", attr(NEU, "skeleton_excluded")$n_neurons, skeleton_use_line(NEU))
fwrite(NEU, outp("pn_transit_per_neuron.csv"))
TT <- NEU[is.finite(turnover) & turnover > 0, .(n = .N, n_left = sum(side == "left", na.rm = TRUE), n_right = sum(side == "right", na.rm = TRUE),
  pn_density = gm(pn_density), arbor_density = gm(arbor_density), turnover = gm(turnover),
  n_pre = as.numeric(stats::median(n_pre[n_pre > 0])), pre_density = gm(pre_density[n_pre > 0]), cable_um_arbor = as.numeric(stats::median(cable_um_arbor)),
  total_cable_um = as.numeric(stats::median(total_cable_um)), turnover_whole = gm(turnover_whole),
  turnover_left = gm(turnover[side == "left"]), turnover_right = gm(turnover[side == "right"])), by = .(dataset, type, super_class)]
TT <- TT[n >= MIN_TYPE_TRANSIT]
wrho <- function(a, b, w) { ok <- is.finite(a) & is.finite(b) & is.finite(w); a <- rank(a[ok]); b <- rank(b[ok]); w <- w[ok]
  stats::cov.wt(cbind(a, b), wt = w / sum(w), cor = TRUE)$cor[1, 2] }
pcor <- function(x, y, z) { ok <- is.finite(x) & is.finite(y) & is.finite(z); x <- rank(x[ok]); y <- rank(y[ok]); z <- rank(z[ok])
  stats::cor(stats::resid(stats::lm(x ~ z)), stats::resid(stats::lm(y ~ z))) }
for (ds in DSS) {
  N <- NEU[dataset == ds & is.finite(turnover) & turnover > 0]; T <- TT[dataset == ds]
  put("transit", sprintf("%s_n_neurons", ds), nrow(N), "cohort neurons with arbour NP-DCVs")
  put("transit", sprintf("%s_n_types", ds), nrow(T), sprintf("all types (no floor); %d with >= 3 neurons (the old floor), %d singletons", sum(T$n >= 3), sum(T$n == 1)))
  put("transit", sprintf("%s_median_pn_density", ds), fmt(stats::median(N$pn_density)), "NP-DCVs per um, neurons")
  put("transit", sprintf("%s_median_arbor_density", ds), fmt(stats::median(N$arbor_density)), "NP-DCVs per um, neurons")
  put("transit", sprintf("%s_median_turnover", ds), fmt(stats::median(N$turnover)), "neurons")
  put("transit", sprintf("%s_median_turnover_whole", ds), fmt(stats::median(N$turnover_whole, na.rm = TRUE)), "neurons; arbour density over whole-skeleton cable, for reference")
  put("transit", sprintf("%s_n_no_arbor_cable", ds), sum(NEU$dataset == ds & !is.finite(NEU$arbor_density)), "cohort neurons with no cable outside the cell-body zone beyond the trunk, or no compartment row: no turnover")
  put("transit", sprintf("%s_share_turnover_gt1", ds), fmt(mean(N$turnover > 1)), "neurons with denser primary neurite than arbour")
  put("transit", sprintf("%s_rho_types_pn_arbor", ds), fmt(rho(log(T$pn_density), log(T$arbor_density))), "Spearman across types")
  put("transit", sprintf("%s_rho_types_turnover_npre", ds), fmt(rho(T$turnover, T$n_pre)), "Spearman across types")
  put("transit", sprintf("%s_rho_types_turnover_predensity", ds), fmt(rho(T$turnover, T$pre_density)), "Spearman across types")
  put("transit", sprintf("%s_rho_types_pn_predensity", ds), fmt(rho(T$pn_density, T$pre_density)), "Spearman across types")
  put("transit", sprintf("%s_rho_types_turnover_cable", ds), fmt(rho(T$turnover, T$cable_um_arbor)), "Spearman across types; cable outside the cell-body zone")
  put("transit", sprintf("%s_pcor_types_turnover_npre_given_cable", ds), fmt(pcor(T$turnover, T$n_pre, log(T$cable_um_arbor))), "rank partial on log cable outside the cell-body zone")
  lr <- T[is.finite(turnover_left) & is.finite(turnover_right) & n_left >= 1 & n_right >= 1]
  put("transit", sprintf("%s_rho_lr_turnover", ds), fmt(rho(lr$turnover_left, lr$turnover_right)), sprintf("types with >= 1 neuron a side: %d", nrow(lr)))
  put("transit", sprintf("%s_rho_lr_turnover_weighted", ds), fmt(wrho(lr$turnover_left, lr$turnover_right, pmin(lr$n_left, lr$n_right))), "weighted by min(n left, n right)")
  lr2 <- lr[n_left >= 2 & n_right >= 2]
  put("transit", sprintf("%s_rho_lr_turnover_ge2", ds), fmt(rho(lr2$turnover_left, lr2$turnover_right)), sprintf("sensitivity, the old floor (>= 2 a side): %d types", nrow(lr2)))
}
FB <- merge(TT[dataset == "fafb"], TT[dataset == "banc"], by = "type", suffixes = c("_f", "_b"))
put("transit", "fafb_banc_n_types", nrow(FB), "types in both (BANC on fafb_cell_type)")
put("transit", "fafb_banc_rho_turnover", fmt(rho(FB$turnover_f, FB$turnover_b)), "Spearman of type turnover")
put("transit", "fafb_banc_rho_pn_density", fmt(rho(FB$pn_density_f, FB$pn_density_b)), "Spearman of type primary-neurite density")
put("transit", "fafb_banc_rho_turnover_weighted", fmt(wrho(FB$turnover_f, FB$turnover_b, pmin(FB$n_f, FB$n_b))), "weighted by min(n)")
FB3 <- FB[n_f >= 3 & n_b >= 3]
put("transit", "fafb_banc_rho_turnover_ge3", fmt(rho(FB3$turnover_f, FB3$turnover_b)), sprintf("sensitivity, >= 3 in both (old floor): %d types", nrow(FB3)))
fwrite(TT, outp("pn_transit_by_type.csv"))
if (Sys.getenv("F3R_ROW2_ONLY") == "transit") {   # rerun section 1 only: replace the transit rows of the existing stats table
  S0 <- fread(outp("pn_packet_stats.csv")); S <- rbind(S0[section != "transit"], rbindlist(ST)[section == "transit"])
  fwrite(S, outp("pn_packet_stats.csv")); message("transit only: ", nrow(rbindlist(ST)), " rows replaced"); quit(save = "no")
}

# ============================================================================================ 2-4 per dataset
GEO <- list(); FEAT <- list(); FEATN <- list(); APP <- list(); APPB <- list(); APPL <- list(); BINS <- list()
for (ds in DSS) {
  # skeleton use rule, per-cable scope: packets are positions along the skeleton (BANC cell-body-only skeletons leave)
  W <- skeleton_use_drop(fread(file.path(DER, sprintf("trunk_waves_pn_%s.csv", ds)), colClasses = c(id = "character")), "per_cable",
                         dataset = ds, what = paste("primary-neurite packets", ds))
  put("packets", sprintf("%s_skeleton_use_excluded", ds), attr(W, "skeleton_excluded")$n_neurons, skeleton_use_line(W))
  PK <- fread(file.path(DER, pk_file(ds, "trunk_pn_packets_%s.csv.gz")), colClasses = c(id = "character"))[id %in% W$id]
  if ("member_keys" %in% names(PK)) PK[, member_keys := NULL]
  PK <- merge(PK, W[, .(id, L)], by = "id")
  # ---- 2. geometry vs distance
  G <- PK[, if (.N >= 4) { o <- order(centre_um); c0 <- centre_um[o]; sp <- diff(c0); mid <- (c0[-1] + c0[-.N]) / 2
    list(n_packets = .N, rho_extent = rho(extent_um, centre_um), rho_ndcv = rho(n_dcv, centre_um), rho_spacing = rho(sp, mid)) }, by = id]
  G[, dataset := ds]; GEO[[ds]] <- G
  for (v in c("rho_extent", "rho_ndcv", "rho_spacing")) {
    x <- G[[v]][is.finite(G[[v]])]
    put("geometry", sprintf("%s_%s_median", ds, v), fmt(stats::median(x)), sprintf("within-neuron Spearman vs distance, %d neurons with >= 4 packets", length(x)))
    put("geometry", sprintf("%s_%s_share_pos", ds, v), fmt(mean(x > 0)), sprintf("sign test p %s", fmt(sgn(sum(x > 0), sum(x != 0)))))
  }
  PK[, dbin := cut(centre_um, c(0, 5, 10, 20, 40, 80, 160, Inf), include.lowest = TRUE)]
  b <- PK[, .(n = .N, extent_um = stats::median(extent_um), n_dcv = as.numeric(stats::median(n_dcv))), by = dbin][order(dbin)]
  sp <- PK[order(id, centre_um), .(mid = (centre_um[-1] + centre_um[-.N]) / 2, sp = diff(centre_um)), by = id]
  sp[, dbin := cut(mid, c(0, 5, 10, 20, 40, 80, 160, Inf), include.lowest = TRUE)]
  b <- merge(b, sp[, .(n_spacings = .N, spacing_um = stats::median(sp)), by = dbin], by = "dbin", all.x = TRUE)
  b[, dataset := ds]; BINS[[ds]] <- b
  put("geometry", sprintf("%s_share_packets_first10um", ds), fmt(mean(PK$centre_um <= 10)), sprintf("of %d packets", nrow(PK)))
  put("geometry", sprintf("%s_share_pn_first10um", ds), fmt(stats::median(pmin(10 / W$L, 1))), "median share of primary-neurite length in the first 10 um")

  # ---- 3. cable features
  cab <- as.data.table(arrow::read_parquet(file.path(CACHE, ds, sprintf("trunk_cable_%s.parquet", ds)),
                                           col_select = c("id", "s_um", "radius_swc", "side_branch_here", "n_own_presyn_1um", "mito", "in_cohort")))
  cab[, id := as.character(id)]; cab <- cab[in_cohort == TRUE & id %in% PK$id]; setorder(cab, id, s_um)
  CL <- split(cab, cab$id); PL <- split(PK, PK$id)
  feat_span <- function(cb, lo, hi) {               # vectorised over spans; cumulative sums over the sorted pieces
    s <- cb$s_um; cs <- function(v) c(0, cumsum(as.numeric(v)))
    cbr <- cs(cb$side_branch_here %in% TRUE); cmi <- cs(cb$mito %in% TRUE); cpr <- cs(cb$n_own_presyn_1um > 0)
    crad <- cs(cb$radius_swc); a <- findInterval(lo - 0.25, s, left.open = TRUE); z <- findInterval(hi + 0.25, s)
    np <- pmax(z - a, 0)
    a5 <- findInterval((lo + hi) / 2 - 5, s, left.open = TRUE); z5 <- findInterval((lo + hi) / 2 + 5, s)
    rad <- ifelse(np > 0, (crad[z + 1] - crad[a + 1]) / np, NA_real_)
    reg <- ifelse(z5 > a5, (crad[z5 + 1] - crad[a5 + 1]) / (z5 - a5), NA_real_)
    list(branch = (cbr[z + 1] - cbr[a + 1]) > 0, mito = (cmi[z + 1] - cmi[a + 1]) > 0,
         presyn = (cpr[z + 1] - cpr[a + 1]) > 0, calibre = rad / reg, rad = rad)
  }
  has_mito <- !all(is.na(cab$mito))
  FR <- rbindlist(parallel::mclapply(names(PL), function(i) {
    cb <- CL[[i]]; p <- PL[[i]]; if (is.null(cb) || nrow(cb) < 10) return(NULL)
    L <- p$L[1]; set.seed(as.integer(substr(i, nchar(i) - 8L, nchar(i))))
    ob <- feat_span(cb, p$lo_um, p$hi_um)
    terc <- stats::quantile(cb$radius_swc, c(1, 2) / 3, na.rm = TRUE)
    tcl <- function(r) findInterval(r, terc) + 1L
    K <- nrow(p); off <- matrix(stats::runif(K * N_SHIFT, -SHIFT_UM, SHIFT_UM), K)
    lo <- p$lo_um + off; hi <- p$hi_um + off
    over <- hi > L; lo[over] <- lo[over] - 2 * (hi[over] - L); hi[over] <- hi[over] - 2 * (hi[over] - L)   # reflect at the ends
    und <- lo < 0; hi[und] <- hi[und] - 2 * lo[und]; lo[und] <- -lo[und]
    nu <- feat_span(cb, as.numeric(lo), as.numeric(hi))
    same <- matrix(tcl(nu$rad), K) == tcl(ob$rad)
    m <- function(v) matrix(as.numeric(v), K)
    data.table(id = i, packet = p$packet, centre_um = p$centre_um,
      branch = ob$branch, mito = if (has_mito) ob$mito else NA, presyn = ob$presyn, calibre = ob$calibre,
      branch_null = rowMeans(m(nu$branch)), mito_null = if (has_mito) rowMeans(m(nu$mito)) else NA_real_,
      mito_null_cal = if (has_mito) rowSums(m(nu$mito) * same) / pmax(rowSums(same), 1) else NA_real_,
      n_cal_matched = rowSums(same), presyn_null = rowMeans(m(nu$presyn)),
      presyn_null_cal = rowSums(m(nu$presyn) * same) / pmax(rowSums(same), 1),   # caliber-matched presynapse null
      calibre_null = rowMeans(m(nu$calibre), na.rm = TRUE))
  }, mc.cores = 8))
  FR[, dataset := ds]; FEATN[[ds]] <- FR
  boot_oe <- function(o, e, g) {
    ug <- unique(g); idx <- split(seq_along(g), g)
    est <- sum(o, na.rm = TRUE) / sum(e, na.rm = TRUE)
    bs <- vapply(seq_len(N_BOOT), function(b) { k <- unlist(idx[sample(ug, length(ug), replace = TRUE)], use.names = FALSE)
      sum(o[k], na.rm = TRUE) / sum(e[k], na.rm = TRUE) }, 0)
    c(oe = est, lo = stats::quantile(bs, 0.025, names = FALSE), hi = stats::quantile(bs, 0.975, names = FALSE))
  }
  rows <- list(
    branch = c(boot_oe(FR$branch, FR$branch_null, FR$id), obs = mean(FR$branch), exp = mean(FR$branch_null)),
    presyn = c(boot_oe(FR$presyn, FR$presyn_null, FR$id), obs = mean(FR$presyn), exp = mean(FR$presyn_null)),
    calibre = c(oe = NA_real_, lo = NA_real_, hi = NA_real_, obs = stats::median(FR$calibre, na.rm = TRUE),
                exp = stats::median(FR$calibre_null, na.rm = TRUE)))
  if (has_mito) {
    rows$mito <- c(boot_oe(FR$mito, FR$mito_null, FR$id), obs = mean(FR$mito), exp = mean(FR$mito_null))
    ok <- which(FR$n_cal_matched >= 5 & is.finite(FR$mito_null_cal))
    rows$mito_calibre_matched <- c(boot_oe(FR$mito[ok], FR$mito_null_cal[ok], FR$id[ok]), obs = mean(FR$mito[ok]), exp = mean(FR$mito_null_cal[ok]))
  }
  okp <- which(FR$n_cal_matched >= 5 & is.finite(FR$presyn_null_cal))
  rows$presyn_calibre_matched <- c(boot_oe(FR$presyn[okp], FR$presyn_null_cal[okp], FR$id[okp]), obs = mean(FR$presyn[okp]), exp = mean(FR$presyn_null_cal[okp]))
  # calibre: median within-packet log ratio observed - null, bootstrap over neurons
  dl <- FR[is.finite(calibre) & is.finite(calibre_null), .(d = stats::median(log(calibre) - log(calibre_null))), by = id]
  bs <- vapply(seq_len(N_BOOT), function(b) stats::median(sample(dl$d, replace = TRUE)), 0)
  rows$calibre[c("oe", "lo", "hi")] <- exp(c(stats::median(dl$d), stats::quantile(bs, c(0.025, 0.975), names = FALSE)))
  F <- rbindlist(lapply(names(rows), function(k) as.data.table(as.list(rows[[k]]))[, feature := k]))
  F[, `:=`(dataset = ds, n_packets = nrow(FR), n_neurons = uniqueN(FR$id))]
  FEAT[[ds]] <- F
  rm(cab, CL); gc()

  # ---- 4. appearance
  A <- fread(file.path(CACHE, ds, sprintf("pn_appearance_%s.csv.gz", ds)), colClasses = c(id = "character", group_id = "character"))
  A <- A[is.finite(size) & is.finite(dark) & id %in% PK$id]
  A[, `:=`(zs = (size - mean(size)) / stats::sd(size), zd = (dark - mean(dark)) / stats::sd(dark), sec = round(z / SEC_NM[[ds]])), by = id]
  PKp <- fread(file.path(DER, pk_file(ds, "trunk_waves_packets_pn_%s.csv.gz")), colClasses = c(id = "character"))
  AL <- split(A, A$id); QL <- split(PKp, PKp$id)
  absd <- function(v, i, j) abs(v[i] - v[j])
  cap <- function(v) if (length(v) > CAP_N) sort(sample(v, CAP_N)) else v   # big packets: random CAP_N members
  secbin <- function(d) cut(d, c(-Inf, 0, 2, Inf), labels = c("0", "1-2", ">=3"))
  RR <- parallel::mclapply(intersect(names(AL), names(QL)), function(i) {
    a <- AL[[i]]; q <- QL[[i]][order(centre_um)]; if (nrow(q) < 2) return(NULL)
    set.seed(as.integer(substr(i, nchar(i) - 8L, nchar(i))))
    a[, pk := 0L]
    for (k in seq_len(nrow(q))) a[s_um >= q$lo_um[k] - 0.025 & s_um <= q$hi_um[k] + 0.025 & pk == 0L, pk := k]
    out <- list(); bins <- list()
    for (k in seq_len(nrow(q) - 1L)) {
      A1 <- which(a$pk == k); A2 <- which(a$pk == k + 1L); if (length(A1) < 3 || length(A2) < 3) next
      A1 <- cap(A1); A2 <- cap(A2)
      u <- c(A1, A2); lab <- rep(1:2, c(length(A1), length(A2)))
      pr <- utils::combn(length(u), 2); ii <- u[pr[1, ]]; jj <- u[pr[2, ]]
      stat <- function(lb) { w <- lb[pr[1, ]] == lb[pr[2, ]]
        dz <- (absd(a$zs, ii, jj) + absd(a$zd, ii, jj)) / 2
        c(within = mean(dz[w]), between = mean(dz[!w]), ws = mean(absd(a$zs, ii, jj)[w]), bs = mean(absd(a$zs, ii, jj)[!w]),
          wd = mean(absd(a$zd, ii, jj)[w]), bd = mean(absd(a$zd, ii, jj)[!w])) }
      o <- stat(lab); nl <- vapply(seq_len(N_PERM), function(b) { s_ <- stat(sample(lab)); log(s_[["between"]] / s_[["within"]]) }, 0)
      lr_ <- log(o[["between"]] / o[["within"]])
      out[[length(out) + 1L]] <- data.table(id = i, pair = k, n1 = length(A1), n2 = length(A2), gap_um = q$centre_um[k + 1] - q$centre_um[k],
        log_ratio = lr_, log_ratio_size = log(o[["bs"]] / o[["ws"]]), log_ratio_dark = log(o[["bd"]] / o[["wd"]]),
        p_perm = (1 + sum(nl >= lr_)) / (1 + N_PERM))
      dz <- (absd(a$zs, ii, jj) + absd(a$zd, ii, jj)) / 2; w <- lab[pr[1, ]] == lab[pr[2, ]]
      bins[[length(bins) + 1L]] <- data.table(id = i, pair = k, sb = secbin(abs(a$sec[ii] - a$sec[jj])), w = w, dz = dz)
    }
    # unpacketed local pairs (<= 1.2 um) vs within-packet pairs, whole neuron
    loc <- NULL
    u0 <- which(a$pk == 0L)
    if (length(u0) >= 2) { s0 <- a$s_um[u0]; o0 <- order(s0); u0 <- u0[o0]; s0 <- s0[o0]
      jx <- findInterval(s0 + 1.2, s0); pi_ <- unlist(lapply(seq_along(u0), function(t) if (jx[t] > t) rep(t, jx[t] - t)))
      pj_ <- unlist(lapply(seq_along(u0), function(t) if (jx[t] > t) (t + 1):jx[t]))
      if (length(pi_)) loc <- mean((absd(a$zs, u0[pi_], u0[pj_]) + absd(a$zd, u0[pi_], u0[pj_])) / 2) }
    wi <- unlist(lapply(seq_len(nrow(q)), function(k) { m <- cap(which(a$pk == k)); if (length(m) < 2) return(NULL)
      pr <- utils::combn(length(m), 2); (absd(a$zs, m[pr[1, ]], m[pr[2, ]]) + absd(a$zd, m[pr[1, ]], m[pr[2, ]])) / 2 }))
    list(pairs = rbindlist(out), bins = rbindlist(bins),
         loc = data.table(id = i, within_packet = if (length(wi)) mean(wi) else NA_real_, unpacketed_local = if (is.null(loc)) NA_real_ else loc))
  }, mc.cores = 8)
  P2 <- rbindlist(lapply(RR, `[[`, "pairs")); P2[, dataset := ds]; APP[[ds]] <- P2
  BB <- rbindlist(lapply(RR, `[[`, "bins")); BB <- BB[, .(dz = mean(dz)), by = .(id, pair, sb, w)]
  BB <- dcast(BB, id + pair + sb ~ w, value.var = "dz"); setnames(BB, c("FALSE", "TRUE"), c("between", "within"), skip_absent = TRUE)
  BB[, dataset := ds]; APPB[[ds]] <- BB
  LO <- rbindlist(lapply(RR, `[[`, "loc")); LO[, dataset := ds]; APPL[[ds]] <- LO
  rm(A, AL); gc()
}
GEO <- rbindlist(GEO); BINS <- rbindlist(BINS); FEAT <- rbindlist(FEAT); APP <- rbindlist(APP); APPB <- rbindlist(APPB); APPL <- rbindlist(APPL)
fwrite(GEO, outp("pn_packet_geometry_per_neuron.csv")); fwrite(BINS, outp("pn_packet_geometry_bins.csv"))
fwrite(FEAT, outp("pn_packet_features.csv"))
fwrite(rbindlist(FEATN), outp("pn_packet_features_per_packet.csv.gz"))
fwrite(APP, outp("pn_packet_appearance_pairs.csv.gz")); fwrite(APPB, outp("pn_packet_appearance_sections.csv.gz"))
fwrite(APPL, outp("pn_packet_appearance_local.csv"))
for (ds in DSS) {
  P2 <- APP[dataset == ds]; nb <- uniqueN(P2$id)
  put("appearance", sprintf("%s_n_pairs", ds), nrow(P2), sprintf("adjacent packet pairs (>= 3 NP-DCVs each) in %d neurons", nb))
  put("appearance", sprintf("%s_median_log_ratio", ds), fmt(stats::median(P2$log_ratio)), "log(between / within mean |dz|), size + darkness")
  put("appearance", sprintf("%s_share_ratio_gt1", ds), fmt(mean(P2$log_ratio > 0)), sprintf("sign test p %s", fmt(sgn(sum(P2$log_ratio > 0), nrow(P2)))))
  put("appearance", sprintf("%s_share_perm_p05", ds), fmt(mean(P2$p_perm < 0.05)), "pairs with permutation p < 0.05 (5% by chance)")
  put("appearance", sprintf("%s_median_log_ratio_size", ds), fmt(stats::median(P2$log_ratio_size, na.rm = TRUE)), "size only")
  put("appearance", sprintf("%s_median_log_ratio_dark", ds), fmt(stats::median(P2$log_ratio_dark, na.rm = TRUE)), "darkness only")
  for (s in c("0", "1-2", ">=3")) { q <- APPB[dataset == ds & sb == s & is.finite(between) & is.finite(within)]
    put("appearance", sprintf("%s_section_%s_median_log_ratio", ds, s), fmt(stats::median(log(q$between / q$within))),
        sprintf("pairs %d units with both kinds at |d section| %s; share > 0 %s", nrow(q), s, fmt(mean(q$between > q$within)))) }
  lo <- APPL[dataset == ds & is.finite(within_packet) & is.finite(unpacketed_local)]
  put("appearance", sprintf("%s_within_vs_local_median_log", ds), fmt(stats::median(log(lo$unpacketed_local / lo$within_packet))),
      sprintf("log(unpacketed pairs <= 1.2 um / within-packet pairs), %d neurons; share > 0 %s", nrow(lo), fmt(mean(lo$unpacketed_local > lo$within_packet))))
}
for (k in seq_len(nrow(FEAT))) put("features", sprintf("%s_%s", FEAT$dataset[k], FEAT$feature[k]),
  sprintf("%s [%s, %s]", fmt(FEAT$oe[k]), fmt(FEAT$lo[k]), fmt(FEAT$hi[k])),
  sprintf("O/E (calibre: median ratio observed / shifted); observed %s, expected %s; %d packets", fmt(FEAT$obs[k]), fmt(FEAT$exp[k]), FEAT$n_packets[k]))

# ============================================================================================ 5. continuum reproducibility
MOD <- readRDS(file.path(DER, "pn_groups_model_fafb.rds")); KEEP <- MOD$features
GF <- fread(file.path(DER, "pn_groups_fafb.csv"))
proj <- function(Fe, key, min_n, cs = list(center = MOD$center, scale = MOD$scale)) {
  P <- Fe[, c(list(n = .N), lapply(.SD, function(v) as.numeric(stats::median(v, na.rm = TRUE)))), by = key, .SDcols = KEEP][n >= min_n]
  for (f in KEEP) P[!is.finite(get(f)), (f) := 0]
  Z <- scale(as.matrix(P[, ..KEEP]), center = cs$center, scale = cs$scale)
  pc <- stats::predict(MOD$pca, Z)
  data.table(type = P[[key]], n = P$n, pc1 = pc[, 1], pc2 = pc[, 2])
}
own_cs <- function(Fe, key, min_n) {              # a dataset's own type-profile centre / scale (within-dataset standardisation)
  P <- Fe[, c(list(n = .N), lapply(.SD, function(v) as.numeric(stats::median(v, na.rm = TRUE)))), by = key, .SDcols = KEEP][n >= min_n]
  for (f in KEEP) P[!is.finite(get(f)), (f) := 0]
  list(center = sapply(P[, ..KEEP], mean), scale = sapply(P[, ..KEEP], stats::sd))
}
FEf <- fread(file.path(DER, "pn_groups_neuron_features_fafb.csv.gz"), colClasses = c(id = "character"))
FEb <- fread(file.path(DER, "pn_groups_neuron_features_banc.csv.gz"), colClasses = c(id = "character"))
FEb <- merge(FEb, AB, by = "id"); FEb <- FEb[!is.na(fafb_cell_type) & fafb_cell_type != ""]
CS_B <- own_cs(FEb, "fafb_cell_type", MIN_TYPE)
CB <- proj(FEb, "fafb_cell_type", MIN_TYPE, CS_B)
CF <- GF[, .(type = cell_type, n_f = n, pc1_f = pc1, pc2_f = pc2, label_f = label, reproduced_lr_f = reproduced_lr, group_f = group)]
CC <- merge(CF, CB[, .(type, n_b = n, pc1_b = pc1, pc2_b = pc2)], by = "type", all.x = TRUE)
put("continuum", "fafb_banc_n_types", sum(is.finite(CC$pc1_b)), sprintf("types with >= %d neurons in both", MIN_TYPE))
put("continuum", "fafb_banc_rho_pc1", fmt(rho(CC$pc1_f, CC$pc1_b)), "BANC projected on the FAFB PCA")
put("continuum", "fafb_banc_rho_pc2", fmt(rho(CC$pc2_f, CC$pc2_b)), "BANC projected on the FAFB PCA")
for (dd in c("fafb", "banc")) {
  Fe <- if (dd == "fafb") FEf[, key := cell_type] else FEb[, key := fafb_cell_type]
  cs <- if (dd == "fafb") list(center = MOD$center, scale = MOD$scale) else CS_B
  L_ <- proj(Fe[side == "left"], "key", 2L, cs); R_ <- proj(Fe[side == "right"], "key", 2L, cs); LR <- merge(L_, R_, by = "type")
  put("continuum", sprintf("%s_lr_rho_pc1", dd), fmt(rho(LR$pc1.x, LR$pc1.y)), sprintf("%d types with >= 2 neurons a side", nrow(LR)))
  put("continuum", sprintf("%s_lr_rho_pc2", dd), fmt(rho(LR$pc2.x, LR$pc2.y)), sprintf("%d types with >= 2 neurons a side", nrow(LR)))
}
# rule labels per type, FAFB vs BANC (BANC neurons keyed on fafb_cell_type)
lab_of <- function(W) {
  W[, placement := fifelse(p_clump >= 0.05, "speckled", fifelse(share_in_packets - share_in_packets_null >= 0.2, "packets", "continuous"))]
  W[, gradient := fifelse(p_grad < 0.05 & grad_log2_fold <= -1, "soma-heavy", fifelse(p_grad < 0.05 & grad_log2_fold >= 1, "distal-heavy", "flat"))]
  md <- function(v) { t <- sort(table(v), decreasing = TRUE); if (t[1] / length(v) >= 0.6) names(t)[1] else "mixed" }
  W[!is.na(type) & type != "", .(n = .N, placement = md(placement), gradient = md(gradient)), by = type][n >= MIN_TYPE]
}
Wf <- fread(file.path(DER, "trunk_waves_pn_fafb.csv"), colClasses = c(id = "character"))[, type := cell_type]
Wb <- merge(fread(file.path(DER, "trunk_waves_pn_banc.csv"), colClasses = c(id = "character")), AB, by = "id")[, type := fafb_cell_type]
LB <- merge(lab_of(Wf), lab_of(Wb), by = "type", suffixes = c("_f", "_b"))
kappa <- function(a, b) { lv <- union(a, b); t <- table(factor(a, lv), factor(b, lv)); po <- sum(diag(t)) / sum(t)
  pe <- sum(rowSums(t) * colSums(t)) / sum(t)^2; (po - pe) / (1 - pe) }
for (ax in c("placement", "gradient")) {
  a <- LB[[paste0(ax, "_f")]]; b <- LB[[paste0(ax, "_b")]]
  put("continuum", sprintf("fafb_banc_%s_agree", ax), fmt(mean(a == b)), sprintf("%d types; kappa %s", nrow(LB), fmt(kappa(a, b))))
}
CC <- merge(CC, LB, by = "type", all.x = TRUE)
fwrite(CC, outp("pn_continuum_types.csv"))
NM <- CC[type %in% NAMED]
for (k in seq_len(nrow(NM))) put("continuum_named", NM$type[k],
  sprintf("PC1 %s / %s, PC2 %s / %s", fmt(NM$pc1_f[k]), fmt(NM$pc1_b[k]), fmt(NM$pc2_f[k]), fmt(NM$pc2_b[k])),
  sprintf("FAFB / BANC; FAFB label '%s' (L-R %s); placement %s / %s, gradient %s / %s", NM$label_f[k], NM$reproduced_lr_f[k],
          NM$placement_f[k], NM$placement_b[k], NM$gradient_f[k], NM$gradient_b[k]))


# ============================================================================================ 6. mitochondria QC
# The shift-control tables are written on O2 from the mitochondrion tables and do not depend on the NP-DCV call. Where
# they are absent (a laptop run) the section's rows are carried over from the existing stats table.
MQ <- file.path(DER, sprintf("pn_mito_qc_%s%s.csv", rep(DSS, 2), rep(c("", "_counts"), each = 2)))
if (!all(file.exists(MQ))) {
  S0 <- if (file.exists(outp("pn_packet_stats.csv"))) fread(outp("pn_packet_stats.csv"), colClasses = "character")[section == "mito_qc"] else NULL
  if (is.null(S0) || !nrow(S0)) stop("primary_neurite_stats: ", paste(MQ[!file.exists(MQ)], collapse = ", "), " absent and ",
                                     outp("pn_packet_stats.csv"), " has no mito_qc rows to carry over; run R/analysis/primary_neurite_mito_qc.R on O2")
  warning("primary_neurite_stats: section 6 (mitochondria QC) NOT recomputed -- ", paste(basename(MQ[!file.exists(MQ)]), collapse = ", "),
          " absent (O2 outputs of R/analysis/primary_neurite_mito_qc.R); its ", nrow(S0), " rows are carried over from ",
          outp("pn_packet_stats.csv"), " and pn_mito_per_100um_types.csv is left as it was", call. = FALSE, immediate. = TRUE)
  ST[[length(ST) + 1L]] <- S0
} else {
for (ds in DSS) {
  Q <- fread(file.path(DER, sprintf("pn_mito_qc_%s.csv", ds)), colClasses = c(id = "character"))[n_boxes > 0]
  for (sh in c("none", "xp1", "xp2", "xp4", "yp2", "zp1"))
    put("mito_qc", sprintf("%s_share_flagged_%s", ds, sh), fmt(mean(Q[[paste0("share_", sh)]])), sprintf("mean over %d cohort neurons of the share of primary-neurite pieces within 0.5 um of an own box, boxes shifted %s", nrow(Q), sh))
  put("mito_qc", sprintf("%s_flag_drop_2um", ds), fmt(mean(Q$share_none) / mean((Q$share_xp2 + Q$share_xm2 + Q$share_yp2 + Q$share_ym2) / 4)), "flagged share, as-is / mean of the four 2-um xy shifts")
}
MC <- rbindlist(lapply(DSS, function(ds) {
  C <- fread(file.path(DER, sprintf("pn_mito_qc_%s_counts.csv", ds)), colClasses = c(root = "character"))
  A <- fread(file.path(DER, sprintf("trunk_neurons_all_pn_%s.csv.gz", ds)), colClasses = c(id = "character"))[status == "ok"]
  A <- merge(A[, .(id, cell_type, total_cable_um)], C[, .(id = root, n_mito)], by = "id", all.x = TRUE)
  A[is.na(n_mito), n_mito := 0L]
  A <- type_key(A, ds); A[, dataset := ds]; A[, mito_per_100um := 100 * n_mito / total_cable_um]
  A[total_cable_um > 0]
}), fill = TRUE)
for (ds in DSS) put("mito_qc", sprintf("%s_mito_per_100um_median", ds), fmt(stats::median(MC[dataset == ds]$mito_per_100um)),
                    sprintf("own mitochondria per 100 um of total cable, %d measured neurons", nrow(MC[dataset == ds])))
MT <- MC[, .(n = .N, mito_per_100um = gm(mito_per_100um)), by = .(dataset, type)][n >= MIN_TYPE]
MB <- merge(MT[dataset == "fafb"], MT[dataset == "banc"], by = "type", suffixes = c("_f", "_b"))
put("mito_qc", "fafb_banc_rho_mito_per_100um", fmt(rho(MB$mito_per_100um_f, MB$mito_per_100um_b)), sprintf("Spearman across %d shared types (>= %d neurons each)", nrow(MB), MIN_TYPE))
put("mito_qc", "fafb_over_banc_mito_per_100um", fmt(stats::median(MB$mito_per_100um_f / MB$mito_per_100um_b)), "median over shared types of the FAFB / BANC ratio (FAFB recall ~0.7-0.8 expected)")
fwrite(MB, outp("pn_mito_per_100um_types.csv"))
K <- fread(file.path(DER, "mito_spotcheck_fafb_key.csv"))
km <- K[kind == "mito"]; kd <- K[kind == "decoy"]
put("mito_qc", "fafb_spot_mito_yes", sprintf("%d of %d", sum(km$call == "Y"), nrow(km)), sprintf("table boxes judged mitochondria by eye (blind; %d unsure, %d no); decoys called mitochondria %d of %d (%d unsure)",
    sum(km$call == "U"), sum(km$call == "N"), sum(kd$call == "Y"), nrow(kd), sum(kd$call == "U")))
put("mito_qc", "fafb_spot_pass", as.character(mean(km$call == "Y") >= 0.7), "pass rule: >= 70% of the 40 table boxes are mitochondria")
}

S <- rbindlist(ST); fwrite(S, outp("pn_packet_stats.csv"))
writeLines(c(sprintf("primary_neurite_stats, %s", format(Sys.time(), "%Y-%m-%d %H:%M")), sprintf("%s | %s | %s | %s", S$section, S$item, S$value, S$note)),
           outp("pn_packet_stats.txt"))
print(S, nrows = 200)
