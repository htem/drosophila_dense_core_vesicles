# slnv_fusion_bands.R -- where do s-LNv_b fusion sites sit relative to their own presynapses: active zone,
# perisynaptic, or extrasynaptic? "Enriched at presynapses" and "outside the active zone" are different
# categories, so extrasynaptic release is kept distinct from non-active-zone release.
#
#   Rscript R/analysis/slnv_fusion_bands.R             (from the repo root)
#
# ARMS   omega (fusion) and docked DCVs: data/derived/presynapse/omega_slnv_points.csv (CATMAID annotations,
#          FAFB14 -> FlyWire nm, python/presynapse/omega_slnv.py); model NP-DCVs: data/derived/presynapse/omega_slnv_model_dcv.csv
#          (python/presynapse/omega_slnv.py run in the figure-3 final NP worktree; its per-root counts equal the a5 NP cache
#          for the 6 roots that cache holds, and the NP rows of data/derived/presynapse/slnv_detection_labels.csv for all 7
#          roots, 1861 included (3,767), so it is the figure-3 NP selection); all 7 matched s-LNv_b roots, incl. 1861.
# PRESYNAPSES  own presynaptic points, data/fafb/fafb_783_synapses.parquet `pre == root`, unique x, y, z (the set the
#          packet scan used).
# DISTANCE  point-level Euclidean distance to the nearest own presynaptic point.
# BANDS  active zone <= c, perisynaptic c-1 um, extrasynaptic > 1 um; c = 0.2 um (primary), 0.1 and 0.3 (sensitivity).
# CABLE  the neuron's SWC (data/fafb/swc_cache; 720575940642237344 is absent there and is read from
#          data/derived/slnv_swc/, copied from run_final_20261107/wt/data/fafb/swc_cache, md5 4b5ee8e7...), sampled every 100 nm along each edge, radius interpolated. Region = the
#          SWC labels the neuron's annotated omega/docked points fall on (omega_slnv_targets.py's rule), minus
#          10 um (Euclidean) of the SWC root. Every arm point is snapped to its nearest cable sample (<= 1.5 um) and
#          kept only inside the region.
# NULL   within neuron, strata = SWC label x within-neuron decile of SWC radius (calibre). Null positions are cable samples
#          moved off the centreline along a random direction normal to the edge, by r x f. PRIMARY = MATCHED: f drawn from
#          the arm's own observed (distance to nearest centreline sample / local SWC radius), pooled over the 7 neurons,
#          capped at 3, so the null has the arm's radial geometry by construction. (Added after the first run: omega sit at
#          a median 0.69 r, like model DCVs at 0.66 r, not at the membrane f = 1 the first design assumed; docked at
#          1.04 r.) 4 offsets per sample. Sensitivities: MEMBRANE (f = 1), CYTOPLASM (f = sqrt(U)), CENTRELINE (f = 0);
#          MATCHED + REGISTRATION NOISE (isotropic Gaussian, sigma 170 nm, median displacement ~0.26 um = the median
#          annotation-to-own-cloud distance in omega_slnv_summary.json) for the hand-registered arms; and
#          MODEL_DCV for omega/docked: the band shares of the neuron's own model NP-DCVs in the same stratum ("does
#          fusion sit where DCVs sit?"), and MODEL_DCV_REG: the same with each model DCV moved by the annotations'
#          registration noise first (model DCVs carry none, so this is the fair comparison at a 0.2 um cut).
#          E per point = the band share of null positions in its stratum (fallback to label only if < 50 positions).
#          Pooled O/E = sum O / sum E; 95% bootstrap over neurons (10,000); one-sided permutation P (10,000 Bernoulli
#          draws per point at its stratum share; normal approximation for arms > 2,000 points, i.e. model DCVs).
# DIAGNOSTIC  each arm's distance to the nearest cable centreline over the local SWC radius (membrane ~ 1 by design).
# OUT    data/derived/presynapse/slnv_fusion_bands_{points,per_neuron,pooled,diag}.csv
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages(source("R/startup/load_light.R"))
suppressMessages(library(data.table))
set.seed(20261109)

PTS <- "data/derived/presynapse/omega_slnv_points.csv"
MD <- "data/derived/presynapse/omega_slnv_model_dcv.csv"
SYN <- "data/fafb/fafb_783_synapses.parquet"
OUT <- "data/derived/presynapse/slnv_fusion_bands"
STEP_NM <- 100; SNAP_NM <- 1500; SOMA_NM <- 10000; N_OFF <- 4; MIN_STRATUM <- 50; NB <- 10000
REG_SIGMA_NM <- 170
F_CAP <- 3
AZ_CUTS <- c(0.1, 0.2, 0.3)

pts <- fread(PTS, colClasses = list(character = c("root_783", "neuron", "nearest_root")))
md <- fread(MD, colClasses = list(character = "root_783"))
roots <- sort(unique(pts$root_783))
syn <- arrow::open_dataset(pinned_input(SYN))
ptype <- syn$schema$GetFieldByName("pre")$type$ToString()
rv <- if (grepl("int", ptype)) bit64::as.integer64(roots) else roots
pre_all <- syn |> dplyr::filter(pre %in% rv) |> dplyr::select(pre, x, y, z) |> dplyr::collect() |> as.data.table()
pre_all[, root_783 := as.character(pre)]
pre_all <- unique(pre_all[, .(root_783, x, y, z)])

read_swc <- function(r) {
  f <- sprintf("data/fafb/swc_cache/%s.swc", r)
  if (!file.exists(f)) f <- sprintf("data/derived/slnv_swc/%s.swc", r)   # copied from the fig3 worktree, md5-equal
  source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
  swc_prune_table(fread(text = grep("^#", readLines(f), value = TRUE, invert = TRUE),
        header = FALSE, col.names = c("id", "lab", "x", "y", "z", "r", "parent")), cols = c("id", "x", "y", "z", "parent"))
}
sample_cable <- function(s) {                      # points every STEP_NM along child->parent edges
  e <- s[parent > 0]
  p <- s[match(e$parent, s$id)]
  a <- as.matrix(e[, .(x, y, z)]); b <- as.matrix(p[, .(x, y, z)])
  L <- sqrt(rowSums((b - a)^2)); ok <- L > 1
  a <- a[ok, , drop = FALSE]; b <- b[ok, , drop = FALSE]; L <- L[ok]
  ra <- e$r[ok]; rb <- p$r[ok]; lab <- e$lab[ok]
  k <- pmax(1L, ceiling(L / STEP_NM)); i <- rep(seq_along(L), k)
  t <- (sequence(k) - 0.5) / rep(k, k)
  xyz <- a[i, ] + (b[i, ] - a[i, ]) * t
  dir <- (b[i, ] - a[i, ]) / L[i]
  data.table(x = xyz[, 1], y = xyz[, 2], z = xyz[, 3], dx = dir[, 1], dy = dir[, 2], dz = dir[, 3],
             r = ra[i] + (rb[i] - ra[i]) * t, lab = lab[i])
}
normal_dirs <- function(D) {                       # random unit vectors normal to each row of D
  v <- matrix(rnorm(nrow(D) * 3), ncol = 3)
  v <- v - rowSums(v * D) * D
  v / sqrt(rowSums(v^2))
}
band_of <- function(d_um, c) ifelse(d_um <= c, "az", ifelse(d_um <= 1, "peri", "extra"))

prep <- function(r) {                              # cable, presynapses, arm points (snapped, region-restricted)
  s <- read_swc(r)
  root_xyz <- as.numeric(s[parent < 0][1, .(x, y, z)])
  C <- sample_cable(s)
  C[, soma := sqrt((x - root_xyz[1])^2 + (y - root_xyz[2])^2 + (z - root_xyz[3])^2) <= SOMA_NM]
  P <- as.matrix(pre_all[root_783 == r, .(x, y, z)])
  a <- pts[root_783 == r & kind %in% c("omega", "docked")]
  Q <- rbind(data.table(arm = a$kind, x = a$x_fw, y = a$y_fw, z = a$z_fw),
             data.table(arm = "model_np_dcv", md[root_783 == r, .(x, y, z)]))
  sn <- RANN::nn2(as.matrix(C[, .(x, y, z)]), as.matrix(Q[, .(x, y, z)]), k = 1)
  Q[, `:=`(ci = sn$nn.idx[, 1], d_axis_nm = sn$nn.dists[, 1])]
  Q[, `:=`(lab = C$lab[ci], r_nm = C$r[ci], soma = C$soma[ci])]
  region <- sort(unique(Q[arm != "model_np_dcv" & d_axis_nm <= SNAP_NM, lab]))
  n_in <- Q[, .N, by = arm]
  Q <- Q[d_axis_nm <= SNAP_NM & lab %in% region & !soma]
  list(C = C, P = P, Q = Q, region = region, n_in = n_in)
}
PREP <- setNames(lapply(roots, prep), roots)
FPOOL <- rbindlist(lapply(PREP, function(x) x$Q[r_nm > 0, .(arm, f = pmin(d_axis_nm / r_nm, F_CAP))]))
FARM <- split(FPOOL$f, FPOOL$arm)

prow <- list(); nrow_ <- list(); drow <- list()
for (r in roots) {
  C <- PREP[[r]]$C; P <- PREP[[r]]$P; Q <- copy(PREP[[r]]$Q); region <- PREP[[r]]$region; n_in <- PREP[[r]]$n_in
  R <- C[lab %in% region & !soma]
  qb <- unique(quantile(R$r, seq(0, 1, 0.1)))
  R[, rdec := findInterval(r, qb, rightmost.closed = TRUE, all.inside = TRUE)]
  Q[, rdec := findInterval(r_nm, qb, rightmost.closed = TRUE, all.inside = TRUE)]
  Q[, d_pre_um := RANN::nn2(P, as.matrix(Q[, .(x, y, z)]), k = 1)$nn.dists[, 1] / 1000]

  # null positions
  Rk <- R[rep(seq_len(nrow(R)), N_OFF)]
  D <- as.matrix(Rk[, .(dx, dy, dz)]); X <- as.matrix(Rk[, .(x, y, z)])
  nd <- normal_dirs(D)
  noise <- function() matrix(rnorm(length(X), sd = REG_SIGMA_NM), ncol = 3)
  geo <- list(membrane = X + nd * Rk$r,
              cytoplasm = X + nd * (Rk$r * sqrt(runif(nrow(Rk)))),
              centreline = X,
              matched_omega = X + nd * (Rk$r * sample(FARM$omega, nrow(Rk), replace = TRUE)),
              matched_docked = X + nd * (Rk$r * sample(FARM$docked, nrow(Rk), replace = TRUE)),
              matched_model_np_dcv = X + nd * (Rk$r * sample(FARM$model_np_dcv, nrow(Rk), replace = TRUE)))
  geo$matched_omega_reg <- geo$matched_omega + noise()
  geo$matched_docked_reg <- geo$matched_docked + noise()
  NL <- rbindlist(lapply(names(geo), function(g)
    data.table(geom = g, lab = Rk$lab, rdec = Rk$rdec, d_pre_um = RANN::nn2(P, geo[[g]], k = 1)$nn.dists[, 1] / 1000)))
  NL <- rbind(NL, Q[arm == "model_np_dcv", .(geom = "model_dcv", lab, rdec, d_pre_um)])
  Mq <- Q[arm == "model_np_dcv"]                   # the neuron's own DCVs given the annotations' registration noise
  Mx <- as.matrix(Mq[, .(x, y, z)]) + matrix(rnorm(nrow(Mq) * 3, sd = REG_SIGMA_NM), ncol = 3)
  NL <- rbind(NL, data.table(geom = "model_dcv_reg", lab = Mq$lab, rdec = Mq$rdec,
                             d_pre_um = RANN::nn2(P, Mx, k = 1)$nn.dists[, 1] / 1000))

  arm_geom <- list(omega = c("matched_omega", "matched_omega_reg", "membrane", "centreline", "model_dcv", "model_dcv_reg"),
                   docked = c("matched_docked", "matched_docked_reg", "membrane", "centreline", "model_dcv", "model_dcv_reg"),
                   model_np_dcv = c("matched_model_np_dcv", "cytoplasm", "centreline"))
  for (c in AZ_CUTS) {
    Q[, band := band_of(d_pre_um, c)]
    NL[, band := band_of(d_pre_um, c)]
    for (g in unique(unlist(arm_geom))) {
      N1 <- NL[geom == g]
      st <- dcast(N1[, .N, by = .(lab, rdec, band)], lab + rdec ~ band, value.var = "N", fill = 0)
      st0 <- dcast(N1[, .N, by = .(lab, band)], lab ~ band, value.var = "N", fill = 0)
      for (b in c("az", "peri", "extra")) { if (!b %in% names(st)) st[[b]] <- 0; if (!b %in% names(st0)) st0[[b]] <- 0 }
      st <- copy(st); st0 <- copy(st0); st[, n := az + peri + extra]; st0[, n := az + peri + extra]
      for (arm_ in names(arm_geom)) {
        if (!g %in% arm_geom[[arm_]]) next
        q <- Q[arm == arm_]
        if (!nrow(q)) next
        j <- st[q[, .(lab, rdec)], on = .(lab, rdec)]; j0 <- st0[q[, .(lab)], on = .(lab)]
        use0 <- is.na(j$n) | j$n < MIN_STRATUM
        for (b in c("az", "peri", "extra")) {
          p <- ifelse(use0, j0[[b]] / j0$n, j[[b]] / j$n)
          prow[[length(prow) + 1]] <- data.table(root_783 = r, arm = arm_, null_geom = g, az_cut_um = c, band = b,
                                                 obs = as.integer(q$band == b), p_null = p, fallback = use0)
        }
      }
    }
  }
  Qd <- copy(Q)[, root_783 := r]
  sp <- RANN::nn2(as.matrix(C[, .(x, y, z)]), P, k = 1)   # presynaptic points' own radial position (diagnostic)
  Pd <- data.table(root_783 = r, arm = "presynapse", lab = C$lab[sp$nn.idx[, 1]], r_nm = C$r[sp$nn.idx[, 1]],
                   d_axis_nm = sp$nn.dists[, 1], d_pre_um = NA_real_)[lab %in% region]
  drow[[length(drow) + 1]] <- rbind(Qd[, .(root_783, arm, lab, r_nm, d_axis_nm, d_pre_um)], Pd)
  nrow_[[length(nrow_) + 1]] <- data.table(root_783 = r, region = paste(region, collapse = "/"),
                                           cable_region_um = nrow(R) * STEP_NM / 1000, n_pre = nrow(P),
                                           n_omega = sum(Q$arm == "omega"), n_docked = sum(Q$arm == "docked"),
                                           n_model = sum(Q$arm == "model_np_dcv"),
                                           n_model_before_region = n_in[arm == "model_np_dcv", N])
}
PT <- rbindlist(prow); DG <- rbindlist(drow); NS <- rbindlist(nrow_)
fwrite(DG, paste0(OUT, "_points.csv"))

PN <- PT[, .(n = .N, O = sum(obs), E = sum(p_null), fallback = mean(fallback)),
         by = .(arm, null_geom, az_cut_um, band, root_783)]
PN[, `:=`(share_obs = O / n, share_exp = E / n, OE = O / E)]
fwrite(PN, paste0(OUT, "_per_neuron.csv"))

pool1 <- function(g, pt) {
  rs <- g$root_783
  bt <- replicate(NB, { i <- sample(seq_along(rs), replace = TRUE); sum(g$O[i]) / sum(g$E[i]) })
  O <- sum(g$O); E <- sum(g$E)
  if (nrow(pt) <= 2000) {                           # exact Bernoulli permutation
    sims <- colSums(matrix(rbinom(nrow(pt) * NB, 1, rep(pt$p_null, NB)), nrow = nrow(pt)))
    pe <- (1 + sum(sims >= O)) / (NB + 1); pd <- (1 + sum(sims <= O)) / (NB + 1)
  } else {                                          # large arms (model DCVs): normal approx. to the Poisson-binomial
    v <- sum(pt$p_null * (1 - pt$p_null))
    pe <- pnorm(O - 0.5, E, sqrt(v), lower.tail = FALSE); pd <- pnorm(O + 0.5, E, sqrt(v))
  }
  data.table(n_neurons = length(rs), n_points = sum(g$n), O = O, E = E, share_obs = O / sum(g$n),
             share_exp = E / sum(g$n), OE = O / E,
             lo = unname(quantile(bt, 0.025, na.rm = TRUE)), hi = unname(quantile(bt, 0.975, na.rm = TRUE)),
             p_enrich = pe, p_deplete = pd,
             neurons_OE_gt1 = sum(g$OE > 1, na.rm = TRUE), neurons_defined = sum(g$E > 0), fallback = mean(pt$fallback))
}
PO <- PN[, pool1(.SD, PT[arm == .BY$arm & null_geom == .BY$null_geom & az_cut_um == .BY$az_cut_um & band == .BY$band]),
         by = .(arm, null_geom, az_cut_um, band)]
fwrite(PO, paste0(OUT, "_pooled.csv"))

# geometry diagnostic and per-neuron material
DGs <- DG[, .(n = .N, median_axis_over_r = median(d_axis_nm / r_nm), median_d_pre_um = median(d_pre_um),
              share_le_0.2 = mean(d_pre_um <= 0.2), share_0.2_1 = mean(d_pre_um > 0.2 & d_pre_um <= 1),
              share_gt_1 = mean(d_pre_um > 1)), by = arm]
syn_tag <- pts[kind == "synapse"]
syn_tag[, d_pre_um := mapply(function(r, x, y, z) min(sqrt(colSums((t(as.matrix(pre_all[root_783 == r, .(x, y, z)])) -
                                                            c(x, y, z))^2))) / 1000, root_783, x_fw, y_fw, z_fw)]
DGs <- rbind(DGs, data.table(arm = "synapse_tag (CATMAID, unspecified)", n = nrow(syn_tag),
                             median_axis_over_r = NA_real_, median_d_pre_um = median(syn_tag$d_pre_um),
                             share_le_0.2 = mean(syn_tag$d_pre_um <= 0.2),
                             share_0.2_1 = mean(syn_tag$d_pre_um > 0.2 & syn_tag$d_pre_um <= 1),
                             share_gt_1 = mean(syn_tag$d_pre_um > 1)), fill = TRUE)
fwrite(DGs, paste0(OUT, "_diag.csv"))
fwrite(NS, paste0(OUT, "_summary.csv"))
print(NS); print(DGs)
print(PO[az_cut_um == 0.2, .(arm, null_geom, band, n_neurons, n_points, O, E = round(E, 1), sh_o = round(share_obs, 3),
                              sh_e = round(share_exp, 3), OE = round(OE, 2), lo = round(lo, 2), hi = round(hi, 2),
                              p_enrich, p_deplete, gt1 = neurons_OE_gt1)])
