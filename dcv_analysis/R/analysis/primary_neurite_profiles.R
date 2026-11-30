########################################################################
#### primary_neurite_profiles.R -- where along the primary neurite do   ####
#### NP-DCVs sit? Density-profile embedding (figure 3 row 2 g cand.) ####
########################################################################
# Static EM: positions only. Per neuron, the NP-DCVs on its primary neurite (PN; neurite_trunk X_pn 0.03, soma edge s = 0 to
# PN end L) give a DENSITY PROFILE along the PN: the share of the neuron's PN NP-DCVs in each of NB = 20 equal bins of
# relative position s / L (soma edge 0 -> PN end 1). The profile is normalised per neuron (shares sum to 1; drawn as
# density relative to uniform, 1 = even spread), so NP-DCV number and PN length do not enter. Hellinger transform
# (sqrt share), then PCA fitted on FAFB TYPE MEANS (types with >= 2 included neurons); neurons and BANC are projected onto
# the FAFB axes. PC1 is signed so that + = distal-heavy (correlation with the profile's mean position); PC2 so that + =
# mid-neurite peak (correlation with the share in bins 6-15). Axes are read from the mean profiles of the types in the
# top and bottom 10% of each PC (written out and drawn beside the panel).
#
# COHORTS (ASB 2026-11-10 priority 1): "rich" = neurons of DCV-rich types (data/derived/presynapse/presyn_pools_cohort.csv
# dcv_rich_type, per dataset) -> primary candidate; "all" = every measured neuron, coloured by DCV-rich status -> second
# candidate. Inclusion: PN measured (status ok), soma root verified, PN >= 30 um, >= MIN_N NP-DCVs on the PN (10;
# sensitivity 5 and 20 via F3R_PROF_MIN). The measure ran on prep candidates only (>= 50 NP-DCVs per neuron in total,
# neurite_trunk prep floor): neurons below it are outside the measured set; their number is reported.
#
# REPRODUCIBILITY: left vs right type means within each dataset (types with >= 1 included neuron per side); FAFB vs BANC
# type means on fafb_cell_type (>= 2 neurons in each); Spearman rho. Sensitivity profile: fixed 2-um bins over the first
# 30 um of the PN (every included PN is >= 30 um) -> its PC1 against the relative-position PC1. Against the current g
# (pn_continuum_types.csv pc1_f, pc2_f): type-level rho.
#
# Inputs: positions <src>/{fafb,banc} (O2 job c68e4444 pn5_dcv_<ds>.parquet: id, s_um for every measured neuron with >= 5
# PN NP-DCVs; fallback data/cache/primary_neurite/<ds>/pn_dcv_s_preview.parquet = the >= 30 cohort run), neuron tables
# data/derived/neurite_trunk/trunk_neurons_all_pn_<ds>.csv.gz, data/derived/presynapse/presyn_pools_cohort.csv, BANC
# data/banc/banc_888_annotations_cache.feather (fafb_cell_type).
# Outputs data/derived/neurite_trunk/pn_profiles_<cohort>_{types,neurons,extremes,loadings,coverage}.csv, _stats.txt.
#
#   Rscript R/analysis/primary_neurite_profiles.R rich|all [positions dir]
suppressPackageStartupMessages({ library(data.table) })
args <- commandArgs(TRUE)
COH <- if (length(args)) args[1] else "rich"
SRC <- if (length(args) > 1) args[2] else "data/cache/primary_neurite/pn5"
DER <- "data/derived/neurite_trunk"
MIN_N <- as.integer(Sys.getenv("F3R_PROF_MIN", "10")); NB <- 20L; ABS_UM <- 30; ABS_BIN <- 2
TAG <- if (MIN_N == 10L) COH else sprintf("%s_min%d", COH, MIN_N)
out <- function(x, f) fwrite(x, file.path(DER, sprintf("pn_profiles_%s_%s.csv", TAG, f)))
ST <- character(); say <- function(...) { s <- sprintf(...); ST <<- c(ST, s); message(s) }

rich <- fread("data/derived/presynapse/presyn_pools_cohort.csv", colClasses = c(id = "character"))[dcv_rich_type == TRUE, .(dataset, id)]
AB <- as.data.table(arrow::read_feather("data/banc/banc_888_annotations_cache.feather", col_select = c("root_id", "fafb_cell_type")))
AB <- unique(AB[, .(id = as.character(root_id), fafb_cell_type)], by = "id")

load_ds <- function(ds) {
  N <- fread(file.path(DER, sprintf("trunk_neurons_all_pn_%s.csv.gz", ds)), colClasses = c(id = "character"),
             select = c("id", "cell_type", "side", "status", "root_is_soma", "trunk_len_um", "n_np_trunk", "n_np"))
  f <- file.path(SRC, sprintf("pn5_dcv_%s.parquet", ds))
  if (!file.exists(f)) { f <- sprintf("data/cache/primary_neurite/%s/pn_dcv_s_preview.parquet", ds); say("%s positions: PREVIEW %s", ds, f) }
  else say("%s positions: %s", ds, f)
  D <- as.data.table(arrow::read_parquet(f, col_select = c("id", "s_um"))); D[, id := as.character(id)]
  N[, rich := id %in% rich[dataset == ds]$id]
  if (ds == "banc") { N <- merge(N, AB, by = "id", all.x = TRUE); N[, type := fifelse(!is.na(fafb_cell_type) & fafb_cell_type != "", fafb_cell_type, NA_character_)] }
  else N[, type := cell_type]
  N[, measured := status == "ok" & root_is_soma == "verified" & trunk_len_um >= 30]
  D <- D[id %in% N[measured == TRUE]$id]
  D <- merge(D, N[, .(id, L = trunk_len_um)], by = "id")[s_um >= 0 & s_um <= L]
  cnt <- D[, .(n_pn = .N), by = id]
  N <- merge(N, cnt, by = "id", all.x = TRUE); N[is.na(n_pn), n_pn := 0L]
  N[, included := measured & n_pn >= MIN_N & (COH == "all" | rich)]
  list(N = N, D = D[id %in% N[included == TRUE]$id], src = f)
}
X <- list(fafb = load_ds("fafb"), banc = load_ds("banc"))

prof <- function(D, N) {
  D[, b := pmin(NB, 1L + floor(NB * s_um / L))]
  M <- dcast(D[, .N, by = .(id, b)], id ~ b, value.var = "N", fill = 0)
  for (k in setdiff(as.character(1:NB), names(M))) M[, (k) := 0]
  ids <- M$id; m <- as.matrix(M[, as.character(1:NB), with = FALSE]); m <- m / rowSums(m)
  D[, a := 1L + floor(s_um / ABS_BIN)]; A <- D[s_um < ABS_UM]
  MA <- dcast(A[, .N, by = .(id, a)], id ~ a, value.var = "N", fill = 0)
  for (k in setdiff(as.character(1:(ABS_UM / ABS_BIN)), names(MA))) MA[, (k) := 0]
  ma <- as.matrix(MA[, as.character(1:(ABS_UM / ABS_BIN)), with = FALSE]); ma <- ma / pmax(rowSums(ma), 1)
  list(ids = ids, P = m, ida = MA$id, PA = ma)
}
for (ds in names(X)) X[[ds]]$pr <- prof(X[[ds]]$D, X[[ds]]$N)

type_mean <- function(M, ids, N) {
  t <- N[match(ids, N$id)]$type; ok <- !is.na(t)
  g <- split(seq_along(ids)[ok], t[ok])
  list(T = t(vapply(g, function(i) colMeans(M[i, , drop = FALSE]), numeric(ncol(M)))), n = lengths(g))
}
# ---- PCA on FAFB type means (Hellinger)
Pf <- X$fafb$pr; Nf <- X$fafb$N
TMf <- type_mean(sqrt(Pf$P), Pf$ids, Nf)
fit <- prcomp(TMf$T[TMf$n >= 2, , drop = FALSE], center = TRUE, scale. = FALSE)
pos <- (1:NB - 0.5) / NB; mid <- as.numeric(1:NB %in% 6:15)
proj <- function(H) sweep(H, 2, fit$center) %*% fit$rotation[, 1:3]
S0 <- proj(TMf$T[TMf$n >= 2, , drop = FALSE]); Pm <- (TMf$T[TMf$n >= 2, , drop = FALSE])^2
sg <- c(sign(cor(S0[, 1], Pm %*% pos)), sign(cor(S0[, 2], Pm %*% mid)), 1)
ve <- fit$sdev^2 / sum(fit$sdev^2)
say("cohort %s, MIN_N %d: FAFB PCA on %d types (>= 2 neurons); variance explained PC1 %.3f PC2 %.3f PC3 %.3f", COH, MIN_N,
    nrow(S0), ve[1], ve[2], ve[3])
out(data.table(bin = 1:NB, pos = pos, pc1 = fit$rotation[, 1] * sg[1], pc2 = fit$rotation[, 2] * sg[2], centre = fit$center), "loadings")

TY <- list(); NE <- list()
for (ds in names(X)) {
  p <- X[[ds]]$pr; N <- X[[ds]]$N
  sc <- proj(sqrt(p$P)); sc <- sweep(sc, 2, sg, `*`)
  NE[[ds]] <- data.table(dataset = ds, id = p$ids, pc1 = sc[, 1], pc2 = sc[, 2], pc3 = sc[, 3],
                         mean_pos = as.numeric(p$P %*% pos), share_mid = as.numeric(p$P %*% mid))
  NE[[ds]] <- merge(NE[[ds]], N[, .(id, type, side, rich, n_pn, L = trunk_len_um)], by = "id")
  TY[[ds]] <- NE[[ds]][!is.na(type), .(n = .N, pc1 = mean(pc1), pc2 = mean(pc2), mean_pos = mean(mean_pos),
                                        share_mid = mean(share_mid), rich = mean(rich) >= 0.5, n_pn = as.numeric(median(n_pn)), L = as.numeric(median(L))),
                       by = .(dataset, type)]
  # left-right
  lr <- NE[[ds]][!is.na(type) & side %in% c("left", "right"), .(pc1 = mean(pc1), pc2 = mean(pc2)), by = .(type, side)]
  lr <- dcast(lr, type ~ side, value.var = c("pc1", "pc2")); lr <- lr[complete.cases(lr)]
  say("%s: %d neurons included, %d types; L-R rho PC1 %.2f PC2 %.2f (%d types)", ds, nrow(NE[[ds]]), uniqueN(NE[[ds]]$type),
      cor(lr$pc1_left, lr$pc1_right, method = "spearman"), cor(lr$pc2_left, lr$pc2_right, method = "spearman"), nrow(lr))
  TY[[ds]][, `:=`(lr_types = nrow(lr))]
}
FB <- merge(TY$fafb[n >= 2], TY$banc[n >= 2], by = "type", suffixes = c("_f", "_b"))
say("FAFB vs BANC (fafb_cell_type, >= 2 neurons each): rho PC1 %.2f PC2 %.2f (%d types)",
    cor(FB$pc1_f, FB$pc1_b, method = "spearman"), cor(FB$pc2_f, FB$pc2_b, method = "spearman"), nrow(FB))
# sensitivity: fixed 2-um bins over the first 30 um
pa <- X$fafb$pr; TA <- type_mean(sqrt(pa$PA), pa$ida, Nf); fa <- prcomp(TA$T[TA$n >= 2, , drop = FALSE])
sa <- fa$x[, 1] * as.numeric(sign(cor(fa$x[, 1], (TA$T[TA$n >= 2, , drop = FALSE])^2 %*% ((1:(ABS_UM / ABS_BIN)) - 0.5))))
m <- merge(data.table(type = names(sa), a1 = sa), TY$fafb, by = "type")
say("fixed 2-um bins over the first %d um (FAFB types >= 2): variance PC1 %.3f; rho with relative PC1 %.2f (%d types)", ABS_UM,
    (fa$sdev^2 / sum(fa$sdev^2))[1], cor(m$a1, m$pc1, method = "spearman"), nrow(m))
# against the current g
G <- fread(file.path(DER, "pn_continuum_types.csv"))[!is.na(pc1_f)]
mg <- merge(TY$fafb, G[, .(type, cpc1 = -pc1_f, cpc2 = pc2_f)], by = "type")
say("vs current g (FAFB types): profile PC1 ~ g x (-PC1, packets) rho %.2f, ~ g y (PC2, density) %.2f; profile PC2 ~ g x %.2f, ~ g y %.2f (%d types)",
    cor(mg$pc1, mg$cpc1, method = "spearman"), cor(mg$pc1, mg$cpc2, method = "spearman"),
    cor(mg$pc2, mg$cpc1, method = "spearman"), cor(mg$pc2, mg$cpc2, method = "spearman"), nrow(mg))
# extremes: mean relative-density profile of the FAFB types (>= 2 neurons) in the top / bottom 10% of each PC
TMP <- type_mean(Pf$P, Pf$ids, Nf); keep <- TMP$n >= 2; tp <- TMP$T[keep, , drop = FALSE]
tt <- TY$fafb[match(rownames(tp), type)]
ex <- rbindlist(lapply(c("pc1", "pc2"), function(pc) {
  q <- quantile(tt[[pc]], c(0.1, 0.9))
  rbind(data.table(pc = pc, end = "low", bin = 1:NB, pos = pos, density = colMeans(tp[tt[[pc]] <= q[1], , drop = FALSE]) * NB),
        data.table(pc = pc, end = "high", bin = 1:NB, pos = pos, density = colMeans(tp[tt[[pc]] >= q[2], , drop = FALSE]) * NB))
}))
ex <- rbind(ex, data.table(pc = "all", end = "mean", bin = 1:NB, pos = pos, density = colMeans(tp) * NB))
out(ex, "extremes")
for (pcv in c("pc1", "pc2")) {
  e <- ex[ex$pc == pcv]
  say("%s low 10%%: density in first / last 20%% of PN %.2f / %.2f; high 10%%: %.2f / %.2f; mid (bins 6-15) low %.2f high %.2f", pcv,
      mean(e[end == "low" & bin <= 4]$density), mean(e[end == "low" & bin >= 17]$density),
      mean(e[end == "high" & bin <= 4]$density), mean(e[end == "high" & bin >= 17]$density),
      mean(e[end == "low" & bin %in% 6:15]$density), mean(e[end == "high" & bin %in% 6:15]$density))
}
# coverage
CV <- rbindlist(lapply(names(X), function(ds) {
  N <- X[[ds]]$N; N[, excl := measured & !included & (COH == "all" | rich)]
  data.table(dataset = ds, prep_neurons = nrow(N), measured_pn30 = sum(N$measured), included = sum(N$included),
             rich_measured = sum(N$measured & N$rich), rich_included = sum(N$included & N$rich),
             excluded_lt_min = sum(N$measured & N$n_pn < MIN_N & (COH == "all" | N$rich)),
             share_rich_included = mean(N[included == TRUE]$rich), share_rich_excluded = mean(N[excl == TRUE]$rich),
             median_n_np_included = median(N[included == TRUE]$n_np), median_n_np_excluded = median(N[excl == TRUE]$n_np),
             median_n_pn_included = median(N[included == TRUE]$n_pn), median_n_pn_excluded = median(N[excl == TRUE]$n_pn),
             src = X[[ds]]$src)
}))
out(CV, "coverage")
for (i in seq_len(nrow(CV))) with(CV[i], say("%s coverage: %d prep neurons, %d with a measured PN >= 30 um and soma root, %d included (DCV-rich %d of %d measured); share DCV-rich included %.2f vs excluded %.2f; median total NP-DCVs included %g vs excluded %g",
  dataset, prep_neurons, measured_pn30, included, rich_included, rich_measured, share_rich_included, share_rich_excluded, median_n_np_included, median_n_np_excluded))
# named exemplars: FAFB types (>= 4 neurons) at the four ends + the row 2 e exemplar types
TF <- TY$fafb[n >= 4]
nm <- unique(c(TF[order(pc1)][1:2]$type, TF[order(-pc1)][1:2]$type, TF[order(pc2)][1]$type, TF[order(-pc2)][1]$type,
               intersect(c("SMP592", "SLP114,SLP115", "m_NSC_DILP", "lLN2X12"), TY$fafb$type)))
TYP <- rbindlist(TY, fill = TRUE); TYP[, named := type %in% nm]
out(TYP, "types"); out(rbindlist(NE), "neurons")
say("named: %s", paste(nm, collapse = "; "))
writeLines(ST, file.path(DER, sprintf("pn_profiles_%s_stats.txt", TAG)))
