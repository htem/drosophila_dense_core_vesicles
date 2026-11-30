########################################################################
#### presyn_exemplar_bands.R -- the figure 3 (d, e) exemplars:     ####
#### per-DCV band calls, per-neuron summary and the choice rule       ####
########################################################################
#   Rscript R/process/presyn_exemplar_bands.R           (from the repo root, about 10 s)
#
# POPULATION. Both exemplars use the SAME NP-DCV set, soma rule and presynapse set: the per-DCV detail tables of
# python/presynapse/dcv_packets.py (git 5e82359a1, unchanged; md5 81a01b62...) run with --ids in the environment of
# O2 script dcv_packets.sh (A5_CACHE = run_final_20261107/a5_cache.parquet, the final cut033 NP call; DATA/CODE =
# run_final_20261107/wt). The pool `all` rows are every arbour NP-DCV of the neuron outside the a5 soma exclusion
# (5 um geodesic or 10 um Euclidean of the SWC root), with x, y, z in FlyWire nm; the `pre` table is the neuron's unique
# own presynaptic points from fafb_783_synapses.parquet (the presynaptic point, synapse_load step 1).
#   CB1508  data/derived/presyn_exemplars/packets_cb1508/ (7 roots requested,
#           720575940608508718 returned "no dcv or presynapses": not in the a5 cache, in_fig3 FALSE in presyn_pools_cohort.csv)
#   s-LNv_b data/derived/slnv_packets/ (720575940631973089 / CATMAID 1861 absent)
# BANDS. d = Euclidean distance from each DCV to the nearest own presynaptic point: active zone <= 200 nm, perisynaptic
#   200-1000 nm, extrasynaptic > 1000 nm.
# FUSION. omega points of data/derived/presynapse/omega_slnv_points.csv (kind == "omega"; x_fw, y_fw, z_fw = FlyWire nm after
#   the FAFB14 registration, python/presynapse/omega_slnv.py), banded by the same rule against the same presynapse set.
#   Registration is ~0.26 um median (omega_slnv_summary.json), so an omega point's active-zone call is not resolved.
# CHOICE RULE for the within-type pick (declared here, applied below):
#   CB1508: among scored roots, a CLEAN axon/dendrite split = >= 50 um of kept axon (SWC 2) AND >= 50 um of kept dendrite
#     (SWC 3) cable, and >= 90% of the kept cable's own presynapses on axon; then the smallest |axon ER_near - type ER|
#     (data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz; type value 3.07 from presyn_pools_er_by_type.csv).
#   s-LNv_b: among the 6 scored roots, the most omega (fusion) points; ties broken by |axon ER_near - type ER (1.16)|.
# OUT data/derived/presyn_exemplars/presyn_exemplar_dcv.csv.gz  (root_783, type, comp, x, y, z, d_pre_nm, band)
#     data/derived/presyn_exemplars/presyn_exemplar_pre.csv.gz  (root_783, type, x, y, z)
#     data/derived/presyn_exemplars/presyn_exemplar_omega.csv   (root_783, x, y, z, d_pre_nm, band)
#     data/derived/presyn_exemplars/presyn_exemplar_neurons.csv (one row per scored root: cable, presynapses, band counts,
#        axon ER, the rule's terms and `chosen`)
suppressPackageStartupMessages({ library(data.table) })
OUT <- "data/derived/presyn_exemplars"
SRC <- c(CB1508 = "data/derived/presyn_exemplars/packets_cb1508/detail", `s-LNv` = "data/derived/slnv_packets/detail")
AZ_NM <- 200; PERI_NM <- 1000
MIN_COMP_UM <- 50; MIN_AXON_PRE <- 0.90
band_of <- function(d) factor(ifelse(d <= AZ_NM, "az", ifelse(d <= PERI_NM, "peri", "extra")), c("az", "peri", "extra"))
nn_dist <- function(q, ref) as.numeric(RANN::nn2(as.matrix(ref[, .(x, y, z)]), as.matrix(q[, .(x, y, z)]), k = 1)$nn.dists)

er_pn <- fread("data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz", colClasses = list(character = "id"))
er_bt <- fread("data/derived/presynapse/presyn_pools_er_by_type.csv")
type_er <- function(t) er_bt[dataset == "fafb" & comp == "axon" & metric == "ER_near" & cell_type == t, ER]

dcv <- list(); pre <- list(); nr <- list()
for (ty in names(SRC)) {
  roots <- unique(sub("_dcv.csv.gz$", "", basename(list.files(SRC[[ty]], "_dcv.csv.gz$"))))
  for (r in roots) {
    d <- fread(file.path(SRC[[ty]], paste0(r, "_dcv.csv.gz")))[pool == "all"]
    p <- unique(fread(file.path(SRC[[ty]], paste0(r, "_pre.csv.gz")))[, .(x, y, z)])
    cb <- fread(file.path(SRC[[ty]], paste0(r, "_cable.csv.gz")))
    cb[, keep := as.logical(keep)]
    stopifnot(!anyDuplicated(d$dcv), nrow(p) > 0)
    d[, d_pre_nm := nn_dist(d, p)][, band := band_of(d_pre_nm)]
    dcv[[r]] <- d[, .(root_783 = r, type = ty, comp, x, y, z, d_pre_nm, band)]
    pre[[r]] <- p[, .(root_783 = r, type = ty, x, y, z)]
    k <- cb[keep == TRUE]
    e <- er_pn[dataset == "fafb" & id == r & comp == "axon"]
    nr[[r]] <- data.table(root_783 = r, type = ty, n_dcv = nrow(d), n_pre = nrow(p),
      axon_um = k[lab == 2, sum(len)], dendrite_um = k[lab == 3, sum(len)], pnl_um = k[lab %in% c(4, 7), sum(len)],
      pre_axon_share = k[lab == 2, sum(n_pre)] / max(1, k[, sum(n_pre)]),
      n_az = sum(d$band == "az"), n_peri = sum(d$band == "peri"), n_extra = sum(d$band == "extra"),
      n_az_axon = d[comp == "axon", sum(band == "az")], n_peri_axon = d[comp == "axon", sum(band == "peri")],
      n_extra_axon = d[comp == "axon", sum(band == "extra")],
      axon_ER_near = if (nrow(e)) e$ER_near else NA_real_, axon_ER_az = if (nrow(e)) e$ER_az else NA_real_,
      axon_ER_peri = if (nrow(e)) e$ER_peri else NA_real_, type_axon_ER = type_er(ty), side = if (nrow(e)) e$side else NA_character_)
  }
}
dcv <- rbindlist(dcv); pre <- rbindlist(pre); nr <- rbindlist(nr)

# fusion (omega) points of the s-LNv_b roots
om <- fread("data/derived/presynapse/omega_slnv_points.csv", colClasses = list(character = c("root_783", "neuron", "nearest_root")))
om <- om[kind == "omega" & root_783 %in% nr[type == "s-LNv", root_783], .(root_783, x = x_fw, y = y_fw, z = z_fw, location)]
om[, d_pre_nm := nn_dist(.SD, pre[root_783 == .BY$root_783]), by = root_783][, band := band_of(d_pre_nm)]
nr <- merge(nr, om[, .(n_omega = .N, n_omega_az = sum(band == "az"), n_omega_peri = sum(band == "peri"),
                       n_omega_extra = sum(band == "extra")), by = root_783], by = "root_783", all.x = TRUE)

# the rule
nr[, d_type_er := abs(axon_ER_near - type_axon_ER)]
nr[, clean_split := axon_um >= MIN_COMP_UM & dendrite_um >= MIN_COMP_UM & pre_axon_share >= MIN_AXON_PRE]
nr[, chosen := FALSE]
cb <- nr[type == "CB1508" & clean_split == TRUE][order(d_type_er)]
if (!nrow(cb)) stop("presyn_exemplar_bands: no CB1508 root passes the clean-split rule")
nr[root_783 == cb$root_783[1], chosen := TRUE]
sl <- nr[type == "s-LNv"][order(-n_omega, d_type_er)]
nr[root_783 == sl$root_783[1], chosen := TRUE]

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
fwrite(dcv, file.path(OUT, "presyn_exemplar_dcv.csv.gz"))
fwrite(pre, file.path(OUT, "presyn_exemplar_pre.csv.gz"))
fwrite(om, file.path(OUT, "presyn_exemplar_omega.csv"))
fwrite(nr[order(type, -chosen, d_type_er)], file.path(OUT, "presyn_exemplar_neurons.csv"))
print(nr[order(type, -chosen, d_type_er), .(root_783, type, side, n_dcv, n_pre, axon_um = round(axon_um), dendrite_um = round(dendrite_um),
         pnl_um = round(pnl_um), pre_axon = round(pre_axon_share, 3), axon_ER_near = round(axon_ER_near, 2), d_type_er = round(d_type_er, 3),
         clean_split, n_omega, n_az, n_peri, n_extra, chosen)])
