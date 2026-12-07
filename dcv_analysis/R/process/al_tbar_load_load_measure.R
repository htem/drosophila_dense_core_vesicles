#!/usr/bin/env Rscript
########################################################################
#### al_tbar_load_load_measure.R -- figure 3 row 4: the CONTINUOUS  ####
#### synapse load at every T-bar site of every AL projection neuron ####
#### (all neuropils), with compartment and partner cell types (O2)  ####
########################################################################
# BINDING DEFINITION: a continuous measure; the DCV load for a cell type is the mean/median of the per presynaptic
# connection loads, each load the sum of exp(-d/250 nm), used for connectivity questions including within the AL:
#   site  = T-bar site, al_tbar_sites() (complete linkage 200 nm) over ALL of the PN's presynapse rows (every neuropil),
#           scored at its MEDOID pair point (the pair point nearest the site centroid), as al_pn_load_tables.R / al_tbar_load.
#   load  = sum_j exp(-d_sj / 250 nm) over the PN's OWN NP-DCVs j (triage NP-DCV call; f3r_read_detections), the k = 256
#           nearest (synapse_dcv_load convention; trunc_nm = distance of the 256th). Sensitivities: lambda 500 and
#           1000 nm, and the count within 1 um. load_250 is also split by band: DCVs <= 200 nm (active zone, l250_az),
#           200-1000 nm (perisynaptic, l250_peri), > 1000 nm within the 256 (l250_far); l250_az + l250_peri + l250_far = load_250.
#   compartment = label of the nearest node of the PN's split SWC (2 axon, 3 dendrite, 4 / 7 primary neurite + linker,
#           1 soma); FAFB data/fafb/swc_cache/<id>.swc, BANC banc_banc_space_split_swc/<id>_split.swc (nm). NA when absent.
#   partners: every post id at the site, classed RN (ORN+HRN+TRN) / PN / LN / CN / other_id / unid and typed (FAFB
#           cell_type; BANC fafb_cell_type else cell_type; "auto:" and connectivity suffix "_[a-z]" pooled).
# POINTS: FAFB's single row point (presynaptic; F3R_FAFB_POINT); BANC presyn_xyz.
#
#   Rscript R/process/al_tbar_load_load_measure.R --dataset fafb|banc --out DIR [--exemplar id1,id2,...]
#   -> DIR/al_tbar_load_load_sites_<ds>.csv.gz      one row per T-bar site of every AL PN (all neuropils)
#      DIR/al_tbar_load_load_partners_<ds>.csv.gz   one row per site x partner cell type (n rows, partner class)
#      DIR/al_tbar_load_load_neurons_<ds>.csv       per PN: NP-DCVs, rows, sites, SWC found / labelled
#      DIR/al_tbar_load_load_exemplar_dcv_<ds>.csv.gz  own NP-DCV positions of the --exemplar roots (for the 3d render)
source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
suppressMessages({ library(dplyr); library(arrow); library(data.table) })
source("R/process/synapse_dcv_load.R")
args <- commandArgs(trailingOnly = TRUE)
.arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
DS <- .arg("dataset", "fafb"); OUT <- .arg("out", "out"); EXID <- strsplit(.arg("exemplar", ""), ",")[[1]]
TEST_N <- as.integer(.arg("test-n", "0"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
AL_CLASSES <- c(ORN = "olfactory_receptor_neuron", HRN = "hygrosensory_receptor_neuron",
                TRN = "thermosensory_receptor_neuron", PN = "antennal_lobe_projection_neuron",
                LN = "antennal_lobe_local_neuron", CN = "antennal_lobe_centrifugal_neuron")
RN <- c("ORN", "HRN", "TRN"); LAMBDA <- c(250, 500, 1000); K <- 256L
SWC <- if (DS == "fafb") c(Sys.getenv("F3R_FAFB_SWC", "data/fafb/swc_cache")) else
  c(dcv_connectome_path("banc/banc_888/banc_banc_space_split_swc"))
t0 <- Sys.time(); .t <- function() round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
.pool <- function(x) sub("_[a-z]$", "", sub("^auto:", "", x))
p <- f3r_paths(DS)
cols <- c(p$meta_id, "cell_class", "cell_type", "side", if (DS == "banc") "fafb_cell_type")
meta <- as.data.table(arrow::read_feather(p$meta, col_select = dplyr::all_of(cols)))
setnames(meta, p$meta_id, "id"); meta[, id := as.character(id)]; meta <- unique(meta, by = "id")
meta[, kind := names(AL_CLASSES)[match(cell_class, AL_CLASSES)]]
meta[, class := fifelse(kind %in% RN, "RN", kind)]
meta[, type := .pool(if (DS == "banc") fifelse(is.na(fafb_cell_type) | fafb_cell_type == "", cell_type, fafb_cell_type) else cell_type)]
pn_ids <- meta[class == "PN", id]
if (TEST_N > 0) pn_ids <- union(head(pn_ids, TEST_N), intersect(EXID, pn_ids))
message(DS, ": ", length(pn_ids), " AL PNs")

det <- as.data.table(f3r_read_detections(DS, pn_ids, np = TRUE))
message(.t(), " min: ", nrow(det), " NP-DCVs on ", uniqueN(det$root), " PNs")
syn <- as.data.table(f3r_read_synapses(DS, pn_ids, point = "pre"))
message(.t(), " min: ", nrow(syn), " presynapse rows (all neuropils) from ", uniqueN(syn$pre), " PNs")
syn[, post_class := fifelse(post %in% meta$id, fcoalesce(meta$class[match(post, meta$id)], "other_id"), "unid")]
syn[, post_type := fifelse(post_class == "unid", NA_character_, meta$type[match(post, meta$id)])]
syn <- as.data.table(al_tbar_sites(as.data.frame(syn), cut_nm = F3R_AZ_NM))
syn[, `:=`(cx = mean(x), cy = mean(y), cz = mean(z)), by = tbar_id]
syn[, dc := sqrt((x - cx)^2 + (y - cy)^2 + (z - cz)^2)]
setorder(syn, tbar_id, dc)
message(.t(), " min: ", uniqueN(syn$tbar_id), " T-bar sites")
.mode <- function(v) { u <- unique(v); u[which.max(tabulate(match(v, u)))] }
st <- syn[, .(n_rows = .N, n_partners = uniqueN(post), n_part_id = uniqueN(post[post_class != "unid"]),
              n_rn_rows = sum(post_class == "RN"), n_pn_rows = sum(post_class == "PN"), n_ln_rows = sum(post_class == "LN"),
              n_cn_rows = sum(post_class == "CN"), n_oth_rows = sum(post_class == "other_id"), n_unid_rows = sum(post_class == "unid"),
              neuropil = .mode(neuropil), x = x[1], y = y[1], z = z[1]), by = .(pre, tbar_id)]
pt <- syn[post_class != "unid", .(n_rows = .N), by = .(pre, tbar_id, post_type, post_class)]

# ---- loads at the medoid: own NP-DCVs, k = 256 nearest -----------------------------------------------------------------
nL <- length(LAMBDA); M <- matrix(0, nrow(st), nL + 5); trunc <- rep(NA_real_, nrow(st)); nown <- integer(nrow(st))
ix_by <- split(seq_len(nrow(st)), st$pre); det_by <- split(seq_len(nrow(det)), det$root)
for (id in names(ix_by)) {
  i <- ix_by[[id]]; j <- det_by[[id]]; if (is.null(j)) next
  D <- as.matrix(det[j, .(x, y, z)]); kk <- min(K, nrow(D))
  nn <- nabor::knn(D, as.matrix(st[i, .(x, y, z)]), k = kk); d <- nn$nn.dists
  for (l in seq_len(nL)) M[i, l] <- rowSums(exp(-d / LAMBDA[l]))
  e <- exp(-d / 250)
  M[i, nL + 1] <- rowSums(e * (d <= 200)); M[i, nL + 2] <- rowSums(e * (d > 200 & d <= 1000)); M[i, nL + 3] <- rowSums(e * (d > 1000))
  M[i, nL + 4] <- rowSums(d <= 200); M[i, nL + 5] <- rowSums(d <= 1000)
  trunc[i] <- d[, kk]; nown[i] <- nrow(D)
}
for (l in seq_len(nL)) set(st, j = paste0("load_", LAMBDA[l]), value = M[, l])
set(st, j = "l250_az", value = M[, nL + 1]); set(st, j = "l250_peri", value = M[, nL + 2]); set(st, j = "l250_far", value = M[, nL + 3])
set(st, j = "n_200", value = as.integer(M[, nL + 4])); set(st, j = "n_1000", value = as.integer(M[, nL + 5]))
st[, trunc_nm := trunc]; st[, n_own := nown]
st[, band_truncated := is.finite(trunc_nm) & trunc_nm <= 1000 & n_own > K]
message(.t(), " min: loads scored")

# ---- compartment from the split SWC ---------------------------------------------------------------------------------
swc_of <- function(id) { f <- as.vector(outer(SWC, paste0(id, c(".swc", "_split.swc")), file.path)); f[file.exists(f)][1] }
st[, comp_lab := NA_integer_]; st[, comp_offset_nm := NA_real_]
ns <- rbindlist(lapply(names(ix_by), function(id) {
  f <- swc_of(id); i <- ix_by[[id]]
  if (is.na(f)) return(data.table(id = id, swc = NA_character_, labelled = FALSE))
  sw <- tryCatch(as.data.table(utils::read.table(f, comment.char = "#", col.names = c("n", "lab", "x", "y", "z", "r", "p"))), error = function(e) NULL)
  if (is.null(sw) || !nrow(sw)) return(data.table(id = id, swc = f, labelled = FALSE))
  sw <- swc_prune_table(sw, c("n", "x", "y", "z", "p"))
  nn <- nabor::knn(as.matrix(sw[, .(x, y, z)]), as.matrix(st[i, .(x, y, z)]), k = 1)
  set(st, i, "comp_lab", as.integer(sw$lab[nn$nn.idx[, 1]])); set(st, i, "comp_offset_nm", nn$nn.dists[, 1])
  data.table(id = id, swc = f, labelled = any(sw$lab %in% c(2L, 3L)))
}))
st[, comp := fcase(comp_lab == 2L, "axon", comp_lab == 3L, "dendrite", comp_lab %in% c(4L, 7L), "pnl", comp_lab == 1L, "soma",
                   default = NA_character_)]
message(.t(), " min: compartments; sites by comp: ", paste(names(table(st$comp, useNA = "ifany")), table(st$comp, useNA = "ifany"), collapse = ", "))
st[, dataset := DS]; pt[, dataset := DS]
fwrite(st, file.path(OUT, sprintf("al_tbar_load_load_sites_%s.csv.gz", DS)))
fwrite(pt, file.path(OUT, sprintf("al_tbar_load_load_partners_%s.csv.gz", DS)))
nu <- merge(data.table(id = pn_ids), det[, .(n_np = .N), by = .(id = root)], by = "id", all.x = TRUE)
nu <- merge(nu, syn[, .(rows = .N, rows_al = sum(neuropil %in% "AL")), by = .(id = pre)], by = "id", all.x = TRUE)
nu <- merge(nu, st[, .(sites = .N, sites_al = sum(neuropil %in% "AL"), sites_dend = sum(comp %in% "dendrite"), sites_axon = sum(comp %in% "axon")),
                   by = .(id = pre)], by = "id", all.x = TRUE)
nu <- merge(nu, ns, by = "id", all.x = TRUE)
nu <- merge(nu, meta[, .(id, cell_type, type, side)], by = "id", all.x = TRUE); nu[, dataset := DS]
fwrite(nu, file.path(OUT, sprintf("al_tbar_load_load_neurons_%s.csv", DS)))
if (length(EXID) && any(EXID %in% det$root))
  fwrite(det[root %in% EXID, .(root, group_id, x, y, z)], file.path(OUT, sprintf("al_tbar_load_load_exemplar_dcv_%s.csv.gz", DS)))
message(.t(), " min: done; ", nrow(st), " sites, ", nrow(pt), " site x partner-type rows")
