#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_tables.R -- antennal-lobe PN -> receptor-neuron loading,  ####
#### per T-bar site, per PN and per (PN cell type x side)             ####
########################################################################
# Track al_pn_load (AL reassessment for Figure 3).
# Laptop, from the repo root:  Rscript R/analysis/al_pn_load_tables.R
#
# INPUT (no new O2 read is needed): the per-synapse tables written ON O2 by
#   R/analysis/synapse_load_audit.R --stage compute --dataset fafb|banc
#   -> data/cache/synapse_load/synapse_load_audit_{fafb,banc}_pn_al_synapses.csv.gz (gitignored)
#   One row per AL-PN presynapse (pre-post pair, neuropil == "AL") x point kind, scored against the PN's OWN NP-DCVs:
#   10-27 pins reduced to one row per 3D detection (largest section), NP = the figure-3 flags
#   detection_np_flag_fig3final_{fafbcellcore3,banccellcore3} (cut033_20261105), the family run_final_20261107 uses
#   (synapse_load_REPORT.md section 1; per-neuron NP counts equal data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz).
#   Point: FAFB's single (presynaptic) point; BANC presyn_xyz (point == "pre"). Other inputs: the per-neuron files
#   data/derived/synapse_load/synapse_load_audit_{fafb,banc}_neurons.csv (class, cell_type, side), data/fafb/fafb_783_meta.feather,
#   data/banc/banc_888_annotations_cache.feather (fafb_cell_type, partner annotation), data/derived/presynapse/presyn_pools_cohort.csv
#   (the phase-1 soma-DCV-rich cell-type call, one rule in both datasets).
#
# DEFINITIONS (binding, synapse_load_REPORT.md section 4):
#   band 1 = own NP-DCVs within 200 nm of the presynaptic point (b1_np); 100 / 300 nm cut sensitivities (n100_np,
#   n300_np); b1_np_thin = 50% random thinning (detection-recall control).
#   UNIT = T-bar site: al_tbar_sites() (complete linkage, all members within 200 nm) over ALL of a PN's AL presynapse
#   rows (every partner, identified or not, as synapse_load_audit.R). Site band-1 count = the count at the site's MEDOID
#   pair point (the pair point nearest the site centroid): one integer per T-bar (b1_med; also n100_med, n300_med,
#   thin_med). b1_mean_id = the phase-1 site score (mean over the site's RN/PN/LN pairs), kept as a sensitivity.
#   Partner classes: RN = ORN + HRN + TRN, PN, LN (cell_class); other_id = an annotated non-AL neuron; unid = a post
#   id absent from the dataset's annotation table (BANC: unproofread fragments).
#   Site class: "RN" if any partner is an RN; "PNLN" if no RN partner and >= 1 PN or LN partner; else "none"
#   (excluded from the contrast). Polyady = distinct partners at the site (tbar_n_partners, all partners) and
#   identified partners (n_part_id).
#   PN inclusion for pooled folds: >= 30 AL presynapse rows (MIN_SYN, as 3j and synapse_load). Tables keep every PN.
#   CELL TYPE: FAFB cell_type; BANC fafb_cell_type ("auto:" prefix stripped), falling back to cell_type; connectivity
#   suffixes `_[a-z]` pooled (no AL PN type carries one).
#
# OUTPUTS
#   data/cache/al_pn_load/al_pn_load_sites_{fafb,banc}.csv.gz      one row per T-bar site (gitignored cache)
#   data/derived/al_pn_load/al_pn_load_pn.csv                      one row per PN (both datasets)
#   data/derived/al_pn_load/al_pn_load_type_side.csv               one row per PN cell type x side x dataset
#   data/derived/al_pn_load/al_pn_load_completeness.csv            partner annotation completeness per dataset x PN side
#   data/derived/al_pn_load/al_pn_load_rn_per_glomerulus.csv       RN neurons per RN type x side x dataset (annotation check)
suppressMessages({ library(dplyr); library(arrow); library(data.table) })
source("R/process/synapse_dcv_load.R")
OUT <- "data/derived/al_pn_load"; CACHE <- "data/cache/al_pn_load"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)
IN <- "data/cache/synapse_load"
MIN_SYN <- 30L
AL_CLASSES <- c(ORN = "olfactory_receptor_neuron", HRN = "hygrosensory_receptor_neuron",
                TRN = "thermosensory_receptor_neuron", PN = "antennal_lobe_projection_neuron",
                LN = "antennal_lobe_local_neuron")
.pool <- function(x) sub("_[a-z]$", "", sub("^auto:", "", x))

# ---- annotation tables (all neurons; used for partner identity) -------------------------------------------------------
fm <- arrow::read_feather("data/fafb/fafb_783_meta.feather", col_select = c("fafb_783_id", "cell_class", "cell_type", "side"))
fm <- data.table(id = as.character(fm$fafb_783_id), cell_class = fm$cell_class, rn_type = fm$cell_type, side = fm$side)
bm <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather",
                          col_select = c("root_id", "cell_class", "cell_type", "fafb_cell_type", "side"))
bm <- data.table(id = as.character(bm$root_id), cell_class = bm$cell_class, rn_type = bm$cell_type,
                 fafb_cell_type = bm$fafb_cell_type, side = bm$side)
fm <- unique(fm, by = "id"); bm <- unique(bm, by = "id")
META <- list(fafb = fm, banc = bm)

neu <- rbindlist(lapply(c("fafb", "banc"), function(d) {
  n <- fread(sprintf("data/derived/synapse_load/synapse_load_audit_%s_neurons.csv", d), colClasses = list(character = "id"))
  n[, dataset := d]
  if (d == "banc") n[, fafb_cell_type := bm$fafb_cell_type[match(id, bm$id)]] else n[, fafb_cell_type := cell_type]
  n
}), fill = TRUE)
neu[, type := .pool(ifelse(is.na(fafb_cell_type) | fafb_cell_type == "", cell_type, fafb_cell_type))]
coh <- fread("data/derived/presynapse/presyn_pools_cohort.csv", colClasses = list(character = "id"))
rich_types <- coh[dcv_rich_type == TRUE, .(dataset, type = .pool(cell_type))] |> unique()
neu[, dcv_rich_type := paste(dataset, type) %in% paste(rich_types$dataset, rich_types$type)]

# ---- per site --------------------------------------------------------------------------------------------------------
cols <- c("pre", "post", "post_class", "point", "x", "y", "z", "dnn_np", "b1_np", "b2_np", "n100_np", "n300_np",
          "b1_np_thin", "btrunc_np")
site_tabs <- list(); pair_tabs <- list()
for (d in c("fafb", "banc")) {
  f <- file.path(IN, sprintf("synapse_load_audit_%s_pn_al_synapses.csv.gz", d))
  s <- fread(f, select = cols, colClasses = list(character = c("pre", "post", "post_class", "point")))
  s <- s[point == (if (d == "fafb") "row" else "pre")]
  M <- META[[d]]
  s[, partner := fifelse(post_class %in% c("RN", "PN", "LN"), post_class, fifelse(post %in% M$id, "other_id", "unid"))]
  s[, post_rn_kind := names(AL_CLASSES)[match(M$cell_class[match(post, M$id)], AL_CLASSES)]]
  s[, post_side := M$side[match(post, M$id)]]
  message(d, ": ", nrow(s), " PN AL presynapse rows from ", uniqueN(s$pre), " PNs; partners ",
          paste(names(table(s$partner)), table(s$partner), collapse = ", "))
  t0 <- Sys.time()
  s <- as.data.table(al_tbar_sites(as.data.frame(s), cut_nm = F3R_AZ_NM))
  message(d, ": T-bar sites ", uniqueN(s$tbar_id), " in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
  # medoid pair point of each site (nearest the centroid)
  s[, `:=`(cx = mean(x), cy = mean(y), cz = mean(z)), by = tbar_id]
  s[, dc := sqrt((x - cx)^2 + (y - cy)^2 + (z - cz)^2)]
  setorder(s, tbar_id, dc)
  st <- s[, .(n_rows = .N, n_partners = uniqueN(post), n_part_id = uniqueN(post[partner != "unid"]),
              n_rn_rows = sum(partner == "RN"), n_pn_rows = sum(partner == "PN"), n_ln_rows = sum(partner == "LN"),
              n_oth_rows = sum(partner == "other_id"), n_unid_rows = sum(partner == "unid"),
              rn_kinds = paste(sort(unique(na.omit(post_rn_kind[partner == "RN"]))), collapse = "+"),
              b1_med = b1_np[1], b2_med = b2_np[1], n100_med = n100_np[1], n300_med = n300_np[1], thin_med = b1_np_thin[1],
              dnn_med = dnn_np[1], trunc_med = btrunc_np[1],
              b1_mean_id = if (any(partner %in% c("RN", "PN", "LN"))) mean(b1_np[partner %in% c("RN", "PN", "LN")]) else NA_real_,
              x = cx[1], y = cy[1], z = cz[1]), by = .(pre, tbar_id)]
  st[, site_class := fifelse(n_rn_rows > 0, "RN", fifelse(n_pn_rows + n_ln_rows > 0, "PNLN", "none"))]
  st[, dataset := d]
  fwrite(st, file.path(CACHE, sprintf("al_pn_load_sites_%s.csv.gz", d)))
  site_tabs[[d]] <- st
  pair_tabs[[d]] <- s[, .(dataset = d, pre, post, partner, post_rn_kind, post_side, b1_np)]
}
sites <- rbindlist(site_tabs); pairs <- rbindlist(pair_tabs)

# ---- per PN ----------------------------------------------------------------------------------------------------------
pn_meta <- neu[class == "PN", .(dataset, pre = id, cell_type, type, side, dcv_rich_type, n_det_np, cable_um)]
pr <- pairs[, .(rows_al = .N, rows_rn = sum(partner == "RN"), rows_pn = sum(partner == "PN"), rows_ln = sum(partner == "LN"),
                rows_other_id = sum(partner == "other_id"), rows_unid = sum(partner == "unid"),
                rows_orn = sum(post_rn_kind %in% "ORN"), rows_hrn = sum(post_rn_kind %in% "HRN"), rows_trn = sum(post_rn_kind %in% "TRN"),
                rn_partners = uniqueN(post[partner == "RN"])), by = .(dataset, pre)]
ps <- sites[, .(sites_all = .N, sites_rn = sum(site_class == "RN"), sites_pnln = sum(site_class == "PNLN"),
                b1_sum_rn = sum(b1_med[site_class == "RN"]), b1_sum_pnln = sum(b1_med[site_class == "PNLN"]),
                b1_mean_rn = mean(b1_med[site_class == "RN"]), b1_mean_pnln = mean(b1_med[site_class == "PNLN"]),
                occ_rn = mean(b1_med[site_class == "RN"] >= 1), occ_pnln = mean(b1_med[site_class == "PNLN"] >= 1),
                polyady_rn = mean(n_partners[site_class == "RN"]), polyady_pnln = mean(n_partners[site_class == "PNLN"]),
                polyady_id_rn = mean(n_part_id[site_class == "RN"]), polyady_id_pnln = mean(n_part_id[site_class == "PNLN"]),
                b1_mean_all = mean(b1_med)), by = .(dataset, pre)]
pn <- merge(pn_meta, merge(pr, ps, by = c("dataset", "pre"), all = TRUE), by = c("dataset", "pre"), all.x = TRUE)
for (v in c("rows_al", "rows_rn", "sites_all", "sites_rn", "sites_pnln")) pn[is.na(get(v)), (v) := 0L]
pn[, included := rows_al >= MIN_SYN]
pn[, log2_fold := log2(b1_mean_rn / b1_mean_pnln)]
fwrite(pn, file.path(OUT, "al_pn_load_pn.csv"))

# ---- per PN cell type x side -----------------------------------------------------------------------------------------
st2 <- merge(sites, pn[, .(dataset, pre, type, side, included)], by = c("dataset", "pre"))
ts <- st2[included == TRUE & site_class != "none", .(
  n_pn = uniqueN(pre), n_pn_rn = uniqueN(pre[site_class == "RN"]),
  sites_rn = sum(site_class == "RN"), sites_pnln = sum(site_class == "PNLN"),
  b1_mean_rn = mean(b1_med[site_class == "RN"]), b1_mean_pnln = mean(b1_med[site_class == "PNLN"]),
  occ_rn = mean(b1_med[site_class == "RN"] >= 1), occ_pnln = mean(b1_med[site_class == "PNLN"] >= 1),
  polyady_rn = mean(n_partners[site_class == "RN"]), polyady_pnln = mean(n_partners[site_class == "PNLN"])),
  by = .(dataset, type, side)]
ts[, log2_fold := log2((b1_mean_rn * sites_rn + 0.5) / sites_rn) - log2((b1_mean_pnln * sites_pnln + 0.5) / sites_pnln)]
ts <- merge(ts, pn[, .(rows_rn_type = sum(rows_rn), rows_al_type = sum(rows_al), dcv_rich_type = any(dcv_rich_type)),
                   by = .(dataset, type, side)], by = c("dataset", "type", "side"), all.x = TRUE)
setorder(ts, dataset, type, side)
fwrite(ts, file.path(OUT, "al_pn_load_type_side.csv"))

# ---- completeness: partner annotation per dataset x PN side ------------------------------------------------------------
pp <- merge(pairs, pn[, .(dataset, pre, side, included)], by = c("dataset", "pre"))
cm <- pp[, .(n_pn = uniqueN(pre), rows = .N, share_rn = mean(partner == "RN"), share_pn = mean(partner == "PN"),
             share_ln = mean(partner == "LN"), share_other_id = mean(partner == "other_id"), share_unid = mean(partner == "unid"),
             rn_rows = sum(partner == "RN"), rn_rows_ipsi = sum(partner == "RN" & !is.na(post_side) & post_side == side),
             rn_partners = uniqueN(post[partner == "RN"])), by = .(dataset, pn_side = side)]
cm2 <- pn[, .(median_rows_rn_per_pn = as.numeric(stats::median(rows_rn)), median_sites_rn_per_pn = as.numeric(stats::median(sites_rn)),
              pn_with_ge10_rn_sites = sum(sites_rn >= 10)), by = .(dataset, pn_side = side)]
cm <- merge(cm, cm2, by = c("dataset", "pn_side"))
fwrite(cm, file.path(OUT, "al_pn_load_completeness.csv"))
rn_all <- rbindlist(lapply(c("fafb", "banc"), function(d) {
  M <- META[[d]]; k <- names(AL_CLASSES)[match(M$cell_class, AL_CLASSES)]
  M[k %in% c("ORN", "HRN", "TRN"), .(n_rn = .N), by = .(rn_type, side)][, dataset := d]
}))
rn_w <- dcast(rn_all, rn_type ~ dataset + side, value.var = "n_rn", fill = 0)
fwrite(rn_w, file.path(OUT, "al_pn_load_rn_per_glomerulus.csv"))

# ---- console summary ---------------------------------------------------------------------------------------------------
print(sites[, .(sites = .N, rn = sum(site_class == "RN"), pnln = sum(site_class == "PNLN"), none = sum(site_class == "none"),
                mean_partners = mean(n_partners)), by = dataset])
print(cm)
print(pn[included == TRUE, .(n_pn = .N, med_sites_rn = as.numeric(median(sites_rn)), ge10 = sum(sites_rn >= 10), ge20 = sum(sites_rn >= 20),
                             dcv_rich_pn = sum(dcv_rich_type)), by = .(dataset, side)])
