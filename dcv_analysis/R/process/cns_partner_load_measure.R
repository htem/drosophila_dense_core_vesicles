########################################################################
#### cns_partner_load_measure.R -- band-1 / band-2 NP-DCV load of every T-bar ####
#### site of every DCV-rich neuron, by partner cell type and class  ####
########################################################################
#
# QUESTION. How widespread across the CNS is "loading some synapses and not others"? This producer measures, for each
# neuron of a soma DCV-rich CELL TYPE, how many of its own NP-DCVs sit at each of its T-bar sites, and tabulates those
# site values by the partner CELL TYPE (and partner class) each site contacts. The statistics are in
# R/analysis/cns_partner_load_partner_load.R. ONE CODE PATH, `dataset` A PARAMETER.
#
# DEFINITION (binding; R/process/synapse_dcv_load.R, which this sources and does not change):
#   d = 3D distance from a pre-post row's PRESYNAPTIC point (FAFB x,y,z; BANC presyn_x/y/z x 16,16,45 nm) to each OWN
#   NP-DCV (largest section). Band 1 "loads this synapse" (active zone) = #{d <= 200 nm}; band 2 perisynaptic =
#   #{200 < d <= 1000 nm}, never pooled with band 1; 100 / 300 nm cut sensitivities; 50% random thinning of the
#   neuron's NP-DCVs (seeded per neuron) as the detection-recall control.
#   UNIT = T-bar site: al_tbar_sites() (complete linkage, 200 nm) over ALL of the neuron's pre-post rows. A site's value
#   is the mean over its rows (as synapse_load_audit.R scores sites); its occupancy is "most rows have >= 1 band-1 DCV";
#   its polyady is the number of distinct posts (identified or not); its compartment is the pre_label (synapse table
#   column, axon / dendrite, as S11 used) held by >= half its rows.
#   PARTNERS: a site counts ONCE for each distinct identified partner cell type it contacts (connectivity types `_[a-z]`
#   pooled: a cell type is the unit). FAFB key = pooled cell_type; BANC key = pooled fafb_cell_type where it
#   exists (the verified join column), else pooled BANC cell_type (nerve-cord types). Unidentified = no type.
#   CLASSES (per site, so a site is never counted twice within a family): same type as the presynaptic neuron vs other
#   identified; sensory partner (super_class sensory*, or flow afferent) vs non-sensory identified; DCV-rich partner
#   type vs DCV-poor (type-level soma call, the cohort's rule; sensory/no-soma types have no call). Values *_only, mixed.
#   Nothing positional is permuted or matched (a network-level question).
#
# STAGES
#   lookup  (local; R/startup/load_light.R)  Rscript R/process/cns_partner_load_measure.R lookup
#           -> data/derived/cns_partner_load/cns_partner_load_lookup_{fafb,banc}.csv.gz: id -> partner key, native type, super_class,
#              flow, side, sensory, type DCV-rich call (NA if the type has no soma density).
#   prep    (O2)  F3R_WORK=./work Rscript cns_partner_load_measure.R prep <ds>  -> $F3R_WORK/<ds>_syn.parquet (cohort pre rows:
#           pre, post, x, y, z nm, pre_label). The NP-DCV positions come from the presyn_pools prep stage, run unchanged
#           before it (Rscript presyn_pools_measure.R prep <ds> -> $F3R_WORK/<ds>_det.parquet), so the NP population is
#           byte-for-byte that of presyn_pools (the triage NP-DCV call, settings/np_dcv_source.csv). Local smoke test only:
#           F3R_CNS_DET_LOCAL=1 writes <ds>_det.parquet from a local FAFB NP table (a sensitivity, warned).
#   measure (O2)  Rscript cns_partner_load_measure.R measure <ds> <task> <ntask> -> $F3R_WORK/<ds>_{partner,class,status}_<task>.csv.gz
#   merge   (O2)  Rscript cns_partner_load_measure.R merge <ds> -> $F3R_WORK/cns_partner_load_{partner,class,status}_<ds>.csv.gz
#           (copied by hand to data/derived/cns_partner_load/)
#
# COHORT: data/derived/presynapse/presyn_pools_cohort.csv rows with dcv_rich_type TRUE (soma DCV-rich pooled cell types, >= 100
#   NP-DCVs; R/process/presyn_pools_measure.R cohort). FAFB figure-3-only neurons of non-rich types are not measured.
#
# OUTPUT COLUMNS (partner and class tables; one row per pre x comp x key x polyady bin 1/2/3+):
#   n_sites, n_rows, s_b1, ss_b1 (sum, sum of squares of site band-1 mean count), s_occ (sites occupied), s_b2, ss_b2,
#   s_b100, s_b300 (cut sensitivities), s_b1t, ss_b1t (50% thinned), s_npart (sum of polyady). Partner rows also carry
#   the special keys __ALL__ (every site of the compartment) and __IDENT__ (sites with >= 1 identified partner).
#   The partner table keeps pre x comp x key combinations with >= 5 sites in total (over polyady bins).

source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else ""
WORK <- Sys.getenv("F3R_WORK", "f3r_work")
COHORT <- Sys.getenv("F3R_COHORT", "data/derived/presynapse/presyn_pools_cohort.csv")
# F3R_NEUROPIL = 1 (AL circuit panel) also keeps the synapse table's neuropil label in <ds>_syn.parquet.
NEUROPIL <- identical(Sys.getenv("F3R_NEUROPIL", "0"), "1")
LOOKUP_DIR <- Sys.getenv("F3R_CNS_LOOKUP", "data/derived/cns_partner_load")
HELPER <- Sys.getenv("F3R_HELPER", "R/process/synapse_dcv_load.R")
CN <- dcv_connectomes_root()
SYN <- list(fafb = Sys.getenv("F3R_FAFB_SYN", file.path(CN, "fafb", "fafb_783_synapses.parquet")),
            banc = Sys.getenv("F3R_BANC_SYN", file.path(CN, "banc", "banc_888", "banc_888_synapses_v3_enriched.parquet")))
BANC_SYN_VOX <- c(16, 16, 45)
MIN_SITES_KEEP <- 5L
pool <- function(x) sub("_[a-z]$", "", x)

# ------------------------------------------------------------------------------------------------------------- lookup
if (stage == "lookup") {
  suppressMessages(source("R/startup/load_light.R"))
  dir.create(LOOKUP_DIR, showWarnings = FALSE, recursive = TRUE)
  thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
  blank <- function(x) { x <- as.character(x); x[is.na(x) | !nzchar(trimws(x))] <- NA_character_; x }
  rich_tab <- function(id, ctype, dens, cut) {
    d <- data.frame(ctype = ctype, dens = dens)[!is.na(ctype), ]
    a <- stats::aggregate(dens ~ ctype, d, function(v) stats::median(v, na.rm = TRUE), na.action = na.pass)
    a$rich <- ifelse(is.na(a$dens), NA, a$dens > cut)
    a
  }
  is_sens <- function(sc, flow) (!is.na(sc) & grepl("^sensory", sc)) | (!is.na(flow) & flow == "afferent")
  # FAFB: types and classes from the meta feather (every id); the DCV-rich call from fafb.meta's soma density per pooled
  # type, exactly as the cohort stage of presyn_pools_measure.R makes it.
  fm <- as.data.frame(arrow::read_feather("data/fafb/fafb_783_meta.feather",
                                          col_select = c("fafb_783_id", "cell_type", "super_class", "flow", "side")))
  fm$id <- as.character(fm$fafb_783_id); fm$native <- pool(blank(fm$cell_type)); fm$key <- fm$native
  fl <- fafb.meta |> dplyr::mutate(ctype = pool(blank(cell_type)))
  # the DCV-rich call is on soma NP-DCV density
  .rf <- dcv_rich_cut("fafb", thr); .rb <- dcv_rich_cut("banc", thr)
  fr <- rich_tab(fl$root_783, fl$ctype, fl[[.rf$col]], .rf$cut)
  fm$rich <- fr$rich[match(fm$native, fr$ctype)]
  fm$sensory <- is_sens(fm$super_class, fm$flow)
  fo <- fm[, c("id", "key", "native", "super_class", "flow", "side", "sensory", "rich")]
  # BANC: the annotation cache (root_id = banc_888 root, the synapse table's id); key = pooled fafb_cell_type, else
  # pooled cell_type. DCV-rich call from banc.dcv per pooled NATIVE cell_type (the cohort's rule).
  ac <- as.data.frame(arrow::read_feather("data/banc/banc_888_annotations_cache.feather",
                                          col_select = c("root_id", "cell_type", "fafb_cell_type", "super_class", "flow", "side")))
  ac$id <- as.character(ac$root_id); stopifnot(!any(grepl("e\\+|\\.", ac$id)))
  ac$native <- pool(blank(ac$cell_type)); ft <- pool(blank(ac$fafb_cell_type))
  ac$key <- ifelse(!is.na(ft), ft, ac$native)
  bl <- banc.dcv |> dplyr::mutate(ctype = pool(blank(cell_type)))
  br <- rich_tab(bl$banc_888_id, bl$ctype, bl[[.rb$col]], .rb$cut)
  ac$rich <- br$rich[match(ac$native, br$ctype)]
  ac$super_class[ac$super_class %in% "ascending_visceral_circulatory"] <- "visceral_circulatory"
  ac$sensory <- is_sens(ac$super_class, ac$flow)
  ao <- ac[!duplicated(ac$id), c("id", "key", "native", "super_class", "flow", "side", "sensory", "rich")]
  for (ds in c("fafb", "banc")) {
    o <- if (ds == "fafb") fo else ao
    f <- file.path(LOOKUP_DIR, sprintf("cns_partner_load_lookup_%s.csv.gz", ds))
    data.table::fwrite(o, f)
    message(sprintf("lookup %s: %d ids, %d typed (%.1f%%), %d types, %d types with a DCV-rich call (%d rich), %d sensory ids",
                    ds, nrow(o), sum(!is.na(o$key)), 100 * mean(!is.na(o$key)), data.table::uniqueN(o$key[!is.na(o$key)]),
                    data.table::uniqueN(o$native[!is.na(o$rich)]), data.table::uniqueN(o$native[o$rich %in% TRUE]),
                    sum(o$sensory)))
  }
  quit(save = "no")
}

suppressPackageStartupMessages({ library(data.table); library(arrow) })
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
cohort_ids <- function(ds) {
  co <- data.table::fread(COHORT, colClasses = c(id = "character"))
  sort(unique(co[dataset == ds & dcv_rich_type == TRUE]$id))
}

# --------------------------------------------------------------------------------------------------------------- prep
if (stage == "prep") {
  ds <- args[2]; ids <- cohort_ids(ds)
  message(sprintf("prep %s: %d DCV-rich-type cohort neurons", ds, length(ids)))
  if (ds == "fafb") {
    q <- arrow::open_dataset(SYN$fafb) |> dplyr::filter(pre %in% ids) |>
      dplyr::select(pre, post, x, y, z, pre_label, dplyr::any_of(if (NEUROPIL) "neuropil" else character()))
    s <- data.table::as.data.table(dplyr::collect(q))
    s[, `:=`(x = as.numeric(x), y = as.numeric(y), z = as.numeric(z))]
  } else {
    q <- arrow::open_dataset(SYN$banc) |> dplyr::filter(pre_root_id %in% ids) |>
      dplyr::select(pre_root_id, post_root_id, presyn_x, presyn_y, presyn_z, pre_label, dplyr::any_of(if (NEUROPIL) "neuropil" else character()))
    s <- data.table::as.data.table(dplyr::collect(q))
    s <- s[, c(list(pre = as.character(pre_root_id), post = as.character(post_root_id),
               x = as.numeric(presyn_x) * BANC_SYN_VOX[1], y = as.numeric(presyn_y) * BANC_SYN_VOX[2],
               z = as.numeric(presyn_z) * BANC_SYN_VOX[3], pre_label = pre_label), if (NEUROPIL) list(neuropil = neuropil))]
  }
  s <- s[pre != post]
  source("R/startup/syn_label_swc.R")   # DCV_SYN_LABEL=swc: BANC labels from the split skeletons in use, not the published table's
  if (syn_label_swc_on(ds)) s[, pre_label := syn_label_from_swc(s, file.path(CN, "banc", "banc_888", "banc_banc_space_split_swc"),
                                                                log = file.path(WORK, sprintf("%s_syn_label_agreement.csv", ds)))]
  data.table::setkey(s, pre)
  arrow::write_parquet(s, file.path(WORK, sprintf("%s_syn.parquet", ds)))
  message(sprintf("prep %s: %s pre-post rows on %d neurons; pre_label shares: %s", ds, format(nrow(s), big.mark = ","),
                  data.table::uniqueN(s$pre), paste(names(table(s$pre_label)), round(prop.table(table(s$pre_label)), 3),
                                                    collapse = " ")))
  if (Sys.getenv("F3R_CNS_DET_LOCAL", "") == "1") {
    source(HELPER)
    d <- data.table::as.data.table(f3r_read_detections(ds, ids, source = "local"))[, .(root, x, y, z)]
    data.table::setkey(d, root)
    arrow::write_parquet(d, file.path(WORK, sprintf("%s_det.parquet", ds)))
    message(sprintf("prep %s: LOCAL 10-21 NP table, %s detections (SENSITIVITY ONLY)", ds, format(nrow(d), big.mark = ",")))
  }
  quit(save = "no")
}

# ------------------------------------------------------------------------------------------------------------ measure
agg_cols <- function(g) g[, .(n_sites = .N, n_rows = sum(nrows), s_b1 = sum(b1), ss_b1 = sum(b1^2), s_occ = sum(occ),
                             s_b2 = sum(b2), ss_b2 = sum(b2^2), s_b100 = sum(b100), s_b300 = sum(b300),
                             s_b1t = sum(b1t), ss_b1t = sum(b1t^2), s_npart = sum(npart)), by = setdiff(names(g), SITE_VALS)]
SITE_VALS <- c("b1", "occ", "b2", "b100", "b300", "b1t", "npart", "nrows")

if (stage == "measure") {
  suppressPackageStartupMessages({ library(nabor); library(igraph) })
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
  P <- vector("list", length(ids)); C <- P; S <- P
  t0 <- Sys.time()
  for (ii in seq_along(ids)) {
    rid <- ids[ii]; si <- ssplit[[rid]]; di <- dsplit[[rid]]
    st <- data.table::data.table(pre = rid, n_det = length(di), n_rows = length(si), status = "ok")
    if (is.null(si) || length(si) < 20) { st$status <- "lt20 presynapse rows"; S[[ii]] <- st; next }
    if (is.null(di) || !length(di)) { st$status <- "no dcv"; S[[ii]] <- st; next }
    s <- as.data.frame(syn[si]); d <- as.data.frame(det[di])
    s <- synapse_dcv_load(s, d, lambda_nm = 250, radius_nm = 200, k = 256L)
    set.seed(as.integer(sum(utf8ToInt(rid)) * 7919L %% .Machine$integer.max))
    dt <- d[sort(sample.int(nrow(d), floor(nrow(d) / 2))), , drop = FALSE]
    s$b1_thin <- if (nrow(dt)) synapse_dcv_load(s[, c("pre", "x", "y", "z")], dt, lambda_nm = 250, k = 256L)$n_band1 else 0L
    s <- al_tbar_sites(s, cut_nm = 200)
    s <- data.table::as.data.table(s)
    m <- lk[J(s$post)]
    s[, `:=`(key = m$key, sensory = m$sensory, rich = m$rich)]
    prekey <- lk[J(rid)]$key
    sites <- s[, .(fa = mean(pre_label %chin% "axon"), fd = mean(pre_label %chin% "dendrite"),
                   b1 = mean(n_band1), occ = as.integer(mean(n_band1 >= 1) >= 0.5), b2 = mean(n_band2),
                   b100 = mean(n_within_100), b300 = mean(n_within_300), b1t = mean(b1_thin),
                   npart = tbar_n_partners[1], nrows = .N, trunc = any(band_truncated),
                   same = any(!is.na(key) & key %chin% prekey), other = any(!is.na(key) & !(key %chin% prekey)),
                   sens = any(sensory %in% TRUE), nonsens = any(!is.na(key) & sensory %in% FALSE),
                   rich = any(rich %in% TRUE), poor = any(rich %in% FALSE), ident = any(!is.na(key))), by = tbar_id]
    sites[, comp := data.table::fifelse(fa >= 0.5, "axon", data.table::fifelse(fd >= 0.5, "dendrite", "other"))]
    sites[, pbin := data.table::fifelse(npart >= 3L, "3+", as.character(npart))]
    st[, `:=`(n_sites = nrow(sites), n_sites_axon = sum(sites$comp == "axon"), n_sites_dend = sum(sites$comp == "dendrite"),
              share_trunc = mean(sites$trunc), share_rows_ident = mean(!is.na(s$key)),
              mean_b1_row = mean(s$n_band1), mean_b1_site = mean(sites$b1), mean_npart = mean(sites$npart),
              prekey = prekey)]
    sites <- sites[comp != "other"]
    # partner-type table: a site once per distinct identified partner type it contacts
    sp <- unique(s[!is.na(key), .(tbar_id, key)])
    pv <- sites[sp, on = "tbar_id", nomatch = NULL][, c("comp", "key", "pbin", SITE_VALS), with = FALSE]
    allv <- rbind(sites[, c("comp", "pbin", SITE_VALS), with = FALSE][, key := "__ALL__"],
                  sites[ident == TRUE, c("comp", "pbin", SITE_VALS), with = FALSE][, key := "__IDENT__"])
    pa <- agg_cols(rbind(pv, allv, use.names = TRUE))
    pa[, tot := sum(n_sites), by = .(comp, key)]
    pa <- pa[tot >= MIN_SITES_KEEP | grepl("^__", key)][, tot := NULL]
    pa[, pre := rid]
    # class table: per site and family, one value
    fam <- function(a, b, la, lb) data.table::fifelse(a & !b, la, data.table::fifelse(!a & b, lb,
                                   data.table::fifelse(a & b, "mixed", NA_character_)))
    cl <- rbind(sites[, .(comp, pbin, family = "same_type", value = fam(same, other, "same_only", "other_only"),
                          b1, occ, b2, b100, b300, b1t, npart, nrows)],
                sites[, .(comp, pbin, family = "sensory", value = fam(sens, nonsens, "sensory_only", "nonsensory_only"),
                          b1, occ, b2, b100, b300, b1t, npart, nrows)],
                sites[, .(comp, pbin, family = "dcv_rich", value = fam(rich, poor, "rich_only", "poor_only"),
                          b1, occ, b2, b100, b300, b1t, npart, nrows)])
    ca <- agg_cols(cl[!is.na(value)]); ca[, pre := rid]
    P[[ii]] <- pa; C[[ii]] <- ca; S[[ii]] <- st
    if (ii %% 100 == 0) message(sprintf("  %d / %d neurons, %.1f min", ii, length(ids),
                                        as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  w <- function(x, nm) data.table::fwrite(data.table::rbindlist(x, fill = TRUE),
                                          file.path(WORK, sprintf("%s_%s_%03d.csv.gz", ds, nm, task)))
  w(P, "partner"); w(C, "class"); w(S, "status")
  message(sprintf("measure %s task %d done in %.1f min", ds, task, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  quit(save = "no")
}

# -------------------------------------------------------------------------------------------------------------- merge
if (stage == "merge") {
  ds <- args[2]
  for (nm in c("partner", "class", "status")) {
    f <- sort(Sys.glob(file.path(WORK, sprintf("%s_%s_[0-9][0-9][0-9].csv.gz", ds, nm))))
    x <- data.table::rbindlist(lapply(f, data.table::fread, colClasses = c(pre = "character")), fill = TRUE)
    data.table::fwrite(x, file.path(WORK, sprintf("cns_partner_load_%s_%s.csv.gz", nm, ds)))
    message(sprintf("merge %s %s: %d files, %s rows", ds, nm, length(f), format(nrow(x), big.mark = ",")))
  }
  quit(save = "no")
}
stop("stage must be one of lookup, prep, measure, merge")
