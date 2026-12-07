########################################################################
#### Two DCV pools per neuron and compartment: at own presynapses   ####
#### vs extrasynaptic                                                ####
########################################################################
#
# ONE CODE PATH, `dataset` A PARAMETER, so BANC and FAFB differ only in their data. Per neuron and compartment it measures the two
# NP-DCV pools figure 3 talks about, with the geometry of python/presynapse/dcv_packets.py re-implemented
# here so the SAME rule runs on BANC:
#   cable     the split SWC cut into <= 0.5 um pieces (dcv_packets PIECE_UM); soma excluded = pieces within 5 um
#             geodesic of the SWC root OR within 10 um Euclidean of it (a5 PERI_UM, SOMA_EUC_UM).
#   eligible  kept pieces whose centre is > 1 um (Euclidean) from every own presynapse (a5 EXTRA_NM).
#   DCVs      soma-excluded by the same rule (geodesic via nearest SWC node, or Euclidean); each takes the label of its
#             nearest kept piece. OFF-SYNAPSE (extrasynaptic) = > 1 um from every own presynapse; an off DCV whose
#             nearest kept piece is not eligible takes the label of its nearest ELIGIBLE piece (dcv_packets `moved`).
#             SYNAPTIC = within 1 um of an own presynapse.
#   presynapses  rows of the synapse table with the neuron as `pre` (FAFB x,y,z; BANC presyn_x/y/z x 16,16,45 nm).
#             Counted as ROWS (output connections, the unit both tables share) and as unique coordinates (sites).
#             Each takes the label of its nearest kept piece.
#   calibre   median SWC radius (nm, floored at 10 as a5.densify) of the compartment's kept pieces (all / eligible /
#             presynapse-proximal).
# Compartments: pnl = primary neurite + linker (labels 7, 4), axon 2, dendrite 3, and `arbour` = all four labels.
#
# STAGES
#   cohort  (local; needs fafb.meta, banc.dcv)  Rscript R/process/presyn_pools_measure.R cohort
#           -> data/derived/presynapse/presyn_pools_cohort_candidates.csv (every neuron of a DCV-rich cell type, + FAFB in_fig3;
#           no NP floor).
#   cohort_floor (O2, base R)  Rscript R/process/presyn_pools_measure.R cohort_floor
#           -> data/derived/presynapse/presyn_pools_cohort.csv, from the candidates and the active NP-DCV call's counts.
#           ONE RULE in both datasets: every neuron of a soma DCV-rich CELL TYPE
#           (connectivity types `_[a-z]` pooled; median soma DCV density over the type's neurons > the dataset's
#           threshold in data/thresholds/peptidergic_threshold.rds, .cxm_dcv_rich's rule) with >= 100 NP-DCVs on the triage call
#           (data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz; the a5 DCV floor). The >= 20 presynapse floor is
#           applied in analysis. FAFB rows also carry in_fig3 (member of the figure-3 packet cohort, the a5 cohort of
#           run_final_20261107; its non-DCV-rich members are kept and flagged so the packet table can validate).
#   prep    (O2)  Rscript R/process/presyn_pools_measure.R prep <fafb|banc> -> $F3R_WORK/<ds>_{det,pre}.parquet: the
#           cohort's NP-DCV positions (FAFB: per-detection export x the triage NP flags; BANC: the NP-only
#           per-section table reduced to its is_rep_subpixel rows, one per detection) and its
#           presynapse rows, in nm.
#   measure (O2)  Rscript R/process/presyn_pools_measure.R measure <ds> <task> <ntask> -> $F3R_WORK/<ds>_rows_<task>.csv
#   merge   (O2)  Rscript R/process/presyn_pools_measure.R merge <ds> -> $F3R_WORK/presyn_pools_measures_<ds>.csv.gz and
#           presyn_pools_strata_<ds>.csv.gz (compartment x within-neuron SWC-radius decile: cable near / local / far from an
#           own presynapse, and NP-DCVs by band -- active zone <= 0.2 um [0.1, 0.3 um sensitivities], perisynaptic
#           0.2-1 um, extrasynaptic > 1 um on local / far cable -- for the enhancement ratio)
#           (copied to data/derived/ by hand)
#
# INPUTS (O2 defaults; override with env vars F3R_<DS>_{DET,SYN,SWC})
#   FAFB NP-DCVs  connectomes/fafb/cell_dcv_v2_20261027/fafb_783_cell_dcv_v2_detections.parquet (pinned export, one row per
#                 detection) x is_np of np_dcv_flags("fafb") (the triage NP-DCV call, settings/np_dcv_source.csv)
#   BANC NP-DCVs  np_dcv_table("banc"): the NP-only per-section table cut from np_dcv_flags("banc")
#   Under a partial NP source (triage_t1) cohort neurons whose DCVs are not all called are dropped, with a warning.
#   FAFB synapses data/fafb/fafb_783_synapses.parquet; BANC banc_888_synapses_v3_enriched.parquet
#   SWC           FAFB data/fafb/swc_cache/<id>.swc; BANC banc_banc_space_split_swc/<id>_split.swc (nm)

source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else ""

D1   <- dcv_o2_root()
RF   <- dcv_o2_path("fig3_np_rebuild", "run_final_20261107")   # wt/ only (synapses, SWC cache): not NP-dependent
WORK <- Sys.getenv("F3R_WORK", "f3r_work")
COHORT <- Sys.getenv("F3R_COHORT", "data/derived/presynapse/presyn_pools_cohort.csv")
CFG <- list(
  fafb = list(det = Sys.getenv("F3R_FAFB_DET",
                 dcv_connectome_path("fafb/cell_dcv_v2_20261027/fafb_783_cell_dcv_v2_detections.parquet")),
              flags = Sys.getenv("F3R_FAFB_FLAGS",
                 np_dcv_flags("fafb")),
              syn = Sys.getenv("F3R_FAFB_SYN", file.path(RF, "wt", "data", "fafb", "fafb_783_synapses.parquet")),
              swc = Sys.getenv("F3R_FAFB_SWC", file.path(RF, "wt", "data", "fafb", "swc_cache")), swc_name = "%s.swc"),
  banc = list(det = Sys.getenv("F3R_BANC_DET", np_dcv_table("banc")),
              syn = Sys.getenv("F3R_BANC_SYN",
                     dcv_connectome_path("banc/banc_888/banc_888_synapses_v3_enriched.parquet")),
              swc = Sys.getenv("F3R_BANC_SWC",
                     dcv_connectome_path("banc/banc_888/banc_banc_space_split_swc")),
              swc_name = "%s_split.swc"))
PIECE_UM <- 0.5; PERI_UM <- 5; SOMA_EUC_UM <- 10; EXTRA_NM <- 1000
LOCAL_NM <- 5000   # strata: eligible cable 1-5 um from an own presynapse = the 'nearby shaft' of Robinson et al. 2016
COMPS <- list(pnl = c(4L, 7L), axon = 2L, dendrite = 3L, arbour = c(2L, 3L, 4L, 7L))
BANC_SYN_VOX <- c(16, 16, 45)

# ------------------------------------------------------------------------------------------------------------- cohort
COHORT_CAND <- Sys.getenv("F3R_COHORT_CAND", "data/derived/presynapse/presyn_pools_cohort_candidates.csv")
# the cohort rule's NP floor: >= 100 NP-DCVs (np_dcv_count_cable_per_neuron.csv.gz, the active NP-DCV call); FAFB in_fig3
# rows are kept whatever their count (flagged). Base R, so stage cohort_floor runs on O2 without the project startup.
.cohort_floor <- function(cand, np) {
  np$dataset <- tolower(np$dataset)
  cand$n_np <- np$n_np[match(paste(cand$dataset, cand$id), paste(np$dataset, np$id))]
  if ("complete" %in% names(np)) {
    cand$n_np_complete <- as.logical(np$complete[match(paste(cand$dataset, cand$id), paste(np$dataset, np$id))])
    est <- sum(!is.na(cand$n_np) & cand$n_np >= 100 & cand$n_np_complete %in% FALSE)
    if (est) warning(sprintf("pools cohort: %d neurons pass the 100 NP-DCV floor on an ESTIMATED count (partial NP source; ",
                             est), "not every DCV called): kept, flagged n_np_complete FALSE; prep drops them", call. = FALSE)
  }
  keep <- (cand$dcv_rich_type %in% TRUE & !is.na(cand$n_np) & cand$n_np >= 100) | (cand$in_fig3 %in% TRUE)
  out <- cand[keep, ]
  first <- c("dataset", "id", "cell_type", "cell_type_raw", "fafb_cell_type", "side", "super_class", "flow", "n_np")
  out[, c(first, setdiff(names(out), first))]
}

if (stage == "cohort_floor") {   # O2: candidates x the active call's NP-DCV counts -> COHORT
  cand <- utils::read.csv(COHORT_CAND, colClasses = c(id = "character"), stringsAsFactors = FALSE)
  np <- utils::read.csv(gzfile(Sys.getenv("F3R_NP_COUNTS", "data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz")),
                        colClasses = c(id = "character"), stringsAsFactors = FALSE)
  out <- .cohort_floor(cand, np)
  utils::write.csv(out, COHORT, row.names = FALSE)
  message(sprintf("pools cohort_floor (%s): FAFB %d neurons (%d types), BANC %d neurons (%d types) -> %s", np_dcv_vintage(),
                  sum(out$dataset == "fafb" & out$dcv_rich_type), length(unique(out$cell_type[out$dataset == "fafb"])),
                  sum(out$dataset == "banc"), length(unique(out$cell_type[out$dataset == "banc"])), COHORT))
  quit(save = "no")
}

if (stage == "cohort") {
  suppressMessages(source("R/startup/load_light.R"))
  thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
  pc <- utils::read.csv(gzfile("data/derived/presynapse/dcv_packets_per_compartment.csv.gz"),
                        colClasses = c(root_783 = "character"), stringsAsFactors = FALSE)
  np <- utils::read.csv(gzfile("data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz"),
                        colClasses = c(id = "character"), stringsAsFactors = FALSE)
  # A CELL TYPE IS THE UNIT: a trailing `_` + one lower-case letter is a connectivity
  # type and is pooled into its cell type, BEFORE the DCV-rich call is made.
  pool <- function(x) sub("_[a-z]$", "", x)
  rich_call <- function(d, dens, cut) d |> dplyr::filter(!is.na(ctype), ctype != "") |>
    dplyr::group_by(ctype) |>
    dplyr::summarise(type_soma_density = stats::median(.data[[dens]], na.rm = TRUE), type_n = dplyr::n(),
                     .groups = "drop") |>
    dplyr::mutate(dcv_rich_type = !is.na(type_soma_density) & type_soma_density > cut)
  # ONE RULE IN BOTH DATASETS: every neuron of a DCV-rich (pooled) cell type with >= 100 NP-DCVs on the final call
  # (the a5 DCV floor; the >= 20 presynapse floor is applied in analysis). FAFB neurons also carry `in_fig3`, membership
  # of the figure-3 packet cohort (the a5 cohort of run_final_20261107), which is what the packet table validates.
  fm <- fafb.meta |> dplyr::mutate(id = as.character(root_783), ctype = pool(cell_type))
  # the DCV-rich call is on soma NP-DCV density; type_soma_density is that type median
  .rf <- dcv_rich_cut("fafb", thr); .rb <- dcv_rich_cut("banc", thr)
  fr <- rich_call(fm, .rf$col, .rf$cut)
  npf <- np[np$dataset == "FAFB", c("id", "n_np")]
  fa <- fm |> dplyr::left_join(fr, by = "ctype") |> dplyr::left_join(npf, by = "id") |>
    dplyr::mutate(in_fig3 = id %in% unique(pc$root_783)) |>
    dplyr::filter(dcv_rich_type | in_fig3) |>
    dplyr::transmute(dataset = "fafb", id, cell_type = ctype, cell_type_raw = cell_type, fafb_cell_type = ctype,
                     side, super_class, flow, n_np, type_soma_density, type_n, dcv_rich_type, in_fig3)
  bm <- banc.dcv |> dplyr::filter(!is.na(banc_888_id), banc_888_id != "") |>
    dplyr::mutate(id = as.character(banc_888_id), ctype = pool(cell_type))
  stopifnot(!any(grepl("e\\+|\\.", bm$id)))
  br <- rich_call(bm, .rb$col, .rb$cut)
  npb <- np[np$dataset == "BANC", c("id", "n_np")]
  ba <- bm |> dplyr::left_join(br, by = "ctype") |> dplyr::filter(dcv_rich_type) |>
    dplyr::left_join(npb, by = "id") |>
    dplyr::distinct(id, .keep_all = TRUE) |>
    dplyr::transmute(dataset = "banc", id, cell_type = ctype, cell_type_raw = cell_type,
                     fafb_cell_type = pool(fafb_cell_type), side, super_class, flow, n_np,
                     type_soma_density, type_n, dcv_rich_type, in_fig3 = FALSE)
  # CANDIDATES: every neuron of a DCV-rich cell type (+ FAFB in_fig3), any n_np. The NP floor is
  # applied by .cohort_floor(), here and in stage cohort_floor on O2 once the NP-DCV counts of a new call exist, so the
  # cohort follows the NP-DCV call without a laptop round trip (the soma DCV-rich call does not depend on it).
  cand <- dplyr::bind_rows(fa, ba)
  utils::write.csv(dplyr::select(cand, -n_np), COHORT_CAND, row.names = FALSE)
  out <- .cohort_floor(cand, np)
  fa <- out[out$dataset == "fafb", ]; ba <- out[out$dataset == "banc", ]
  utils::write.csv(out, COHORT, row.names = FALSE)
  message(sprintf(paste("f3r cohort: FAFB %d neurons by the rule (%d types), of which %d in the figure-3 cohort;",
                        "%d figure-3 neurons NOT of a DCV-rich cell type (kept, flagged); BANC %d neurons (%d types)"),
                  sum(fa$dcv_rich_type & !is.na(fa$n_np) & fa$n_np >= 100),
                  dplyr::n_distinct(fa$cell_type[fa$dcv_rich_type]), sum(fa$in_fig3 & fa$dcv_rich_type),
                  sum(fa$in_fig3 & !fa$dcv_rich_type), nrow(ba), dplyr::n_distinct(ba$cell_type)))
  quit(save = "no")
}

suppressPackageStartupMessages({ library(data.table); library(arrow); library(nabor); library(igraph) })
source("R/startup/cell_dcv_source.R")   # cell_dcv_rep_column(): is_rep_subpixel, is_rep only with a warning
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
cohort_ids <- function(ds) {
  co <- data.table::fread(COHORT, colClasses = c(id = "character"))
  co[dataset == ds]$id
}

# --------------------------------------------------------------------------------------------------------------- prep
# Row-group streaming. uint64 ids are cast to TEXT inside arrow, so an 18-digit id never passes through an R double;
# group ids are cast to int64 (all < 2^63) and handled as bit64::integer64.
stream_filter <- function(path, cols, id_col, ids, extra = NULL, int64_cols = character(0)) {
  pf <- arrow::ParquetFileReader$create(path)
  nm <- names(pf$GetSchema())
  idx <- match(cols, nm) - 1L
  if (anyNA(idx)) stop("columns absent in ", path, ": ", paste(cols[is.na(idx)], collapse = ", "))
  out <- vector("list", pf$num_row_groups)
  for (i in seq_len(pf$num_row_groups) - 1L) {
    t <- pf$ReadRowGroup(i, column_indices = idx)
    t[[id_col]] <- t[[id_col]]$cast(arrow::utf8())
    for (g in int64_cols) t[[g]] <- t[[g]]$cast(arrow::int64())
    d <- data.table::as.data.table(as.data.frame(t))
    d <- d[get(id_col) %chin% ids]
    if (!is.null(extra)) d <- extra(d)
    out[[i + 1L]] <- d
    if ((i + 1L) %% 50 == 0) message(sprintf("  %s: row group %d / %d", basename(path), i + 1L, pf$num_row_groups))
  }
  data.table::rbindlist(out)
}

if (stage == "prep") {
  ds <- args[2]; cf <- CFG[[ds]]; ids <- cohort_ids(ds)
  cr <- np_dcv_complete_roots(ds)
  if (!is.null(cr) && any(!ids %in% cr)) {
    warning(sprintf("prep %s: %d of %d cohort neurons have only a sampled triage call (NP-DCV source %s): DROPPED",
                    ds, sum(!ids %in% cr), length(ids), np_dcv_source()), call. = FALSE, immediate. = TRUE)
    ids <- ids[ids %in% cr]
  }
  if (ds == "banc" && !nzchar(Sys.getenv("F3R_BANC_DET"))) np_dcv_check_table("banc")
  message(sprintf("prep %s: %d cohort neurons", ds, length(ids)))
  if (ds == "fafb") {
    # FAFB: the pinned per-detection export (one row per detection) restricted to the triage NP-DCV call, i.e. the
    # group ids flagged is_np in np_dcv_flags("fafb") (settings/np_dcv_source.csv).
    fl <- stream_filter(cf$flags, c("root_id", "group_id", "is_np"), "root_id", ids,
                        extra = function(d) d[is_np == TRUE], int64_cols = "group_id")
    det <- stream_filter(cf$det, c("group_id", "root_783", "x", "y", "z"), "root_783", ids, int64_cols = "group_id")
    n_all <- nrow(det)
    det <- det[unique(fl[, .(group_id)]), on = "group_id", nomatch = NULL]   # data.table joins integer64 natively
    message(sprintf("  FAFB: %s detections of cohort roots, %s NP on the triage call (%.1f%%)",
                    format(n_all, big.mark = ","), format(nrow(det), big.mark = ","), 100 * nrow(det) / n_all))
    det <- det[, .(root = root_783, x, y, z)]
    pre <- stream_filter(cf$syn, c("pre", "x", "y", "z"), "pre", ids)
    data.table::setnames(pre, "pre", "root")
  } else {
    # BANC: the NP-only per-SECTION table, reduced to one row per detection by its is_rep_subpixel section (root and
    # position). A table cut from the PLAIN export has only is_rep (the 16 nm widest section): cell_dcv_rep_column()
    # then falls back to it and warns.
    rep_col <- cell_dcv_rep_column(names(arrow::ParquetFileReader$create(cf$det)$GetSchema()), cf$det)
    det <- stream_filter(cf$det, c("root_id", rep_col, "global_x_nm", "global_y_nm", "global_z_nm"), "root_id", ids,
                         extra = function(d) d[get(rep_col) == TRUE])
    det <- det[, .(root = root_id, x = global_x_nm, y = global_y_nm, z = global_z_nm)]
    pre <- stream_filter(cf$syn, c("pre_root_id", "presyn_x", "presyn_y", "presyn_z"), "pre_root_id", ids)
    pre <- pre[, .(root = pre_root_id, x = presyn_x * BANC_SYN_VOX[1], y = presyn_y * BANC_SYN_VOX[2],
                   z = presyn_z * BANC_SYN_VOX[3])]
  }
  det[, `:=`(x = as.numeric(x), y = as.numeric(y), z = as.numeric(z))]
  pre[, `:=`(x = as.numeric(x), y = as.numeric(y), z = as.numeric(z))]
  data.table::setkey(det, root); data.table::setkey(pre, root)
  arrow::write_parquet(det, file.path(WORK, sprintf("%s_det.parquet", ds)))
  arrow::write_parquet(pre, file.path(WORK, sprintf("%s_pre.parquet", ds)))
  message(sprintf("prep %s: %s NP-DCVs on %d neurons; %s presynapse rows on %d neurons", ds,
                  format(nrow(det), big.mark = ","), data.table::uniqueN(det$root),
                  format(nrow(pre), big.mark = ","), data.table::uniqueN(pre$root)))
  quit(save = "no")
}

# ------------------------------------------------------------------------------------------------------------ measure
read_swc <- function(path) {
  l <- readLines(path, warn = FALSE)
  l <- l[!grepl("^\\s*#", l) & nzchar(trimws(l))]
  w <- data.table::fread(text = l, header = FALSE)
  w <- w[, 1:7]; data.table::setnames(w, c("node", "lab", "x", "y", "z", "r", "par")); w <- swc_prune_table(w)
  pi <- match(w$par, w$node)
  root <- which(is.na(pi))
  if (length(root) != 1) stop(length(root), " roots")
  list(lab = as.integer(w$lab), xyz = as.matrix(w[, .(x, y, z)]), rad = as.numeric(w$r), pi = pi, root = root)
}

pieces_of <- function(S) {
  ch <- which(!is.na(S$pi))
  a <- S$xyz[ch, , drop = FALSE]; b <- S$xyz[S$pi[ch], , drop = FALSE]
  L <- sqrt(rowSums((a - b)^2)) / 1000
  g <- igraph::graph_from_edgelist(cbind(ch, S$pi[ch]), directed = FALSE)
  g <- igraph::add_vertices(g, max(0, nrow(S$xyz) - igraph::vcount(g)))
  geo <- as.numeric(igraph::distances(g, v = S$root, weights = pmax(L, 1e-9)))
  k <- pmax(1L, as.integer(ceiling(L / PIECE_UM)))
  e <- rep(seq_along(ch), k)
  j <- seq_along(e) - rep(cumsum(k) - k, k)          # 1..k within each edge
  t <- (j - 0.5) / k[e]
  P <- a[e, , drop = FALSE] + (b[e, , drop = FALSE] - a[e, , drop = FALSE]) * t
  r <- S$rad[ch][e] + (S$rad[S$pi[ch]][e] - S$rad[ch][e]) * t
  list(xyz = P, r = pmax(r, 10), len = L[e] / k[e], geo = geo[ch][e] + (geo[S$pi[ch]][e] - geo[ch][e]) * t,
       lab = S$lab[ch][e], node_geo = geo)
}

nn1 <- function(data, query) {
  if (!nrow(query)) return(list(idx = integer(0), d = numeric(0)))
  r <- nabor::knn(data, query, k = 1); list(idx = as.integer(r$nn.idx[, 1]), d = as.numeric(r$nn.dists[, 1]))
}

one_neuron <- function(rid, D, Sx, swc_path) {
  base <- data.table::data.table(id = rid)
  if (is.null(D) || !nrow(D)) return(list(stat = base[, status := "no dcv"], rows = NULL))
  if (is.null(Sx) || !nrow(Sx)) return(list(stat = base[, status := "no presynapses"], rows = NULL))
  if (!file.exists(swc_path)) return(list(stat = base[, status := "no swc"], rows = NULL))
  S <- read_swc(swc_path)
  pc <- pieces_of(S)
  if (!any(pc$lab %in% c(2L, 3L))) return(list(stat = base[, status := "no split labels"], rows = NULL))
  rxyz <- S$xyz[S$root, ]
  keep <- pc$geo > PERI_UM & sqrt(colSums((t(pc$xyz) - rxyz)^2)) / 1000 > SOMA_EUC_UM
  kidx <- which(keep)
  if (length(kidx) < 4) return(list(stat = base[, status := "no cable outside soma"], rows = NULL))
  ni <- nn1(S$xyz, D)
  peri <- pc$node_geo[ni$idx] <= PERI_UM | sqrt(colSums((t(D) - rxyz)^2)) / 1000 <= SOMA_EUC_UM
  d2p <- nn1(Sx, D)$d
  dpre_p <- nn1(Sx, pc$xyz)$d
  elig <- keep & dpre_p > EXTRA_NM
  near_k <- kidx[nn1(pc$xyz[kidx, , drop = FALSE], D)$idx]
  arb <- !peri; off <- arb & d2p > EXTRA_NM; syn <- arb & d2p <= EXTRA_NM
  eidx <- which(elig)
  pool_off <- near_k
  if (length(eidx) && any(off & !elig[near_k])) {
    mv <- which(off & !elig[near_k])
    pool_off[mv] <- eidx[nn1(pc$xyz[eidx, , drop = FALSE], D[mv, , drop = FALSE])$idx]
  }
  pre_k <- nn1(pc$xyz[kidx, , drop = FALSE], Sx)
  pre_piece <- kidx[pre_k$idx]
  site_key <- paste(Sx[, 1], Sx[, 2], Sx[, 3])
  lk <- pc$lab[near_k]; lo <- pc$lab[pool_off]; lp <- pc$lab[pre_piece]
  rows <- data.table::rbindlist(lapply(names(COMPS), function(cn) {
    L <- COMPS[[cn]]
    pk <- keep & pc$lab %in% L
    data.table::data.table(id = rid, comp = cn, n_pieces = sum(pk),
      cable_um = sum(pc$len[pk]), cable_elig_um = sum(pc$len[pk & elig]),
      n_all = sum(arb & lk %in% L), n_syn = sum(syn & lk %in% L), n_off = sum(off & lo %in% L),
      n_off_moved = sum(off & lo %in% L & !elig[near_k]),
      n_pre = sum(lp %in% L), n_pre_sites = data.table::uniqueN(site_key[lp %in% L]),
      r_med_nm = if (any(pk)) stats::median(pc$r[pk]) else NA_real_,
      r_med_elig_nm = if (any(pk & elig)) stats::median(pc$r[pk & elig]) else NA_real_,
      r_med_near_nm = if (any(pk & !elig)) stats::median(pc$r[pk & !elig]) else NA_real_)
  }))
  # STRATA for the calibre-matched enhancement ratio (after Robinson et al. 2016 Biophys J 111:852). Each NP-DCV is classed by ITS OWN Euclidean distance d
  # to the nearest own presynaptic point:
  #   band 1  AT THE ACTIVE ZONE     d <= 0.2 um   (sensitivity: d <= 0.1 um, d <= 0.3 um)
  #   band 2  PERISYNAPTIC           0.2 < d <= 1 um
  #   band 3  EXTRASYNAPTIC          d > 1 um      (figure 3's off-synapse pool)
  # CABLE cannot be cut at 0.2 um: presynaptic points sit a median ~0.35 um off the skeleton axis, more than the AZ cut. So
  # cable is classed by the piece centre's distance to the nearest presynaptic point: near (<= 1 um, the presynaptic cable
  # that bands 1 and 2 are both normalised by), local (1-5 um, Robinson's 'nearby shaft'), far (> 5 um). The neuron's kept
  # pieces are cut into SWC-radius deciles (within the neuron, compartments together). Per compartment x decile: cable per
  # cable band, and DCVs per DCV band -- bands 1-2 at their nearest kept piece's decile, band 3 at the cable band and
  # decile of its (eligible) piece.
  rk <- pc$r[kidx]
  brk <- unique(stats::quantile(rk, probs = seq(0, 1, 0.1), names = FALSE))
  dec <- rep(NA_integer_, length(pc$r))
  dec[kidx] <- if (length(brk) > 1) findInterval(rk, brk, rightmost.closed = TRUE, all.inside = TRUE) else 1L
  cband <- ifelse(dpre_p <= EXTRA_NM, "near", ifelse(dpre_p <= LOCAL_NM, "local", "far"))
  strata <- data.table::rbindlist(lapply(c("pnl", "axon", "dendrite"), function(cn) {
    L <- COMPS[[cn]]
    pk <- keep & pc$lab %in% L
    if (!any(pk)) return(NULL)
    cab <- data.table::data.table(dec = dec[pk], cb = cband[pk], len = pc$len[pk])[, .(cable_um = sum(len)), by = .(dec, cb)]
    cab <- data.table::dcast(cab, dec ~ cb, value.var = "cable_um", fill = 0)
    for (b in c("near", "local", "far")) if (!b %in% names(cab)) cab[[b]] <- 0
    data.table::setnames(cab, c("near", "local", "far"), c("cable_near", "cable_local", "cable_far"))
    s_i <- which(syn & lk %in% L); o_i <- which(off & lo %in% L)
    ds_ <- data.table::data.table(dec = dec[near_k[s_i]], d = d2p[s_i])
    dn <- ds_[, .(n_az100 = sum(d <= 100), n_az = sum(d <= 200), n_az300 = sum(d <= 300), n_peri = sum(d > 200)), by = dec]
    do_ <- data.table::data.table(dec = dec[pool_off[o_i]], cb = cband[pool_off[o_i]])
    dx <- do_[, .(n_local = sum(cb == "local"), n_far = sum(cb == "far")), by = dec]
    m <- Reduce(function(x, y) merge(x, y, by = "dec", all = TRUE), list(cab, dn, dx))
    for (v in setdiff(names(m), "dec")) m[is.na(get(v)), (v) := 0]
    m[, `:=`(id = rid, comp = cn, r_lo_nm = brk[pmax(1L, dec)], r_hi_nm = brk[pmin(length(brk), dec + 1L)])]
    m
  }), use.names = TRUE, fill = TRUE)
  # per-compartment band counts for the two-pool and loading tables (bands 1, 2 and the AZ sensitivities)
  rows[, `:=`(n_az100 = vapply(COMPS[comp], function(L) sum(syn & lk %in% L & d2p <= 100), 0),
              n_az    = vapply(COMPS[comp], function(L) sum(syn & lk %in% L & d2p <= 200), 0),
              n_az300 = vapply(COMPS[comp], function(L) sum(syn & lk %in% L & d2p <= 300), 0))]
  rows[, n_perisyn := n_syn - n_az]   # band 2 (0.2-1 um); not n_peri_soma below
  # PRESYNAPSE-CENTRED view, Longden et al.'s bands for mitochondria: for each own presynaptic
  # point, the distance to the nearest own arbour NP-DCV (soma-excluded); count of presynapse rows per band, by the
  # presynapse's compartment. Bands < 0.2 / 0.2-1 / 1-3 / > 3 um.
  dP <- if (any(arb)) nn1(D[arb, , drop = FALSE], Sx)$d else rep(Inf, nrow(Sx))
  rows[, `:=`(pre_dcv_lt02 = vapply(COMPS[comp], function(L) sum(lp %in% L & dP < 200), 0),
              pre_dcv_02_1 = vapply(COMPS[comp], function(L) sum(lp %in% L & dP >= 200 & dP < 1000), 0),
              pre_dcv_1_3  = vapply(COMPS[comp], function(L) sum(lp %in% L & dP >= 1000 & dP < 3000), 0),
              pre_dcv_gt3  = vapply(COMPS[comp], function(L) sum(lp %in% L & dP >= 3000), 0))]
  stat <- base[, `:=`(status = "ok", n_det = nrow(D), n_peri_soma = sum(peri), n_pre_rows = nrow(Sx),
                      n_pre_sites_total = data.table::uniqueN(site_key),
                      dcv_node_med_nm = stats::median(ni$d), pre_piece_med_nm = stats::median(pre_k$d),
                      swc_nodes = nrow(S$xyz), swc_root_lab = S$lab[S$root])]
  list(stat = stat, rows = rows, strata = strata)
}

if (stage == "measure") {
  ds <- args[2]; task <- as.integer(args[3]); ntask <- as.integer(args[4]); cf <- CFG[[ds]]
  lim <- as.integer(Sys.getenv("F3R_LIMIT", "0"))
  ids <- sort(cohort_ids(ds))
  ids <- ids[(seq_along(ids) - 1L) %% ntask == task]
  if (lim > 0) ids <- head(ids, lim)
  det <- data.table::as.data.table(dplyr::collect(dplyr::filter(
           arrow::open_dataset(file.path(WORK, sprintf("%s_det.parquet", ds))), root %in% ids)))
  pre <- data.table::as.data.table(arrow::read_parquet(file.path(WORK, sprintf("%s_pre.parquet", ds))))
  pre <- pre[root %chin% ids]
  Dl <- split(det[, .(x, y, z)], det$root); Pl <- split(pre[, .(x, y, z)], pre$root)
  t0 <- Sys.time(); st <- list(); rw <- list(); sr <- list()
  for (k in seq_along(ids)) {
    rid <- ids[k]
    r <- tryCatch(one_neuron(rid, if (!is.null(Dl[[rid]])) as.matrix(Dl[[rid]]),
                             if (!is.null(Pl[[rid]])) as.matrix(Pl[[rid]]),
                             file.path(cf$swc, sprintf(cf$swc_name, rid))),
                  error = function(e) list(stat = data.table::data.table(id = rid,
                                       status = paste("error:", conditionMessage(e))), rows = NULL))
    st[[k]] <- r$stat; rw[[k]] <- r$rows; sr[[k]] <- r$strata
    if (k %% 50 == 0) message(sprintf("%d / %d (%.0f s)", k, length(ids), as.numeric(Sys.time() - t0, units = "secs")))
  }
  st <- data.table::rbindlist(st, fill = TRUE); rw <- data.table::rbindlist(rw, fill = TRUE)
  data.table::fwrite(st, file.path(WORK, sprintf("%s_status_%03d.csv", ds, task)))
  data.table::fwrite(rw, file.path(WORK, sprintf("%s_rows_%03d.csv", ds, task)))
  data.table::fwrite(data.table::rbindlist(sr, fill = TRUE), file.path(WORK, sprintf("%s_strata_%03d.csv", ds, task)))
  message(sprintf("task %d: %d neurons, %d ok, %.0f s", task, nrow(st), sum(st$status == "ok"),
                  as.numeric(Sys.time() - t0, units = "secs")))
  quit(save = "no")
}

if (stage == "merge") {
  ds <- args[2]
  st <- data.table::rbindlist(lapply(Sys.glob(file.path(WORK, sprintf("%s_status_*.csv", ds))),
                                     data.table::fread, colClasses = c(id = "character")), fill = TRUE)
  rw <- data.table::rbindlist(lapply(Sys.glob(file.path(WORK, sprintf("%s_rows_*.csv", ds))),
                                     data.table::fread, colClasses = c(id = "character")), fill = TRUE)
  m <- merge(rw, st, by = "id", all.x = TRUE)
  m[, dataset := ds]
  data.table::fwrite(m, file.path(WORK, sprintf("presyn_pools_measures_%s.csv.gz", ds)))
  data.table::fwrite(st, file.path(WORK, sprintf("presyn_pools_status_%s.csv", ds)))
  sr <- data.table::rbindlist(lapply(Sys.glob(file.path(WORK, sprintf("%s_strata_*.csv", ds))),
                                     data.table::fread, colClasses = c(id = "character")), fill = TRUE)
  sr[, dataset := ds]
  data.table::fwrite(sr, file.path(WORK, sprintf("presyn_pools_strata_%s.csv.gz", ds)))
  message(sprintf("merge %s: %d neurons, status: %s", ds, nrow(st),
                  paste(names(table(sub(":.*", "", st$status))), table(sub(":.*", "", st$status)), collapse = "; ")))
  quit(save = "no")
}

stop("usage: presyn_pools_measure.R cohort | prep <ds> | measure <ds> <task> <ntask> | merge <ds>")
