########################################################################
#### presyn_window_sweep_measure.R -- the two NP-DCV pools of        ####
#### presyn_pools_measure.R at a sweep of near-presynapse windows    ####
########################################################################
#
# WHY. Every "near own presynapses" number of the placement figure uses ONE window: a DCV, and a piece of cable, is near
# if it lies within 1 um (Euclidean) of one of the neuron's own presynaptic points (presyn_pools_measure.R EXTRA_NM).
# This producer repeats that measurement at other windows, so the analysis (R/analysis/presyn_window_sweep.R) can say
# whether the result depends on the 1 um choice.
#
# ONE GEOMETRY. Nothing is re-implemented: every top-level definition of R/process/presyn_pools_measure.R (inputs, env
# overrides, 0.5 um pieces, soma rule, compartments, read_swc / pieces_of / nn1 / one_neuron) is evaluated from that file,
# and its stage blocks are skipped. sweep_neuron() below is one_neuron()'s pool logic with the window as a loop variable,
# so the skeleton and the nearest-neighbour searches are done once per neuron. SELF-CHECK: for the first PWS_CHECK_N
# neurons of every task (default 25; "all" for every neuron) the 1,000 nm rows are compared with one_neuron() itself and
# the task stops on any difference. The analysis also compares the 1,000 nm rows of every neuron with the committed
# data/derived/presynapse/presyn_pools_measures_<ds>.csv.gz.
#
# PER NEURON x COMPARTMENT x WINDOW w (compartments pnl, axon, dendrite, arbour; soma zone excluded, as the parent)
#   cable_um        kept cable (window-independent)
#   cable_elig_um   kept cable whose piece centre is > w from every own presynaptic point; near cable = the difference
#   n_all           NP-DCVs outside the soma zone, by nearest kept piece (window-independent)
#   n_syn           NP-DCVs <= w from an own presynaptic point, by nearest kept piece
#   n_off           NP-DCVs > w from every own presynaptic point, by nearest ELIGIBLE piece (n_off_moved: relabelled)
#   n_pre           presynapse rows by nearest kept piece (window-independent)
#   r_med_elig_nm, r_med_near_nm   median SWC radius of eligible / near pieces
# NOTE on narrow windows: cable is classed by PIECE CENTRE (pieces <= 0.5 um; presynaptic points sit a median ~0.35 um off
# the skeleton axis), so below ~0.5 um a presynapse can have no near piece at all and DCVs per um of near cable is
# inflated by geometry. Windows under 500 nm are measured for completeness and flagged in the analysis.
#
# STAGES (O2: source O2 script r_env.sh; run from a directory holding R/ and data/derived/presynapse/presyn_pools_cohort.csv)
#   prep     the parent's:  Rscript R/process/presyn_pools_measure.R prep <ds>   -> $F3R_WORK/<ds>_{det,pre}.parquet
#   measure  Rscript R/process/presyn_window_sweep_measure.R measure <ds> <task> <ntask>
#            -> $F3R_WORK/<ds>_pws_{rows,status}_<task>.csv
#   merge    Rscript R/process/presyn_window_sweep_measure.R merge <ds>
#            -> $F3R_WORK/presyn_window_sweep_measures_<ds>.csv.gz   (copy to data/derived/presyn_window/)
#   Wrapper for both datasets in one job: O2 script presyn_window/presyn_window_sweep.sh (O2 script npdcv/run_all.sh runs the same stages as pwin_<ds>)
# ENV  PWS_WINDOWS_NM  comma-separated windows in nm (default 300,400,500,750,1000,1500,2000,3000); must include 1000
#      PWS_CHECK_N     neurons per task checked against one_neuron() (default 25; "all")
#      PWS_NP_CALL     label written to the `np_call` column (default "final"); set it when the NP-DCV table is not the
#                      final call, so a substituted input can never pass as the paper's
#      F3R_WORK, F3R_COHORT, F3R_<DS>_{DET,FLAGS,SYN,SWC}, F3R_LIMIT   as the parent

PWS_PARENT <- "R/process/presyn_pools_measure.R"
for (.e in parse(PWS_PARENT, keep.source = FALSE)) {
  .head <- if (is.call(.e)) as.character(.e[[1]])[1] else ""
  if (.head %in% c("if", "stop")) next          # the parent's stage blocks and its usage stop()
  eval(.e, globalenv())
}
stopifnot(exists("one_neuron"), exists("pieces_of"), exists("nn1"), exists("read_swc"), exists("COMPS"),
          EXTRA_NM == 1000, PIECE_UM == 0.5)     # the parent this sweep was written against
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else ""
WINDOWS_NM <- sort(unique(as.numeric(strsplit(Sys.getenv("PWS_WINDOWS_NM", "300,400,500,750,1000,1500,2000,3000"), ",")[[1]])))
stopifnot(all(is.finite(WINDOWS_NM)), all(WINDOWS_NM > 0), 1000 %in% WINDOWS_NM)
CHECK_N <- Sys.getenv("PWS_CHECK_N", "25")
NP_CALL <- Sys.getenv("PWS_NP_CALL", "final")
CHECK_COLS <- c("n_pieces", "cable_um", "cable_elig_um", "n_all", "n_syn", "n_off", "n_off_moved", "n_pre", "n_pre_sites",
                "r_med_nm", "r_med_elig_nm", "r_med_near_nm")

# one_neuron()'s pools (R/process/presyn_pools_measure.R), with EXTRA_NM replaced by each window in turn
sweep_neuron <- function(rid, D, Sx, swc_path) {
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
  near_k <- kidx[nn1(pc$xyz[kidx, , drop = FALSE], D)$idx]
  arb <- !peri
  pre_k <- nn1(pc$xyz[kidx, , drop = FALSE], Sx)
  pre_piece <- kidx[pre_k$idx]
  site_key <- paste(Sx[, 1], Sx[, 2], Sx[, 3])
  lk <- pc$lab[near_k]; lp <- pc$lab[pre_piece]
  rows <- data.table::rbindlist(lapply(WINDOWS_NM, function(w) {
    elig <- keep & dpre_p > w
    off <- arb & d2p > w; syn <- arb & d2p <= w
    eidx <- which(elig)
    pool_off <- near_k
    if (length(eidx) && any(off & !elig[near_k])) {
      mv <- which(off & !elig[near_k])
      pool_off[mv] <- eidx[nn1(pc$xyz[eidx, , drop = FALSE], D[mv, , drop = FALSE])$idx]
    }
    lo <- pc$lab[pool_off]
    data.table::rbindlist(lapply(names(COMPS), function(cn) {
      L <- COMPS[[cn]]
      pk <- keep & pc$lab %in% L
      data.table::data.table(id = rid, comp = cn, window_nm = w, n_pieces = sum(pk),
        cable_um = sum(pc$len[pk]), cable_elig_um = sum(pc$len[pk & elig]),
        n_all = sum(arb & lk %in% L), n_syn = sum(syn & lk %in% L), n_off = sum(off & lo %in% L),
        n_off_moved = sum(off & lo %in% L & !elig[near_k]),
        n_pre = sum(lp %in% L), n_pre_sites = data.table::uniqueN(site_key[lp %in% L]),
        r_med_nm = if (any(pk)) stats::median(pc$r[pk]) else NA_real_,
        r_med_elig_nm = if (any(pk & elig)) stats::median(pc$r[pk & elig]) else NA_real_,
        r_med_near_nm = if (any(pk & !elig)) stats::median(pc$r[pk & !elig]) else NA_real_)
    }))
  }))
  stat <- base[, `:=`(status = "ok", n_det = nrow(D), n_peri_soma = sum(peri), n_pre_rows = nrow(Sx),
                      n_pre_sites_total = data.table::uniqueN(site_key),
                      dcv_node_med_nm = stats::median(ni$d), pre_piece_med_nm = stats::median(pre_k$d),
                      swc_nodes = nrow(S$xyz), swc_root_lab = S$lab[S$root])]
  list(stat = stat, rows = rows)
}

# the 1,000 nm rows must be one_neuron()'s, column for column
check_against_parent <- function(rid, D, Sx, swc_path, rows) {
  ref <- one_neuron(rid, D, Sx, swc_path)$rows
  mine <- rows[window_nm == 1000]
  if (is.null(ref) || !nrow(mine)) stop("presyn_window_sweep self-check: no rows to compare for ", rid)
  ref <- ref[match(mine$comp, ref$comp)]
  for (v in CHECK_COLS) {
    a <- mine[[v]]; b <- ref[[v]]
    if (!isTRUE(all.equal(a, b, tolerance = 1e-12, check.attributes = FALSE)))
      stop("presyn_window_sweep self-check FAILED for ", rid, ", column ", v, ": sweep ", paste(format(a), collapse = " "),
           " vs one_neuron() ", paste(format(b), collapse = " "))
  }
  TRUE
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
  n_check <- if (identical(CHECK_N, "all")) length(ids) else as.integer(CHECK_N)
  t0 <- Sys.time(); st <- list(); rw <- list(); checked <- 0L
  for (k in seq_along(ids)) {
    rid <- ids[k]
    D <- if (!is.null(Dl[[rid]])) as.matrix(Dl[[rid]]); Sx <- if (!is.null(Pl[[rid]])) as.matrix(Pl[[rid]])
    swc <- file.path(cf$swc, sprintf(cf$swc_name, rid))
    r <- tryCatch(sweep_neuron(rid, D, Sx, swc),
                  error = function(e) list(stat = data.table::data.table(id = rid,
                                       status = paste("error:", conditionMessage(e))), rows = NULL))
    # the self-check is outside the tryCatch: a mismatch must stop the task, not become a status line
    if (!is.null(r$rows) && checked < n_check) { check_against_parent(rid, D, Sx, swc, r$rows); checked <- checked + 1L }
    st[[k]] <- r$stat; rw[[k]] <- r$rows
    if (k %% 50 == 0) message(sprintf("%d / %d (%.0f s)", k, length(ids), as.numeric(Sys.time() - t0, units = "secs")))
  }
  st <- data.table::rbindlist(st, fill = TRUE); rw <- data.table::rbindlist(rw, fill = TRUE)
  st[, n_checked_task := checked]
  data.table::fwrite(st, file.path(WORK, sprintf("%s_pws_status_%03d.csv", ds, task)))
  data.table::fwrite(rw, file.path(WORK, sprintf("%s_pws_rows_%03d.csv", ds, task)))
  message(sprintf("task %d: %d neurons, %d ok, %d checked against one_neuron() at 1,000 nm (all identical), windows %s nm, %.0f s",
                  task, nrow(st), sum(st$status == "ok"), checked, paste(WINDOWS_NM, collapse = "/"),
                  as.numeric(Sys.time() - t0, units = "secs")))
  quit(save = "no")
}

if (stage == "merge") {
  ds <- args[2]
  rd <- function(pat) data.table::rbindlist(lapply(Sys.glob(file.path(WORK, sprintf(pat, ds))),
                                                   data.table::fread, colClasses = c(id = "character")), fill = TRUE)
  st <- rd("%s_pws_status_*.csv"); rw <- rd("%s_pws_rows_*.csv")
  n_cohort <- length(cohort_ids(ds))
  if (data.table::uniqueN(st$id) != n_cohort)
    warning(sprintf("presyn_window_sweep merge %s: %d neurons in the task files, %d in the cohort -- tasks MISSING",
                    ds, data.table::uniqueN(st$id), n_cohort), call. = FALSE, immediate. = TRUE)
  m <- merge(rw, st, by = "id", all.x = TRUE)
  m[, `:=`(dataset = ds, np_call = NP_CALL)]
  out <- file.path(WORK, sprintf("presyn_window_sweep_measures_%s.csv.gz", ds))
  data.table::fwrite(m, out)
  data.table::fwrite(st, file.path(WORK, sprintf("presyn_window_sweep_status_%s.csv", ds)))
  message(sprintf("merge %s: %d of %d cohort neurons, %d rows, windows %s nm, np_call %s, status: %s -> %s", ds,
                  data.table::uniqueN(st$id), n_cohort, nrow(m), paste(sort(unique(m$window_nm)), collapse = "/"), NP_CALL,
                  paste(names(table(sub(":.*", "", st$status))), table(sub(":.*", "", st$status)), collapse = "; "), out))
  quit(save = "no")
}

stop("usage: presyn_window_sweep_measure.R measure <ds> <task> <ntask> | merge <ds>   (prep: presyn_pools_measure.R prep <ds>)")
