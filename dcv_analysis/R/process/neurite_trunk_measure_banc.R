########################################################################
#### neurite_trunk_measure_banc.R -- NP-DCVs along the TRUNK, BANC v888 ####
#### (BANC entry of the neurite_trunk producer; figure 3 panel d)   ####
########################################################################
#
# ONE CODE PATH for BANC and FAFB, so a dataset difference cannot come from the pipeline. The trunk definition, X scan, NP-DCV assignment, cable table and merge are those of
# python/presynapse/neurite_trunk.py (FAFB track, entry R/process/neurite_trunk_measure.R), imported unchanged through
# python/presynapse/neurite_trunk_banc.py, which registers DS["banc"] and re-bins BANC's ~0.1-um cable pieces onto a 0.5-um grid.
# This file holds only what is BANC-specific: the loaders (prep, layout) and the stage wrappers. The definitions are
# in python/presynapse/neurite_trunk.py's docstring; in short: soma root (re-rooted at the node nearest the soma centre when > 5 um
# away), main path = most downstream cable, trunk end = first branch point outside the soma zone whose second-largest
# child holds >= X of total cable, s from the soma exclusion edge, NP-DCVs on their nearest piece of the whole neuron.
#
# BANC LOADERS
#   NP-DCVs    the NP-only per-SECTION table of the triage NP-DCV call (np_dcv_table("banc"), settings/np_dcv_source.csv),
#              is_rep_subpixel rows = one per detection, global_*_nm (as presyn_pools_measure.R prep). EVERY root (no
#              DCV-rich-type filter). layout STOPS if the counts json does not name the active NP flags
#              (np_dcv_check_table) or the one-per-detection total differs from its detections_np. Under a partial NP
#              source (triage_t1) candidates are restricted to neurons whose every DCV is called (warned): the trunk
#              cohort is then the tier-1 neurons only.
#   presynapses  banc_888_synapses_v3_enriched.parquet rows with the neuron as pre_root_id, presyn_x/y/z x (16, 16, 45) nm,
#              ALL rows (FAFB counts presynapse rows; neurite_trunk.py dedups nothing).
#   mitochondria  banc_mito_hosts_v888.parquet, host_root_id (never the CAVE root), status ok, confidence
#              high; bounding box lo = bbox_b x vox, hi = (bbox_e + 1) x vox at (16, 16, 45) nm, the FAFB convention
#              (prep logs the bbox-centre vs centroid check for e inclusive and exclusive).
#   soma       the nucleus point (data/banc/banc_888_nuclei.csv.gz); a root with several nuclei takes the one nearest its
#              SWC root. No nucleus: no soma record (neurite_trunk.py's rule: root trusted unless the class has its soma
#              outside the volume; cohort column root_is_soma).
#   SWC        banc_888/banc_banc_space_split_swc/<id>_split.swc (nm). Section thickness 45 nm (z_section).
#   annotation data/banc/banc_888_annotations_cache.feather (root_id = v888): cell_type, super_class, side, flow.
#   mesh radius NA: there is no BANC mesh-vertex cache ($DCV_SSL_DATA1/varicosity/ holds fafb_verts only).
#
# STAGES (O2; run from a directory holding R/process/, python/presynapse/neurite_trunk_banc.py and data/banc/{banc_888_nuclei.csv.gz,
#         banc_888_annotations_cache.feather}; source run_final_20261107/wt/o2/r_env.sh; threads 1)
#   prep    banc <task> <ntask>   row groups -> $F3R_TRUNK_WORK/{det,pre,mito}/s<shard>_t<task>.parquet (64 shards by
#                                 the root id's last 3 digits)
#   layout  banc                  neurite_trunk.py's prep layout in $F3R_TRUNK_OUT/prep: candidates.csv (>= 50 NP-DCVs and a
#                                 split SWC; task = shard - 1), det/syn/mito_<task>.parquet, np_counts.csv.gz,
#                                 banc_soma_centre.csv.gz
#   xscan   banc <task>           neurite_trunk.xscan -> $F3R_TRUNK_OUT/xscan/xscan_<task>.csv
#   choosex banc                  FAFB's choose_x() (copied verbatim below) -> trunk_xscan_summary_banc.csv, chosen_x.txt
#   measure banc <task>           neurite_trunk.measure at X = F3R_TRUNK_X (else SHARED_X 0.17) -> parts/
# PRIMARY NEURITE ONLY: the same stages with the FAFB entry's settings, F3R_LAB_SET=7,
# F3R_X_GRID=0.005,0.15,0.005, F3R_X_RANGE=0.005,0.15, F3R_LAB_MIN=2, F3R_COH_LEN=30, F3R_COH_N=30, F3R_TRUNK_X = X_pn and
# F3R_TRUNK_OUT = $DCV_SSL_DATA1/f3r_trunk/banc_pn (its prep/ = a link to banc/prep). The env reaches python/presynapse/neurite_trunk.py.
#   merge   banc                  neurite_trunk.merge -> trunk_neurons_banc.csv, trunk_neurons_all_banc.csv.gz,
#                                 trunk_dcv_banc.parquet, trunk_cable_banc.parquet
#   export  banc <dir>            compact copies (zstd, float32 / int32 nm; same columns) of the four tables in <dir>
#   dcvkey  banc                  group_id (detection key, text) onto trunk_dcv_banc.parquet by exact (root, x, y, z) join
#                                 to the NP table; n_np_soma, n_np_arbor_minus_trunk onto the neuron tables
#   named   banc <src> <dst>      the named-type subset (waves NAMED + SMP168) of the dcv / cable tables, tracked

source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else ""
ds <- if (length(args) > 1) args[2] else "banc"
if (ds != "banc") stop("neurite_trunk_measure_banc.R is the BANC entry; FAFB is R/process/neurite_trunk_measure.R")
suppressPackageStartupMessages({ library(data.table); library(arrow) })
source("R/startup/cell_dcv_source.R")   # cell_dcv_rep_column(): is_rep_subpixel, is_rep only with a warning

D1   <- dcv_o2_root()
CN   <- dcv_connectomes_root()
OUT  <- Sys.getenv("F3R_TRUNK_OUT", file.path(D1, "f3r_trunk", "banc"))
WORK <- Sys.getenv("F3R_TRUNK_WORK", file.path(OUT, "work"))
CODE <- Sys.getenv("F3R_TRUNK_CODE", ".")                              # checkout holding python/presynapse/neurite_trunk.py
PY   <- Sys.getenv("F3R_PY", "python3")
ADAPTER <- Sys.getenv("F3R_BANC_ADAPTER", "python/presynapse/neurite_trunk_banc.py")
CF <- list(det = np_dcv_table("banc"),
           counts = paste0(np_dcv_table("banc"), ".counts.json"),
           syn = file.path(CN, "banc", "banc_888", "banc_888_synapses_v3_enriched.parquet"),
           mito = file.path(Sys.getenv("DCV_MITO", "/path/to/mitochondria"), "banc_mito_hosts_v888.parquet"),
           swc = file.path(CN, "banc", "banc_888", "banc_banc_space_split_swc"), swc_fmt = "%s_split.swc",
           nuc = "data/banc/banc_888_nuclei.csv.gz", vox = c(16, 16, 45))
NS <- 64L; MIN_NP_PREP <- 50L
X_RANGE <- as.numeric(strsplit(Sys.getenv("F3R_X_RANGE", "0.02,0.20"), ",")[[1]])   # as R/process/neurite_trunk_measure.R
LAB_MIN_UM <- as.numeric(Sys.getenv("F3R_LAB_MIN", "10"))
SHARED_X <- "0.17"                                   # one trunk X in FAFB and BANC, the measured 0.17
shard_of <- function(id) as.integer(substring(id, nchar(id) - 2L)) %% NS + 1L
SOMA <- file.path(OUT, "prep", "banc_soma_centre.csv.gz")

py <- function(...) {
  env <- c(sprintf("F3R_TRUNK_CODE=%s", normalizePath(CODE)), sprintf("F3R_SOMA=%s", SOMA),
           sprintf("F3R_BANC_ANN=%s", normalizePath("data/banc/banc_888_annotations_cache.feather")),
           "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1")
  st <- system2(PY, c(ADAPTER, ...), env = env)
  if (st != 0) stop("neurite_trunk_banc.py ", paste(..., collapse = " "), " exited ", st)
}

# --------------------------------------------------------------------------------------------------------------- prep
read_rg <- function(pf, i, cols, id_col) {          # one row group; the id cast to TEXT inside arrow (rule 18)
  nm <- names(pf$GetSchema()); idx <- match(cols, nm) - 1L
  if (anyNA(idx)) stop("columns absent: ", paste(cols[is.na(idx)], collapse = ", "))
  t <- pf$ReadRowGroup(i, column_indices = idx)
  t[[id_col]] <- t[[id_col]]$cast(arrow::utf8())
  data.table::as.data.table(as.data.frame(t))
}
write_shards <- function(d, kind, task) {
  dd <- file.path(WORK, kind); dir.create(dd, showWarnings = FALSE, recursive = TRUE)
  d[, shard := shard_of(root)]
  for (s in seq_len(NS)) arrow::write_parquet(d[shard == s, !"shard"], file.path(dd, sprintf("s%02d_t%03d.parquet", s, task)))
}
if (stage == "prep") {
  task <- as.integer(args[3]); ntask <- as.integer(args[4]); t0 <- Sys.time()
  stream <- function(path, cols, id_col, f) {
    pf <- arrow::ParquetFileReader$create(path); rg <- seq_len(pf$num_row_groups) - 1L
    rg <- rg[rg %% ntask == task - 1L]
    data.table::rbindlist(lapply(rg, function(i) f(read_rg(pf, i, cols, id_col))))
  }
  v <- CF$vox
  rep_col <- cell_dcv_rep_column(names(arrow::ParquetFileReader$create(CF$det)$GetSchema()), CF$det)
  det <- stream(CF$det, c("root_id", rep_col, "global_x_nm", "global_y_nm", "global_z_nm"), "root_id",
                function(d) d[get(rep_col) == TRUE, .(root = root_id, x = as.numeric(global_x_nm), y = as.numeric(global_y_nm),
                                                z = as.numeric(global_z_nm))])
  write_shards(det, "det", task)
  pre <- stream(CF$syn, c("pre_root_id", "presyn_x", "presyn_y", "presyn_z"), "pre_root_id",
                function(d) d[, .(root = pre_root_id, x = presyn_x * v[1], y = presyn_y * v[2], z = presyn_z * v[3])])
  write_shards(pre, "pre", task)
  bb <- c("bbox_bx_vox16", "bbox_ex_vox16", "bbox_by_vox16", "bbox_ey_vox16", "bbox_bz_vox16", "bbox_ez_vox16")
  mi <- stream(CF$mito, c("host_root_id", "status", "confidence", "centroid_x_vox16", "centroid_y_vox16", "centroid_z_vox16", bb),
               "host_root_id", function(d) d[as.character(status) == "ok" & as.character(confidence) == "high"])
  chk <- mi[, .(incl_x = stats::median(abs((bbox_bx_vox16 + bbox_ex_vox16 + 1) / 2 - centroid_x_vox16)),
                excl_x = stats::median(abs((bbox_bx_vox16 + bbox_ex_vox16) / 2 - centroid_x_vox16)),
                incl_z = stats::median(abs((bbox_bz_vox16 + bbox_ez_vox16 + 1) / 2 - centroid_z_vox16)),
                excl_z = stats::median(abs((bbox_bz_vox16 + bbox_ez_vox16) / 2 - centroid_z_vox16)))]
  mi <- mi[, .(root = host_root_id, lo_x = bbox_bx_vox16 * v[1], hi_x = (bbox_ex_vox16 + 1) * v[1],
               lo_y = bbox_by_vox16 * v[2], hi_y = (bbox_ey_vox16 + 1) * v[2],
               lo_z = bbox_bz_vox16 * v[3], hi_z = (bbox_ez_vox16 + 1) * v[3])]
  write_shards(mi, "mito", task)
  message(sprintf("prep banc task %d/%d: %s NP-DCVs, %s presynapse rows, %s high-confidence mitos (%.0f s); bbox-centre vs centroid (vox), median |d| e-inclusive x %.2f z %.2f, e-exclusive x %.2f z %.2f",
                  task, ntask, format(nrow(det), big.mark = ","), format(nrow(pre), big.mark = ","),
                  format(nrow(mi), big.mark = ","), as.numeric(Sys.time() - t0, units = "secs"),
                  chk$incl_x, chk$incl_z, chk$excl_x, chk$excl_z))
  quit(save = "no")
}

# ------------------------------------------------------------------------------------------------------------- layout
if (stage == "layout") {
  js <- paste(readLines(CF$counts, warn = FALSE), collapse = " ")          # flat json: two fields read by regex
  cj <- list(flags = sub('.*"flags"\\s*:\\s*"([^"]*)".*', "\\1", js),
             detections_np = as.numeric(sub('.*"detections_np"\\s*:\\s*([0-9]+).*', "\\1", js)))
  np_dcv_check_table("banc", CF$det)
  CR <- np_dcv_complete_roots("banc")
  P <- file.path(OUT, "prep"); dir.create(P, showWarnings = FALSE, recursive = TRUE)
  rd <- function(kind, s) data.table::rbindlist(lapply(Sys.glob(file.path(WORK, kind, sprintf("s%02d_t*.parquet", s))),
                                                       function(f) data.table::as.data.table(arrow::read_parquet(f))))
  nu <- data.table::fread(CF$nuc, colClasses = c(pt_root_id = "character", nucleus_id = "character"))
  CAND <- vector("list", NS); CNT <- CAND; SO <- CAND; n_det <- 0
  for (s in seq_len(NS)) {
    det <- rd("det", s); n_det <- n_det + nrow(det)
    cnt <- det[, .(n_np = .N), by = root]
    cnt[, has_swc := file.exists(file.path(CF$swc, sprintf(CF$swc_fmt, root)))]
    cand <- cnt[n_np >= MIN_NP_PREP & has_swc == TRUE][order(root)][, task := s - 1L]
    if (!is.null(CR)) {
      nd <- sum(!cand$root %chin% CR)
      if (nd) warning(sprintf("layout shard %d: %d candidates have only a sampled triage call (NP-DCV source %s): DROPPED", s, nd,
                              np_dcv_source()), call. = FALSE, immediate. = TRUE)
      cand <- cand[root %chin% CR]
    }
    k <- sprintf("%03d", s - 1L)
    arrow::write_parquet(det[root %chin% cand$root], file.path(P, sprintf("det_%s.parquet", k)))
    arrow::write_parquet(rd("pre", s)[root %chin% cand$root], file.path(P, sprintf("syn_%s.parquet", k)))
    arrow::write_parquet(rd("mito", s)[root %chin% cand$root], file.path(P, sprintf("mito_%s.parquet", k)))
    # soma centre = nucleus point; several nuclei on one root: the one nearest the SWC root node
    n <- nu[pt_root_id %chin% cand$root]
    multi <- n[, .N, by = pt_root_id][N > 1]$pt_root_id
    if (length(multi)) {
      pick <- vapply(multi, function(r) {
        l <- readLines(file.path(CF$swc, sprintf(CF$swc_fmt, r)), warn = FALSE)
        w <- data.table::fread(text = l[!grepl("^\\s*#", l) & nzchar(trimws(l))], header = FALSE)
        rt <- as.numeric(unlist(w[V7 == -1][1, 3:5]))
        nn <- n[pt_root_id == r]; nn$nucleus_id[which.min(sqrt((nn$x_nm - rt[1])^2 + (nn$y_nm - rt[2])^2 + (nn$z_nm - rt[3])^2))]
      }, "")
      n <- n[!(pt_root_id %chin% multi) | nucleus_id %chin% pick]
    }
    SO[[s]] <- n[, .(id = pt_root_id, soma_x = x_nm, soma_y = y_nm, soma_z = z_nm,
                     n_nuclei = nu[, .N, by = pt_root_id][match(n$pt_root_id, pt_root_id)]$N)]
    CAND[[s]] <- cand; CNT[[s]] <- cnt
    if (s %% 8 == 0) message(sprintf("layout: shard %d / %d", s, NS))
  }
  if (n_det != cj$detections_np) stop("STOP: one-per-detection NP-DCVs ", n_det, " differ from the counts json's detections_np ", cj$detections_np)
  cand <- data.table::rbindlist(CAND); cnt <- data.table::rbindlist(CNT); so <- data.table::rbindlist(SO)
  data.table::fwrite(cand, file.path(P, "candidates.csv")); data.table::fwrite(cnt, file.path(P, "np_counts.csv.gz"))
  data.table::fwrite(so, SOMA)
  message(sprintf("layout banc: %s NP-DCVs (= counts json) on %d roots; %d with >= %d; %d candidates with a split SWC; %d with a soma (nucleus) record (%d multi-nucleus, nearest the SWC root)",
                  format(n_det, big.mark = ","), nrow(cnt), sum(cnt$n_np >= MIN_NP_PREP), MIN_NP_PREP, nrow(cand), nrow(so),
                  sum(so$n_nuclei > 1)))
  quit(save = "no")
}

# --------------------------------------------------------------------------------------------- xscan / X / measure
if (stage == "xscan") {
  task <- as.integer(args[3])
  cand <- data.table::fread(file.path(OUT, "prep", "candidates.csv"), colClasses = c(root = "character"))
  dir.create(file.path(OUT, "xscan"), showWarnings = FALSE)
  idf <- file.path(OUT, "xscan", sprintf("ids_%03d.txt", task))
  ids <- cand[task == as.integer(args[3])]$root
  lim <- as.integer(Sys.getenv("F3R_LIMIT", "0")); if (lim > 0) ids <- head(ids, lim)
  writeLines(ids, idf)
  py("xscan", ds, idf, file.path(OUT, "xscan", sprintf("xscan_%03d.csv", task)))
  quit(save = "no")
}

choose_x <- function(xs) {                         # R/process/neurite_trunk_measure.R choose_x(), verbatim
  v <- xs[has_split_labels == TRUE & lab_end_um >= LAB_MIN_UM]
  v[, skel := pmax(skel_end_um, 0)]
  S <- v[, .(n = .N, median_abs_diff_um = stats::median(abs(skel - lab_end_um)),
             median_len_ratio = stats::median(skel / lab_end_um), share_within_10um = mean(abs(skel - lab_end_um) <= 10),
             share_within_5um = mean(abs(skel - lab_end_um) <= 5),
             median_signed_diff_um = stats::median(skel - lab_end_um)), by = X][order(X)]
  S[, in_range := X >= X_RANGE[1] - 1e-9 & X <= X_RANGE[2] + 1e-9]
  best <- S[in_range == TRUE][which.min(median_abs_diff_um)]$X
  S[, chosen := abs(X - best) < 1e-9]
  S
}

if (stage == "choosex") {
  f <- Sys.glob(file.path(OUT, "xscan", "xscan_*.csv"))
  xs <- data.table::rbindlist(lapply(f, data.table::fread, colClasses = c(id = "character")))
  S <- choose_x(xs)
  data.table::fwrite(S, file.path(OUT, sprintf("trunk_xscan_summary_%s.csv", ds)))
  writeLines(format(S[chosen == TRUE]$X), file.path(OUT, "chosen_x.txt"))
  print(S)
  message(sprintf("choosex %s: %d neurons scanned, %d with labels 4/7 >= %g um; X = %s", ds, data.table::uniqueN(xs$id),
                  S$n[1], LAB_MIN_UM, S[chosen == TRUE]$X))
  quit(save = "no")
}

if (stage == "measure") {
  X <- Sys.getenv("F3R_TRUNK_X", SHARED_X)
  Sys.setenv(F3R_TRUNK_X = X)
  py("measure", ds, OUT, args[3], NS)
  quit(save = "no")
}

if (stage == "merge") { py("merge", ds, OUT); quit(save = "no") }

# ------------------------------------------------------------------------------------------------------------- export
# Same columns, compact types (zstd; float32 positions / distances / radii, int32 nm coordinates) so the BANC tables can
# sit beside the FAFB ones locally. The O2 files in $F3R_TRUNK_OUT are the canonical ones.
if (stage == "export") {
  dst <- args[3]; dir.create(dst, showWarnings = FALSE, recursive = TRUE)
  f32 <- function(v) arrow::Array$create(as.numeric(v), type = arrow::float32())
  i32 <- function(v) arrow::Array$create(as.integer(round(v)), type = arrow::int32())
  compact <- function(f) {
    d <- data.table::as.data.table(arrow::read_parquet(file.path(OUT, f)))
    d[, id := as.character(id)]
    cols <- lapply(names(d), function(k) {
      if (k %in% c("x", "y", "z")) i32(d[[k]])
      else if (is.double(d[[k]]) && !k %in% c("mito")) f32(d[[k]])
      else d[[k]]
    })
    names(cols) <- names(d)
    arrow::write_parquet(do.call(arrow::arrow_table, cols), file.path(dst, f), compression = "zstd", compression_level = 9)
    message(sprintf("export %s: %s rows, %.1f MB", f, format(nrow(d), big.mark = ","), file.size(file.path(dst, f)) / 1e6))
  }
  compact(sprintf("trunk_dcv_%s.parquet", ds)); compact(sprintf("trunk_cable_%s.parquet", ds))
  for (f in c(sprintf("trunk_neurons_%s.csv", ds), sprintf("trunk_neurons_all_%s.csv.gz", ds),
              sprintf("trunk_xscan_summary_%s.csv", ds))) file.copy(file.path(OUT, f), file.path(dst, f), overwrite = TRUE)
  quit(save = "no")
}

# ------------------------------------------------------------------------------------------------------------- dcvkey
# Detection key for the per-DCV table (join to the kind_placement per-DCV appearance). The NP-DCV
# x, y, z of trunk_dcv_banc.parquet ARE the NP table's global_*_nm of the rep row (is_rep_subpixel; is_rep for a table cut from the plain export), so the key is recovered by an exact
# join on (root, x, y, z); group_id is carried as TEXT (uint64 > 2^53 would be corrupted as a double, rule 18). Adds
# group_id to $F3R_TRUNK_OUT/trunk_dcv_banc.parquet in place and to the neuron tables n_np_soma = n_np - n_np_arbour and
# n_np_arbor_minus_trunk = n_np_arbour - n_np_trunk (the helper version run here predates those columns).
if (stage == "dcvkey") {
  fd <- file.path(OUT, sprintf("trunk_dcv_%s.parquet", ds))
  d <- data.table::as.data.table(arrow::read_parquet(fd)); d[, id := as.character(id)]
  ids <- unique(d$id)
  pf <- arrow::ParquetFileReader$create(CF$det)
  rep_col <- cell_dcv_rep_column(names(pf$GetSchema()), CF$det)   # must be the flag prep used
  K <- data.table::rbindlist(lapply(seq_len(pf$num_row_groups) - 1L, function(i) {
    t <- pf$ReadRowGroup(i, column_indices = match(c("root_id", "group_id", rep_col, "global_x_nm", "global_y_nm", "global_z_nm"),
                                                   names(pf$GetSchema())) - 1L)
    t$root_id <- t$root_id$cast(arrow::utf8()); t$group_id <- t$group_id$cast(arrow::utf8())
    x <- data.table::as.data.table(as.data.frame(t))[get(rep_col) == TRUE & root_id %chin% ids]
    x[, .(id = root_id, group_id, x = as.numeric(global_x_nm), y = as.numeric(global_y_nm), z = as.numeric(global_z_nm))]
  }))
  dup <- K[, .N, by = .(id, x, y, z)][N > 1]
  K <- unique(K, by = c("id", "x", "y", "z"))
  d[, `:=`(xr = round(x), yr = round(y), zr = round(z))]
  d <- K[, .(id, xr = x, yr = y, zr = z, group_id)][d, on = c("id", "xr", "yr", "zr")]
  d[, c("xr", "yr", "zr") := NULL]
  gmax <- suppressWarnings(max(as.numeric(d$group_id), na.rm = TRUE))
  message(sprintf("dcvkey %s: %s trunk NP-DCVs, %s with a group_id (%.4f%%); %d NP-table (root, x, y, z) duplicates; max group_id %.4g (2^53 = %.4g)",
                  ds, format(nrow(d), big.mark = ","), format(sum(!is.na(d$group_id)), big.mark = ","),
                  100 * mean(!is.na(d$group_id)), nrow(dup), gmax, 2^53))
  arrow::write_parquet(d, fd)
  for (f in c(sprintf("trunk_neurons_%s.csv", ds), sprintf("trunk_neurons_all_%s.csv.gz", ds))) {
    N <- data.table::fread(file.path(OUT, f), colClasses = c(id = "character"))
    if (all(c("n_np", "n_np_arbour", "n_np_trunk") %in% names(N)))
      N[, `:=`(n_np_soma = n_np - n_np_arbour, n_np_arbor_minus_trunk = n_np_arbour - n_np_trunk)]
    data.table::fwrite(N, file.path(OUT, f))
  }
  quit(save = "no")
}

# -------------------------------------------------------------------------------------------------------------- named
# Small tracked subset (as trunk_{dcv,cable}_fafb_named.parquet): cohort neurons of the named types of
# R/analysis/neurite_trunk_waves.R (NAMED, BANC native cell_type) plus SMP168 (figure 3b's neuron type), all columns.
if (stage == "named") {
  src <- args[3]; dst <- args[4]
  NAMED <- c("m_NSC_DILP", "m_NSC_DH44", "l_NSC_CRZ", "l_NSC_DH31", "DNc01", "DNc02", "s-LNv_a", "s-LNv_b", "l-LNv",
             "DN1a", "EPG", "CB1508", "FB1A", "SMP168")
  N <- data.table::fread(file.path(src, sprintf("trunk_neurons_%s.csv", ds)), colClasses = c(id = "character"))
  ids <- N[cell_type %in% NAMED]$id
  for (k in c("dcv", "cable")) {
    d <- arrow::open_dataset(file.path(src, sprintf("trunk_%s_%s.parquet", k, ds))) |>
      dplyr::filter(id %in% ids) |> dplyr::collect()
    arrow::write_parquet(d, file.path(dst, sprintf("trunk_%s_%s_named.parquet", k, ds)), compression = "zstd")
    message(sprintf("named %s: %d neurons, %s rows", k, length(unique(d$id)), format(nrow(d), big.mark = ",")))
  }
  quit(save = "no")
}

stop("usage: neurite_trunk_measure_banc.R prep banc <task> <ntask> | layout banc | xscan banc <task> | choosex banc | ",
     "measure banc <task> | merge banc | export banc <dir> | dcvkey banc | named banc <src_dir> <dst_dir>")
