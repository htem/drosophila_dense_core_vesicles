########################################################################
#### neurite_trunk_measure.R -- NP-DCVs along the TRUNK (primary neurite  ####
#### + linker, soma to where the arbour starts), shared FAFB/BANC     ####
#### format (figure 3 panel d, ASB 2026-11-10)                       ####
########################################################################
#
# QUESTION (ASB). Along the trunk, do NP-DCVs sit in PACKETS at intervals (IPC / m_NSC_DILP: clumps spaced down the
# trunk), in a continuous STREAM, or SPECKLED? This producer writes the positions; R/analysis/neurite_trunk_waves.R scores
# them. Static EM cannot show motion: the tables describe placement only.
#
# DEFINITIONS (skeleton only, identical in FAFB and BANC; full text in the docstring of python/presynapse/neurite_trunk.py)
#   root      SWC root, checked against the soma centre (FAFB: data/derived/neurite_trunk/fafb_soma_centre.csv.gz, stage
#             `soma`); re-rooted at the nearest node when > 5 um away (22 of 28,545 local FAFB skeletons).
#   main path at each branch point, the child with the most downstream cable.
#   end       the first branch point OUTSIDE the soma zone where the second-largest child subtree holds >= X of total
#             cable. Inside the soma zone (a5 rule: <= 5 um geodesic or <= 10 um Euclidean from the root) branch
#             points do not end the trunk: the FAFB soma is a hub of skeleton spokes (m_NSC_DILP roots: median 18.5
#             children over the 18 IPCs), and counting them ended 9 of 18 IPC trunks at the soma.
#   X         (ties in the median |end difference|, within 0.5 um, go to the largest share within 5 um)
#             SHARED_X = 0.17 in FAFB and BANC (coordinator decision 2026-11-10, final: keep the X both datasets were
#             measured at; FAFB optimum 0.17, BANC optimum 0.15 at 22.51 vs 22.79 um median end difference, a flat curve). Stage `choosex` still writes each dataset's
#             agreement table and its own optimum (chosen_x.txt) for the record; `measure` uses SHARED_X unless
#             F3R_TRUNK_X is set.
#   s         path distance from the soma exclusion edge; NP-DCVs take their nearest 0.5-um piece of the whole
#             neuron and are kept when it is a kept trunk piece (NOT a5's nearest KEPT piece, which piled NP-DCVs just
#             outside the 10-um soma cut onto s = 0).
#   cohort    also requires a soma root: neurons whose soma lies outside the volume (flow afferent, ascending,
#             sensory classes) are measured but left out (root_is_soma column).
#   NP-DCVs   FAFB: the final-chain NP table (fafbcellcore3 cut033 is_np, run_final_20261107/np/); `prep` STOPS if its
#             counts json does not name the fafbcellcore3 flags or the row count differs. Never all detections.
# COHORT  trunk >= 50 um and >= 50 NP-DCVs on the trunk (no presynapse or DCV-rich-type requirement). Every neuron with
#         >= 50 NP-DCVs in total and an SWC is measured; the all-neuron table keeps the status of each.
#
# STAGES (heavy ones on O2; F3R_TRUNK_OUT = output dir, default $DCV_SSL_DATA1/f3r_trunk/<ds>)
#   soma    <ds>                       laptop, FAFB: soma centres from the soma-model detections (positions only)
#   prep    <ds> <ntask>               NP-DCVs, presynapse rows and mito boxes of the candidates, split by task
#   xscan   <ds> <task> <ntask>        per candidate and X: skeleton end and label end
#   choosex <ds>                       agreement table -> trunk_xscan_summary_<ds>.csv, chosen_x.txt
#   measure <ds> <task> <ntask>        shared format, per task (parts/)
#   merge   <ds>                       trunk_neurons_<ds>.csv, trunk_neurons_all_<ds>.csv.gz, trunk_dcv_<ds>.parquet,
#                                      trunk_cable_<ds>.parquet (columns: python/presynapse/neurite_trunk.py)
# The python helper (python/presynapse/neurite_trunk.py; it imports python/presynapse/dcv_packets.py for the a5 SWC reader, 0.5-um pieces, soma
# rule and the mesh radius) does the geometry; this file is the entry point and holds the X choice.
#
# PRIMARY NEURITE ONLY (ASB redirect 2026-11-10): the same stages with F3R_LAB_SET=7 (label 7 = primary neurite),
# F3R_X_GRID=0.005,0.15,0.005, F3R_X_RANGE=0.005,0.15, F3R_LAB_MIN=2, F3R_COH_LEN=30, F3R_COH_N=30, F3R_TRUNK_X = the
# chosen X_pn (data/derived/neurite_trunk/pn_x_choice.csv) and F3R_TRUNK_OUT = $DCV_SSL_DATA1/f3r_trunk/<ds>_pn. The
# primary neurite is the main path from the soma edge to the first branch point beyond the soma zone whose side
# subtree holds >= X_pn of total cable, for ALL neurons (labels only choose X_pn and are reported beside it).
#
# BANC TRACK: add a "banc" entry to DS in python/presynapse/neurite_trunk.py (or a sibling R/process/neurite_trunk_measure_banc.R that
# calls the same stages); do not change the FAFB entry or delete this code. The shared definition, cohort rule and
# output columns are above; X should be one value across datasets (coordinator's call if the two optima differ).

source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else ""
ds <- if (length(args) > 1) args[2] else "fafb"
D1 <- dcv_o2_root()
OUT <- Sys.getenv("F3R_TRUNK_OUT", file.path(D1, "f3r_trunk", ds))
CODE <- Sys.getenv("F3R_TRUNK_CODE", ".")                       # checkout holding python/
PY <- Sys.getenv("F3R_PY", "/home/ab714/.conda/envs/dcvssl/bin/python")
SOMA <- Sys.getenv("F3R_SOMA", file.path(CODE, "data", "derived", "neurite_trunk", sprintf("%s_soma_centre.csv.gz", ds)))
X_RANGE <- as.numeric(strsplit(Sys.getenv("F3R_X_RANGE", "0.02,0.20"), ",")[[1]])
SHARED_X <- "0.17"
LAB_MIN_UM <- as.numeric(Sys.getenv("F3R_LAB_MIN", "10"))

suppressPackageStartupMessages(library(data.table))

py <- function(...) {
  env <- c(sprintf("DCV_PACKETS_CODE=%s", normalizePath(CODE)), sprintf("F3R_SOMA=%s", SOMA),
           "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1")
  st <- system2(PY, c(file.path(CODE, "python", "presynapse", "neurite_trunk.py"), ...), env = env)
  if (st != 0) stop("neurite_trunk.py ", paste(..., collapse = " "), " exited ", st)
}

if (stage == "soma") {
  # Soma centre per neuron = the soma-model cutout centre: center_x/y in 4 nm voxels (constant per root), z = median of
  # center_z (40 nm sections) over the neuron's soma detections. Only positions are read.
  stopifnot(ds == "fafb")
  f <- Sys.getenv("F3R_SOMA_DET", "data/fafb/fafb_783_soma_dcv_detection.feather")
  t <- data.table::as.data.table(arrow::read_feather(f, col_select = c("root_783", "center_x", "center_y", "center_z")))
  s <- t[, .(soma_x = 4 * center_x[1], soma_y = 4 * center_y[1], soma_z = 40 * stats::median(center_z),
             n_x = data.table::uniqueN(center_x)), by = root_783]
  if (mean(s$n_x > 1) > 0.01) stop("center_x is not constant per root: the cutout-centre assumption broke")
  dir.create(dirname(SOMA), showWarnings = FALSE, recursive = TRUE)
  data.table::fwrite(s[, .(id = as.character(root_783), soma_x, soma_y, soma_z)], SOMA)
  message(sprintf("soma: %d neurons -> %s", nrow(s), SOMA))
  quit(save = "no")
}

if (stage == "prep") { py("prep", ds, OUT, args[3]); quit(save = "no") }

if (stage == "xscan") {
  task <- as.integer(args[3])
  cand <- data.table::fread(file.path(OUT, "prep", "candidates.csv"), colClasses = c(root = "character"))
  dir.create(file.path(OUT, "xscan"), showWarnings = FALSE)
  idf <- file.path(OUT, "xscan", sprintf("ids_%03d.txt", task))
  writeLines(cand[task == as.integer(args[3])]$root, idf)
  py("xscan", ds, idf, file.path(OUT, "xscan", sprintf("xscan_%03d.csv", task)))
  quit(save = "no")
}

choose_x <- function(xs) {
  v <- xs[has_split_labels == TRUE & lab_end_um >= LAB_MIN_UM]
  v[, skel := pmax(skel_end_um, 0)]
  S <- v[, .(n = .N, median_abs_diff_um = stats::median(abs(skel - lab_end_um)),
             median_len_ratio = stats::median(skel / lab_end_um), share_within_10um = mean(abs(skel - lab_end_um) <= 10),
             share_within_5um = mean(abs(skel - lab_end_um) <= 5), mean_abs_diff_um = mean(abs(skel - lab_end_um)),
             median_signed_diff_um = stats::median(skel - lab_end_um)), by = X][order(X)]
  S[, in_range := X >= X_RANGE[1] - 1e-9 & X <= X_RANGE[2] + 1e-9]
  # minimise the median |end difference|; ties (within 0.5 um of the minimum: for the primary neurite the median is 0
  # at every X) are broken by the largest share within 5 um
  cand <- S[in_range == TRUE][median_abs_diff_um <= min(median_abs_diff_um) + 0.5]
  best <- cand[which.max(share_within_5um)]$X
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
  py("measure", ds, OUT, args[3], args[4])
  quit(save = "no")
}

if (stage == "merge") { py("merge", ds, OUT); quit(save = "no") }

stop("usage: neurite_trunk_measure.R soma|prep|xscan|choosex|measure|merge <ds> [task ntask]")
