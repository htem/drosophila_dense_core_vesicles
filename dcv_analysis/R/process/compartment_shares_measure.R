########################################################################
#### Share of ALL mapped NP-DCVs by compartment, every neuron with   ####
#### >= 1 NP-DCV (figure 3 row 1)                                    ####
########################################################################
#
# ONE CODE PATH, `dataset` A PARAMETER. Every root in the final NP-DCV table (not a cohort) is measured. Each NP-DCV
# takes a compartment by the presyn_pools rule (R/process/presyn_pools_measure.R, whose read_swc / pieces_of / nn1 are copied
# here unchanged so the two give the same answer on the same neuron):
#   soma          nearest SWC node within 5 um geodesic of the SWC root, OR the DCV within 10 um Euclidean of the root
#                 (a5 PERI_UM, SOMA_EUC_UM) -- the presyn_pools / a5 soma rule; PLUS any DCV whose nearest SWC node, or
#                 nearest kept 0.5 um piece, carries the SWC soma label (1). The label-only part is counted apart
#                 (n_soma_lab) so the pure presyn_pools rule can be recovered.
#   other DCVs    the label of the nearest KEPT 0.5 um piece (pieces outside the soma rule): 2 axon, 3 dendrite,
#                 4 linker, 7 primary neurite. A neuron with no label 2 or 3 on any node is UNSPLIT: all its non-soma
#                 NP-DCVs are `unsplit` whatever their labels. In a split neuron, a DCV whose piece has any other label
#                 (0, 5, 6, ...) is `unsplit_node`.
#   no skeleton   a root with NP-DCVs and no SWC file (status "no swc"), or an SWC with < 2 nodes ("degenerate swc").
# The presyn_pools comp sums (n_all: non-soma-rule DCVs by nearest kept piece, labels 2 / 3 / 4+7) are written as
# pools_axon / pools_dendrite / pools_pnl so data/derived/presynapse/presyn_pools_per_neuron.csv.gz can be reproduced.
#
# INPUTS (O2)
#   FAFB  np_dcv_table("fafb"): the NP-only per-DETECTION table of the triage NP-DCV call (settings/np_dcv_source.csv;
#         np/*.counts.json, checked by np_dcv_check_table). root_783 string, x y z nm (FlyWire space).
#   BANC  np_dcv_table("banc"): the NP-only per-SECTION table of the same call; is_rep_subpixel rows = one per detection.
#         root_id uint64 (v888), global_{x,y,z}_nm.
#   Under a partial NP source (triage_t1) only neurons whose every DCV is called are kept (warned): the per-neuron table
#   then covers the tier-1 neurons only.
#   Sub-pixel exports only: BANC picks is_rep_subpixel and falls back to is_rep, with a
#   warning, for a table cut from the plain export (cell_dcv_rep_column). Only position and root are read, but both are
#   the rep section's, which moves for ~12-13% of DCVs between the two flags (FAFB: the table's x y z / root_783 are the
#   rep section's as python/process/build_fafb_cell_dcv_v2_detections.py writes it; the run_final copy is from the plain export).
#   SWC   FAFB connectomes/fafb/fafb_fafb_space_swc/<id>.swc (identical to run_final's swc_cache);
#         BANC connectomes/banc/banc_888/banc_banc_space_split_swc/<id>_split.swc (nm).
# STAGES (O2; F3R_WORK holds the shards)
#   prep    Rscript R/process/compartment_shares_measure.R prep <fafb|banc> [nshard]
#           -> $F3R_WORK/<ds>_det/shard=<k>/ (root, x, y, z; shard = last 6 digits of the root id mod nshard)
#   measure Rscript R/process/compartment_shares_measure.R measure <ds> <shard>  -> $F3R_WORK/<ds>_comp_<shard>.csv
#   merge   Rscript R/process/compartment_shares_measure.R merge <ds>  -> $F3R_WORK/compartment_per_neuron_<ds>.csv.gz
#   (copied to data/derived/compartment/; analysed by R/analysis/compartment_shares.R)

source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else ""
D1   <- dcv_o2_root()
CX   <- dcv_connectomes_root()
WORK <- Sys.getenv("F3R_WORK", "f3r_work")
CFG <- list(
  fafb = list(det = Sys.getenv("F3R_FAFB_DET", np_dcv_table("fafb")),
              swc = Sys.getenv("F3R_FAFB_SWC", file.path(CX, "fafb", "fafb_fafb_space_swc")), swc_name = "%s.swc"),
  banc = list(det = Sys.getenv("F3R_BANC_DET", np_dcv_table("banc")),
              swc = Sys.getenv("F3R_BANC_SWC", file.path(CX, "banc", "banc_888", "banc_banc_space_split_swc")),
              swc_name = "%s_split.swc"))
PIECE_UM <- 0.5; PERI_UM <- 5; SOMA_EUC_UM <- 10
LAB_COMP <- c(`1` = "soma", `2` = "axon", `3` = "dendrite", `4` = "linker", `7` = "primary_neurite")
COMP_OUT <- c("soma", "primary_neurite", "linker", "axon", "dendrite", "unsplit", "unsplit_node")

suppressPackageStartupMessages({ library(data.table); library(arrow); library(dplyr) })
source("R/startup/cell_dcv_source.R")   # cell_dcv_rep_column(): is_rep_subpixel, is_rep only with a warning
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)

# --------------------------------------------------------------------------------------------------------------- prep
if (stage == "prep") {
  ds <- args[2]; nsh <- if (length(args) >= 3) as.integer(args[3]) else 64L
  cf <- CFG[[ds]]
  if (!nzchar(Sys.getenv(sprintf("F3R_%s_DET", toupper(ds))))) np_dcv_check_table(ds, cf$det)
  d <- arrow::open_dataset(cf$det)
  if (ds == "fafb") {
    q <- d |> dplyr::transmute(root = root_783, x = as.numeric(x), y = as.numeric(y), z = as.numeric(z))
  } else {
    rep_col <- cell_dcv_rep_column(names(d), cf$det)
    if (is.na(rep_col)) stop("compartment_shares_measure: BANC NP table has neither is_rep_subpixel nor is_rep")
    q <- d |> dplyr::filter(!!rlang::sym(rep_col)) |>
      dplyr::transmute(root = as.character(root_id), x = as.numeric(global_x_nm), y = as.numeric(global_y_nm),
                       z = as.numeric(global_z_nm))
  }
  # root ids are 18-digit strings (never doubles); root "0" = detections assigned to no neuron, counted and dropped
  n_tot <- q |> dplyr::count() |> dplyr::collect() |> dplyr::pull(n)
  n_bad <- q |> dplyr::filter(is.na(root) | nchar(root) != 18L) |> dplyr::count() |> dplyr::collect() |> dplyr::pull(n)
  cr <- np_dcv_complete_roots(ds)
  if (!is.null(cr)) {
    n_in <- q |> dplyr::distinct(root) |> dplyr::count() |> dplyr::collect() |> dplyr::pull(n)
    q <- q |> dplyr::filter(root %in% cr)
    warning(sprintf("prep %s: NP-DCV source %s is partial: kept only the %d neurons whose every DCV is called (of %d with an NP-DCV)",
                    ds, np_dcv_source(), length(cr), n_in), call. = FALSE, immediate. = TRUE)
  }
  q <- q |> dplyr::filter(!is.na(root), nchar(root) == 18L) |>
    dplyr::mutate(shard = as.integer(substr(root, 13L, 18L)) %% nsh)
  out <- file.path(WORK, sprintf("%s_det", ds))
  arrow::write_dataset(q, out, partitioning = "shard", format = "parquet")
  chk <- arrow::open_dataset(out) |> dplyr::count() |> dplyr::collect() |> dplyr::pull(n)
  nr <- arrow::open_dataset(out) |> dplyr::distinct(root) |> dplyr::collect() |> nrow()
  message(sprintf("prep %s: %s NP-DCV rows in; %s with no 18-digit root (dropped); %s written on %s roots; %d shards",
                  ds, format(n_tot, big.mark = ","), format(n_bad, big.mark = ","), format(chk, big.mark = ","),
                  format(nr, big.mark = ","), nsh))
  stopifnot(chk + n_bad == n_tot)
  quit(save = "no")
}

# ------------------------------------------------------------------------------------- geometry (as presyn_pools_measure.R)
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
  j <- seq_along(e) - rep(cumsum(k) - k, k)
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

lab_string <- function(x) if (!length(x)) "" else { tb <- table(x); paste(names(tb), as.integer(tb), sep = ":", collapse = ";") }

one_neuron <- function(rid, D, swc_path) {
  st <- data.table::data.table(id = rid, n_np = nrow(D))
  if (!file.exists(swc_path)) return(st[, status := "no swc"])
  S <- read_swc(swc_path)
  if (nrow(S$xyz) < 2) return(st[, `:=`(status = "degenerate swc", swc_nodes = nrow(S$xyz))])
  pc <- pieces_of(S)
  rxyz <- S$xyz[S$root, ]
  keep <- pc$geo > PERI_UM & sqrt(colSums((t(pc$xyz) - rxyz)^2)) / 1000 > SOMA_EUC_UM
  kidx <- which(keep)
  ni <- nn1(S$xyz, D)
  peri <- pc$node_geo[ni$idx] <= PERI_UM | sqrt(colSums((t(D) - rxyz)^2)) / 1000 <= SOMA_EUC_UM
  lab_node <- S$lab[ni$idx]
  # nearest KEPT piece (the presyn_pools rule); a skeleton with no kept piece falls back to the nearest node's label
  lk <- if (length(kidx)) pc$lab[kidx[nn1(pc$xyz[kidx, , drop = FALSE], D)$idx]] else lab_node
  somalab <- !peri & (lab_node == 1L | lk == 1L)
  split <- any(S$lab %in% c(2L, 3L))
  comp <- rep(NA_character_, nrow(D))
  comp[peri | somalab] <- "soma"
  rest <- is.na(comp)
  if (!split) comp[rest] <- "unsplit" else {
    m <- unname(LAB_COMP[as.character(lk[rest])])
    comp[rest] <- ifelse(is.na(m), "unsplit_node", m)
  }
  cnt <- vapply(COMP_OUT, function(cn) sum(comp == cn), 0)
  names(cnt) <- paste0("n_", COMP_OUT)
  cab <- vapply(c(axon = 2L, dendrite = 3L, linker = 4L, primary_neurite = 7L),
                function(l) sum(pc$len[keep & pc$lab == l]), 0)
  st[, `:=`(status = "ok", split = split, n_soma_rule = sum(peri), n_soma_lab = sum(somalab))]
  st[, names(cnt) := as.list(cnt)]
  # lab_soma_rule: the SWC label of the nearest NODE of each soma-rule DCV, for the sensitivity in which the soma rule is
  # applied only where the SWC root is a soma (root label 1 / 4 / 7, not an axon or dendrite cut end)
  st[, `:=`(lab_nonsoma_unsplit = lab_string(lk[comp %in% c("unsplit", "unsplit_node")]),
            lab_soma_rule = lab_string(lab_node[peri]),
            pools_axon = sum(!peri & lk == 2L), pools_dendrite = sum(!peri & lk == 3L),
            pools_pnl = sum(!peri & lk %in% c(4L, 7L)), n_kept_pieces = length(kidx),
            cable_axon_um = cab[["axon"]], cable_dendrite_um = cab[["dendrite"]], cable_linker_um = cab[["linker"]],
            cable_pn_um = cab[["primary_neurite"]], cable_other_um = sum(pc$len[keep & !pc$lab %in% c(2L, 3L, 4L, 7L)]),
            swc_nodes = nrow(S$xyz), swc_root_lab = S$lab[S$root], swc_labels = lab_string(S$lab),
            dcv_node_med_nm = stats::median(ni$d), dcv_node_p95_nm = unname(stats::quantile(ni$d, 0.95)))]
  st
}

# ------------------------------------------------------------------------------------------------------------ measure
if (stage == "measure") {
  ds <- args[2]; k <- as.integer(args[3]); cf <- CFG[[ds]]
  lim <- as.integer(Sys.getenv("F3R_LIMIT", "0"))
  det <- arrow::open_dataset(file.path(WORK, sprintf("%s_det", ds))) |> dplyr::filter(shard == k) |>
    dplyr::select(root, x, y, z) |> dplyr::collect() |> data.table::as.data.table()
  ids <- sort(unique(det$root))
  if (lim > 0) ids <- head(ids, lim)
  Dl <- split(det[root %chin% ids, .(x, y, z)], det[root %chin% ids]$root)
  t0 <- Sys.time(); out <- vector("list", length(ids))
  for (i in seq_along(ids)) {
    rid <- ids[i]
    out[[i]] <- tryCatch(one_neuron(rid, as.matrix(Dl[[rid]]), file.path(cf$swc, sprintf(cf$swc_name, rid))),
                         error = function(e) data.table::data.table(id = rid, n_np = nrow(Dl[[rid]]),
                                                                   status = paste("error:", conditionMessage(e))))
    if (i %% 500 == 0) message(sprintf("shard %d: %d / %d (%.0f s)", k, i, length(ids),
                                       as.numeric(Sys.time() - t0, units = "secs")))
  }
  out <- data.table::rbindlist(out, fill = TRUE)
  data.table::fwrite(out, file.path(WORK, sprintf("%s_comp_%03d.csv", ds, k)))
  message(sprintf("shard %d done: %d roots, %d ok, %.0f s", k, nrow(out), sum(out$status == "ok"),
                  as.numeric(Sys.time() - t0, units = "secs")))
  quit(save = "no")
}

if (stage == "merge") {
  ds <- args[2]
  fs <- Sys.glob(file.path(WORK, sprintf("%s_comp_*.csv", ds)))
  m <- data.table::rbindlist(lapply(fs, data.table::fread, colClasses = c(id = "character")), fill = TRUE)
  stopifnot(!anyDuplicated(m$id), !any(grepl("e\\+", m$id)))
  m[, dataset := ds]
  data.table::fwrite(m, file.path(WORK, sprintf("compartment_per_neuron_%s.csv.gz", ds)))
  message(sprintf("merge %s: %d shard files, %d roots, %s NP-DCVs; status: %s", ds, length(fs), nrow(m),
                  format(sum(m$n_np), big.mark = ","),
                  paste(names(table(sub(":.*", "", m$status))), table(sub(":.*", "", m$status)), collapse = "; ")))
  quit(save = "no")
}

stop("usage: compartment_shares_measure.R prep <ds> [nshard] | measure <ds> <shard> | merge <ds>")
