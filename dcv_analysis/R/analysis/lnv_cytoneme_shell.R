# Thin processes leaving the soma, and the NP-DCVs inside them: LNv against LNv-sized controls (BANC).
#
# Question: do s-LNv and l-LNv somata carry DCV-filled protrusions (cytonemes) that a zoom panel could show?
# The mesh shape at the soma is read, not the skeleton.
#
# Per neuron:
#   soma centre  the nucleus (data/banc/banc_888_nuclei.csv.gz, one nucleus on the root)
#   R            sphere radius of the measured soma volume (soma_r_um in the perisomatic bands table)
#   processes    the BANC mesh, restricted to the part connected to the soma (largest component within R + 3 um),
#                cut by a shell R + 1 to R + 3 um; each mesh component crossing the shell is one process. Width =
#                2 x the median distance of its vertices from the component's radial axis. THIN = width < 1 um.
#                The widest component is the primary neurite or, in pear-shaped somata (l-LNv), the soma's own tail.
#   DCVs         whole-cell NP-DCVs (BANC is_rep rows flagged is_np in np_dcv_flags("banc"), the triage NP-DCV call
#                every figure 3 producer applies) in the same shell, each assigned to the
#                nearest process vertex within 1 um
# Readout: share of the shell's DCVs that sit in thin processes. The count of thin processes per soma area is
# reported too: it does not separate LNv from controls (thin processes are a general feature of BANC somata).
#
# Inputs (O2, `O2 script perisomatic_dcv_shell.py`; copy the files into one directory and pass it as <points-dir>):
#   banc_888_perisomatic_dcv_bands.csv.gz          all neurons; read here only for soma_r_um
#   banc_888_perisomatic_dcv_points_np.csv.gz      --focus = the 16 LNv + the 51 controls, --np-flags as above,
#                                                  --tag np. NP-DCVs only.
# Controls: neurons with soma R 2.7-5.5 um (the LNv range), one per cell type (right side if present), 25 random
# DCV-rich and 25 random DCV-poor types (median soma dcv_density_score against data/thresholds/peptidergic_threshold.rds
# banc_threshold), numpy default_rng(42); the drawn list is written to data/derived/presynapse/lnv_cytoneme_processes.csv.
# Meshes: bancr::banc_read_neuron_meshes(banc_888_id), cached as .rds in --mesh-dir.
#
# Writes: data/derived/presynapse/lnv_cytoneme_processes.csv (one row per neuron)
#         data/derived/presynapse/lnv_cytoneme_points_exemplar.csv.gz (the exemplar's DCVs within R + 10 um, with in_thin)
#
# Run: Rscript R/analysis/lnv_cytoneme_shell.R <points-dir> <mesh-dir> <controls.csv> [points tags, default np]
#      controls.csv: columns id (banc_888_id, text), ct, group (dcv_rich / dcv_poor / clock; s-LNv / l-LNv rows are checked
#      against the metadata, not added twice). In the rebuild (O2 script npdcv/laptop_rebuild.sh): points-dir = data/cache/lnv_cytoneme_shell
#      (O2 stage lnvshell, fetched), mesh-dir = data/cache_banc_mesh, controls = O2 script npdcv/lnv_shell_roster.csv (the fixed roster).

suppressMessages({library(dplyr); library(igraph); library(RANN)})

EXEMPLAR <- "720575941505232578"   # s-LNv_b, left; thin-process NP-DCV share 11.8%, near the s-LNv median (10.0%)

soma_processes <- function(id, pts, R, ctr, mesh_dir) {
  f <- file.path(mesh_dir, paste0(id, ".rds"))
  if (!file.exists(f)) saveRDS(bancr::banc_read_neuron_meshes(id), f)
  m <- readRDS(f); if (inherits(m, "neuronlist")) m <- m[[1]]
  v <- t(m$vb[1:3, ]); d <- sqrt(colSums((t(v) - ctr)^2)) / 1000; tri <- t(m$it)
  edges <- function(sel) matrix(as.character(rbind(tri[sel, 1:2], tri[sel, 2:3], tri[sel, c(1, 3)])), ncol = 2)
  # soma-connected mesh: the largest component within R + 3 um (drops arbor that passes close to the soma)
  gi <- graph_from_edgelist(edges(rowSums(matrix(d[tri] <= R + 3, ncol = 3)) == 3), directed = FALSE)
  ci <- components(gi); ok <- logical(nrow(v)); ok[as.integer(names(ci$membership)[ci$membership == which.max(ci$csize)])] <- TRUE
  gs <- graph_from_edgelist(edges(rowSums(matrix(d[tri] >= R + 1 & d[tri] <= R + 3 & ok[tri], ncol = 3)) == 3), directed = FALSE)
  cs <- components(gs); vid <- as.integer(names(cs$membership))
  comp <- bind_rows(lapply(seq_len(cs$no), function(k) {
    vv <- v[vid[cs$membership == k], , drop = FALSE]; if (nrow(vv) < 20) return(NULL)     # specks
    cen <- colMeans(vv); u <- (cen - ctr) / sqrt(sum((cen - ctr)^2)); rel <- sweep(vv, 2, cen)
    perp <- rel - (rel %*% u) %*% t(u)
    data.frame(comp = k, width_um = 2 * median(sqrt(rowSums(perp^2))) / 1000)
  }))
  P <- cbind(pts$dx_nm, pts$dy_nm, pts$dz_nm) + matrix(ctr, nrow(pts), 3, byrow = TRUE)
  pts$comp <- NA_integer_
  sh <- pts$d_minus_r_um >= 1 & pts$d_minus_r_um <= 3
  if (any(sh)) {
    nn <- nn2(v[vid, , drop = FALSE], P[sh, , drop = FALSE], k = 1)
    a <- cs$membership[nn$nn.idx[, 1]]; a[nn$nn.dists[, 1] > 1000] <- NA; pts$comp[sh] <- a
  }
  thin <- comp$comp[comp$width_um < 1]
  pts$in_thin <- !is.na(pts$comp) & pts$comp %in% thin
  list(row = data.frame(soma_r_um = R, n_proc = nrow(comp), n_thin = length(thin),
                        n_thin_dcv = sum(thin %in% pts$comp[sh]), dcv_shell = sum(sh), dcv_thin = sum(pts$in_thin),
                        widest_um = max(comp$width_um)),
       pts = pts)
}

main <- function(points_dir, mesh_dir, controls_csv, tags = "np") {
  rd <- function(f) read.csv(file.path(points_dir, f), colClasses = c(root_id = "character"))
  bands <- rd("banc_888_perisomatic_dcv_bands.csv.gz")
  pts <- do.call(rbind, lapply(tags, function(g) rd(sprintf("banc_888_perisomatic_dcv_points_%s.csv.gz", g))))
  nu <- read.csv("data/banc/banc_888_nuclei.csv.gz", colClasses = c(pt_root_id = "character"))
  nu <- nu[nu$n_nuclei_on_root == 1, ]
  meta <- arrow::read_feather("data/banc/banc_888_meta.feather", col_select = c("banc_888_id", "cell_type", "side"))
  meta$banc_888_id <- as.character(meta$banc_888_id)
  ctl <- read.csv(controls_csv, colClasses = c(id = "character"))
  lnv <- meta$banc_888_id[grepl("^[sl]-LNv", meta$cell_type) & meta$banc_888_id %in% pts$root_id]
  # a roster that also lists the LNv (O2 script npdcv/lnv_shell_roster.csv, the O2 stage's --focus): they must be the LNv of the
  # metadata with points, and only its other rows are controls
  rl <- ctl$id[ctl$group %in% c("s-LNv", "l-LNv")]; ctl <- ctl[!ctl$group %in% c("s-LNv", "l-LNv"), ]
  if (length(rl) && !setequal(rl, lnv))
    stop(sprintf("lnv_cytoneme_shell: the roster lists %d LNv, the metadata and the points give %d (roster only: %s; points only: %s)", length(rl), length(lnv),
                 paste(setdiff(rl, lnv), collapse = ","), paste(setdiff(lnv, rl), collapse = ",")))
  nop <- setdiff(ctl$id, pts$root_id)
  if (length(nop)) warning(sprintf("lnv_cytoneme_shell: %d of %d control neurons have NO NP-DCV within R + 10 um in the points table (measured with 0 points): %s",
                                   length(nop), nrow(ctl), paste(nop, collapse = ",")), call. = FALSE)
  ids <- data.frame(root_id = c(lnv, ctl$id), group = c(sub("_[ab]$", "", meta$cell_type[match(lnv, meta$banc_888_id)]), ctl$group))
  out <- list()
  for (i in seq_len(nrow(ids))) {
    id <- ids$root_id[i]
    ctr <- as.numeric(nu[nu$pt_root_id == id, c("x_nm", "y_nm", "z_nm")])
    r <- soma_processes(id, pts[pts$root_id == id, ], bands$soma_r_um[bands$root_id == id], ctr, mesh_dir)
    out[[id]] <- cbind(data.frame(root_id = id, group = ids$group[i],
                                  cell_type = meta$cell_type[match(id, meta$banc_888_id)],
                                  side = meta$side[match(id, meta$banc_888_id)]), r$row)
    if (id == EXEMPLAR) {
      e <- r$pts[r$pts$d_minus_r_um < 10, c("dx_nm", "dy_nm", "dz_nm", "d_minus_r_um", "in_thin")]
      write.csv(e, gzfile("data/derived/presynapse/lnv_cytoneme_points_exemplar.csv.gz"), row.names = FALSE)
    }
  }
  res <- bind_rows(out)
  res$thin_share <- res$dcv_thin / pmax(res$dcv_shell, 1)
  res$thin_per_100um2 <- 100 * res$n_thin / (4 * pi * res$soma_r_um^2)
  if (nrow(res) < nrow(ids)) warning(sprintf("lnv_cytoneme_shell: %d of %d neurons measured", nrow(res), nrow(ids)))
  write.csv(res, "data/derived/presynapse/lnv_cytoneme_processes.csv", row.names = FALSE)
  print(res %>% group_by(group) %>% summarise(n = n(), share = median(thin_share), per_area = median(thin_per_100um2)))
}

if (sys.nframe() == 0) { a <- commandArgs(TRUE); main(a[1], a[2], a[3], if (length(a) >= 4) strsplit(a[4], ",")[[1]] else "np") }
