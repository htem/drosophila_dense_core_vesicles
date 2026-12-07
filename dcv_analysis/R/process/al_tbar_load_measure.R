#!/usr/bin/env Rscript
########################################################################
#### al_tbar_load_measure.R -- figure 3 row 4 (antennal lobe): T-bar   ####
#### site loading of every AL neuron, under OUR band-1 definition   ####
#### and under Somhegyi (2018)'s nearest-site definition (O2)       ####
########################################################################
# Source questions: H. Somhegyi, PhD dissertation 2018, chapter 2 (DM6 glomerulus, hand-annotated FAFB; 20 ORNs, 5 PNs,
# 37 LN fragments). Her "DCV at a presynaptic site": each DCV is assigned to ONE presynaptic site, the nearest by path
# length, and counts as "at" that site when its Euclidean distance to it is below the class's mean presynaptic site size
# (616 nm ORN, 881 nm PN, 720 nm LN). That radius spans our bands 1 + 2, not the 0.2 um active zone.
#
# POPULATION: every AL neuron of the dataset -- receptor neurons (RN = ORN + HRN + TRN), PNs, LNs and AL centrifugal
# neurons (CN), by cell_class (as R/analysis/al_dcv_questions.R / synapse_load_audit.R, plus CN). Presynapses with
# neuropil == "AL". NP-DCVs: f3r_read_detections() (pinned exports, one row per 3D detection at its largest section, NP =
# the triage NP-DCV call, settings/np_dcv_source.csv; R/process/synapse_dcv_load.R).
# POINTS: FAFB's single row point (the presynaptic point, F3R_FAFB_POINT); BANC presyn_xyz.
#
# UNIT = T-bar site: al_tbar_sites() (complete linkage, all members within 200 nm) over all of a neuron's AL presynapse
# rows. A site is scored at its MEDOID pair point (the pair point nearest the site centroid), as R/analysis/al_pn_load_tables.R.
#   b1        own NP-DCVs <= 200 nm of the medoid (band 1, the active zone; OUR definition)
#   n_<r>     own NP-DCVs within r nm (r = 100, 300, 616, 720, 881, 1000): radius sensitivities (no assignment)
#   h_count   HANNAH'S DEFINITION: every own NP-DCV of the neuron is assigned to its nearest own AL site medoid
#             (EUCLIDEAN nearest, a stand-in for her path-length nearest) and counted at that site when the distance is
#             <= the class radius H_RADIUS (RN 616, PN 881, LN 720 nm). CN: not in her data, NA.
#   Partner classes per site: rows onto RN / PN / LN / CN / annotated non-AL (other_id) / unannotated (unid).
# Per neuron also: own NP-DCVs in total, "in the AL" (within AL_NEAR_NM = 2 um of any of the neuron's own AL synapse
# points, pre or post -- a stand-in for her DM6 volume), and assigned under Hannah's rule (her "~60% at presynaptic sites").
#
# STAGES (O2; source .../run_final_20261107/wt/o2/r_env.sh; run from a workdir whose `data` links to the repo data)
#   Rscript R/process/al_tbar_load_measure.R --stage measure --dataset fafb|banc --out DIR
#       DIR/al_tbar_load_sites_<ds>.csv.gz    one row per AL T-bar site of every AL neuron
#       DIR/al_tbar_load_neurons_<ds>.csv     one row per AL neuron
#       DIR/al_tbar_load_det_<ds>.rds         (scratch) the NP detections, for the cluster stage
#   Rscript R/process/al_tbar_load_measure.R --stage cluster --dataset fafb|banc --out DIR --swc-dirs d1,d2
#       DIR/al_tbar_load_cluster_<ds>.csv     Somhegyi's clustering test per PN (ch. 2 Methods, "Quantifying presynaptic site
#           clustering"): for each of a PN's T-bar sites with >= 1 receptor-neuron partner, s_i = sum over every other site j
#           of sign_j / d_ij (sign +1 if j also has an RN partner, -1 otherwise; d = path length along the PN's own
#           skeleton, floored at CL_FLOOR_NM); the PN's clustering value is the median of s_i over its RN sites. Null: RN
#           labels shuffled among the PN's sites (sites with >= 1 identified AL partner), N_SHUF = 10,000 times for DM6 PNs
#           (her glomerulus) and N_SHUF_OTHER = 1,000 for every other PN; P = (1 + #null >= obs) / (1 + n). Sites are snapped
#           to the nearest skeleton node; the Euclidean version of the same score is a check. PNs with >= 30 AL rows and
#           >= CL_MIN_RN (5) RN sites.
suppressMessages({ library(dplyr); library(arrow); library(data.table) })
source("R/process/synapse_dcv_load.R")
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
args <- commandArgs(trailingOnly = TRUE)
.arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
STAGE <- .arg("stage", "measure"); DS <- .arg("dataset", "fafb"); OUT <- .arg("out", "out")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
AL_CLASSES <- c(ORN = "olfactory_receptor_neuron", HRN = "hygrosensory_receptor_neuron",
                TRN = "thermosensory_receptor_neuron", PN = "antennal_lobe_projection_neuron",
                LN = "antennal_lobe_local_neuron", CN = "antennal_lobe_centrifugal_neuron")
RN <- c("ORN", "HRN", "TRN")
H_RADIUS <- c(RN = 616, PN = 881, LN = 720)      # Somhegyi 2018 ch. 2: mean presynaptic site size per class (nm)
AL_NEAR_NM <- 2000
COUNT_NM <- c(100, 200, 300, 616, 720, 881, 1000)
MIN_SYN <- 30L; CL_MIN_RN <- as.integer(.arg("cl-min-rn", "5")); N_SHUF <- as.integer(.arg("n-shuf", "10000")); CL_FLOOR_NM <- 100
N_SHUF_OTHER <- as.integer(.arg("n-shuf-other", "1000")); DM6_TYPES <- c("DM6_adPN")
t0 <- Sys.time(); .t <- function() round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
.cls <- function(cc) { k <- names(AL_CLASSES)[match(cc, AL_CLASSES)]; ifelse(k %in% RN, "RN", k) }
p <- f3r_paths(DS)
meta <- arrow::read_feather(p$meta, as_data_frame = FALSE) %>%
  dplyr::transmute(id = as.character(.data[[p$meta_id]]), cell_class, cell_type, side) %>% dplyr::collect() %>%
  dplyr::distinct(id, .keep_all = TRUE)
meta$class <- .cls(meta$cell_class); meta$rn_kind <- names(AL_CLASSES)[match(meta$cell_class, AL_CLASSES)]
al <- meta[meta$class %in% c("RN", "PN", "LN", "CN"), ]
message(DS, ": AL neurons ", paste(names(table(al$class)), table(al$class), collapse = ", "))
al_all <- al                                # partner classes always use every AL neuron
TEST_N <- as.integer(.arg("test-n", "0"))   # > 0: a quick test on the first TEST_N neurons of each class plus the DM6 PNs
if (TEST_N > 0) al <- al[unlist(lapply(split(seq_len(nrow(al)), al$class), head, TEST_N)) |> union(which(al$cell_type %in% "DM6_adPN")), ]

if (STAGE == "measure") {
  fdet <- file.path(OUT, sprintf("al_tbar_load_det_%s.rds", DS))
  if (file.exists(fdet)) det <- readRDS(fdet) else { det <- f3r_read_detections(DS, al$id, np = TRUE); saveRDS(det, fdet) }
  message(.t(), " min: ", nrow(det), " NP detections on ", dplyr::n_distinct(det$root), " AL neurons")
  syn <- f3r_read_synapses(DS, al$id, point = "pre", neuropil = "AL")
  message(.t(), " min: ", nrow(syn), " AL presynapse rows from ", dplyr::n_distinct(syn$pre), " neurons")
  # the neuron's own AL synapse points as the POSTsynaptic partner (for the "in the AL" DCV set only)
  if (DS == "fafb") {
    po <- arrow::open_dataset(p$syn) %>% dplyr::filter(post %in% al$id, neuropil == "AL") %>%
      dplyr::transmute(id = post, x = as.numeric(x), y = as.numeric(y), z = as.numeric(z)) %>% dplyr::collect()
  } else {
    po <- arrow::open_dataset(p$syn) %>% dplyr::mutate(post = as.character(post_root_id)) %>%
      dplyr::filter(post %in% al$id, neuropil == "AL") %>%
      dplyr::transmute(id = post, x = as.numeric(postsyn_x) * 16, y = as.numeric(postsyn_y) * 16,
                       z = as.numeric(postsyn_z) * 45) %>% dplyr::collect()
  }
  po <- as.data.table(po)
  message(.t(), " min: ", nrow(po), " AL postsynapse rows onto AL neurons")
  syn <- as.data.table(syn)
  syn[, partner := fifelse(post %in% al_all$id, al_all$class[match(post, al_all$id)], fifelse(post %in% meta$id, "other_id", "unid"))]
  syn[, post_rn_kind := meta$rn_kind[match(post, meta$id)]]
  syn <- as.data.table(al_tbar_sites(as.data.frame(syn), cut_nm = F3R_AZ_NM))
  message(.t(), " min: ", uniqueN(syn$tbar_id), " T-bar sites")
  syn[, `:=`(cx = mean(x), cy = mean(y), cz = mean(z)), by = tbar_id]
  syn[, dc := sqrt((x - cx)^2 + (y - cy)^2 + (z - cz)^2)]
  setorder(syn, tbar_id, dc)
  st <- syn[, .(n_rows = .N, n_partners = uniqueN(post), n_part_id = uniqueN(post[partner != "unid"]),
                n_rn_rows = sum(partner == "RN"), n_pn_rows = sum(partner == "PN"), n_ln_rows = sum(partner == "LN"),
                n_cn_rows = sum(partner == "CN"), n_oth_rows = sum(partner == "other_id"), n_unid_rows = sum(partner == "unid"),
                n_orn_rows = sum(post_rn_kind %in% "ORN"),
                rn_kinds = paste(sort(unique(na.omit(post_rn_kind[partner == "RN"]))), collapse = "+"),
                x = x[1], y = y[1], z = z[1]), by = .(pre, tbar_id)]
  sc <- synapse_dcv_load(as.data.frame(st[, .(pre, x, y, z)]), det, count_nm = COUNT_NM, lambda_nm = 250)
  for (r in COUNT_NM) set(st, j = paste0("n_", r), value = sc[[paste0("n_within_", r)]])
  st[, b1 := n_200]; st[, d_nn := sc$d_nn_nm]; st[, trunc_nm := sc$trunc_nm]
  st[, class := al$class[match(pre, al$id)]]
  # Hannah's rule: each DCV -> nearest own site medoid; counted when within the class radius
  st[, h_count := NA_integer_]; st[, h_dnn := NA_real_]
  det_by <- split(seq_len(nrow(det)), det$root); site_by <- split(seq_len(nrow(st)), st$pre)
  post_by <- split(seq_len(nrow(po)), po$id)
  nrow_al <- syn[, .N, by = pre]
  nu <- rbindlist(lapply(al$id, function(id) {
    j <- det_by[[id]]; i <- site_by[[id]]; cl <- al$class[match(id, al$id)]
    n_np <- length(j); n_al <- NA_integer_; n_as <- NA_integer_
    if (n_np && length(i)) {
      D <- as.matrix(det[j, c("x", "y", "z")]); Q <- as.matrix(st[i, .(x, y, z)])
      ip <- post_by[[id]]
      P <- rbind(Q, if (!is.null(ip)) as.matrix(po[ip, .(x, y, z)]))
      near <- nabor::knn(P, D, k = 1)$nn.dists[, 1] <= AL_NEAR_NM
      n_al <- sum(near)
      if (cl %in% names(H_RADIUS)) {
        nn <- nabor::knn(Q, D, k = 1); hit <- nn$nn.dists[, 1] <= H_RADIUS[[cl]]
        n_as <- sum(hit)
        set(st, i, "h_count", tabulate(nn$nn.idx[hit, 1], nbins = length(i)))
      }
    } else if (length(i) && cl %in% names(H_RADIUS)) set(st, i, "h_count", 0L)
    data.table(id = id, n_np = n_np, n_np_al = n_al, n_np_assigned = n_as)
  }))
  st[, dataset := DS]
  fwrite(st, file.path(OUT, sprintf("al_tbar_load_sites_%s.csv.gz", DS)))
  nu <- merge(as.data.table(al)[, .(id, class, cell_type, side)], nu, by = "id")
  nu <- merge(nu, nrow_al[, .(id = pre, rows_al = N)], by = "id", all.x = TRUE); nu[is.na(rows_al), rows_al := 0L]
  ns <- st[, .(n_sites = .N, occ_b1 = mean(b1 >= 1), mean_b1 = mean(b1), occ_h = mean(h_count >= 1), mean_h = mean(h_count),
               sum_h = sum(h_count)), by = .(id = pre)]
  nu <- merge(nu, ns, by = "id", all.x = TRUE); nu[, dataset := DS]
  fwrite(nu, file.path(OUT, sprintf("al_tbar_load_neurons_%s.csv", DS)))
  message(.t(), " min: done; ", nrow(st), " sites; ", nrow(nu), " neurons")
}

if (STAGE == "cluster") {
  SWC_DIRS <- strsplit(.arg("swc-dirs", ""), ",")[[1]]
  st <- fread(file.path(OUT, sprintf("al_tbar_load_sites_%s.csv.gz", DS)), colClasses = list(character = c("pre", "tbar_id")))
  nu <- fread(file.path(OUT, sprintf("al_tbar_load_neurons_%s.csv", DS)), colClasses = list(character = "id"))
  st <- st[class == "PN" & (n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows) > 0]
  keep <- nu[class == "PN" & rows_al >= MIN_SYN, id]
  nrn <- st[pre %in% keep, .(k = sum(n_rn_rows > 0)), by = pre][k >= CL_MIN_RN]
  swc_of <- function(id) { f <- as.vector(outer(SWC_DIRS, paste0(id, c(".swc", "_split.swc")), file.path)); f[file.exists(f)][1] }
  # Somhegyi's value for label vectors in the columns of L (n_sites x B, logical): median over RN sites of W %*% sign
  hval <- function(W, L) { S <- W %*% (2 * L - 1); vapply(seq_len(ncol(L)), function(b) stats::median(S[L[, b], b]), 0) }
  set.seed(20261109)
  res <- rbindlist(lapply(nrn$pre, function(id) {
    s <- st[pre == id]; lab <- s$n_rn_rows > 0; Q <- as.matrix(s[, .(x, y, z)])
    ct <- nu$cell_type[match(id, nu$id)]; nsh <- if (ct %in% DM6_TYPES) N_SHUF else N_SHUF_OTHER
    E <- as.matrix(stats::dist(Q)); We <- 1 / pmax(E, CL_FLOOR_NM); diag(We) <- 0
    f <- swc_of(id); Wg <- NULL; off <- NA_real_; ncomp <- NA_integer_; fin <- NA_real_
    if (!is.na(f)) {
      sw <- utils::read.table(f, comment.char = "#", col.names = c("n", "lab", "x", "y", "z", "r", "p"))
      sw <- swc_prune_table(sw, c("n", "x", "y", "z", "p"))
      par <- match(sw$p, sw$n); ch <- which(!is.na(par))
      L <- sqrt(rowSums((as.matrix(sw[ch, c("x", "y", "z")]) - as.matrix(sw[par[ch], c("x", "y", "z")]))^2))
      g <- igraph::graph_from_edgelist(cbind(ch, par[ch]), directed = FALSE)
      g <- igraph::add_vertices(g, max(0, nrow(sw) - igraph::vcount(g)))
      nn <- nabor::knn(as.matrix(sw[, c("x", "y", "z")]), Q, k = 1); off <- stats::median(nn$nn.dists[, 1])
      v <- nn$nn.idx[, 1]; uv <- unique(v)
      M <- igraph::distances(g, v = uv, to = uv, weights = pmax(L, 1e-6))
      G <- M[match(v, uv), match(v, uv), drop = FALSE]
      fin <- mean(is.finite(G[upper.tri(G)]))
      Wg <- 1 / pmax(G, CL_FLOOR_NM); Wg[!is.finite(G)] <- 0; diag(Wg) <- 0
    }
    PERM <- vapply(seq_len(nsh), function(b) sample(lab), logical(length(lab)))
    one <- function(W) { if (is.null(W)) return(c(NA, NA, NA)); o <- hval(W, matrix(lab))
      nl <- unlist(lapply(split(seq_len(nsh), ceiling(seq_len(nsh) / 500)), function(cc) hval(W, PERM[, cc, drop = FALSE])))
      c(o, (1 + sum(nl >= o)) / (1 + nsh), (o - mean(nl)) / stats::sd(nl)) }
    g1 <- one(Wg); e1 <- one(We)
    data.table(pre = id, n_sites = nrow(s), n_rn_sites = sum(lab), n_shuf = nsh, swc = f, snap_offset_nm = off, path_finite = fin,
               S_path = g1[1], P_path = g1[2], z_path = g1[3], S_euc = e1[1], P_euc = e1[2], z_euc = e1[3])
  }))
  if (!nrow(res)) stop("cluster: no PN passes rows_al >= ", MIN_SYN, " and >= ", CL_MIN_RN, " RN sites")
  res <- merge(res, nu[, .(pre = id, cell_type, side)], by = "pre", all.x = TRUE); res[, dataset := DS]
  fwrite(res, file.path(OUT, sprintf("al_tbar_load_cluster_%s.csv", DS)))
  message(.t(), " min: cluster done; ", nrow(res), " PNs, ", sum(!is.na(res$swc)), " with a skeleton")
}
