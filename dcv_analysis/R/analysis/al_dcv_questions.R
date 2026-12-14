#!/usr/bin/env Rscript
########################################################################
#### DCVs in the antennal lobe: the questions                       ####
########################################################################
# Each question is asked of the data and answered by one panel of a candidate supplement, and the
# answers feed one narrative paragraph (a deep dive that sets up the MIP LN modelling).
#   1. Do all AL cell classes -- receptor neurons, PNs, LNs -- have DCVs?
#   2. Is the variance in DCV level greatest for LNs?
#   3. Are DCV levels low but more consistent in receptor neurons and PNs?
#   4. At PN output synapses in the AL, are DCVs preferentially where a receptor neuron is the
#      postsynaptic partner? (channel-specific presynaptic modulation)
#   5. Does that hold for particular PNs / glomeruli and not others? (Hannah: DM6, by hand.)
#   6. Are DCVs seemingly released from PN DENDRITES, and onto whom? (the figure-3 workflow)
#   7. Do LNs put DCVs in only some of the glomeruli they innervate, relative to their presynapses?
#   8. Do multiglomerular PNs use DCVs differently from uniglomerular PNs?
#   9. Are AL centrifugal inputs more DCV-rich than the sensory inputs?
# RECEPTOR NEURONS (RN) are ORNs + HRNs + TRNs, the olfactory, hygro- and thermosensory inputs of
# the AL; any analysis that includes ORNs also includes HRNs and TRNs.
#
# MEASURES
#   density (1-3, 8, 9; both connectomes): NP-DCVs (triage call) per micrometre of cable, both counted outside the cell-body zone
#     (R/startup/arbor_cable.R); the whole-skeleton value is kept as density_whole. Receptor neurons have no soma in either volume,
#     so soma DCV cannot compare the classes. Both datasets from the tables of the fetched O2 run (see the density section).
#     Spread = SD of log10 density over neurons, and over cell-type medians.
#   AL coverage (4-9; FAFB, where detections and synapses share one frame, FlyWire nm): of a
#     neuron's presynapses in the AL, the share with one of its OWN NP detections within SEG_R_NM
#     (200 nm, the paper's segregation radius) -- the figure-3 "DCV+ presynapse". It is the only
#     like-for-like measure for neurons whose arbours mostly lie OUTSIDE the AL (centrifugal, PN axons).
#   4 null: the house segregation null (panels_dcv_synapse_segregation.R): partner labels permuted
#     within windows of adjacent synapses along the PN's first principal axis, 1,000 shuffles.
#   7: an LN presynapse is placed in a glomerulus by its PARTNER's name -- <X>RN_<glomerulus> for
#     receptor neurons, <glomerulus>_<lineage>PN for uniglomerular PNs (cell_sub_class), the
#     convention in drosophila_cell_functions -- other partners are left unplaced. Per glomerulus
#     (>= GLOM_MIN_SYN placed presynapses) a one-sided binomial test of f_g against the LN's own f,
#     BH over every LN x glomerulus test (q_all; the within-LN BH, q_low, is kept
#     for reference); DCV-POOR needs q_all < 0.05 AND f_g < f / 4 -- the effect size as well as the
#     test, because DCV+ status clumps at bouton scale and the binomial counts are overdispersed.
#   4 multiple testing: q_hi / q_lo, BH over the testable PNs.
#   Glomerulus odour scene: cell_function_detailed of that glomerulus's receptor neurons.
#
#   Rscript R/analysis/al_dcv_questions.R
# Writes, under data/derived/al/: al_dcv_neuron_density.csv, al_presyn_coverage.csv,
#   al_pn_rn_dcv_synapse.csv, al_ln_glomerulus_dcv.csv.
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr); library(arrow) })
source("R/startup/load_light.R")
source("R/figures/segregation_constants.R")

AL_CLASSES <- c(ORN = "olfactory_receptor_neuron", HRN = "hygrosensory_receptor_neuron",
                TRN = "thermosensory_receptor_neuron", PN = "antennal_lobe_projection_neuron",
                LN = "antennal_lobe_local_neuron", CN = "antennal_lobe_centrifugal_neuron")
RN <- c("ORN", "HRN", "TRN")
OUT_DIR <- "data/derived/al"
NULL_SHUFFLES <- 1000L
GLOM_MIN_SYN <- 30L
dir.create(OUT_DIR, showWarnings = FALSE)

.class_of <- function(cc) names(AL_CLASSES)[match(cc, AL_CLASSES)]
.pn_sub <- function(sc) ifelse(sc %in% "uniglomerular_projection_neuron", "uPN",
                               ifelse(sc %in% "multiglomerular_projection_neuron", "mPN", NA_character_))
.glom <- function(cls, sc, ct) ifelse(cls %in% RN & grepl("^[A-Z]RN_", ct), sub("^[A-Z]RN_", "", ct),
                                      ifelse(sc %in% "uniglomerular_projection_neuron", sub("_.*", "", ct), NA_character_))

# ---- density, both connectomes (1-3, 8, 9) -----------------------------------------------------
# Class membership from the metadata; NP-DCVs and cable per neuron from the tables of the O2 run fetched here, one code path for
# both datasets: data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz (NP-DCVs of the triage call, whole-skeleton cable) and
# the arbor rule of R/startup/arbor_cable.R (data/derived/compartment/compartment_measure_<ds>.csv.gz). density = NP-DCVs per um of
# cable, both OUTSIDE the cell-body zone (n_np_arbor / cable_um_arbor; NA without an arbor measure); density_whole = every NP-DCV
# over the whole-skeleton cable, kept beside it. A neuron with no row or no cable in the count table is left out, as before.
#   Rscript R/analysis/al_dcv_questions.R density      writes this table alone (laptop step of O2 script npdcv/laptop_rebuild.sh: the
#                                                      Figure 3 / S11 antennal-lobe analyses take class, PN kind, side and glomerulus from it)
source("R/startup/arbor_cable.R"); source("R/startup/skeleton_source.R")
AL_COUNT <- "data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz"
if (!file.exists(AL_COUNT)) stop("al_dcv_questions: ", AL_COUNT, " ABSENT (O2 stage count; O2 script npdcv/laptop_fetch.py)")
al_np <- data.table::fread(AL_COUNT, colClasses = list(character = "id"))
al_members <- list(
  FAFB = fafb.meta %>% dplyr::filter(cell_class %in% AL_CLASSES) %>%
    dplyr::transmute(id = as.character(root_783), cell_type, class = .class_of(cell_class), pn_sub = .pn_sub(cell_sub_class), side,
                     glomerulus = .glom(class, cell_sub_class, cell_type)),
  BANC = banc.meta.all %>% dplyr::filter(cell_class %in% AL_CLASSES) %>%
    dplyr::transmute(id = as.character(root_id), cell_type, class = .class_of(cell_class), pn_sub = .pn_sub(cell_sub_class), side,
                     glomerulus = .glom(class, cell_sub_class, cell_type)))
dens <- dplyr::bind_rows(lapply(names(al_members), function(ds) {
  m <- al_members[[ds]]; c1 <- al_np[toupper(dataset) == ds]; k <- match(m$id, c1$id)
  m$cable_um <- c1$cable_um[k]; m$n_dcv <- c1$n_np[k]
  ok <- is.finite(m$cable_um) & m$cable_um > 0
  if (any(!ok)) warning(sprintf("al_dcv_questions: %d of %d %s AL neurons have no row or no cable in %s and are LEFT OUT (%s)", sum(!ok), nrow(m), ds,
                                basename(AL_COUNT), paste(sprintf("%s %d", names(table(m$class[!ok])), as.integer(table(m$class[!ok]))), collapse = ", ")), call. = FALSE)
  m <- as.data.frame(arbor_join(m[ok, ], ds, paste(ds, "AL neurons"))); m$dataset <- ds
  # skeleton use rule, whole-cable scope (R/startup/skeleton_source.R): NP-DCVs per um of cable leave out BANC skeletons for cell-body
  # measures only and cable > 5x L2 (none among the AL neurons on 5 December 2026; the message states the count)
  m <- as.data.frame(skeleton_use_drop(m, "whole_cable", dataset = ds, what = paste("AL density", ds)))
  m$density_whole <- m$n_dcv / m$cable_um
  m$density <- ifelse(is.finite(m$cable_um_arbor) & m$cable_um_arbor > 0, m$n_np_arbor / m$cable_um_arbor, NA_real_)
  m[, c("id", "cell_type", "class", "pn_sub", "side", "cable_um", "glomerulus", "n_dcv", "dataset", "density", "cable_um_arbor", "n_np_arbor", "density_whole")]
}))
readr::write_csv(dens, file.path(OUT_DIR, "al_dcv_neuron_density.csv"), na = "")   # empty for NA, as the table always was
message("density (NP-DCVs per um of cable outside the cell-body zone; ", sum(is.na(dens$density)), " neurons without an arbor measure):\n",
        paste(capture.output(print(dens %>% dplyr::count(dataset, class))), collapse = "\n"))
if (identical(commandArgs(TRUE), "density")) { message("al_dcv_questions: density table only"); quit(save = "no", status = 0) }
# the FAFB neurons of the coverage sections: every AL neuron of the metadata, with the density table's counts (NA: not in the count table)
fa <- fafb.meta %>% dplyr::filter(cell_class %in% AL_CLASSES) %>%
  dplyr::transmute(id = as.character(root_783), cell_type, class = .class_of(cell_class), pn_sub = .pn_sub(cell_sub_class), side,
                   glomerulus = .glom(class, cell_sub_class, cell_type), odour_scene = cell_function_detailed) %>%
  dplyr::left_join(dens %>% dplyr::filter(dataset == "FAFB") %>% dplyr::select(id, n_dcv, cable_um), by = "id")

# ---- AL presynapses of every class, FAFB ------------------------------------------------------------
cls_map  <- stats::setNames(.class_of(fafb.meta$cell_class), as.character(fafb.meta$root_783))
glom_map <- stats::setNames(fa$glomerulus, fa$id)
syn_all <- arrow::open_dataset(pinned_input(SYN_PATH)) %>% dplyr::filter(pre %in% fa$id) %>%
  dplyr::select(pre, post, x, y, z, neuropil) %>% dplyr::collect()
dcv <- arrow::open_dataset(cell_dcv_path()) %>% dplyr::filter(root_783 %in% fa$id) %>%
  dplyr::select(root_783, x, y, z) %>% dplyr::collect()
syn_by <- split(syn_all, syn_all$pre); dcv_by <- split(dcv, dcv$root_783)
.dpos <- function(s, d) if (is.null(d) || !nrow(d)) rep(FALSE, nrow(s)) else
  nabor::knn(as.matrix(d[, c("x", "y", "z")]), as.matrix(s[, c("x", "y", "z")]), k = 1)$nn.dists[, 1] <= SEG_R_NM

cov <- dplyr::bind_rows(lapply(fa$id, function(id) {
  s <- syn_by[[id]]; if (is.null(s)) return(NULL)
  dp <- .dpos(s, dcv_by[[id]]); al <- s$neuropil %in% "AL"
  data.frame(id = id, n_syn_al = sum(al), f_al = if (sum(al) >= SEG_MIN_SYN) mean(dp[al]) else NA_real_,
             n_syn_outside_al = sum(!al), f_outside_al = if (sum(!al) >= SEG_MIN_SYN) mean(dp[!al]) else NA_real_)
})) %>% dplyr::left_join(fa %>% dplyr::select(id, cell_type, class, pn_sub, side, glomerulus, n_dcv, cable_um), by = "id")
readr::write_csv(cov, file.path(OUT_DIR, "al_presyn_coverage.csv"))

# ---- 4-6: PN output synapses in the AL ---------------------------------------------------------------
.rn_null <- function(dpos, is_rn, xyz, shuffles = NULL_SHUFFLES) {
  # the house windowed null (panels_dcv_synapse_segregation.R .dcv_seg_index), for ONE contrast
  n <- length(dpos); f <- mean(dpos)
  ord <- tryCatch(order(stats::prcomp(xyz, center = TRUE)$x[, 1]), error = function(e) seq_len(n))
  dpos <- dpos[ord]; is_rn <- is_rn[ord]
  W <- max(12L, min(n, as.integer(round(n / 8)))); win <- ((seq_len(n) - 1L) %/% W) + 1L
  e_obs <- mean(dpos[is_rn]) / f - 1
  e_sh <- vapply(seq_len(shuffles), function(i) {
    g <- stats::ave(is_rn, win, FUN = function(v) v[sample.int(length(v))])
    mean(dpos[as.logical(g)]) / f - 1 }, numeric(1))
  c(E = e_obs, E_null = mean(e_sh), p_hi = (1 + sum(e_sh >= e_obs)) / (shuffles + 1),
    p_lo = (1 + sum(e_sh <= e_obs)) / (shuffles + 1))
}
set.seed(1)
pn <- fa %>% dplyr::filter(class == "PN")
prow <- lapply(pn$id, function(id) {
  s <- syn_by[[id]]; if (is.null(s)) return(NULL)
  s <- s[s$neuropil %in% "AL", ]; if (nrow(s) < SEG_MIN_SYN) return(NULL)
  pc <- cls_map[as.character(s$post)]; dp <- .dpos(s, dcv_by[[id]])
  is_rn <- pc %in% RN
  k <- function(cl) sum(pc %in% cl); kd <- function(cl) sum(dp & pc %in% cl)
  out <- data.frame(id = id, n_syn_al = nrow(s), f = mean(dp),
                    n_to_rn = k(RN), n_to_pn = k("PN"), n_to_ln = k("LN"),
                    n_dcvpos = sum(dp), n_dcvpos_rn = kd(RN), n_dcvpos_pn = kd("PN"), n_dcvpos_ln = kd("LN"),
                    f_rn = if (any(is_rn)) mean(dp[is_rn]) else NA_real_,
                    f_other = if (any(!is_rn)) mean(dp[!is_rn]) else NA_real_)
  if (sum(is_rn) >= SEG_K && sum(!is_rn) >= SEG_K && out$f > 0 && out$f < 1)
    out <- cbind(out, t(.rn_null(dp, is_rn, as.matrix(s[, c("x", "y", "z")]))))
  out
})
res <- dplyr::bind_rows(prow) %>%
  dplyr::mutate(q_hi = stats::p.adjust(p_hi, "BH"), q_lo = stats::p.adjust(p_lo, "BH")) %>%   # NA rows are not counted
  dplyr::left_join(pn %>% dplyr::select(id, cell_type, pn_sub, side, glomerulus), by = "id") %>%
  dplyr::left_join(cov %>% dplyr::select(id, f_outside_al), by = "id")
readr::write_csv(res, file.path(OUT_DIR, "al_pn_rn_dcv_synapse.csv"))
message(sprintf("4-6: %d PNs with >= %d AL presynapses; %d testable against the null", nrow(res), SEG_MIN_SYN, sum(!is.na(res$E))))

# ---- 7: LN DCV deposition by glomerulus ----------------------------------------------------------------
ln <- fa %>% dplyr::filter(class == "LN")
grows <- lapply(ln$id, function(id) {
  s <- syn_by[[id]]; if (is.null(s)) return(NULL)
  s <- s[s$neuropil %in% "AL", ]; if (nrow(s) < SEG_MIN_SYN) return(NULL)
  s$dpos <- .dpos(s, dcv_by[[id]]); f <- mean(s$dpos)
  s$glom <- unname(glom_map[as.character(s$post)])
  g <- s[!is.na(s$glom), ] %>% dplyr::group_by(glomerulus = glom) %>%
    dplyr::summarise(n = dplyr::n(), n_dcvpos = sum(dpos), .groups = "drop") %>% dplyr::filter(n >= GLOM_MIN_SYN)
  if (nrow(g) < 3 || f == 0) return(NULL)
  g$p_low <- vapply(seq_len(nrow(g)), function(i) stats::binom.test(g$n_dcvpos[i], g$n[i], f, alternative = "less")$p.value, 0)
  g$q_low <- stats::p.adjust(g$p_low, "BH")
  g %>% dplyr::mutate(id = id, f_ln = f, n_al = nrow(s), n_placed = sum(!is.na(s$glom)), f_g = n_dcvpos / n)
})
scene <- fa %>% dplyr::filter(class %in% RN, !is.na(glomerulus)) %>% dplyr::count(glomerulus, odour_scene) %>%
  dplyr::group_by(glomerulus) %>% dplyr::slice_max(n, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
  dplyr::select(glomerulus, odour_scene)
gl <- dplyr::bind_rows(grows) %>%
  dplyr::mutate(q_all = stats::p.adjust(p_low, "BH"), dcv_poor = q_all < 0.05 & f_g < f_ln / 4) %>%
  dplyr::left_join(ln %>% dplyr::select(id, cell_type, side), by = "id") %>%
  dplyr::left_join(scene, by = "glomerulus")
readr::write_csv(gl, file.path(OUT_DIR, "al_ln_glomerulus_dcv.csv"))
by_ln <- gl %>% dplyr::group_by(id) %>% dplyr::summarise(n_poor = sum(dcv_poor), .groups = "drop")
message(sprintf("7: %d LNs with >= 3 glomeruli of >= %d placed presynapses; %d have at least one DCV-poor glomerulus",
                nrow(by_ln), GLOM_MIN_SYN, sum(by_ln$n_poor > 0)))
