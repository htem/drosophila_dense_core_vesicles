#!/usr/bin/env Rscript
# neurohemal_cable.R -- cable of the neurohemal cohort (BANC v888) split by where it runs: neuropil, cell body rind, tissue surface.
#
# Skeletons: one mesh-derived TEASAR skeleton per neuron (python/presynapse/neurohemal_skeletons.py), so cable length is comparable
# across the cohort. The published split SWCs are not: about a third of this cohort carry spurs inside thick
# neurites, with 1.4 to 16 times the chunkedgraph L2 cable length. Edges are cut into pieces of at most 0.5 um; every
# measurement is at the piece centre.
#
# Compartments, in this order:
# The cable split is per neuron (cohort column `neuron`): DNg28 on the right is two segments, pooled.
#   soma      within SOMA_UM of the neuron's nucleus centre
#   neuropil  inside bancr::banc_neuropil.surf
#   neck      outside the neuropil between the brain and the nerve cord neuropils (y in NECK_Y, um): the neck connective, where
#             every neurite is within a few um of the outside, so "surface" has no meaning there
#   surface   outside the neuropil and within SURF_UM of the tissue surface (bancr::banc.surf, the outline of the imaged tissue)
#   rind      outside the neuropil and deeper than that: cell body rind and the tracts that cross it
# `dorsal`: the nearest point of the tissue surface lies dorsal of the piece (BANC z increases dorsally in the cord).
# `n_soma_above`: nuclei within 5 um of the piece whose centre is nearer the tissue surface than the piece, i.e. cell bodies between
# the piece and the exterior. `n_soma_below`: nuclei within 10 um and deeper than the piece.
#
#   Rscript R/analysis/neurohemal_cable.R <dir of skeleton csvs>
# Writes data/derived/neurohemal/neurohemal_pieces_banc.csv.gz and neurohemal_cable_split_banc.csv.
suppressMessages({ library(dplyr); library(readr); library(Rvcg); library(nat); library(bancr) })
args <- commandArgs(trailingOnly = TRUE)
SKEL <- if (length(args)) args[1] else Sys.getenv("DCV_NEUROHEMAL_SKEL")
if (!dir.exists(SKEL)) stop("neurohemal_cable: no skeleton directory '", SKEL, "'")
OUT <- "data/derived/neurohemal"
PIECE_UM <- 0.5; SURF_UM <- 3; SURF_SENS <- c(2, 5); SOMA_UM <- 12; NECK_Y <- c(306, 550); NEAR_UM <- 10

mesh_of <- function(s) vcgUpdateNormals(vcgClean(as.mesh3d(s), sel = c(0, 1), silent = TRUE))
SURFS <- list(tissue = mesh_of(banc.surf), neuropil = mesh_of(banc_neuropil.surf))
signed <- function(X, m) vcgClostKD(X, m, sign = TRUE, threads = 4)
# sign convention, checked on a point outside the tissue and one inside the cord neuropil
chk <- rbind(c(0, 0, 0), c(495000, 700000, 180000))
stopifnot(signed(chk, SURFS$tissue)$quality[1] > 0, signed(chk, SURFS$tissue)$quality[2] < 0,
          signed(chk, SURFS$neuropil)$quality[1] < 0, signed(chk, SURFS$neuropil)$quality[2] > 0)

pieces_of <- function(id) {
  s <- read_csv(file.path(SKEL, paste0(id, ".csv")), show_col_types = FALSE)
  X <- as.matrix(s[, c("x", "y", "z")]); kid <- which(s$parent_id >= 0); par <- match(s$parent_id[kid], s$node_id)
  stopifnot(!anyNA(par))
  L <- sqrt(rowSums((X[kid, , drop = FALSE] - X[par, , drop = FALSE])^2)) / 1000
  k <- pmax(1L, ceiling(L / PIECE_UM)); e <- rep(seq_along(kid), k); j <- sequence(k); t <- (j - 0.5) / k[e]
  P <- X[kid[e], , drop = FALSE] * (1 - t) + X[par[e], , drop = FALSE] * t
  # parent piece: the next piece along the edge (child -> parent), then the first piece of the parent node's own edge
  start <- cumsum(k) - k + 1L; edge_of <- match(seq_len(nrow(X)), kid)
  pp <- seq_along(e) + 1L; last <- start + k - 1L; pp[last] <- start[edge_of[par]]
  tibble(root_id = id, piece = seq_along(e) - 1L, parent_piece = ifelse(is.na(pp), -1L, pp - 1L),
         x_nm = P[, 1], y_nm = P[, 2], z_nm = P[, 3], len_um = L[e] / k[e])
}

co <- read_csv(file.path(OUT, "neurohemal_cohort_banc.csv"), col_types = cols(.default = "c"))
if (length(args) > 1) { co <- filter(co, cohort == args[2]); OUT <- args[3]; dir.create(OUT, FALSE) }   # a subset run, written elsewhere
p <- bind_rows(lapply(co$root_id, pieces_of))
X <- as.matrix(p[, c("x_nm", "y_nm", "z_nm")])
kt <- signed(X, SURFS$tissue)
p$depth_um <- -kt$quality / 1000
p$dorsal <- (kt$vb[3, ] - X[, 3]) * p$depth_um > 0
p$in_neuropil_um <- signed(X, SURFS$neuropil)$quality / 1000
sm <- co[match(p$root_id, co$root_id), ]
p$soma_um <- sqrt((p$x_nm - as.numeric(sm$soma_x_nm))^2 + (p$y_nm - as.numeric(sm$soma_y_nm))^2 + (p$z_nm - as.numeric(sm$soma_z_nm))^2) / 1000
p$region <- ifelse(p$y_nm / 1000 < NECK_Y[1], "brain", ifelse(p$y_nm / 1000 < NECK_Y[2], "neck", "cord"))
comp_at <- function(cut) with(p, ifelse(!is.na(soma_um) & soma_um < SOMA_UM, "soma", ifelse(in_neuropil_um > 0, "neuropil",
  ifelse(region == "neck", "neck", ifelse(depth_um <= cut, "surface", "rind")))))
p$compartment <- comp_at(SURF_UM)
for (s in SURF_SENS) p[[paste0("compartment_", s, "um")]] <- comp_at(s)
# cell bodies between the piece and the exterior, and under it
nuc <- read_csv("data/banc/banc_888_nuclei.csv.gz", col_types = cols(pt_root_id = "c", nucleus_id = "c", .default = "d"),
                col_select = c("x_nm", "y_nm", "z_nm"))
N <- as.matrix(nuc); nd <- -signed(N, SURFS$tissue)$quality / 1000
nn <- nabor::knn(N, X, k = 60, radius = NEAR_UM * 1000)
idx <- nn$nn.idx; idx[idx == 0] <- NA
D <- matrix(nd[idx], nrow(idx))
p$n_soma_above <- rowSums(D < p$depth_um & nn$nn.dists < 5000, na.rm = TRUE)
p$n_soma_below <- rowSums(D >= p$depth_um, na.rm = TRUE)

r1 <- function(v, k) round(v, k)
pw <- p %>% mutate(across(c(x_nm, y_nm, z_nm), ~ round(.x)), across(c(len_um, depth_um, in_neuropil_um, soma_um), ~ round(.x, 3)))
write_csv(pw, file.path(OUT, "neurohemal_pieces_banc.csv.gz"))

split <- p %>% left_join(co %>% select(root_id, neuron, cohort, cell_type, side, body_part_effector), by = "root_id") %>% mutate(root_id = neuron) %>%
  group_by(cohort, cell_type, root_id, side, body_part_effector) %>%
  summarise(cable_um = sum(len_um),
            neuropil_um = sum(len_um[compartment == "neuropil"]), rind_um = sum(len_um[compartment == "rind"]),
            neck_um = sum(len_um[compartment == "neck"]), surface_um = sum(len_um[compartment == "surface"]),
            soma_um = sum(len_um[compartment == "soma"]),
            surface_cord_um = sum(len_um[compartment == "surface" & region == "cord"]),
            surface_cord_dorsal_um = sum(len_um[compartment == "surface" & region == "cord" & dorsal]),
            surface_brain_um = sum(len_um[compartment == "surface" & region == "brain"]),
            surface_2um_um = sum(len_um[compartment_2um == "surface"]), surface_5um_um = sum(len_um[compartment_5um == "surface"]),
            cord_outside_neuropil_um = sum(len_um[region == "cord" & compartment %in% c("rind", "surface")]),
            surface_no_soma_above_share = sum(len_um[compartment == "surface" & n_soma_above == 0]) / sum(len_um[compartment == "surface"]),
            surface_soma_below_share = sum(len_um[compartment == "surface" & n_soma_below > 0]) / sum(len_um[compartment == "surface"]),
            .groups = "drop") %>%
  mutate(arbor_um = cable_um - soma_um, surface_share = surface_um / arbor_um, across(where(is.numeric), ~ signif(.x, 5)))
write_csv(split, file.path(OUT, "neurohemal_cable_split_banc.csv"))
print(as.data.frame(split %>% filter(cohort == "primary") %>% select(cell_type, root_id, side, arbor_um, neuropil_um, rind_um, neck_um, surface_um,
      surface_cord_um, surface_cord_dorsal_um, surface_no_soma_above_share, surface_soma_below_share)))
