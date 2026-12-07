########################################################################
#### primary_neurite_continuum_exemplars.R -- figure 3 row 2 (e) exemplars ####
#### chosen by their place on the continuum of panel (g)               ####
########################################################################
#
# RULE (FAFB cell types with >= MIN_N cohort neurons, positions from R/analysis/primary_neurite_groups.R pn_groups_fafb.csv):
#   packet end   lowest PC1   (PC1 loads -0.5 on clumping, both nulls, and packet excess: low PC1 = clumped into packets)
#   stream end   highest PC1
#   dense end    highest PC2  (PC2 loads +0.61 on NP-DCV density and +0.52 on density-calibre coupling)
#   centre       nearest (0, 0)
# The neuron drawn is the type's exemplar_id (the neuron nearest the type's medians of the standardised features, same
# producer). Writes data/derived/neurite_trunk/pn_exemplars_fafb.csv and the exemplars' primary-neurite NP-DCVs and cable
# (trunk_{dcv,cable}_pn_fafb_continuum_exemplars.parquet, from the O2 fafb_pn tables cached in data/cache/primary_neurite/fafb/).
#
#   Rscript R/analysis/primary_neurite_continuum_exemplars.R
suppressPackageStartupMessages({ library(data.table); library(arrow) })
D <- "data/derived/neurite_trunk"; C <- "data/cache/primary_neurite/fafb"; MIN_N <- 6L
G <- fread(file.path(D, "pn_groups_fafb.csv"), colClasses = c(exemplar_id = "character"))
# the roles below read the components' signs, which primary_neurite_groups.R fixes; a table from a fit without that
# orientation would swap the ends
if (stats::cor(G$pc1, G$clump_u, use = "complete.obs") >= 0 || stats::cor(G$pc2, G$density, use = "complete.obs") <= 0)
  stop("primary_neurite_continuum_exemplars: pn_groups_fafb.csv is not oriented (PC1 should fall with clump_u, PC2 rise with ",
       "density); re-run R/analysis/primary_neurite_groups.R")
G <- G[n >= MIN_N]
pick <- rbind(G[which.min(pc1)][, role := "packet end"], G[which.max(pc1)][, role := "stream end"],
              G[which.max(pc2)][, role := "dense end"], G[which.min(pc1^2 + pc2^2)][, role := "centre"])
if (anyDuplicated(pick$cell_type)) stop("primary_neurite_continuum_exemplars: one type fills two roles")
W <- fread(file.path(D, "trunk_waves_pn_fafb.csv"), colClasses = c(id = "character"))
E <- merge(pick[, .(role, cell_type, n_type = n, pc1, pc2, id = exemplar_id)], W[, .(id, n, L, density, g0, n_packets, share_in_packets)], by = "id")
stopifnot(nrow(E) == 4L)
E <- E[match(c("packet end", "centre", "dense end", "stream end"), role)]
fwrite(E, file.path(D, "pn_exemplars_fafb.csv"))
# e only: a fifth row, DNg26 (n = 4, off-scale in the continuum at -PC1 9.8,
# PC2 10.8; < MIN_N so not a continuum pick), its type exemplar neuron, role "soma-proximal pile". f / g keep the four.
G2 <- fread(file.path(D, "pn_groups_fafb.csv"), colClasses = c(exemplar_id = "character"))[cell_type == "DNg26"]
E5 <- merge(G2[, .(role = "soma-proximal pile", cell_type, n_type = n, pc1, pc2, id = exemplar_id)],
            W[, .(id, n, L, density, g0, n_packets, share_in_packets)], by = "id")
stopifnot(nrow(E5) == 1L)
E5 <- rbind(E, E5)
fwrite(E5, file.path(D, "pn_exemplars_e_fafb.csv"))
for (k in c("dcv", "cable")) {
  t <- as.data.table(arrow::read_parquet(file.path(C, sprintf("trunk_%s_fafb.parquet", k)))); t[, id := as.character(id)]
  t <- t[id %in% E5$id]
  stopifnot(uniqueN(t$id) == 5L)
  arrow::write_parquet(t, file.path(D, sprintf("trunk_%s_pn_fafb_continuum_exemplars.parquet", k)), compression = "snappy")
}
print(E)
