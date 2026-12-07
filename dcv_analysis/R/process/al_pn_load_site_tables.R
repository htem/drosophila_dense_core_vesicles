#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_site_tables.R -- the AL T-bar site tables the S11     ####
#### glom producers read (azr / tdd / glr), from the T-bar site loads ####
########################################################################
# The site tables behind al_pn_load_rn_az_counts.R (--sites azr_sites.csv.gz), al_pn_load_tbar_dcv_distance.R
# (tdd_sites.csv.gz), al_glom_lr_dcvsets.R and al_glom_lr_dend_density.R (glr_sites.csv.gz) are not kept, so they are
# regenerated here from the T-bar sites of R/process/al_tbar_load_load_measure.R
# (DIR/al_tbar_load_load_sites_<ds>.csv.gz: medoid point x, y, z per site, partner rows by class). The sites are geometry
# (synapse rows), not NP-DCVs, so they do not depend on the NP-DCV call.
# RULE (the site set of R/analysis/al_pn_load_rn_az_robust.R, which joins these tables back to its own sites): every AL
#   PN with >= 30 AL synapse rows (rows_al of al_tbar_load_load_neurons_<ds>.csv); its DENDRITIC sites with >= 1 identified
#   partner, where dendritic = the SWC compartment for a neuron with a labelled skeleton and the AL neuropil otherwise;
#   cls = "rn" (>= 1 receptor-neuron partner row) or "other". tdd adds axon sites, at most 400 per PN (seed 7), cls "axon".
#   azr and glr are the same table. On the FAFB load sites this gives 106,875 sites of 391 PNs and on BANC 225,136 of 503,
#   the row counts of the published al_pn_load_rn_az_counts tables.
#   Rscript R/process/al_pn_load_site_tables.R <ds> <dir with al_tbar_load_load_{sites,neurons}_<ds>.csv(.gz)> <out dir>
#   -> <out>/{azr,glr,tdd}_sites_<ds>.csv.gz: dataset, pre, tbar_id, x, y, z, cls (ids text)
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); ds <- a[1]; IN <- a[2]; OUT <- a[3]
s <- fread(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", ds)), colClasses = list(character = c("pre", "tbar_id")))
neu <- fread(file.path(IN, sprintf("al_tbar_load_load_neurons_%s.csv", ds)), colClasses = list(character = "id"))
pn <- neu[rows_al >= 30, id]
lab <- neu[labelled %in% TRUE, id]
s[, dend := fifelse(pre %in% lab & comp %in% c("axon", "dendrite", "pnl"), comp == "dendrite", neuropil %in% "AL")]
d <- s[pre %in% pn & dend & n_part_id > 0, .(dataset = ds, pre, tbar_id, x, y, z, cls = fifelse(n_rn_rows > 0, "rn", "other"))]
set.seed(7)
ax <- s[pre %in% pn & comp == "axon"][, .SD[sample(.N, min(.N, 400L))], by = pre][, .(dataset = ds, pre, tbar_id, x, y, z, cls = "axon")]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
fwrite(d, file.path(OUT, sprintf("azr_sites_%s.csv.gz", ds))); fwrite(d, file.path(OUT, sprintf("glr_sites_%s.csv.gz", ds)))
fwrite(rbind(d, ax), file.path(OUT, sprintf("tdd_sites_%s.csv.gz", ds)))
message(sprintf("%s: %d AL PNs (>= 30 AL rows); %d dendritic sites of %d PNs with an identified partner (%d RN); %d axon sites -> %s",
                ds, length(pn), nrow(d), uniqueN(d$pre), sum(d$cls == "rn"), nrow(ax), OUT))
