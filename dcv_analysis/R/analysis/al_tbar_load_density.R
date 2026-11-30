#!/usr/bin/env Rscript
########################################################################
#### al_tbar_load_density.R -- figure 3(i): NP-DCV density per um of   ####
#### cable by antennal-lobe class, FAFB and BANC (Somhegyi Q1-3)     ####
########################################################################
# Track al_tbar_load (figure 3 row 4). Laptop, repo root:
#   /usr/local/bin/Rscript R/analysis/al_tbar_load_density.R
# CLASS MEMBERSHIP: data/derived/al/al_dcv_neuron_density.csv (R/analysis/al_dcv_questions.R: cell_class; PN split into
#   uniglomerular / multiglomerular by cell_sub_class; receptor = ORN + HRN + TRN pooled; centrifugal = AL centrifugal).
#   Only id / class / pn_sub / side / glomerulus are taken from it; its n_dcv (10-21 / O2-port vintage) is NOT used.
# DENSITY: NP-DCVs on the FINAL call / cable, data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz (run_cut033_20261105,
#   the table figure 3 uses). Whole cell, as figure 3(b). Somhegyi 2018 divided the DCVs
#   inside DM6 by the DM6 path length, so her class means are a reference, not a like-for-like value.
# OUTPUTS data/derived/al_tbar_load/
#   al_tbar_load_density_neurons.csv   one row per AL neuron with cable: dataset, id, class5, glomerulus, n_np, cable_um, density
#   al_tbar_load_density_summary.csv   dataset x class5: n, mean, SD, median, quartiles, 5th/95th pct, SD and IQR of log10,
#                                   bootstrap 95% CI of the log10 SD (2,000 resamples, seed 1); plus the DM6 subset
#                                   (receptor ORN_DM6, uniglomerular DM6 PNs; all LNs) for comparison with Somhegyi.
suppressMessages(library(data.table))
OUT <- "data/derived/al_tbar_load"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))
cl[, class5 := fcase(class %in% c("ORN", "HRN", "TRN"), "RN", class == "PN" & pn_sub %in% "uPN", "uPN",
                     class == "PN" & pn_sub %in% "mPN", "mPN", class == "LN", "LN", class == "CN", "CN", default = NA_character_)]
np <- fread("data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz", colClasses = list(character = "id"))
d <- merge(cl[!is.na(class5), .(dataset, id, class, class5, cell_type, side, glomerulus)], np[, .(dataset, id, n_np, cable_um)],
           by = c("dataset", "id"))
d <- d[is.finite(cable_um) & cable_um > 0]; d[, density := n_np / cable_um]
message("neurons: ", paste(capture.output(print(d[, .N, by = .(dataset, class5)])), collapse = "\n"))
message("class rows without a final-call count: ", nrow(cl[!is.na(class5)]) - nrow(d))
fwrite(d, file.path(OUT, "al_tbar_load_density_neurons.csv"))
set.seed(1)
summ <- function(x) { l <- log10(x[x > 0]); bs <- replicate(2000, stats::sd(sample(l, replace = TRUE)))
  q <- stats::quantile(x, c(.05, .25, .5, .75, .95), names = FALSE)
  data.table(n = length(x), n_zero = sum(x == 0), mean = mean(x), sd = stats::sd(x), cv = stats::sd(x) / mean(x),
             p05 = q[1], q25 = q[2], median = q[3], q75 = q[4], p95 = q[5],
             sd_log10 = stats::sd(l), sd_log10_lo = stats::quantile(bs, .025, names = FALSE),
             sd_log10_hi = stats::quantile(bs, .975, names = FALSE), iqr_log10 = log10(q[4] / q[2])) }
s1 <- d[, summ(density), by = .(dataset, class5)][, subset := "all"]
dm6 <- d[(class5 == "RN" & cell_type == "ORN_DM6") | (class5 == "uPN" & cell_type == "DM6_adPN") | class5 == "LN"]
s2 <- dm6[, summ(density), by = .(dataset, class5)][, subset := "DM6 (RN ORN_DM6, uPN DM6_adPN, all LN)"]
fwrite(rbind(s1, s2), file.path(OUT, "al_tbar_load_density_summary.csv"))
print(rbind(s1, s2)[, .(dataset, class5, subset = substr(subset, 1, 3), n, mean = signif(mean, 3), sd = signif(sd, 3), median = signif(median, 3), sd_log10 = signif(sd_log10, 3))])
