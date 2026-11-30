########################################################################
#### Figure 3: share of off-synapse NP-DCVs in packets, per neuron    ####
#### and per cell type (ASB 2026-11-08, "Rebuild on packets")          ####
########################################################################
#
# A PACKET (python/presynapse/dcv_packets.py): a geodesic ball of 0.5-4 um path radius along the neuron's cable holding
# >= 5 off-synapse NP-DCVs (> 1 um from every own presynapse) and significantly more than expected from uniform placement
# per um of eligible cable (Kulldorff Poisson scan, Monte Carlo maximum over every window and scale, P < 0.05). Scanned per
# compartment (primary neurite + linker, axon, dendrite).
#
# Per neuron, pooled over its compartments and weighted by each compartment's off-synapse NP-DCVs:
#   share      in packets, uniform expectation (the headline)
#   share_null the same rule on uniform random placements of the same DCVs (3 placements per compartment): chance
#   share_cal  in packets when the expectation keeps the compartment's own calibre dependence (DCVs per um in ten SWC
#              radius deciles); packets that calibre does not explain
#   share_cal_null the same rule on calibre-weighted placements: chance for share_cal
#   g0         pair correlation of off-synapse NP-DCVs within 0.5 um along the cable over uniform placement (weighted
#              geometric mean over scanned compartments); an effect size that does not rise with DCV count, so the
#              figure 3(g) ranking uses it. n_g0_comp: compartments entering it.
# Per cell type (>= 3 neurons in the cohort): medians over neurons; truncation_risk and known_peptidergic are TYPE
# annotations carried from data/derived/presynapse/offsyn_cluster_shares_by_type.csv (python/presynapse/offsyn_cluster_shares.py), which are
# independent of the cluster call.
#
# INPUT  data/derived/presynapse/dcv_packets_per_compartment.csv.gz (python/presynapse/dcv_packets.py, O2 run O2 script dcv_packets.sh)
#        data/derived/presynapse/dcv_packets_n200_per_compartment.csv.gz (the same scan on 200 random off-synapse DCVs per neuron)
# OUTPUT data/derived/presynapse/packet_shares_per_neuron.csv, data/derived/presynapse/packet_shares_by_type.csv
#
#   Rscript R/process/build_packet_shares.R

suppressPackageStartupMessages(library(dplyr))
f_in <- "data/derived/presynapse/dcv_packets_per_compartment.csv.gz"
pc <- utils::read.csv(gzfile(f_in), colClasses = c(root_783 = "character"), stringsAsFactors = FALSE)
off <- pc[pc$pool == "off", ]
z <- function(x) ifelse(is.na(x), 0, x)   # a compartment with < 10 DCVs is not scanned: none of its DCVs is in a packet
pn <- off |>
  group_by(root_783, cell_type, side, super_class) |>
  summarise(n_off = sum(n), n_compartments = n(),
            share = sum(z(uni_share) * n) / max(sum(n), 1),
            share_null = sum(z(uni_null_share) * n) / max(sum(n), 1),
            share_cal = sum(z(cal_share) * n) / max(sum(n), 1),
            share_cal_null = sum(z(cal_null_share) * n) / max(sum(n), 1),
            n_packets = sum(z(uni_n_packets)), .groups = "drop")
if (nrow(pn) != length(unique(pc$root_783)))
  stop("build_packet_shares: ", length(unique(pc$root_783)) - nrow(pn), " neurons have no off-synapse rows")
# PAIR CORRELATION g0, the figure 3(g) ranking. The packet share is the output of a
# significance test, so it rises with a neuron's DCV count (Spearman 0.69 per neuron) and a ranking on it is mostly a ranking
# of count. g0 (python/presynapse/dcv_packets.py, part (b)) is an effect size, not a test: pairs of off-synapse NP-DCVs within 0.5 um of
# each other along the cable, observed over the exact expectation for uniform placement per um of eligible cable. Its
# expectation does not depend on N. Per neuron: the geometric mean of the compartments' g0, weighted by their DCVs, over
# compartments with >= 10 off-synapse NP-DCVs (scanned) and g0 > 0 (174 of 20,072 scanned compartments have no pair within
# 0.5 um and are left out, as log(0) has no place on the ranked log axis; n_g0_comp says how many compartments enter).
# The expectation is UNIFORM per um, so bunching that follows swellings of the cable is included in g0.
g0n <- off[off$n >= 10 & !is.na(off$g0) & off$g0 > 0, ] |>
  group_by(root_783) |>
  summarise(g0 = exp(sum(log(g0) * n) / sum(n)), n_g0_comp = n(), .groups = "drop")
pn <- left_join(pn, g0n, by = "root_783")
old <- utils::read.csv("data/derived/presynapse/offsyn_cluster_shares_by_type.csv", stringsAsFactors = FALSE)
tb <- function(x) x %in% c("True", "TRUE", TRUE)
bt <- pn |> filter(!is.na(cell_type), cell_type != "") |>
  group_by(cell_type) |>
  summarise(n_neurons = n(), share = median(share), share_null = median(share_null),
            share_cal = median(share_cal), share_cal_null = median(share_cal_null),
            pos = mean(share > share_null),
            n_g0 = sum(!is.na(g0)), g0 = median(g0, na.rm = TRUE), .groups = "drop") |>   # n_g0 first: summarise is sequential
  filter(n_neurons >= 3) |>
  left_join(transmute(old, cell_type, truncation_risk = tb(truncation_risk), known_peptidergic = tb(known_peptidergic)),
            by = "cell_type")
miss <- sum(is.na(bt$truncation_risk))
if (miss > 0) warning("build_packet_shares: ", miss, " of ", nrow(bt), " types have no row in offsyn_cluster_shares_by_type.csv; ",
                      "their truncation_risk and known_peptidergic are set FALSE", call. = FALSE)
bt$truncation_risk[is.na(bt$truncation_risk)] <- FALSE
bt$known_peptidergic[is.na(bt$known_peptidergic)] <- FALSE
# FIXED-N SENSITIVITY. The scan is a significance test, so its power, and the
# share it finds, rise with a neuron's number of off-synapse DCVs (Spearman 0.69 per neuron). python/presynapse/dcv_packets.py
# --subsample 200 re-scans every neuron with >= 200 off-synapse NP-DCVs on 200 of them drawn at random
# (data/derived/presynapse/dcv_packets_n200_per_compartment.csv.gz). Thinning has the opposite bias (it dissolves local packets in
# very large neurons), so neither arm is neutral: the per-neuron n200 shares are written beside the full ones.
f_n2 <- "data/derived/presynapse/dcv_packets_n200_per_compartment.csv.gz"
n2 <- utils::read.csv(gzfile(f_n2), colClasses = c(root_783 = "character"), stringsAsFactors = FALSE)
n2 <- n2[n2$status == "ok", ]
p2 <- n2 |> group_by(root_783) |>
  summarise(share_n200 = sum(z(uni_share) * n) / sum(n), share_cal_n200 = sum(z(cal_share) * n) / sum(n),
            share_null_n200 = sum(z(uni_null_share) * n) / sum(n), .groups = "drop")
pn <- left_join(pn, p2, by = "root_783")
utils::write.csv(pn, "data/derived/presynapse/packet_shares_per_neuron.csv", row.names = FALSE)
utils::write.csv(bt, "data/derived/presynapse/packet_shares_by_type.csv", row.names = FALSE)
message(sprintf("fig3 packet shares: %d neurons (median share %.1f%%, null %.2f%%, calibre %.1f%%); %d types (%d without truncation risk)",
                nrow(pn), 100 * median(pn$share), 100 * median(pn$share_null), 100 * median(pn$share_cal),
                nrow(bt), sum(!bt$truncation_risk)))
