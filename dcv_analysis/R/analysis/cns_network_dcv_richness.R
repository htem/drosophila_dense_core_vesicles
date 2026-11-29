#### Which CNS networks hold the DCV-rich neurons? (ASB, 2026-10-24) ####
# Per BANC CNS network (banc_888 meta `cns_network`, left/right pooled, as in the S13 network strip): the
# scored neurons, their median soma DCV density and its dataset percentile, the share above the DCV-rich cut,
# and the share belonging to a DCV-rich CELL TYPE (the paper's call: the type's median above the cut, types
# from every scored neuron, numbers.R ct_rich_frac). Descriptive composition only: no expectation is
# subtracted (spatial nulls do not apply to network-level questions).
# COVERAGE (measured 2026-10-24, GCS meta and the live SeaTable agree, 55,152 / 55,186 of ~188.6k rows): BANC's
# `cns_network` exists for central-brain, nerve-cord and visual projection neurons and for ascending and descending
# neurons (96-100% of each), and NOT, by design, for optic-lobe intrinsic, motor, visceral/circulatory, sensory or
# glial cells. So "visual" is the visual projection neurons only. Neurons without a network are grouped by super
# class instead -- optic-lobe intrinsic, motor, visceral/circulatory -- marked group_source = "super_class", so the
# table covers every scored neuron with an annotation (ASB: the right join is the one that brings in the most data).
# Joined on root_888 = banc_root_id, the key matching the most neurons (root_id, the LIVE root, matches 13% fewer).
#   Rscript R/analysis/cns_network_dcv_richness.R  -> data/banc/cns_network_dcv_richness.csv
suppressMessages({ source("R/startup/load_light.R"); library(dplyr) })
# the cut is on soma NP-DCV density (ROADMAP §790): the type call and frac_above_cut read NPCOL; median_density stays all-DCV
.rc <- dcv_rich_cut("banc"); thr <- .rc$cut; NPCOL <- .rc$col
# DCV_BANC_META: a local copy of the same GCS meta feather (O2 has no gcsfs). Named loudly so a run on it is visible.
.meta_local <- Sys.getenv("DCV_BANC_META", "")
if (nzchar(.meta_local)) {
  warning("cns_network_dcv_richness.R: reading the BANC meta from the LOCAL copy ", .meta_local,
          " (DCV_BANC_META), not from settings/data_sources.csv", call. = FALSE)
  raw <- arrow::read_feather(.meta_local)
} else {
  raw <- arrow::read_feather(dcv_source_file(banc.meta.file))
}
sc_group <- c(optic_lobe_intrinsic = "optic lobe intrinsic", motor = "motor (efferent)",
              visceral_circulatory = "visceral/circulatory (efferent)",
              ascending_visceral_circulatory = "visceral/circulatory (efferent)")
net <- raw %>% transmute(id = as.character(root_888), cn = gsub("^(left|right) ", "", cns_network),
                         sc = as.character(super_class)) %>%
  mutate(has = !is.na(cn) & cn != "",
         network = ifelse(has, cn, unname(sc_group[sc])),
         group_source = ifelse(has, "cns_network", "super_class")) %>%
  filter(!is.na(network)) %>% distinct(id, .keep_all = TRUE) %>% select(id, network, group_source)
src <- if (exists("banc.dcv.all")) banc.dcv.all else banc.dcv
scored <- src %>% mutate(id = as.character(banc_root_id)) %>% filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0)
d <- scored %>% inner_join(net, by = "id")
if (nrow(d) < 0.2 * nrow(scored)) stop("cns_network join covers only ", nrow(d), " of ", nrow(scored),
                                        " scored neurons -- check the id key (root_888 vs banc_root_id).")
tm <- scored %>% filter(!is.na(cell_type), cell_type != "") %>% group_by(cell_type) %>%
  summarise(md = median(.data[[NPCOL]], na.rm = TRUE), .groups = "drop") %>% mutate(rich = !is.na(md) & md > thr)
pct <- stats::ecdf(scored$banc_soma_dcv_density)
out <- d %>% left_join(tm, by = "cell_type") %>% group_by(network, group_source) %>%
  summarise(n_neurons = n(), n_typed = sum(!is.na(rich)), median_density = median(banc_soma_dcv_density),
            median_pctile = 100 * pct(median(banc_soma_dcv_density)),
            frac_above_cut = mean(.data[[NPCOL]] > thr, na.rm = TRUE),
            frac_in_rich_type = sum(rich %in% TRUE) / sum(!is.na(rich)), .groups = "drop") %>%
  arrange(desc(frac_in_rich_type)) %>%
  mutate(n_scored_all = nrow(scored), n_with_network = nrow(d), banc_cut = thr)
print(as.data.frame(out[, 1:7]), digits = 3)
readr::write_csv(out, "data/banc/cns_network_dcv_richness.csv")
