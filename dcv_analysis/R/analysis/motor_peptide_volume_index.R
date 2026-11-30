#!/usr/bin/env Rscript
# ==== Two small descriptive analyses on the 10-27 pin (O2 note REQUEST_motor_peptide_volume_index_2026-10-31.md) ====
#
# A. Motor-neuron peptide literature (Tony Azevedo). In the stick insect only the common
#    inhibitor and the DUM neurons of a leg carry a neuropeptide (MIP; Liessem et al. 2021, J Neurosci 41:2911); the
#    excitatory motor neurons carry none. Here, BANC, cell-type calls (median soma DCV density > the BANC cut, the
#    paper's rule, read from data/thresholds/peptidergic_threshold.rds):
#      A1 DCV-rich share of MOTOR cell types by body part (cell_class *_motor_neuron)
#      A2 the octopaminergic efferents (neurotransmitter_verified contains octopamine, flow efferent): DCV-rich calls and
#         any MIP in neuropeptide_verified. (The transcript side is read from data/single_cell/aminergic_np_per_gene.csv
#         in the request's answer; the atlases themselves are not on O2.)
# B. Volume-transmission index: per neuron, whole-cell DCV detections NOT in the soma (axon +
#    dendrite + linker + primary neurite of the split skeleton; somatic and unassigned-node DCVs excluded) divided by
#    the neuron's presynaptic sites (deduplicated on coordinate); cell-type medians, connectivity types (`_` + one
#    lower-case letter) pooled to cell types. Afferents and efferents are EXCLUDED from the ranked set (their outputs
#    lie outside the CNS); the neurosecretory efferent types are written as separate rows, positive_control = TRUE.
#    DESCRIPTIVE ONLY: no null, no neuropil matching (spatial nulls do not apply to network-level questions).
#
# Inputs : banc.dcv / banc.dcv.all (R/startup/load_meta.R -> the pinned soma export), data/thresholds/peptidergic_threshold.rds,
#          data/banc/banc_888_axonal_dcv_density.csv (10-27 pin whole cell by compartment),
#          data/banc/banc_888_placement_per_neuron.csv (n_pre_sites, O2 script banc_cell_compartments.py --placement),
#          data/banc/banc_888_annotations_cache.feather (flow, cell_class, neurotransmitter/neuropeptide_verified)
# Outputs: data/derived/vnc/motor_dcv_rich_by_body_part.csv, data/derived/vnc/octopaminergic_efferent_dcv.csv,
#          data/banc/banc_dcv_per_presyn_types.csv
#   Rscript R/analysis/motor_peptide_volume_index.R
suppressMessages({ source("R/startup/load_light.R"); source("R/startup/load_meta.R"); library(dplyr) })

thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
# the cut is on soma NP-DCV density: dcv_rich and fold_over_cut use med_np_density; med_density stays all-DCV
.rc <- dcv_rich_cut("banc", thr); cut_b <- .rc$cut; NPCOL <- .rc$col
if (!NPCOL %in% names(banc.dcv)) stop("motor_peptide_volume_index: banc.dcv has no `", NPCOL, "`.")
message("BANC soma cut ", signif(cut_b, 4))
ann <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather",
                           col_select = c("root_id", "flow", "super_class", "cell_class", "cell_type",
                                          "neurotransmitter_verified", "neuropeptide_verified")) %>%
  dplyr::mutate(root_id = as.character(.data$root_id))
.modal <- function(x) { x <- x[!is.na(x) & x != ""]; if (!length(x)) NA_character_ else names(sort(table(x), decreasing = TRUE))[1] }
.pool <- function(ct) sub("_[a-z]$", "", ct)            # connectivity type -> cell type

# ---- the paper's type rule, on the same table numbers.R uses (banc.dcv, fr_b) ----
types <- banc.dcv %>%
  dplyr::filter(!is.na(.data$banc_soma_dcv_density), .data$banc_soma_dcv_density > 0,
                !is.na(.data$cell_type), .data$cell_type != "") %>%
  dplyr::group_by(.data$cell_type) %>%
  dplyr::summarise(n_scored = dplyr::n(), med_density = stats::median(.data$banc_soma_dcv_density),
                   med_np_density = stats::median(.data[[NPCOL]], na.rm = TRUE),
                   super_class = .modal(.data$super_class), cell_class = .modal(.data$cell_class),
                   known_peptides = .modal(.data$known_peptides),
                   protein_evidence = any(.data$known_peptides_evidence %in% "protein_expression" &
                                            !is.na(.data$known_peptides) & .data$known_peptides != ""),
                   .groups = "drop") %>%
  dplyr::mutate(dcv_rich = !is.na(.data$med_np_density) & .data$med_np_density > cut_b)

# ---- A1: motor types by body part ----
mot <- types %>% dplyr::filter(.data$super_class %in% "motor") %>%
  dplyr::mutate(body_part = ifelse(grepl("_motor_neuron$", .data$cell_class), sub("_motor_neuron$", "", .data$cell_class),
                                   ifelse(is.na(.data$cell_class), "unannotated", .data$cell_class)),
                leg = .data$body_part %in% c("leg", "front_leg", "middle_leg", "hind_leg"))
message(sprintf("motor cell types: %d (DCV-rich %d, %.1f%%)", nrow(mot), sum(mot$dcv_rich), 100 * mean(mot$dcv_rich)))
a1 <- dplyr::bind_rows(
  mot %>% dplyr::group_by(.data$body_part) %>%
    dplyr::summarise(n_types = dplyr::n(), n_dcv_rich = sum(.data$dcv_rich), .groups = "drop"),
  mot %>% dplyr::group_by(body_part = ifelse(.data$leg, "ALL leg", "ALL non-leg")) %>%
    dplyr::summarise(n_types = dplyr::n(), n_dcv_rich = sum(.data$dcv_rich), .groups = "drop"),
  data.frame(body_part = "ALL motor", n_types = nrow(mot), n_dcv_rich = sum(mot$dcv_rich))) %>%
  dplyr::mutate(frac_dcv_rich = .data$n_dcv_rich / .data$n_types, banc_threshold = cut_b,
                rich_types = vapply(.data$body_part, function(b) {
                  s <- if (b == "ALL motor") mot else if (b == "ALL leg") mot[mot$leg, ] else if (b == "ALL non-leg") mot[!mot$leg, ] else mot[mot$body_part == b, ]
                  paste(sort(s$cell_type[s$dcv_rich]), collapse = ";") }, ""),
                rule = "cell type DCV-rich iff median soma NP-DCV density of its neurons > BANC cut (super_class motor; body part = cell_class minus _motor_neuron)")
readr::write_csv(a1 %>% dplyr::arrange(dplyr::desc(.data$n_types)), "data/derived/vnc/motor_dcv_rich_by_body_part.csv")
print(as.data.frame(a1[, c("body_part", "n_types", "n_dcv_rich", "frac_dcv_rich")]))

# ---- A2: octopaminergic efferents ----
oa_ids <- ann %>% dplyr::filter(.data$flow %in% "efferent", grepl("octopamine", .data$neurotransmitter_verified))
a2 <- oa_ids %>% dplyr::group_by(.data$cell_type) %>%
  dplyr::summarise(n_neurons_annotated = dplyr::n(), cell_class = .modal(.data$cell_class),
                   neurotransmitter_verified = .modal(.data$neurotransmitter_verified),
                   neuropeptide_verified = .modal(.data$neuropeptide_verified), .groups = "drop") %>%
  dplyr::left_join(types %>% dplyr::select("cell_type", "n_scored", "med_density", "med_np_density", "dcv_rich", "known_peptides", "protein_evidence"),
                   by = "cell_type") %>%
  dplyr::mutate(mip_verified = grepl("Mip|MIP", .data$neuropeptide_verified) | grepl("Mip|MIP", .data$known_peptides),
                fold_over_cut = .data$med_np_density / cut_b, banc_threshold = cut_b) %>%
  dplyr::arrange(dplyr::desc(.data$med_density))
dsx <- ann %>% dplyr::filter(grepl("Dsx_OA|dsx_OA", .data$cell_type)) %>% dplyr::count(.data$cell_type, .data$flow)
if (nrow(dsx)) { message("abd_Dsx_OA-like types (all flows):"); print(as.data.frame(dsx)) } else
  warning("motor_peptide_volume_index.R: no cell_type matching Dsx_OA in the BANC annotation -- abd_Dsx_OA is NOT in A2.", call. = FALSE)
readr::write_csv(a2, "data/derived/vnc/octopaminergic_efferent_dcv.csv")
print(as.data.frame(a2[, c("cell_type", "n_neurons_annotated", "n_scored", "fold_over_cut", "dcv_rich", "neuropeptide_verified", "mip_verified")]))

# ---- B: arbor DCVs per presynaptic site ----
ax <- utils::read.csv("data/banc/banc_888_axonal_dcv_density.csv", colClasses = c(id = "character"), stringsAsFactors = FALSE)
pl <- utils::read.csv("data/banc/banc_888_placement_per_neuron.csv", colClasses = c(id = "character"), stringsAsFactors = FALSE)
nb0 <- nrow(ax)
ax <- ax %>% dplyr::filter(.data$split_source %in% c("banc_split_swc", "o2_nerve_exit")) %>%   # a real split; fallbacks out
  dplyr::mutate(arbor_dcvs = .data$n_dcv_axon + .data$n_dcv_dendrite + .data$n_dcv_linker + .data$n_dcv_primary_neurite)
message(sprintf("axonal table: %s neurons, %s with a split skeleton", format(nb0, big.mark = ","), format(nrow(ax), big.mark = ",")))
nn <- ax %>% dplyr::select("id", "arbor_dcvs", "n_dcv_soma", "n_dcv_other") %>%
  dplyr::inner_join(pl %>% dplyr::select("id", "n_pre_sites"), by = "id") %>%
  dplyr::inner_join(ann %>% dplyr::select(id = "root_id", "flow", "super_class", "cell_class", "cell_type", "neuropeptide_verified"), by = "id") %>%
  dplyr::filter(!is.na(.data$cell_type), .data$cell_type != "") %>%
  dplyr::mutate(cell_type_pooled = .pool(.data$cell_type))
miss <- nrow(ax) - nrow(nn)
message(sprintf("joined to presynaptic sites + annotation: %s neurons (%s split neurons dropped: untyped, or no placement row)",
                format(nrow(nn), big.mark = ","), format(miss, big.mark = ",")))
if (miss / nrow(ax) > 0.5) warning("motor_peptide_volume_index.R: the join lost more than half the split neurons -- check the id columns.", call. = FALSE)
nsec <- nn$flow %in% "efferent" & nn$super_class %in% c("visceral_circulatory", "ascending_visceral_circulatory")
nn <- nn %>% dplyr::mutate(set = dplyr::case_when(nsec ~ "positive_control",
                                                 .data$flow %in% c("afferent", "efferent") ~ "excluded",
                                                 TRUE ~ "ranked"))
zero_pre <- sum(nn$set != "excluded" & nn$n_pre_sites == 0)
message(sprintf("neurons with no presynaptic site (ratio undefined, dropped): %d", zero_pre))
ptype <- types %>% dplyr::mutate(cell_type_pooled = .pool(.data$cell_type)) %>% dplyr::group_by(.data$cell_type_pooled) %>%
  dplyr::summarise(protein_evidence = any(.data$protein_evidence), known_peptides = .modal(.data$known_peptides),
                   soma_dcv_rich = stats::median(.data$med_density) > cut_b, .groups = "drop")
b <- nn %>% dplyr::filter(.data$set != "excluded", .data$n_pre_sites > 0) %>%
  dplyr::mutate(ratio = .data$arbor_dcvs / .data$n_pre_sites) %>%
  dplyr::group_by(cell_type = .data$cell_type_pooled) %>%
  dplyr::summarise(n = dplyr::n(), med_dcv = stats::median(.data$arbor_dcvs),
                   med_presyn = stats::median(.data$n_pre_sites),
                   # `ratio` = med_dcv / med_presyn, the definition R/figures/panels_volume_index.R (removed in aeac5733bf) draws;
                   # the median of the per-neuron ratios is kept beside it
                   ratio = stats::median(.data$arbor_dcvs) / stats::median(.data$n_pre_sites),
                   ratio_neuron_median = stats::median(.data$ratio),
                   super_class = .modal(.data$super_class),
                   neuropeptide_verified = .modal(.data$neuropeptide_verified),
                   positive_control = any(.data$set == "positive_control"), .groups = "drop") %>%
  dplyr::left_join(ptype %>% dplyr::rename(cell_type = "cell_type_pooled"), by = "cell_type") %>%
  dplyr::mutate(protein_evidence = .data$protein_evidence %in% TRUE) %>%
  dplyr::arrange(.data$positive_control, dplyr::desc(.data$ratio))
stopifnot(!anyDuplicated(b$cell_type))
b$rank <- ifelse(b$positive_control, NA_integer_, rank(-ifelse(b$positive_control, NA, b$ratio), na.last = "keep", ties.method = "min"))
b$definition <- "ratio = med_dcv / med_presyn: cell-type medians of arbor DCVs (axon+dendrite+linker+primary neurite whole-cell detections, 10-27 pin) and presynaptic sites (deduplicated); ratio_neuron_median = median per-neuron ratio; connectivity types pooled; afferents and efferents excluded from the ranking, neurosecretory efferents kept as positive_control rows"
readr::write_csv(b, "data/banc/banc_dcv_per_presyn_types.csv")
message(sprintf("B: %d ranked cell types (%d with protein-level peptide), %d positive-control neurosecretory types",
                sum(!b$positive_control), sum(!b$positive_control & b$protein_evidence), sum(b$positive_control)))
r <- b[!b$positive_control, ]
message(sprintf("ranked: median ratio %.3g; protein-evidence types median %.3g vs others %.3g",
                stats::median(r$ratio), stats::median(r$ratio[r$protein_evidence]), stats::median(r$ratio[!r$protein_evidence])))
print(as.data.frame(utils::head(r[, c("cell_type", "n", "med_dcv", "med_presyn", "ratio", "protein_evidence", "known_peptides")], 25)))
print(as.data.frame(b[b$positive_control, c("cell_type", "n", "med_dcv", "med_presyn", "ratio", "neuropeptide_verified")]))
