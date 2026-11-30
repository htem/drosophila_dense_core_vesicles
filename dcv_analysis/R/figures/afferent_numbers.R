# numbers.csv rows for Figure 6 (afferents; merged into the pipeline 2026-10-24 by R/text/numbers_afferent.R) -- was: PROPOSED rows for the afferent figure (panels a-f, supplement) and its Results / legend sentences.
# numbers.csv and R/text/numbers*.R are owned by another session: this writes data/derived/connectivity/afferent_numbers.csv
# (variable_name, value, type, description) for that owner to merge. Every value is read from a table written by the
# producers, never typed:
#   data/derived/connectivity/afferent_connectivity_{stats,wiring_tests}.csv      (python/connectivity/afferent_connectivity.py; panels c, e, S c-e)
#   data/derived/influence/sensory_rank_dcv_region_summary.csv                 (panels_sensory_rank_dcv.R; panel e, S a)
#   data/derived/influence/efferent_rank_dcv_summary.csv                       (panels_efferent_rank_dcv.R; panel f, S b)
#   figures/figure_5/links{sensory_rank_dcv_rho_banc_region,efferent_rank_dcv_rho_banc}_stats.txt (permutation p)
#   data/derived/influence/aorta_seed_audit.csv, data/derived/influence/sensory_seed_coverage_audit.csv (R/process/sensory_seed_audit.R)
#   Rscript R/figures/afferent_numbers.R   (after the producers; appends nothing, rewrites the file)
suppressMessages({ library(dplyr) })

main <- function() {
  f2 <- function(v) sprintf("%.2f", v); fp <- function(p) formatC(p, format = "g", digits = 2)
  # at the permutation floor the value is the BOUND 0.0001; the text types "P \u2264 " before the link
  fpp <- function(p, nperm = 10000) if (p <= 1 / (nperm + 1) + 1e-12) "0.0001" else fp(p)
  rows <- list(); add <- function(n, v, d) rows[[length(rows) + 1]] <<- data.frame(variable_name = n, value = as.character(v), type = "auto", description = d)

  # ---- (c), S(c-e): afferent DCV vs partner DCV ----
  S <- read.csv("data/derived/connectivity/afferent_connectivity_stats.csv", stringsAsFactors = FALSE) %>% filter(measure == "partner_dcv_wmean")
  for (ds in c("banc", "fafb")) for (side in c("targets", "inputs")) {
    pool <- S %>% filter(dataset == ds, side == !!side, control == "pooled"); wf <- S %>% filter(dataset == ds, side == !!side, control == "cell_function")
    stopifnot(nrow(pool) == 1, nrow(wf) == 1)
    pre <- sprintf("aff_wiring_%s_%s", side, ds); who <- if (side == "targets") "intrinsic postsynaptic targets" else "intrinsic presynaptic inputs"
    add(paste0(pre, "_rho"), f2(pool$rho), sprintf("%s: type-level Spearman rho, afferent axonal DCV density vs synapse-weighted soma DCV density of its %s.", toupper(ds), who))
    add(paste0(pre, "_p"), fpp(pool$p_perm), sprintf("%s: permutation P (10,000 permutations of afferent axonal DCV density over afferent cell types) for the type-level Spearman rho between afferent axonal DCV density and the synapse-weighted somatic DCV density of the afferent's %s.", toupper(ds), who))
    add(paste0(pre, "_n_types"), pool$n, sprintf("%s: afferent cell types in the type-level Spearman correlation between afferent axonal DCV density and the synapse-weighted somatic DCV density of their %s.", toupper(ds), who))
    add(paste0(pre, "_rho_within_function"), f2(wf$rho), sprintf("%s: type-level Spearman rho between afferent axonal DCV density and the synapse-weighted somatic DCV density of their %s, computed within cell-function groups (ranks within each group, permuted within group).", toupper(ds), who))
    add(paste0(pre, "_p_within_function"), fpp(wf$p_perm), sprintf("%s: permutation P (10,000 permutations within cell-function groups) for the within-function Spearman rho between afferent axonal DCV density and the synapse-weighted somatic DCV density of their %s.", toupper(ds), who))
  }
  # ---- (d) sensory_rank_dcv_rho_banc_region (was (e) until the 2026-11-02 cut of the ascending panel) ----
  sm <- read.csv("data/derived/influence/sensory_rank_dcv_region_summary.csv", stringsAsFactors = FALSE)
  so <- sm %>% filter(solved); ns <- sm %>% filter(!solved)
  st <- readLines("figures/figure_5/links/sensory_rank_dcv_rho_banc_region_stats.txt")
  perm_line <- grep("^Internal vs external, rho \\(types\\)", st, value = TRUE); spec_line <- grep("^Internal vs external, rho on specificity", st, value = TRUE)
  getp <- function(line, key) sub(paste0(".*", key, " = ([0-9.eE+-]+).*"), "\\1", line)
  add("srd_region_channels", nrow(so), "BANC sensory channels (cell_function x body region) solved and ranked in panel e (>= 1 seed in the influence graph).")
  add("srd_region_channels_internal", sum(so$site == "internal"), "Of those, internal-organ channels.")
  add("srd_region_channels_external", sum(so$site == "external"), "Of those, external-surface channels.")
  add("srd_region_channels_flagged", sum(so$n_seed < 4), "Of those, channels with fewer than 4 seeds (open points in panel d).")
  add("srd_region_channels_flagged_list", paste(so$label[so$n_seed < 4], collapse = "; "), "The flagged channels.")
  add("srd_region_channels_not_solved", paste(sprintf("%s (%s)", ns$label, ns$reason), collapse = "; "), "Labeled groups with no ranking.")
  add("srd_region_rho_internal_median", f2(median(so$rho_type[so$site == "internal"])), "Median type-level rho (adjusted influence vs soma DCV density) over internal-organ channels.")
  add("srd_region_rho_external_median", f2(median(so$rho_type[so$site == "external"])), "Median over external-surface channels.")
  add("srd_region_rho_site_perm_p", getp(perm_line, "permutation p"), "Site-label permutation P, internal vs external median rho (channels not independent).")
  add("srd_region_rho_site_wilcox_p", getp(perm_line, "Wilcoxon p"), "Wilcoxon rank-sum P, the same contrast.")
  add("srd_region_rho_spec_internal_median", f2(median(so$rho_type_spec[so$site == "internal"])), "BANC: median, over internal-organ sensory channels (cell function by body region), of the specificity rho, the Spearman rho, across intrinsic cell types, between median specificity (adjusted influence from that channel minus the mean over the other channels) and median somatic DCV density.")
  add("srd_region_rho_spec_external_median", f2(median(so$rho_type_spec[so$site == "external"])), "BANC: median, over external-surface sensory channels (cell function by body region), of the specificity rho, the Spearman rho, across intrinsic cell types, between median specificity (adjusted influence from that channel minus the mean over the other channels) and median somatic DCV density.")
  add("srd_region_rho_spec_site_perm_p", getp(spec_line, "permutation p"), "BANC: permutation P, with site labels shuffled across sensory channels, for the difference in median specificity rho between internal-organ and external-surface channels (specificity rho is the Spearman rho, across intrinsic cell types, between median specificity (adjusted influence from that channel minus the mean over the other channels) and median somatic DCV density).")
  top <- so[which.max(so$rho_type), ]; bot <- so[which.min(so$rho_type), ]
  add("srd_region_rho_top_channel", top$label, "Channel with the highest rho in d."); add("srd_region_rho_top", f2(top$rho_type), "Its rho.")
  add("srd_region_rho_bottom_channel", bot$label, "Channel with the lowest rho in d."); add("srd_region_rho_bottom", f2(bot$rho_type), "Its rho.")
  ao <- so %>% filter(modality == "aorta | aorta | internal")
  add("srd_region_rho_aorta", f2(ao$rho_type), "Type-level rho for the CB0991 aorta channel (2 seeds; flagged).")
  add("srd_region_rho_spec_aorta", f2(ao$rho_type_spec), "Its specificity rho.")
  add("srd_region_rho_isn", f2(so$rho_type[so$label == "ISN (hemolymph)"]), "Type-level rho for the ISN channel (4 seeds).")

  # ---- (f) ----
  ef <- read.csv("data/derived/influence/efferent_rank_dcv_summary.csv", stringsAsFactors = FALSE)
  est <- readLines("figures/figure_5/links/efferent_rank_dcv_rho_banc_stats.txt")
  fl <- grep("^Neurosecretory vs motor classes", est, value = TRUE); fs <- grep("^Same on specificity", est, value = TRUE)
  main_f <- ef %>% filter(n_seed >= 4)
  add("erd_classes", nrow(ef), "BANC efferent classes (cell_sub_class, cell_class where NA) solved for backward influence (>= 1 neuron in the graph).")
  add("erd_classes_shown", nrow(main_f), "BANC efferent classes (cell sub-class, or cell class where sub-class is missing) with at least 4 neurons in the influence graph, drawn in Figure 5f.")
  add("erd_neurons_seeded", sum(ef$n_seed), "Efferent neurons seeding those classes.")
  add("erd_targets", sub("^Targets: ([0-9,]+) .*", "\\1", grep("^Targets:", est, value = TRUE)),
      "Intrinsic BANC neurons (not afferent, efferent or sensory) with a soma DCV score: the targets ranked in f.")
  t1 <- main_f[which.max(main_f$rho_type), ]; b1 <- main_f[which.min(main_f$rho_type), ]
  add("erd_rho_top_class", t1$label, "Efferent class (>= 4 neurons) with the highest backward rho in f."); add("erd_rho_top", f2(t1$rho_type), "Its rho.")
  add("erd_rho_bottom_class", b1$label, "Efferent class (>= 4 neurons) with the lowest backward rho in f."); add("erd_rho_bottom", f2(b1$rho_type), "Its rho.")
  ts <- main_f[which.max(main_f$rho_type_spec), ]; bs <- main_f[which.min(main_f$rho_type_spec), ]
  add("erd_rho_spec_top_class", ts$label, "Class with the highest specificity rho (>= 4 neurons)."); add("erd_rho_spec_top", f2(ts$rho_type_spec), "Its specificity rho.")
  add("erd_rho_spec_bottom_class", bs$label, "Class with the lowest specificity rho (>= 4 neurons)."); add("erd_rho_spec_bottom", f2(bs$rho_type_spec), "Its specificity rho.")
  gm <- function(line, k) sub(paste0(".*", k, " ([-0-9.]+).*"), "\\1", line)
  add("erd_rho_nsc_median", f2(median(ef$rho_type[ef$family == "neurosecretory"])), "Median backward rho over neurosecretory classes (all sizes).")
  add("erd_rho_motor_median", f2(median(ef$rho_type[ef$family %in% c("skeletal motor", "visceral motor")])), "Median over motor classes (skeletal and visceral).")
  add("erd_rho_family_perm_p", getp(fl, "permutation p"), "BANC: permutation P (10,000 shuffles of family labels across efferent classes) for the difference between neurosecretory and motor classes in median type-level rho, the Spearman rho across intrinsic cell types between backward influence onto the class and median somatic DCV density. Legend;")
  add("erd_rho_family_wilcox_p", getp(fl, "Wilcoxon p"), "Wilcoxon rank-sum P, the same contrast.")
  add("erd_rho_spec_nsc_median", f2(median(ef$rho_type_spec[ef$family == "neurosecretory"])), "BANC: median, over neurosecretory efferent classes, of the specificity rho, the Spearman rho, across intrinsic cell types, between median specificity (backward influence onto that class minus the mean onto the other classes) and median somatic DCV density.")
  add("erd_rho_spec_motor_median", f2(median(ef$rho_type_spec[ef$family %in% c("skeletal motor", "visceral motor")])), "BANC: median, over skeletal and visceral motor efferent classes, of the specificity rho, the Spearman rho, across intrinsic cell types, between median specificity (backward influence onto that class minus the mean onto the other classes) and median somatic DCV density.")
  add("erd_rho_spec_family_perm_p", getp(fs, "permutation p"), "BANC: permutation P, with family labels shuffled across efferent classes, for the difference in median specificity rho between neurosecretory and motor classes (specificity rho is the Spearman rho, across intrinsic cell types, between median specificity (backward influence onto that class minus the mean onto the other classes) and median somatic DCV density).")
  add("erd_rho_skeletal_negative", sprintf("%d of %d", sum(main_f$rho_type < 0 & main_f$family == "skeletal motor"), sum(main_f$family == "skeletal motor")),
      "Skeletal-motor classes in f (>= 4 neurons) with a negative backward rho.")
  add("erd_rho_neuron_range", sprintf("%s to %s", f2(min(ef$rho_neuron)), f2(max(ef$rho_neuron))), "Neuron-level rho range over all classes (a shared offset; the type-level and specificity rho carry the class differences).")

  # ---- aorta, seed coverage ----
  a <- read.csv("data/derived/influence/aorta_seed_audit.csv", colClasses = c(root_id = "character"))
  add("aorta_cb0991_labelled", nrow(a), "CB0991 aorta sensory neurons labeled in BANC.")
  add("aorta_cb0991_in_graph", sum(a$in_graph), "BANC: number of the CB0991 aorta sensory neurons present in the influence graph, that is with at least one edge in the BANC connectivity edgelist. Legend;")
  add("aorta_cb0991_type_median_axonal_dcv", f2(a$type_median_axonal[1]), "CB0991 type median axonal DCV density (whole-cell detections per um^3 of axon).")
  add("aorta_cb0991_axonal_cut", f2(a$axonal_cut[1]), "BANC afferent DCV-rich cut on that measure.")
  add("aorta_cb0991_type_rank", sprintf("%d of %d", a$type_rank_of_sensory_types[1], a$n_sensory_types[1]), "CB0991's rank among BANC sensory types on that measure.")
  add("aorta_cb0991_axonal_range", sprintf("%s-%s", f2(min(a$dcv_per_um3_axon)), f2(max(a$dcv_per_um3_axon))), "Per-neuron axonal DCV density range over the five CB0991 neurons.")
  add("aorta_cb0991_axonal_rich_n", sum(a$axonal_rich), "CB0991 neurons above the afferent cut individually.")
  add("aorta_cb0991_dcv_count_range", sprintf("%s-%s", format(min(a$n_dcv_total), big.mark = ","), format(max(a$n_dcv_total), big.mark = ",")),
      "Whole-cell NP DCV detections per CB0991 neuron.")
  add("aorta_cb0991_dcv_count_pct_min", sprintf("%.0f", min(a$n_dcv_total_pct_of_sensory_neurons)), "Lowest percentile of those counts among BANC sensory neurons (all five are at or above it).")
  add("aorta_cb0991_soma_density_range", sprintf("%s-%s", formatC(min(a$soma_dcv_density_score, na.rm = TRUE), format = "f", digits = 4),
                                                 formatC(max(a$soma_dcv_density_score, na.rm = TRUE), format = "f", digits = 4)),
      sprintf("Soma DCV density score (all DCV kinds; NP carve-out unavailable) of the %d CB0991 neurons with a scored soma, against the BANC soma cut.", sum(!is.na(a$soma_dcv_density_score))))
  add("aorta_cb0991_soma_cut", formatC(a$soma_cut[1], format = "f", digits = 4), "BANC soma DCV-rich cut (NP-class density).")
  cov <- read.csv("data/derived/influence/sensory_seed_coverage_audit.csv", stringsAsFactors = FALSE)
  add("sensory_labelled_not_in_graph", format(nrow(cov), big.mark = ","), "Labelled BANC sensory neurons (cell_function x body region) absent from the influence graph.")
  add("sensory_not_in_graph_below_count5", format(sum(cov$reason == "below_count_5"), big.mark = ","), "Of those, with edges but none of >= 5 synapses (the calculator's threshold).")
  add("sensory_not_in_graph_no_edge", sum(cov$reason == "no_edge_v888"), "Of those, with no edge at all in the v888 edgelist (fragments in v888).")

  out <- do.call(rbind, rows)
  stopifnot(!anyNA(out$value), !any(out$value %in% c("", "NA")), !anyDuplicated(out$variable_name))
  write.csv(out, "data/derived/connectivity/afferent_numbers.csv", row.names = FALSE)
  message(sprintf("wrote data/derived/connectivity/afferent_numbers.csv: %d rows", nrow(out)))
}

if (!interactive()) main()
