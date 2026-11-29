###########################################################################
#### NT predictions x DCV profile families / content classes
###########################################################################
#
# Do BANC's per-neuron transmitter predictions, summarised per CELL TYPE, correlate with the
# DCV profile families and the k=16 vesicle content classes (ASB, 2026-08-19)?
#
# Inputs
#   data/derived/dcv_appearance/dcv_profile_groups_types_bilateral300v_sol085.csv
#       294 bilateral BANC cell types -> 4 DCV profile groups (merge-screened run,
#       solidity >= 0.85, hand_geom k=4), the same clustering the figures
#       draw. The 3-type group is a flagged MERGE-ARTEFACT pocket, not biology -- the flag is
#       carried through every output here.
#   data/banc/banc_888_annotations_cache.feather
#       per-neuron `neurotransmitter_predicted` (categorical) + `neurotransmitter_score`
#       (the confidence of that call). banc_888 has NO per-NT probability columns
#       (unlike FAFB's fw.meta), so "confidence-weighted" here means: per type, each
#       NT's weight is the sum of the winning-call confidences of the neurons carrying
#       that call, normalised over the type. Dominant NT = argmax; the type's
#       confidence = mean winning score among its dominant-call neurons.
#   data/derived/dcv_appearance/three_level_merged700vv_k16_ssl_segx1.npz
#       profiles_type (72 NP-ground-truth types x 16 classes, pooled crop-level class
#       composition). Its rows follow np.unique(neuron_ct) -- numpy's C/ASCII byte
#       order, NOT R's locale collation (asserted in section 4). This is the GT store:
#       all 72 types are literature-annotated peptidergic, so the class x NT test is
#       CONDITIONED on known-peptidergic types.
#
# Tests (all permutation-based; seed 42; every p travels with its statistic)
#   1. dominant NT x family contingency: chi-square statistic, p by permuting family
#      labels across types (B = 20,000); Cramer's V as effect size.
#   2. THE SAME TEST STRATIFIED BY HEMILINEAGE: hemilineage predicts NT and plausibly vesicle
#      profile, so family labels are also permuted WITHIN hemilineage (types with no
#      hemilineage pooled into one stratum). Both p's are reported.
#   3. per-NT weighted probability vs family: Kruskal-Wallis per NT, BH across NTs,
#      each with raw and hemilineage-stratified permutation p.
#   4. k=16 class composition x dominant NT on the 72 GT types: Kruskal-Wallis of
#      each class's fraction across dominant-NT groups (>= 3 types per group), raw +
#      stratified permutation p, BH across the 16 classes. Non-NP candidate class flags
#      (data/derived/dcv_appearance/contaminant_class_profile.csv) ride along: an NT association on such
#      a class reads as classical-transmitter vesicle contamination, not peptide biology.
#
# Outputs
#   data/derived/dcv_appearance/nt_x_dcv_family_banc.csv   per-type: family (+flag), dominant NT,
#                                           confidence, hemilineage, per-NT weights
#   data/derived/dcv_appearance/nt_x_dcv_class_banc.csv    per-class NT association (feeds
#                                           dcv_class_peptide_triangulation.R's NT tier)
#   figures/figure_2/links/soma_dcv_nt_x_family_banc.{png,pdf} (+_main, .labs.tsv,
#                                           _stats.txt sidecar)
#
#   Rscript R/analysis/nt_x_dcv_family.R

suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(arrow); library(reticulate)
})
source("R/startup/gcs_functions.R")
source("R/startup/get_colours.R")
source("R/startup/theme.R")
source("R/startup/stats_sidecar.R")

set.seed(42)
B_PERM <- 20000L   # contingency permutations
B_KW   <- 10000L   # per-variable Kruskal-Wallis permutations

FAM_CSV  <- "data/derived/dcv_appearance/dcv_profile_groups_types_bilateral300v_sol085.csv"
SIG_CSV  <- "data/derived/dcv_appearance/dcv_profile_groups_signatures_bilateral300v_sol085.csv"
META_FTH <- "data/banc/banc_888_annotations_cache.feather"
NPZ      <- "data/derived/dcv_appearance/three_level_merged700vv_k16_ssl_segx1.npz"
CONTAM   <- "data/derived/dcv_appearance/contaminant_class_profile.csv"
for (f in c(FAM_CSV, SIG_CSV, META_FTH, NPZ, CONTAM)) {
  if (!file.exists(f))
    stop("nt_x_dcv_family: required input ABSENT -- ", f,
         ". Restore it rather than substituting: a run on partial inputs would look ",
         "like a complete analysis and would not be one.")
}

# ---------------------------------------------------------------------------
# 1. Per-type confidence-weighted NT calls
# ---------------------------------------------------------------------------
fam <- read_csv(FAM_CSV, show_col_types = FALSE)
sig <- read_csv(SIG_CSV, show_col_types = FALSE)
# Merge-artefact flag derived from the signature table (families with < 5 types), not a typed id.
pocket_groups <- sig$profile_group[sig$n_types < 5]
fam <- fam %>%
  mutate(family_flag = ifelse(profile_group %in% pocket_groups,
                              "merge_artefact_pocket", "ok"))

meta <- arrow::read_feather(
  META_FTH,
  col_select = c("cell_type", "hemilineage", "super_class", "cell_class",
                 "neurotransmitter_predicted", "neurotransmitter_score"))

# Aggregate over ALL annotated BANC neurons of each family type -- more neurons than
# the bilateral store sampled per type, and orthogonal to how the families were built.
m <- meta %>%
  filter(cell_type %in% fam$cell_type,
         !is.na(neurotransmitter_predicted), neurotransmitter_predicted != "",
         !is.na(neurotransmitter_score))

nt_levels <- sort(unique(m$neurotransmitter_predicted))

# score-weighted NT composition per type
wt <- m %>%
  group_by(cell_type, neurotransmitter_predicted) %>%
  summarise(w = sum(neurotransmitter_score),
            mean_win_score = mean(neurotransmitter_score), .groups = "drop") %>%
  group_by(cell_type) %>%
  mutate(p = w / sum(w)) %>%
  ungroup()

dom <- wt %>%
  group_by(cell_type) %>%
  slice_max(p, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(cell_type, dominant_nt = neurotransmitter_predicted,
         dominant_nt_weight = p, nt_confidence = mean_win_score)

nt_wide <- wt %>%
  dplyr::select(cell_type, neurotransmitter_predicted, p) %>%
  pivot_wider(names_from = neurotransmitter_predicted, values_from = p,
              values_fill = 0, names_prefix = "p_")

# modal non-NA hemilineage per type (deterministic tie-break: alphabetical)
hemi <- meta %>%
  filter(cell_type %in% fam$cell_type, !is.na(hemilineage), hemilineage != "") %>%
  dplyr::count(cell_type, hemilineage) %>%
  arrange(cell_type, desc(n), hemilineage) %>%
  group_by(cell_type) %>% slice_head(n = 1) %>% ungroup() %>%
  dplyr::select(cell_type, hemilineage)

n_meta <- meta %>% filter(cell_type %in% fam$cell_type) %>% dplyr::count(cell_type, name = "n_neurons_meta")

per_type <- fam %>%
  left_join(n_meta,  by = "cell_type") %>%
  left_join(hemi,    by = "cell_type") %>%
  left_join(dom,     by = "cell_type") %>%
  left_join(nt_wide, by = "cell_type")
missing_meta <- per_type$cell_type[is.na(per_type$n_neurons_meta)]
if (length(missing_meta))
  warning("nt_x_dcv_family: ", length(missing_meta), " family types absent from the ",
          "banc_888 meta and carried with NA NT columns (not silently dropped): ",
          paste(missing_meta, collapse = ", "))

write_csv(per_type, "data/derived/dcv_appearance/nt_x_dcv_family_banc.csv")
message("wrote data/derived/dcv_appearance/nt_x_dcv_family_banc.csv (", nrow(per_type), " types)")

# ---------------------------------------------------------------------------
# 2. Test 1 + 2: dominant NT x family, raw and hemilineage-stratified
# ---------------------------------------------------------------------------
tt <- per_type %>% filter(!is.na(dominant_nt))
chisq_stat <- function(a, b) suppressWarnings(chisq.test(table(a, b), correct = FALSE)$statistic)

x2_obs <- chisq_stat(tt$dominant_nt, tt$profile_group)
n_tab  <- nrow(tt)
k_min  <- min(length(unique(tt$dominant_nt)), length(unique(tt$profile_group)))
cramers_v <- sqrt(as.numeric(x2_obs) / (n_tab * (k_min - 1)))

perm_raw <- replicate(B_PERM, chisq_stat(tt$dominant_nt, sample(tt$profile_group)))
p_raw <- (sum(perm_raw >= x2_obs) + 1) / (B_PERM + 1)

# Stratified: permute family labels WITHIN hemilineage. Types with no hemilineage share one
# "NA_stratum" (one stratum each would freeze their labels and make the test conservative).
strat <- ifelse(is.na(tt$hemilineage), "NA_stratum", tt$hemilineage)
perm_within <- function(g, s) { for (u in unique(s)) { i <- which(s == u); if (length(i) > 1) g[i] <- sample(g[i]) }; g }
perm_str <- replicate(B_PERM, chisq_stat(tt$dominant_nt, perm_within(tt$profile_group, strat)))
p_str <- (sum(perm_str >= x2_obs) + 1) / (B_PERM + 1)

# How much freedom does the stratified null actually have? If most strata are singletons
# the stratified test is vacuously non-significant, and that must be visible, not silent.
strat_sizes <- table(strat)
n_movable <- sum(strat_sizes[strat_sizes > 1])
message(sprintf("family x NT: X2 = %.1f, Cramer's V = %.2f, raw perm p %s, hemilineage-stratified p %s (%d/%d types in movable strata)",
                x2_obs, cramers_v, fmt_p_perm(p_raw, B_PERM), fmt_p_perm(p_str, B_PERM), n_movable, n_tab))

# ---------------------------------------------------------------------------
# 3. Test 3: per-NT weighted probability vs family (KW per NT, BH across NTs)
# ---------------------------------------------------------------------------
kw_stat <- function(x, g) suppressWarnings(kruskal.test(x, g)$statistic)
kw_one <- function(nt) {
  x <- tt[[paste0("p_", nt)]]
  if (is.null(x)) return(NULL)
  x[is.na(x)] <- 0
  obs <- kw_stat(x, factor(tt$profile_group))
  pr  <- replicate(B_KW, kw_stat(x, factor(sample(tt$profile_group))))
  ps  <- replicate(B_KW, kw_stat(x, factor(perm_within(tt$profile_group, strat))))
  # which family carries the highest median weight for this NT (direction, for reading)
  med <- tapply(x, tt$profile_group, median)
  data.frame(nt = nt, kw = as.numeric(obs),
             p_perm = (sum(pr >= obs) + 1) / (B_KW + 1),
             p_perm_strat = (sum(ps >= obs) + 1) / (B_KW + 1),
             top_family = names(med)[which.max(med)])
}
kw_nt <- bind_rows(lapply(nt_levels, kw_one)) %>%
  mutate(q_perm = p.adjust(p_perm, "BH"), q_perm_strat = p.adjust(p_perm_strat, "BH")) %>%
  arrange(p_perm)
print(kw_nt, digits = 3)

# ---------------------------------------------------------------------------
# 4. Test 4: k=16 class composition x dominant NT on the 72 GT-store types
# ---------------------------------------------------------------------------
np <- reticulate::import("numpy")
z  <- np$load(NPZ)
profiles_type <- z$get("profiles_type")            # 72 x 16
neuron_ct     <- as.character(z$get("neuron_ct"))
# Row order = np.unique(neuron_ct) (C/ASCII byte order). R's default sort() is locale-collated
# and would scramble the positional vectors below, so take the order from np.unique itself and
# assert it equals R's C-collation (radix) sort.
gt_types <- as.character(np$unique(neuron_ct))
stopifnot(identical(gt_types, sort(unique(neuron_ct), method = "radix")),
          nrow(profiles_type) == length(gt_types))

# dominant NT per GT type, same confidence-weighted rule; comma-joined GT type names
# (e.g. "CRZ01,CRZ02") pool the meta rows of their member types.
gt_nt <- vapply(gt_types, function(t) {
  mm <- meta %>%
    filter(cell_type %in% strsplit(t, ",")[[1]],
           !is.na(neurotransmitter_predicted), neurotransmitter_predicted != "",
           !is.na(neurotransmitter_score))
  if (!nrow(mm)) return(NA_character_)
  w <- tapply(mm$neurotransmitter_score, mm$neurotransmitter_predicted, sum)
  names(w)[which.max(w)]
}, character(1))
gt_hemi <- vapply(gt_types, function(t) {
  hh <- meta %>% filter(cell_type %in% strsplit(t, ",")[[1]],
                        !is.na(hemilineage), hemilineage != "") %>% pull(hemilineage)
  if (!length(hh)) return(NA_character_)
  names(sort(table(hh), decreasing = TRUE))[1]
}, character(1))

nt_counts <- table(gt_nt[!is.na(gt_nt)])
nt_keep   <- names(nt_counts)[nt_counts >= 3]
sel       <- !is.na(gt_nt) & gt_nt %in% nt_keep
g_nt      <- factor(gt_nt[sel])
# same NA-pooling choice as the family test above: un-annotated types form one
# shared stratum so they stay movable under the stratified null
g_strat   <- ifelse(is.na(gt_hemi[sel]), "NA_stratum", gt_hemi[sel])
strat4_sizes <- table(g_strat)
n_movable4   <- sum(strat4_sizes[strat4_sizes > 1])
message(sprintf("class x NT (GT store): %d/%d types with an NT call in groups of >=3 (%s); %d/%d types in movable hemilineage strata. CONDITIONED on literature-annotated peptidergic types.",
                sum(sel), length(gt_types), paste(nt_keep, collapse = ", "),
                n_movable4, sum(sel)))

contam <- read_csv(CONTAM, show_col_types = FALSE)
kw_class <- bind_rows(lapply(seq_len(ncol(profiles_type)), function(k) {
  x   <- profiles_type[sel, k]
  obs <- kw_stat(x, g_nt)
  pr  <- replicate(B_KW, kw_stat(x, sample(g_nt)))
  ps  <- replicate(B_KW, kw_stat(x, factor(perm_within(as.character(g_nt), g_strat))))
  med <- tapply(x, g_nt, median)
  data.frame(class = k - 1L, kw = as.numeric(obs),
             p_perm = (sum(pr >= obs) + 1) / (B_KW + 1),
             p_perm_strat = (sum(ps >= obs) + 1) / (B_KW + 1),
             top_nt = names(med)[which.max(med)],
             n_types = sum(sel))
})) %>%
  left_join(contam %>% dplyr::select(class, non_np_candidate, contam_enrichment = enrichment),
            by = "class") %>%
  mutate(q_perm = p.adjust(p_perm, "BH"), q_perm_strat = p.adjust(p_perm_strat, "BH")) %>%
  arrange(p_perm)
print(kw_class, digits = 3)
write_csv(kw_class, "data/derived/dcv_appearance/nt_x_dcv_class_banc.csv")
message("wrote data/derived/dcv_appearance/nt_x_dcv_class_banc.csv")

# ---------------------------------------------------------------------------
# 5. Panel: NT x family heatmap (Pearson residuals + counts)
# ---------------------------------------------------------------------------
tab <- table(tt$dominant_nt, tt$profile_group)
exp_tab <- outer(rowSums(tab), colSums(tab)) / sum(tab)
resid <- (tab - exp_tab) / sqrt(exp_tab)

fam_sizes <- fam %>% dplyr::count(profile_group)
fam_lab <- setNames(
  sprintf("family %d\n(%d types)%s", fam_sizes$profile_group, fam_sizes$n,
          ifelse(fam_sizes$profile_group %in% pocket_groups, "\nmerge-artefact\npocket", "")),
  as.character(fam_sizes$profile_group))

hm <- as.data.frame(as.table(resid)) %>%
  rename(nt = Var1, family = Var2, pearson_resid = Freq) %>%
  left_join(as.data.frame(as.table(tab)) %>% rename(nt = Var1, family = Var2, n = Freq),
            by = c("nt", "family")) %>%
  mutate(family_lab = fam_lab[as.character(family)],
         nt = factor(nt, levels = rev(sort(unique(as.character(nt))))),
         # n = 0 cells get NO fill: a rare NT (n = 1 across all families) has a small
         # but non-zero expected count everywhere, so its empty cells would otherwise
         # colour on tiny residuals and read as signal. Grey = no types observed.
         fill_resid = ifelse(n == 0, NA_real_, pearson_resid))

# The title reports the verdict of both tests; the stratified (hemilineage) test is the guard.
panel_title <- if (p_raw <= 0.05 && p_str <= 0.05) {
  "A cell type's fast transmitter is coupled to its dense-core-vesicle profile"
} else if (p_raw <= 0.05) {
  "Transmitter and vesicle profile co-vary, but not detectably beyond shared lineage"
} else {
  "A cell type's fast transmitter does not predict its dense-core-vesicle profile"
}
# Non-significance under stratification means the coupling cannot be separated from lineage,
# not that lineage produced it.
verdict_str <- if (p_str <= 0.05) {
  "and the coupling survives holding hemilineage fixed"
} else {
  "but the coupling is NOT separable from shared lineage"
}

p_panel <- ggplot(hm, aes(family_lab, nt, fill = fill_resid)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = n), size = pt_size(7), colour = "grey15") +
  scale_fill_gradient2(low = unname(paper.cols[["gaba"]]), mid = "grey96",
                       high = unname(paper.cols[["highlight"]]), midpoint = 0,
                       na.value = "grey85", name = "Pearson\nresidual") +
  labs(
    title = panel_title,
    subtitle = sprintf(paste(
      "Each of %d bilateral BANC cell types gets a confidence-weighted dominant transmitter",
      "(from per-neuron predictions) and one of %d vesicle-profile families (size, packing,",
      "count). Cells show how many types carry each pairing; colour is the departure from",
      "independence (Pearson residual); grey cells hold no types at all. Chi-square = %.1f,",
      "Cramer's V = %.2f, permutation p %s (B = %s); %s (within-hemilineage permutation",
      "p %s). The three-type family is a flagged merge-artefact pocket, not a biological kind."),
      nrow(tt), dplyr::n_distinct(tt$profile_group), x2_obs, cramers_v, fmt_p_perm(p_raw, B_PERM),
      format(B_PERM, big.mark = ","), verdict_str, fmt_p_perm(p_str, B_PERM)),
    x = NULL, y = NULL) +
  theme_paper() +
  theme(plot.title = element_text(size = rel(0.85)),
        plot.subtitle = element_text(size = rel(0.62)),
        panel.grid.major = element_blank(),
        axis.text.x = element_text(size = rel(0.85)))

save_panel(p_panel, "soma_dcv_nt_x_family_banc", w = 10.96, h = 5.6,
           fig = "figure_2", h_main = 4.0)

write_stat_sidecar(
  "figures/figure_2/links/soma_dcv_nt_x_family_banc",
  "NT predictions x DCV profile families / classes",
  lines = c(
    sprintf("Types with an NT call: n = %d of %d family types (%d absent from banc_888 meta: %s)",
            nrow(tt), nrow(fam), length(missing_meta), paste(missing_meta, collapse = ", ")),
    sprintf("Test 1 (dominant NT x family): chi-square = %.2f, Cramer's V = %.3f, permutation p %s (B = %d)",
            x2_obs, cramers_v, fmt_p_perm(p_raw, B_PERM), B_PERM),
    sprintf("Test 2 (hemilineage-stratified permutation, co-location control): p %s (%d/%d types in movable strata)",
            fmt_p_perm(p_str, B_PERM), n_movable, n_tab),
    "Test 3 (per-NT weighted probability vs family, Kruskal-Wallis, BH across NTs): see table 1",
    sprintf("Test 4 (k=16 class fraction vs dominant NT on %d GT-store types, groups >= 3: %s; %d/%d types in movable hemilineage strata; CONDITIONED on literature-annotated peptidergic types): see table 2. Rows aligned to np.unique order (asserted in-script).",
            sum(sel), paste(nt_keep, collapse = ", "), n_movable4, sum(sel)),
    "Non-NP candidate classes are flagged in table 2: an NT association there reads as classical-transmitter vesicle contamination, not peptide biology.",
    "Seed 42. All p-values are label-permutation p-values; stratified = permuted within hemilineage (NA = own stratum)."),
  table = bind_rows(
    kw_nt %>% mutate(what = "NT weight vs family") %>%
      rename(unit = nt, top_group = top_family),
    kw_class %>% mutate(what = "class fraction vs NT", unit = as.character(class)) %>%
      dplyr::select(what, unit, kw, p_perm, p_perm_strat, q_perm, q_perm_strat, top_group = top_nt,
             non_np_candidate)))

message("nt_x_dcv_family.R complete.")
