# The NP-rich fraction across development: embryo / pupa / adult
#
# Two things, kept apart:
#  1. data/derived/single_cell/np_rich_trajectory.csv, figure S5h: the S5d / S5i rule (>= 1 Nplp1 read after thinning
#     to 2,817 UMI) per stage, embryo (Seroka et al. 2022) -> pupal nerve cord (Cachero et al. 2026)
#     and optic lobe (Kurmangaliyev et al. 2020) -> adult brain (Allen et al. 2026). The values are
#     computed by python/single_cell/np_rich_nplp1_trajectory.py; this script only assembles them.
#  2. The cachero_* tables: the seven-gene neuroendocrine ladder (>= 1 processing gene AND Cadps AND
#     (dimm OR CrebA)) per pupal stage, read by numbers.R and the S5h stats sidecar. Not drawn.
#
# Confound, reported not hidden: region changes with stage across datasets; only the
# within-region pupal series isolate stage. Every row carries `region`.
#
#   Rscript R/analysis/np_rich_developmental_trajectory.R
# Writes: dcv_ext("cachero_et_al_2026")/cachero_np_rich_by_stage.csv   (seven-gene rule x stage, VNC)
#         dcv_ext("cachero_et_al_2026")/cachero_fate_genes_by_stage.csv (dimm/CrebA x stage)
#         dcv_ext("cachero_et_al_2026")/cachero_np_rich_coverage.csv    (when computed)
#         dcv_ext("cachero_et_al_2026")/cachero_motor_np_rule.csv       (when computed)
#         data/derived/single_cell/np_rich_trajectory.csv                                   (S5h, Nplp1 rule)
# Needs:  data/derived/single_cell/nplp1_trajectory_arms.csv (python3 python/single_cell/np_rich_nplp1_trajectory.py)
# The four cachero files go to the EXTERNAL atlas root (`cach_dir`); only
# data/derived/single_cell/np_rich_trajectory.csv is written inside the repo.

suppressMessages({ library(dplyr); library(readr) })

# dcv_ext() lives in gcs_functions.R; source it only if not already loaded.
if (!exists("dcv_ext")) source("R/startup/gcs_functions.R")

cach_dir <- dcv_ext("cachero_et_al_2026")
percell_path <- file.path(cach_dir, "cachero_percell_scores.csv.gz")
stopifnot(file.exists(percell_path))

# The manuscript's rule, in three clauses, read from data/reference/peptide_gene_panels.csv (not
# retyped). "manuscript_rule", not "processing": this must reproduce the set the Doc names.
# Symbols as the atlas spells them (`Phm` is real; `phm` is an all-zero row).
source("R/startup/get_gene_panels.R")
processing_genes <- gene_panel("manuscript_rule")
release_gene <- "Cadps"
identity_genes <- gene_panel("fate")

percell <- read_csv(percell_path, show_col_types = FALSE)
needed <- c(processing_genes, release_gene, identity_genes)
missing <- setdiff(needed, names(percell))
if (length(missing))
  stop("rule genes absent from the per-cell panel: ", paste(missing, collapse = ", "),
       " -- add them to MACHINERY in python/single_cell/cachero_percell_scores.py and re-run it")
message(sprintf("Cachero per-cell panel: %d mature, hemilineage-annotated cells; all %d rule genes present",
                nrow(percell), length(needed)))

# Values are log1p(CP10K) (and log1p of downsampled counts), so "> 0" means >= 1 read. Cells too
# shallow to thin (depth_ok == 0) are EXCLUDED from the matched set, never counted as negatives.
det <- function(g) percell[[g]] > 0
det_ds <- function(g) percell[[paste0(g, "_ds")]] > 0
deep <- percell$depth_ok == 1

n_processing <- Reduce(`+`, lapply(processing_genes, function(g) as.integer(det(g))))
n_processing_ds <- Reduce(`+`, lapply(processing_genes, function(g) as.integer(det_ds(g))))
has_identity <- Reduce(`|`, lapply(identity_genes, det))
has_identity_ds <- Reduce(`|`, lapply(identity_genes, det_ds))

# Same ladder as the Allen script, so the two datasets are read off the same rules, plus
# the manuscript's own rule as a separate named row.
rules <- c(
  lapply(seq_along(processing_genes), function(k) list(
    name = sprintf(">=%d of %d processing genes + Cadps", k, length(processing_genes)),
    keep = (n_processing >= k) & det(release_gene),
    keep_ds = (n_processing_ds >= k) & det_ds(release_gene))),
  list(list(
    name = "manuscript rule: >=1 processing gene + Cadps + (dimm or CrebA)",
    keep = (n_processing >= 1) & det(release_gene) & has_identity,
    keep_ds = (n_processing_ds >= 1) & det_ds(release_gene) & has_identity_ds)),
  # Split the identity OR: if CrebA rather than dimm carries the rule, dimm's decline cannot explain it.
  list(list(
    name = "manuscript rule variant: identity = dimm only",
    keep = (n_processing >= 1) & det(release_gene) & det("dimm"),
    keep_ds = (n_processing_ds >= 1) & det_ds(release_gene) & det_ds("dimm"))),
  list(list(
    name = "manuscript rule variant: identity = CrebA only",
    keep = (n_processing >= 1) & det(release_gene) & det("CrebA"),
    keep_ds = (n_processing_ds >= 1) & det_ds(release_gene) & det_ds("CrebA"))),
  # The BROAD peptidergic panel (manuscript/peptidergic_gene_panel_review.md): amon (PC2) and
  # svr (CPD) process every prohormone, Cadps supports DCV release. No amidation or fate genes,
  # which are DIMM targets and select the neuroendocrine subset (Hadzic 2015; Park 2008).
  list(list(
    name = "broad peptidergic panel: amon & svr & Cadps",
    keep = det("amon") & det("svr") & det("Cadps"),
    keep_ds = det_ds("amon") & det_ds("svr") & det_ds("Cadps"))),
  # Pal1: the broadly expressed amidation paralogue (Han et al. 2004).
  if ("Pal1" %in% names(percell)) list(list(
    name = "broad peptidergic panel + Pal1: amon & svr & Cadps & Pal1",
    keep = det("amon") & det("svr") & det("Cadps") & det("Pal1"),
    keep_ds = det_ds("amon") & det_ds("svr") & det_ds("Cadps") & det_ds("Pal1"))))

# ---- per stage, and pooled ---------------------------------------------------
# `Stage` is hours APF: order numerically, not alphabetically (else 36 sorts before 6).
stage_levels <- as.character(sort(unique(as.numeric(percell$Stage))))
percell$Stage <- factor(as.character(percell$Stage), levels = stage_levels)

# Fraction of cells passing rule r, raw and depth-matched, per stage and pooled ("all").
summarise_rule <- function(r) {
  rows <- lapply(c(list(NULL), as.list(stage_levels)), function(st) {
    sel <- if (is.null(st)) rep(TRUE, nrow(percell)) else percell$Stage == st
    sel_ds <- sel & deep
    data.frame(
      stage = if (is.null(st)) "all" else st,
      rule = r$name,
      n_cells = sum(sel),
      n_cells_ds = sum(sel_ds),
      med_nUMI = median(percell$nUMI[sel]),
      frac_np_rich = mean(r$keep[sel]),
      frac_np_rich_ds = if (sum(sel_ds)) mean(r$keep_ds[sel_ds]) else NA_real_,
      frac_also_any_peptide = if (sum(r$keep[sel])) mean(percell$any_pep[sel & r$keep] > 0) else NA_real_)
  })
  bind_rows(rows)
}
np_rich <- bind_rows(lapply(rules, summarise_rule)) %>% mutate(region = "ventral nerve cord")

# ---- the fate genes, per stage ----------------------------------------------
# dimm and CrebA detection per stage, and each one's share of the rule's NP-rich cells.
doc_rule_keep <- (n_processing >= 1) & det(release_gene) & has_identity
fate <- bind_rows(lapply(identity_genes, function(g) {
  bind_rows(lapply(c(list(NULL), as.list(stage_levels)), function(st) {
    sel <- if (is.null(st)) rep(TRUE, nrow(percell)) else percell$Stage == st
    sel_ds <- sel & deep
    data.frame(gene = g,
               stage = if (is.null(st)) "all" else st,
               n_cells = sum(sel), n_cells_ds = sum(sel_ds),
               frac_detected = mean(det(g)[sel]),
               frac_detected_ds = if (sum(sel_ds)) mean(det_ds(g)[sel_ds]) else NA_real_,
               # of the cells the manuscript rule calls NP-rich, how many owe it to THIS gene
               frac_of_np_rich = mean(det(g)[sel & doc_rule_keep]))
  }))
})) %>% mutate(region = "ventral nerve cord")

# ---- what the hemilineage annotation costs us -------------------------------
# The per-cell panel holds only hemilineage-labelled mature cells; the motor-neuron table (no
# hemilineage filter) shows how many cells that drops and whether they are shallower. Reported only.
coverage <- NULL
mn_path <- file.path(cach_dir, "motor_neuron_percell_cachero.csv.gz")
if (file.exists(mn_path)) {
  mn <- read_csv(mn_path, show_col_types = FALSE,
                 col_select = c("hemilineage", "stage", "mature", "nUMI", "any_peptide"))
  mn <- mn %>% filter(mature %in% c(TRUE, 1, "True"))
  labelled <- !mn$hemilineage %in% c("NA", "nan", "", "Unclassified") & !is.na(mn$hemilineage)
  coverage <- data.frame(
    n_mature = nrow(mn),
    n_hemilineage_labelled = sum(labelled),
    frac_labelled = mean(labelled),
    med_nUMI_labelled = median(mn$nUMI[labelled]),
    med_nUMI_unlabelled = median(mn$nUMI[!labelled]),
    frac_any_peptide_labelled = mean(mn$any_peptide[labelled] > 0),
    frac_any_peptide_unlabelled = mean(mn$any_peptide[!labelled] > 0))
  message(sprintf("hemilineage coverage: %d of %d mature cells labelled (%.1f%%); median nUMI %.0f vs %.0f",
                  coverage$n_hemilineage_labelled, coverage$n_mature, 100 * coverage$frac_labelled,
                  coverage$med_nUMI_labelled, coverage$med_nUMI_unlabelled))
}

# ---- sanity check: does the panel exclude motor neurons? --------------------
# DIMM marks neurosecretory cells, not motor neurons (Park et al. 2008), yet motor neurons carry
# proctolin. If the strict rule rejects most motor neurons and the broad one does not, the strict
# rule measures neurosecretory capacity. The motor table is joined by POSITION (same loom, same
# column order); the join stops unless hemilineage, stage and nUMI agree on every row.
motor_rule <- NULL
if (file.exists(mn_path)) {
  mn_all <- read_csv(mn_path, show_col_types = FALSE,
                     col_select = c("hemilineage", "stage", "mature", "nUMI", "is_motor_neuron"))
  aligned <- mn_all %>%
    filter(mature %in% c(TRUE, 1, "True"),
           !hemilineage %in% c("NA", "nan", "", "Unclassified"), !is.na(hemilineage))
  ok <- nrow(aligned) == nrow(percell) &&
    identical(as.character(aligned$hemilineage), as.character(percell$hemilineage)) &&
    identical(as.character(aligned$stage), as.character(percell$Stage)) &&
    isTRUE(all.equal(aligned$nUMI, percell$nUMI))
  if (!ok)
    stop("motor-neuron table no longer aligns row-for-row with the per-cell panel -- ",
         "re-run python/single_cell/motor_neuron_peptides.py and cachero_percell_scores.py together")
  is_motor <- as.logical(aligned$is_motor_neuron)
  motor_rule <- bind_rows(lapply(rules, function(r) {
    data.frame(rule = r$name, region = "ventral nerve cord", dataset = "Cachero et al. 2026",
               n_motor = sum(is_motor), n_other = sum(!is_motor),
               n_motor_ds = sum(is_motor & deep),
               frac_motor = mean(r$keep[is_motor]),
               frac_other = mean(r$keep[!is_motor]),
               frac_motor_ds = mean(r$keep_ds[is_motor & deep]),
               frac_other_ds = mean(r$keep_ds[!is_motor & deep]))
  }))
  message(sprintf("motor neurons in the per-cell panel: %d of %d (%.1f%%)",
                  sum(is_motor), length(is_motor), 100 * mean(is_motor)))
}

# ---- assemble the trajectory (figure S5h) -----------------------------------
# NOT the seven-gene rule above. S5h uses the S5d / S5i rule (ASB): a cell is
# NP-rich when it has >= 1 Nplp1 read after binomial thinning to the common depth (2,817 UMI, read
# from cord_rule_transfer.csv); cells below that depth are excluded. One value per stage.
# Cell sets: embryo = elav+ cells of whole stage-12/14/16 embryos (Seroka et al. 2022, the S5d
# embryo rows); nerve cord = mature hemilineage-annotated cells (Cachero et al. 2026, the S5i calls);
# optic lobe = W1118 and DGRP cells pooled per stage, 24-96 h APF (Kurmangaliyev et al. 2020, stage
# from the authors' GSE156455 metadata); adult = central-brain cells
# (Allen et al. 2026). Computed by python/single_cell/np_rich_nplp1_trajectory.py; copied here unchanged.
arms_path <- file.path("data", "derived", "single_cell", "nplp1_trajectory_arms.csv")
if (!file.exists(arms_path))
  stop(arms_path, " not found -- run python3 python/single_cell/np_rich_nplp1_trajectory.py first")
arms <- read_csv(arms_path, show_col_types = FALSE)
stopifnot(length(unique(arms$depth_umi)) == 1)
trajectory <- arms %>%
  transmute(point = ifelse(grepl("^whole embryo", region), paste("embryo", stage), stage),
            order,
            stage_class = case_when(grepl("^whole embryo", region) ~ "embryonic",
                                    stage == "adult" ~ "adult", TRUE ~ "pupal"),
            region, dataset, cell_set, rule = sprintf("Nplp1 >= 1 read at %d UMI", depth_umi),
            n_cells_total, n_cells_kept, n_cells, frac_np_rich) %>%
  # points shared by two regions share an `order` (one x position); `region` separates them
  arrange(order, region)

write_csv(np_rich, file.path(cach_dir, "cachero_np_rich_by_stage.csv"))
write_csv(fate, file.path(cach_dir, "cachero_fate_genes_by_stage.csv"))
if (!is.null(coverage)) write_csv(coverage, file.path(cach_dir, "cachero_np_rich_coverage.csv"))
if (!is.null(motor_rule)) write_csv(motor_rule, file.path(cach_dir, "cachero_motor_np_rule.csv"))
write_csv(trajectory, "data/derived/single_cell/np_rich_trajectory.csv")

cat("\n=== NP-rich fraction in the pupal nerve cord, by stage (Cachero et al. 2026) ===\n")
print(as.data.frame(np_rich %>% dplyr::select(rule, stage, n_cells, n_cells_ds, med_nUMI,
                                       frac_np_rich, frac_np_rich_ds)), row.names = FALSE, digits = 3)
cat("\n=== Peptidergic / secretory identity genes, by stage ===\n")
print(as.data.frame(fate), row.names = FALSE, digits = 3)
if (!is.null(motor_rule)) {
  cat("\n=== Sanity check: are motor neurons excluded by the panel? (pupal nerve cord) ===\n")
  cat("Park et al. 2008: DIMM marks 'neurosecretory cells and NOT interneurons or motorneurons'.\n")
  print(as.data.frame(motor_rule), row.names = FALSE, digits = 3)
}
cat("\n=== Developmental trajectory (figure S5h), Nplp1 at the common depth ===\n")
cat("NB region is confounded with stage across datasets: embryo = whole animal (elav+), nerve cord, optic lobe, brain.\n")
print(as.data.frame(trajectory), row.names = FALSE, digits = 3)
