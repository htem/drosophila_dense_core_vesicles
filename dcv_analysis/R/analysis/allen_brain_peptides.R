# Allen et al. 2026 adult central brain (GSE296540) -> peptide / motor-neuron / NP-rich metrics
#
# The brain half of the single-cell claims (the nerve-cord half is motor_neuron_peptides.py).
#   1. fraction of neurons expressing >= 1 neuropeptide, by fast-transmitter class
#   2. fraction "NP-rich" under the manuscript's machinery rule (processing gene + Cadps +
#      dimm/CrebA), a strictness ladder, and the broad panel (amon & svr & Cadps)
#   3. peptide and monoamine genes in motor neurons (rhea & futsch & twit) vs other neurons
#
# The 11 GB object is read ONCE and a compact per-cell cache written; later runs read the cache.
# Do not add a second readRDS. Groups differ in sequencing depth, so quote the depth-matched
# (`ds_`) columns.
#
#   Rscript R/analysis/allen_brain_peptides.R
# Writes, all under dcv_ext("allen_et_al_2026"):
#         allen_percell_brain.csv.gz        (per cell: det_/ds_ detection)
#         allen_percell_expr_brain.csv.gz   (per cell: log1p CP10K levels)
#         allen_transmitter_peptide_brain.csv, allen_np_rich_brain.csv, allen_fate_genes_brain.csv,
#         allen_gene_summary_brain.csv, allen_motor_np_rule_brain.csv

suppressMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(readr)
})
# Gene sets come from data/reference/peptide_gene_panels.csv, never retyped here.
source("R/startup/get_gene_panels.R")
source("R/startup/gcs_functions.R")   # dcv_ext()

allen_rds <- dcv_ext("allen_et_al_2026", "GSE296540_central_brain_neuron__noKCs.rds")
out_dir <- dcv_ext("allen_et_al_2026")
percell_path <- file.path(out_dir, "allen_percell_brain.csv.gz")
# Companion cache of continuous expression (log1p CP10K, as Cachero), so cells can be ranked by
# level, not only detection. Regenerate by deleting it and rerunning.
expr_path <- file.path(out_dir, "allen_percell_expr_brain.csv.gz")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Neuropeptide panel: data/reference/np_gene_panel.csv (ASB, 2026-08-31), same as the Cachero script.
# Request the panel `gene` names only; `alt` spellings are aliases (ALIASES below), not extra
# genes, or one gene gets two columns. (Arc1, a capsid protein, is not in the panel.)
.np_panel52 <- utils::read.csv("data/reference/np_gene_panel.csv", stringsAsFactors = FALSE)
peptide_genes <- unique(.np_panel52$gene)

# Peptide processing, DCV release, and the two fate regulators the manuscript names.
machinery_genes <- c("amon", "svr", "Pal1", "Pal2", "Phm", "7B2", "Cadps", "dimm", "CrebA", "IA-2")

# Monoamine biosynthesis as listed in the manuscript (which writes `TrH`; the symbol is `Trh`).
# Lookup below is exact-symbol only: case-insensitive matching can hit all-zero duplicate rows.
monoamine_genes <- c("Trh", "Hn", "Ddc", "ple", "Tbh", "Tdc1", "Tdc2", "Vmat")

# Fast-transmitter identity, used to split cells the way manuscript panel 4I does.
transmitter_genes <- c(acetylcholine = "VAChT", gaba = "Gad1", glutamate = "VGlut",
                       dopamine = "ple", serotonin = "Trh", octopamine = "Tdc2")

# Larval motor-neuron markers (Nguyen et al. 2024), same rule as the VNC script.
motor_neuron_markers <- c("rhea", "futsch", "twit")

depth_match_quantile <- 0.10   # target depth = this quantile of nUMI
set.seed(1)

# ---------------------------------------------------------------------------
# One expensive pass: load, extract, cache. Skipped entirely if the cache exists.
# ---------------------------------------------------------------------------
if (!file.exists(percell_path) || !file.exists(expr_path)) {
  message("Loading the 11 GB Seurat object -- this is the slow step and happens once ...")
  allen <- readRDS(dcv_single_cell_file("allen_et_al_2026", basename(allen_rds)))  # absent: stops with whom to ask
  message(sprintf("  loaded: %d genes x %d cells", nrow(allen), ncol(allen)))
  message("  metadata columns: ", paste(colnames(allen@meta.data), collapse = ", "))

  counts <- SeuratObject::LayerData(allen, assay = "RNA", layer = "counts")
  gene_symbols <- rownames(counts)

  # Symbols go through resolve_gene_symbols() (exact incl. aliases, then a unique
  # case-insensitive match); missing and ambiguous genes are reported, not silently dropped.
  # Receptors (for the autoreceptor question), read from data/reference/peptide_receptor_pairs.csv.
  receptor_genes <- unique(stats::na.omit(peptide_receptor_pairs()$receptor))
  receptor_genes <- receptor_genes[nzchar(receptor_genes) & receptor_genes != "NA"]

  # Other genes that may co-vary with peptidergic identity (ASB): gap junctions, fast-transmitter
  # genes and voltage-gated channels, kept as separate groups. Innexins are `Inx2` etc. (capital
  # I); `ogre` = Inx1, `shakB` = Inx8, `zpg` = Inx4.
  gap_junction_genes <- c("Inx2", "Inx3", "Inx5", "Inx6", "Inx7", "ogre", "shakB", "zpg")
  fast_nt_genes      <- c("ChAT", "VAChT", "VGlut", "Gad1", "Gad2", "VGAT", "Vmat")
  channel_genes      <- c("para", "Sh", "Shab", "Shaw", "Shal", "slo", "SK", "eag", "elk",
                          "Hk", "sei", "cac", "Ca-alpha1D", "Ca-alpha1T", "Ih", "Irk1",  # elk dropped: absent
                          "Irk2", "Irk3", "NaCP60E", "Nach", "ppk")
  signalling_genes <- c(gap_junction_genes, fast_nt_genes, channel_genes)
  message("  137(a) panels requested: ", length(gap_junction_genes), " gap junction, ",
          length(fast_nt_genes), " fast-NT, ", length(channel_genes), " channel")
  message("  receptors requested from data/reference/peptide_receptor_pairs.csv: ",
          length(receptor_genes))
  wanted <- unique(c(peptide_genes, machinery_genes, monoamine_genes, receptor_genes,
                     signalling_genes, unname(transmitter_genes), motor_neuron_markers))
  # Explicit alias table, tried exactly before resolve_gene_symbols()' unique case-insensitive
  # fallback (as python/single_cell/np_rich_rule_prevalence.py does). Keyed on the PANEL spelling, else an
  # entry is unreachable.
  .alt_of <- .np_panel52[nzchar(.np_panel52$alt), ]
  ALIASES <- stats::setNames(Map(c, .alt_of$gene, .alt_of$alt), .alt_of$gene)
  ALIASES <- c(ALIASES, list(
                  FMRFa = c("FMRFa", "Fmrf", "FMRFamide"),
                  natalisin = c("natalisin", "Nat", "Natalisin"),
                  AstC = c("AstC", "AstC-ORF")))
  stopifnot(length(peptide_genes) == nrow(.np_panel52))
  resolved <- resolve_gene_symbols(wanted, gene_symbols, aliases = ALIASES,
                                   context = "Allen central brain")
  # Two vectors: `found_symbol` (atlas name) subsets the matrix; `found` (panel name) names every
  # output column, so an alias never changes the schema downstream consumers join on.
  found_symbol <- unname(resolved[!is.na(resolved)])
  found <- names(resolved)[!is.na(resolved)]
  via_alias <- resolved[!is.na(resolved) & resolved != names(resolved)]
  if (length(via_alias))
    message("  resolved via alias: ",
            paste(sprintf("%s->%s", names(via_alias), via_alias), collapse = ", "))
  missing <- names(resolved)[is.na(resolved)]
  if (length(missing)) message("  NOT in this atlas (dropped): ", paste(missing, collapse = ", "))

  # Pull only the rows we need (by atlas symbol, renamed to panel names), then free the object.
  panel_counts <- as.matrix(counts[found_symbol, , drop = FALSE])
  rownames(panel_counts) <- found
  cell_meta <- allen@meta.data
  n_umi <- if ("nCount_RNA" %in% colnames(cell_meta)) cell_meta$nCount_RNA else Matrix::colSums(counts)
  n_gene <- if ("nFeature_RNA" %in% colnames(cell_meta)) cell_meta$nFeature_RNA else Matrix::colSums(counts > 0)
  rm(counts, allen); invisible(gc())

  # Carry whatever cell annotation is present, including cluster labels: per-cell gene-gene
  # correlations are dropout-dominated, so machinery covariation shows only at an aggregate
  # level, and Allen's clusters are the available unit (it has no hemilineage).
  keep_meta <- intersect(c("cell_type", "cell_type_mask", "seurat_clusters", "tissue",
                           "sex", "experiment", "availability", "subcluster_clusters",
                           "RNA_snn_res.1", "RNA_snn_res.2", "RNA_snn_res.5",
                           "RNA_snn_res.10", "RNA_snn_res.20", "RNA_snn_res.50"),
                         colnames(cell_meta))
  percell <- data.frame(cell_id = colnames(panel_counts),
                        nUMI = as.numeric(n_umi), nGene = as.numeric(n_gene),
                        cell_meta[, keep_meta, drop = FALSE],
                        check.names = FALSE)

  # Detection: at least one read. This is what every "% of cells expressing" number means.
  detected <- t(panel_counts > 0)
  colnames(detected) <- paste0("det_", found)

  # Depth-matched detection: thin every cell's panel counts to a common library size so two
  # groups are read at the same sequencing effort. Cells shallower than the target cannot be
  # thinned up and are excluded from the matched comparison (never counted as negatives).
  target_depth <- as.numeric(quantile(percell$nUMI[percell$nUMI > 0], depth_match_quantile))
  deep_enough <- percell$nUMI >= target_depth
  keep_prob <- ifelse(deep_enough, target_depth / pmax(percell$nUMI, 1), 0)
  thinned <- matrix(rbinom(length(panel_counts), size = as.vector(t(panel_counts)),
                           prob = rep(keep_prob, times = length(found))),
                    nrow = ncol(panel_counts), ncol = length(found))
  detected_ds <- thinned > 0
  detected_ds[!deep_enough, ] <- FALSE
  colnames(detected_ds) <- paste0("ds_", found)

  percell$depth_matched <- deep_enough
  percell <- cbind(percell, as.data.frame(detected), as.data.frame(detected_ds))
  readr::write_csv(percell, percell_path)
  message("  wrote ", percell_path, sprintf(" (%d cells, target depth %.0f UMI)",
                                            nrow(percell), target_depth))

  # --- continuous expression, the companion cache -----------------------------------
  # log1p CP10K (as Cachero), using each cell's TOTAL library size, not the panel sum.
  raw_cells_by_gene <- t(panel_counts)                       # cells x genes, same layout as `thinned`
  expr <- log1p(raw_cells_by_gene / pmax(percell$nUMI, 1) * 1e4)
  colnames(expr) <- paste0("expr_", found)

  # Depth-matched expression: denominator is target_depth. Cells too shallow to thin get NA,
  # not 0 (0 would read as "measured, not expressed").
  ds_expr <- log1p(thinned / target_depth * 1e4)
  ds_expr[!deep_enough, ] <- NA_real_
  colnames(ds_expr) <- paste0("dsexpr_", found)

  # cluster labels travel with the expression cache (the signal is aggregate-level)
  expr_meta <- intersect(c("cell_id", "nUMI", "nGene", "depth_matched", "subcluster_clusters",
                           "RNA_snn_res.1", "RNA_snn_res.2", "RNA_snn_res.5",
                           "RNA_snn_res.10", "RNA_snn_res.20", "RNA_snn_res.50"),
                         colnames(percell))
  expr_df <- cbind(
    percell[, expr_meta, drop = FALSE],
    round(as.data.frame(expr), 4),      # 4 dp: keeps the file ~1/3 the size, far below
    round(as.data.frame(ds_expr), 4))   # any precision that matters for a rank ordering
  readr::write_csv(expr_df, expr_path)
  message("  wrote ", expr_path,
          sprintf(" (%d cells x %d genes, log1p CP10K; %d cells too shallow to depth-match -> NA)",
                  nrow(expr_df), length(found), sum(!deep_enough)))

  rm(panel_counts, detected, detected_ds, thinned, raw_cells_by_gene, expr, ds_expr, expr_df)
  invisible(gc())
}

percell <- readr::read_csv(percell_path, show_col_types = FALSE)
message(sprintf("per-cell table: %d cells", nrow(percell)))

have <- function(g) paste0("det_", g) %in% names(percell)
det <- function(g) percell[[paste0("det_", g)]]
det_ds <- function(g) percell[[paste0("ds_", g)]]

# ---------------------------------------------------------------------------
# Question 1: peptide expression by fast-transmitter class (manuscript panel 4I)
# ---------------------------------------------------------------------------
# A cell is assigned to a transmitter class if that class's marker is detected. Cells can
# satisfy more than one; the manuscript's phrasing ("% of cholinergic neurons") is a
# per-class rate, not a partition, so overlapping membership is correct here.
peps_present <- peptide_genes[vapply(peptide_genes, have, logical(1))]
any_peptide <- Reduce(`|`, lapply(peps_present, det))
any_peptide_ds <- Reduce(`|`, lapply(peps_present, det_ds))

transmitter_rows <- lapply(names(transmitter_genes), function(class_name) {
  marker <- transmitter_genes[[class_name]]
  if (!have(marker)) return(NULL)
  in_class <- det(marker)
  in_class_ds <- det_ds(marker) & percell$depth_matched
  data.frame(
    transmitter = class_name, marker = marker,
    n_cells = sum(in_class),
    frac_any_peptide = mean(any_peptide[in_class]),
    n_cells_ds = sum(in_class_ds),
    frac_any_peptide_ds = if (sum(in_class_ds)) mean(any_peptide_ds[in_class_ds]) else NA_real_)
})
transmitter_summary <- bind_rows(transmitter_rows)

# ---------------------------------------------------------------------------
# Question 2: what fraction of neurons are NP-rich by the machinery definition
# ---------------------------------------------------------------------------
# A strictness ladder (>= k processing genes + Cadps), since the answer depends on how many are
# demanded. "manuscript_rule", not "processing": reproduces the set the Doc itself names.
processing <- gene_panel("manuscript_rule")
processing <- processing[vapply(processing, have, logical(1))]
n_processing <- Reduce(`+`, lapply(processing, function(g) as.integer(det(g))))
n_processing_ds <- Reduce(`+`, lapply(processing, function(g) as.integer(det_ds(g))))

np_rich_rows <- lapply(seq_along(processing), function(k) {
  rule <- n_processing >= k
  rule_ds <- n_processing_ds >= k
  if (have("Cadps")) { rule <- rule & det("Cadps"); rule_ds <- rule_ds & det_ds("Cadps") }
  data.frame(
    rule = sprintf(">=%d of %d processing genes + Cadps", k, length(processing)),
    frac_np_rich = mean(rule),
    frac_np_rich_ds = mean(rule_ds[percell$depth_matched]),
    frac_also_any_peptide = mean(any_peptide[rule]))
})
np_rich_summary <- bind_rows(np_rich_rows)

# The manuscript's own rule, verbatim: >= 1 processing gene AND Cadps AND (dimm OR CrebA).
if (all(vapply(c("Cadps", "dimm", "CrebA"), have, logical(1)))) {
  doc_rule <- (n_processing >= 1) & det("Cadps") & (det("dimm") | det("CrebA"))
  doc_rule_ds <- (n_processing_ds >= 1) & det_ds("Cadps") & (det_ds("dimm") | det_ds("CrebA"))
  # Identity clause also split (dimm only / CrebA only), as in np_rich_developmental_trajectory.R.
  dimm_only <- (n_processing >= 1) & det("Cadps") & det("dimm")
  dimm_only_ds <- (n_processing_ds >= 1) & det_ds("Cadps") & det_ds("dimm")
  creba_only <- (n_processing >= 1) & det("Cadps") & det("CrebA")
  creba_only_ds <- (n_processing_ds >= 1) & det_ds("Cadps") & det_ds("CrebA")
  np_rich_summary <- bind_rows(
    np_rich_summary,
    data.frame(rule = "manuscript rule: >=1 processing gene + Cadps + (dimm or CrebA)",
               frac_np_rich = mean(doc_rule),
               frac_np_rich_ds = mean(doc_rule_ds[percell$depth_matched]),
               frac_also_any_peptide = mean(any_peptide[doc_rule])),
    data.frame(rule = "manuscript rule variant: identity = dimm only",
               frac_np_rich = mean(dimm_only),
               frac_np_rich_ds = mean(dimm_only_ds[percell$depth_matched]),
               frac_also_any_peptide = mean(any_peptide[dimm_only])),
    data.frame(rule = "manuscript rule variant: identity = CrebA only",
               frac_np_rich = mean(creba_only),
               frac_np_rich_ds = mean(creba_only_ds[percell$depth_matched]),
               frac_also_any_peptide = mean(any_peptide[creba_only])))
}

# The BROAD peptidergic panel (manuscript/peptidergic_gene_panel_review.md): amon & svr & Cadps.
# The manuscript rule above is the DIMM regulon (Hadzic et al. 2015), which marks the
# NEUROENDOCRINE subset (Park et al. 2008) and so excludes e.g. DIMM-negative motor neurons
# making proctolin. amon (PC2) and svr (CPD) process every prohormone; Cadps supports DCV
# release. No amidation or fate genes.
broad_core <- gene_panel("core")
if (all(vapply(broad_core, have, logical(1)))) {
  broad_rule <- Reduce(`&`, lapply(broad_core, det))
  broad_rule_ds <- Reduce(`&`, lapply(broad_core, det_ds))
  np_rich_summary <- bind_rows(
    np_rich_summary,
    data.frame(rule = "broad peptidergic panel: amon & svr & Cadps",
               frac_np_rich = mean(broad_rule),
               frac_np_rich_ds = mean(broad_rule_ds[percell$depth_matched]),
               frac_also_any_peptide = mean(any_peptide[broad_rule])))
  # Variant with Pal1, the broadly expressed amidation paralogue (Han et al. 2004); never the headline.
  if (have("Pal1")) {
    broad_pal1 <- broad_rule & det("Pal1")
    broad_pal1_ds <- broad_rule_ds & det_ds("Pal1")
    np_rich_summary <- bind_rows(
      np_rich_summary,
      data.frame(rule = "broad peptidergic panel + Pal1: amon & svr & Cadps & Pal1",
                 frac_np_rich = mean(broad_pal1),
                 frac_np_rich_ds = mean(broad_pal1_ds[percell$depth_matched]),
                 frac_also_any_peptide = mean(any_peptide[broad_pal1])))
  }
}

# dimm and CrebA detection: the data behind the Doc's "dimm is downregulated in the adult".
fate_summary <- bind_rows(lapply(c("dimm", "CrebA"), function(g) {
  if (!have(g)) return(NULL)
  data.frame(gene = g, frac_detected = mean(det(g)),
             frac_detected_ds = mean(det_ds(g)[percell$depth_matched]),
             frac_of_peptide_cells = mean(det(g)[any_peptide]),
             # of the cells the manuscript rule calls NP-rich, how many owe it to THIS gene
             frac_of_np_rich = if (exists("doc_rule")) mean(det(g)[doc_rule]) else NA_real_)
}))

# ---------------------------------------------------------------------------
# Question 3: motor neurons in the brain
# ---------------------------------------------------------------------------
motor_summary <- NULL
if (all(vapply(motor_neuron_markers, have, logical(1)))) {
  is_motor <- Reduce(`&`, lapply(motor_neuron_markers, det))
  gene_rows <- lapply(c(peps_present, monoamine_genes[vapply(monoamine_genes, have, logical(1))]),
                      function(g) {
    data.frame(gene = g,
               kind = if (g %in% peps_present) "peptide" else "monoamine",
               frac_motor = mean(det(g)[is_motor]),
               frac_other = mean(det(g)[!is_motor]),
               frac_motor_ds = mean(det_ds(g)[is_motor & percell$depth_matched]),
               frac_other_ds = mean(det_ds(g)[!is_motor & percell$depth_matched]))
  })
  motor_summary <- bind_rows(gene_rows) %>%
    mutate(enrichment = frac_motor / frac_other,
           enrichment_ds = frac_motor_ds / frac_other_ds) %>%
    arrange(desc(enrichment_ds))
  message(sprintf("\nmotor neurons (rhea+futsch+twit): %d of %d cells (%.1f%%)",
                  sum(is_motor), nrow(percell), 100 * mean(is_motor)))
}

# ---------------------------------------------------------------------------
# Sanity check: does the panel exclude motor neurons?
# ---------------------------------------------------------------------------
# If the strict (DIMM) rule excludes most motor neurons and the broad rule does not, the strict
# rule measures neurosecretory capacity rather than peptidergic identity (Park et al. 2008).
motor_rule_summary <- NULL
if (exists("is_motor")) {
  # Rule names must match the ladder's and the nerve-cord script's exactly: numbers.R selects by name.
  rule_vecs <- list()
  if (exists("doc_rule"))
    rule_vecs[["manuscript rule: >=1 processing gene + Cadps + (dimm or CrebA)"]] <-
      list(doc_rule, doc_rule_ds)
  if (exists("dimm_only"))
    rule_vecs[["manuscript rule variant: identity = dimm only"]] <- list(dimm_only, dimm_only_ds)
  if (exists("broad_rule"))
    rule_vecs[["broad peptidergic panel: amon & svr & Cadps"]] <- list(broad_rule, broad_rule_ds)
  if (exists("broad_pal1"))
    rule_vecs[["broad peptidergic panel + Pal1: amon & svr & Cadps & Pal1"]] <-
      list(broad_pal1, broad_pal1_ds)
  motor_rule_summary <- bind_rows(lapply(names(rule_vecs), function(nm) {
    v <- rule_vecs[[nm]]
    data.frame(rule = nm, region = "central brain", dataset = "Allen et al. 2026",
               n_motor = sum(is_motor), n_other = sum(!is_motor),
               n_motor_ds = sum(is_motor & percell$depth_matched),
               frac_motor = mean(v[[1]][is_motor]),
               frac_other = mean(v[[1]][!is_motor]),
               frac_motor_ds = mean(v[[2]][is_motor & percell$depth_matched]),
               frac_other_ds = mean(v[[2]][!is_motor & percell$depth_matched]))
  }))
}

# ---------------------------------------------------------------------------
readr::write_csv(transmitter_summary, file.path(out_dir, "allen_transmitter_peptide_brain.csv"))
readr::write_csv(np_rich_summary, file.path(out_dir, "allen_np_rich_brain.csv"))
readr::write_csv(fate_summary, file.path(out_dir, "allen_fate_genes_brain.csv"))
if (!is.null(motor_summary))
  readr::write_csv(motor_summary, file.path(out_dir, "allen_gene_summary_brain.csv"))
if (!is.null(motor_rule_summary))
  readr::write_csv(motor_rule_summary, file.path(out_dir, "allen_motor_np_rule_brain.csv"))

cat("\n=== Peptide expression by fast transmitter (manuscript panel 4I) ===\n")
cat("Doc currently states: ACh 19%, GABA 24%, Glu 19%, DA 17%, 5-HT 34%, OA/TA 38%\n")
print(as.data.frame(transmitter_summary), row.names = FALSE)
cat("\n=== NP-rich by processing-machinery rule (Doc states 19%, from the embryo) ===\n")
print(as.data.frame(np_rich_summary), row.names = FALSE)
cat("\n=== Peptidergic / secretory fate genes ('dimm downregulated in adult, data not shown') ===\n")
print(as.data.frame(fate_summary), row.names = FALSE)
if (!is.null(motor_summary)) {
  cat("\n=== Brain motor neurons: most enriched genes (depth-matched) ===\n")
  print(head(as.data.frame(motor_summary), 12), row.names = FALSE)
}
if (!is.null(motor_rule_summary)) {
  cat("\n=== Sanity check: are motor neurons excluded by the panel? ===\n")
  cat("Park et al. 2008: DIMM marks 'neurosecretory cells and NOT interneurons or motorneurons'.\n")
  print(as.data.frame(motor_rule_summary), row.names = FALSE, digits = 3)
}
