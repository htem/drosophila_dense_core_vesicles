#!/usr/bin/env Rscript
########################################################################
#### Which genes track DCV load -- in the cord, the brain and the OL ####
########################################################################
# Spearman of each gene's expression against DCV load across units, in three datasets, with a
# family-wise permutation bar (95th percentile of the max |rho| under shuffled DCV). One table
# feeds figure 3(c) (machinery genes + one collapsed neuropeptide sum per dataset) and the
# supplement (every gene), so the two cannot drift (ASB, 2026-09-01).
#
# Each atlas is joined on the key it supports:
#   cord   Cachero pupal nerve cord         HEMILINEAGE x BANC cord-hemilineage DCV
#   brain  Allen CX + PN atlases, Aso MB    CELL TYPE   x FAFB cell-type DCV
#   optic  Kurmangaliyev V1.1a optic lobe   CELL TYPE   x FAFB optic cell-type DCV
# Brain uses cell types (as the cell-type supplement does) because a hemilineage join to Clowney
# matched too few units. Brain expression is `log2_fc_pb`, each type's pseudobulk fold change
# over its own atlas, since the atlases differ in depth. ORN is excluded (axonal, not soma, DCV).
#
# DCV measure: env DCV_RHO_MEASURE = "density" (default, the paper-wide rule) or
# "count" (kept as a sensitivity run only).
#
#   Rscript R/analysis/gene_dcv_rho_three_datasets.R          (DCV_RHO_OUT overrides the output)
# Writes: data/derived/single_cell/gene_dcv_rho_by_dataset.csv
suppressMessages({ library(dplyr); library(tidyr); library(readr) })
source("R/startup/load_light.R")

OUT  <- Sys.getenv("DCV_RHO_OUT", "data/derived/single_cell/gene_dcv_rho_by_dataset.csv")
MEASURE <- match.arg(Sys.getenv("DCV_RHO_MEASURE", "density"), c("density", "count"))
message("DCV measure: ", MEASURE)
NPERM <- 2000L
MIN_UNITS <- 8L

# Machinery genes (with spelling variants). Anything else is a neuropeptide precursor, except
# discovery genes, which the cord table labels and which keep their own family.
MACHINERY <- c("amon", "svr", "Cadps", "Phm", "Pal1", "Pal2", "7B2", "IA-2", "IA.2",
               "dimm", "CrebA", "Fur1", "Fur2")

#' Spearman of every column of M against y, plus the family-wise permutation bar.
.rho_block <- function(M, y, label) {
  keep <- apply(M, 2, function(x) sum(is.finite(x)) == length(x) && stats::sd(x) > 0)
  if (any(!keep))
    message("  [", label, "] constant or incomplete, not tested: ",
            paste(colnames(M)[!keep], collapse = ", "))
  M <- M[, keep, drop = FALSE]
  if (!ncol(M)) return(NULL)
  rho <- apply(M, 2, function(x) suppressWarnings(stats::cor(x, y, method = "spearman")))
  set.seed(1)
  nullmax <- vapply(seq_len(NPERM), function(i) {
    ys <- sample(y)
    max(abs(apply(M, 2, function(x) suppressWarnings(stats::cor(x, ys, method = "spearman")))),
        na.rm = TRUE)
  }, numeric(1))
  bar <- stats::quantile(nullmax, 0.95, na.rm = TRUE)
  data.frame(gene = names(rho), rho = as.numeric(rho), fw_bar = as.numeric(bar),
             n_units = length(y), stringsAsFactors = FALSE)
}

#' One dataset: a wide unit x gene matrix and a named DCV vector, already joined.
.one <- function(wd, ycol, dataset, unit_key) {
  y <- wd[[ycol]]
  M <- as.matrix(wd %>% dplyr::select(-dplyr::all_of(c("unit", ycol))))
  if (length(y) < MIN_UNITS) {
    warning(dataset, ": only ", length(y), " units join -- under the ", MIN_UNITS,
            " floor, so NO correlation is reported for it rather than a noisy one.", call. = FALSE)
    return(NULL)
  }
  # the individual genes
  per <- .rho_block(M, y, dataset)
  if (is.null(per)) return(NULL)
  per$family <- ifelse(per$gene %in% MACHINERY, "machinery", "neuropeptide")
  # cord: use the table's own family labels, so discovery genes are not called "neuropeptide"
  if (exists(".cach_fam") && dataset == "nerve cord") {
    fm <- .cach_fam$family[match(per$gene, .cach_fam$gene)]
    per$family <- ifelse(!is.na(fm), fm, per$family)
    # The cord table's `family` labels predate the current panel, so data/reference/np_gene_panel.csv
    # decides neuropeptide membership; the cord table still decides which genes are discovery.
    .panel_np <- utils::read.csv("data/reference/np_gene_panel.csv", stringsAsFactors = FALSE)$gene
    .is_disc <- !is.na(fm) & fm == "discovered"
    per$family <- ifelse(per$gene %in% .panel_np & !.is_disc & !(per$gene %in% MACHINERY),
                         "neuropeptide", per$family)
  }
  # A non-machinery gene is a neuropeptide only if it is on the curated panel: the optic table
  # also carries housekeeping controls (Act5C, Gapdh1, alphaTub84B, RpL32, RpS17), aminergic
  # markers and others, which track cell size and once entered the optic sum (64 genes, not 52).
  per$family <- ifelse(per$family == "neuropeptide" & !(per$gene %in% .panel_np_genes),
                       "other", per$family)
  # Collapsed neuropeptide bar: neuropeptide expression is fragmented, so the SUM over precursors
  # is correlated as its own column (not a mean of per-gene rhos).
  npcols <- intersect(colnames(M)[!colnames(M) %in% MACHINERY], .panel_np_genes)
  if (exists(".cach_fam") && dataset == "nerve cord") {
    # NEVER sum the discovery genes into the neuropeptide bar -- they are receptors and channels
    disc <- .cach_fam$gene[.cach_fam$family == "discovery"]
    npcols <- setdiff(npcols, disc)
  }
  if (length(npcols) >= 3) {
    npsum <- rowSums(M[, npcols, drop = FALSE], na.rm = TRUE)
    coll <- .rho_block(matrix(npsum, ncol = 1,
                              dimnames = list(NULL, "all neuropeptides")), y, dataset)
    if (!is.null(coll)) { coll$family <- "neuropeptide (collapsed)"; per <- dplyr::bind_rows(per, coll) }
  }
  per$dataset <- dataset; per$unit_key <- unit_key; per$n_genes_collapsed <- length(npcols)
  per
}

res <- list()

# ---- CORD: Cachero hemilineages x BANC cord-hemilineage DCV -----------------------------------
# The cord arm alone carries discovery genes (receptors, channels, monoamine, gap junctions);
# the other atlases' tables lack them, which the supplement must state.
# Panel membership from data/reference/np_gene_panel.csv (the table's own `family` is stale), matching
# both the panel spelling and the atlas `alt` spelling (e.g. Burs / burs).
.np_panel_tbl <- utils::read.csv("data/reference/np_gene_panel.csv", stringsAsFactors = FALSE)
.panel_np_genes <- unique(c(.np_panel_tbl$gene, .np_panel_tbl$alt[nzchar(.np_panel_tbl$alt)]))
# Map any spelling back to its panel gene, so genes are counted once.
.panel_canon <- stats::setNames(c(.np_panel_tbl$gene, .np_panel_tbl$gene[nzchar(.np_panel_tbl$alt)]),
                                c(.np_panel_tbl$gene, .np_panel_tbl$alt[nzchar(.np_panel_tbl$alt)]))
ex <- readr::read_csv("data/single_cell/cachero_hemilineage_gene_expression.csv",
                      show_col_types = FALSE) %>%
  dplyr::filter(family %in% c("neuropeptide", "machinery", "discovered") |
                  gene %in% .panel_np_genes) %>%
  dplyr::mutate(family = ifelse(gene %in% .panel_np_genes & family == "census_other",
                                "neuropeptide", family))
# One row per panel gene: the table holds both spellings of a few genes, so keep the spelling it
# labels "neuropeptide" and drop the twin (else the collapsed sum double-counts).
ex <- ex %>%
  dplyr::mutate(.canon = ifelse(gene %in% names(.panel_canon), unname(.panel_canon[gene]), gene)) %>%
  dplyr::group_by(.canon) %>%
  dplyr::filter(is.na(.canon) | dplyr::n_distinct(gene) == 1 |
                  gene == gene[which.max(family == "neuropeptide")]) %>%
  dplyr::ungroup() %>% dplyr::select(-.canon)
.n_cord_np <- length(unique(unname(.panel_canon[intersect(unique(ex$gene), .panel_np_genes)])))
message("cord: ", .n_cord_np, " of ", nrow(.np_panel_tbl), " curated precursors carried")
if (.n_cord_np < nrow(.np_panel_tbl))
  warning("cord arm carries only ", .n_cord_np, " of ", nrow(.np_panel_tbl),
          " curated precursors -- the arms are NOT on the same panel; check ",
          "cachero_hemilineage_gene_expression.csv", call. = FALSE)
.cach_fam <- ex %>% dplyr::distinct(gene, family) %>%
  dplyr::mutate(family = ifelse(family == "discovered", "discovery", family))
m <- readr::read_csv("data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv", show_col_types = FALSE)
wd <- ex %>% dplyr::select(hemilineage, gene, pseudobulk) %>%
  tidyr::pivot_wider(names_from = gene, values_from = pseudobulk) %>%
  dplyr::inner_join(m %>% dplyr::select(hemilineage,
                                        banc_med_dcv = if (MEASURE == "count") "banc_med_dcv" else "banc_med_dcv_density"),
                    by = "hemilineage") %>%
  dplyr::rename(unit = hemilineage)
message("cord: ", nrow(wd), " hemilineages join")
res$cord <- .one(wd, "banc_med_dcv", "nerve cord", "hemilineage")

# ---- BRAIN: Allen type II (CX) + PN atlas cell types x FAFB cell-type DCV ---------------------
# Reads the cell-type supplement's own two files, so the panels move together.
BRAIN_ARMS <- c("CX", "PN", "MB")
.f_fold <- "data/single_cell/np_celltype_expr_fold.csv"
.f_dcv  <- "data/derived/dcv_appearance/np_gene_dcv_celltype_matrix.csv"
for (.f in c(.f_fold, .f_dcv))
  if (!file.exists(.f))
    stop("brain arm: ", .f, " ABSENT -- it comes from python/single_cell/np_expression_vs_atlas.py and ",
         "build_np_gene_dcv_correlation(); the brain arm cannot be built without it")
fold <- readr::read_csv(.f_fold, show_col_types = FALSE)
if (!"log2_fc_pb" %in% names(fold))
  stop("brain arm: ", .f_fold, " has no log2_fc_pb column -- rerun ",
       "python3 python/single_cell/np_expression_vs_atlas.py")
dcvm <- readr::read_csv(.f_dcv, show_col_types = FALSE) %>%
  dplyr::distinct(arm, cell_type, dcv_count = .data[[if (MEASURE == "count") "dcv_count" else "dcv_density"]])
.missing_arm <- setdiff(BRAIN_ARMS, unique(fold$arm))
if (length(.missing_arm))
  warning("brain arm: requested arm(s) ", paste(.missing_arm, collapse = ", "),
          " are NOT in ", .f_fold, " -- the brain arm is built from fewer atlases than ",
          "intended and its n is correspondingly smaller", call. = FALSE)
# Keep only neuropeptide and machinery families: aminergic, arc_capsid and discovered genes would
# otherwise be labelled "neuropeptide" and summed into the collapsed bar.
fb <- fold %>%
  dplyr::filter(arm %in% BRAIN_ARMS, family %in% c("neuropeptide", "machinery")) %>%
  dplyr::transmute(arm, cell_type, gene, expr = log2_fc_pb)
wdb <- fb %>%
  tidyr::pivot_wider(names_from = gene, values_from = expr) %>%
  dplyr::inner_join(dcvm %>% dplyr::filter(arm %in% BRAIN_ARMS),
                    by = c("arm", "cell_type")) %>%
  # keep the arm in the unit name: a bare type name could collide between atlases
  dplyr::mutate(unit = paste(arm, cell_type, sep = ":")) %>%
  dplyr::select(-arm, -cell_type)
message("brain: ", nrow(wdb), " cell types join (",
        paste(sprintf("%s %d", BRAIN_ARMS,
                      sapply(BRAIN_ARMS, function(a) sum(fb$arm == a & !duplicated(fb$cell_type)))),
              collapse = ", "), ")")
res$brain <- .one(wdb, "dcv_count", "brain", "cell type")

# ---- OPTIC: Kurmangaliyev cell types x FAFB optic cell-type DCV --------------------------------
# Kurmangaliyev V1.1a (ASB, 2026-09-03): `expr_sum_time` = mean over replicates, summed over time
# points (python/single_cell/kurmangaliyev_v11a_types.py).
# Join key: Matsliah name first (e.g. only Matsliah calls Pm09 "Pm09"), then Schlegel, then Nern.
# Comma-separated names (one cluster spanning several connectome types) are dropped and counted.
.v11 <- readr::read_csv("data/derived/optic_lobe/kurmangaliyev_v11a_type_expression.csv",
                        show_col_types = FALSE) %>%
  dplyr::mutate(unit = dplyr::coalesce(dplyr::na_if(trimws(Matsliah_type), ""),
                                       dplyr::na_if(trimws(Schlegel_type), ""),
                                       dplyr::na_if(trimws(Nern_type), ""),
                                       type2))
.n_all <- dplyr::n_distinct(.v11$unit)
.v11 <- .v11 %>% dplyr::filter(!grepl(",", unit))
message("optic V1.1a: ", dplyr::n_distinct(.v11$unit), " unambiguous units of ", .n_all,
        " (", .n_all - dplyr::n_distinct(.v11$unit), " dropped for comma-separated names)")
# One row per (unit, gene): clusters mapping to one connectome type are summed.
kw <- .v11 %>%
  dplyr::group_by(unit, gene) %>%
  dplyr::summarise(v = sum(expr_sum_time, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = gene, values_from = v) %>%
  dplyr::rename(cell_type = unit)
ot <- fafb.meta %>%
  dplyr::filter(super_class %in% c("optic_lobe_intrinsic", "visual_projection"),
                !is.na(cell_type), cell_type != "", !is.na(soma_dcv_count)) %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(n = dplyr::n(),
                   dcv = stats::median(if (MEASURE == "count") soma_dcv_count else soma_dcv_density),
                   .groups = "drop") %>%
  dplyr::filter(n >= 5)
wdo <- kw %>% dplyr::inner_join(ot %>% dplyr::select(cell_type, dcv), by = "cell_type") %>%
  dplyr::rename(unit = cell_type)
message("optic: ", nrow(wdo), " cell types join FAFB DCV (was 42 on the 2020 tables)")
if (nrow(wdo) < 20)
  warning("optic arm: only ", nrow(wdo), " cell types join after the V1.1a re-point -- the 2020 ",
          "tables reached 42. Check the join key before trusting this arm.", call. = FALSE)
res$optic <- .one(wdo, "dcv", "optic lobe", "cell type")

out <- dplyr::bind_rows(res)
if (!nrow(out)) stop("no dataset produced a correlation")
out <- out %>% dplyr::mutate(clears = abs(rho) >= fw_bar) %>%
  dplyr::arrange(dataset, dplyr::desc(rho))
readr::write_csv(out, OUT)
message("wrote ", OUT, " (", nrow(out), " rows)")
for (d in unique(out$dataset)) {
  z <- out %>% dplyr::filter(dataset == d)
  cat(sprintf("\n%s (n = %d %ss, family-wise bar %.2f)\n", d, z$n_units[1], z$unit_key[1],
              z$fw_bar[1]))
  print(as.data.frame(z %>% dplyr::filter(family != "neuropeptide") %>%
    dplyr::transmute(gene, family, rho = round(rho, 3), clears)), row.names = FALSE)
  np <- z %>% dplyr::filter(family == "neuropeptide")
  cat(sprintf("  individual peptides: %d tested, %d clear, best %s %.2f\n",
              nrow(np), sum(np$clears), np$gene[which.max(abs(np$rho))],
              np$rho[which.max(abs(np$rho))]))
}
