#!/usr/bin/env Rscript
########################################################################
#### Gene x gene co-expression over THREE families, four atlases     ####
########################################################################
# Gene x gene Spearman co-expression heatmap data (ASB, 2026-09-01) over neuropeptide, machinery
# and discovery genes, for four atlases: Allen brain (precomputed in np_gene_crosscorrelation.csv),
# Cachero nerve cord (per-hemilineage pseudobulk), Kurmangaliyev pupal and Ozel adult optic lobe
# (per cell type). Every arm is correlated over POPULATIONS, not cells: per-cell correlations are
# swamped by dropout, so mixing levels would show a summarisation difference, not biology.
# A soma DCV DENSITY column is added where a connectome value per population exists (cord and
# optic arms; Allen's subclusters have none).
#
# THE S4e VOLCANO HITS ARE A FIFTH GROUP, "S4e" (ASB 2026-11-10: "add the S4e hits to figure S7 ... as part of
# 'discovery'"): the rows of data/derived/single_cell/expression_added_genes.csv whose `source` starts "S4e" (the genes S4e names,
# panels_hemilineage_gene_scan.R). Measured per arm from: cord, cachero_hemilineage_gene_expression_s4e.csv (same
# recipe, python/single_cell/cachero_hemilineage_gene_dcv.py --s4e); Allen, the per-cell companion cache
# allen_percell_expr_brain_added.csv.gz, depth-matched here exactly as R/analysis/allen_brain_peptides.R does
# (.s4e_allen below); Ozel, R/process/ozel_adult_type_pseudobulk.R (gene set includes them). Kurmangaliyev: only
# where python/single_cell/optic_type_pseudobulk.py has been re-run with them; otherwise not measured in that facet.
#
#   Rscript R/analysis/np_gene_coexpression_wide.R
# Writes: data/derived/dcv_appearance/np_gene_coexpression_wide.csv
suppressMessages({ library(dplyr); library(tidyr); library(readr) })
if (!exists("dcv_ext")) source("R/startup/gcs_functions.R")   # dcv_ext() only

OUT <- "data/derived/dcv_appearance/np_gene_coexpression_wide.csv"
MIN_HEMI <- 8L

allen <- readr::read_csv("data/derived/dcv_appearance/np_gene_crosscorrelation.csv", show_col_types = FALSE) %>%
  dplyr::filter(grepl("^Allen", atlas))
fam <- readr::read_csv("data/derived/dcv_appearance/np_gene_families.csv", show_col_types = FALSE)
ex <- readr::read_csv("data/single_cell/cachero_hemilineage_gene_expression.csv",
                      show_col_types = FALSE)
# ---- the S4e hits (see header) ----
.s4e_src <- readr::read_csv("data/derived/single_cell/expression_added_genes.csv", show_col_types = FALSE)
S4E <- .s4e_src$gene[startsWith(as.character(.s4e_src$source), "S4e")]
if (!length(S4E)) stop("np_gene_coexpression_wide: no S4e rows in data/derived/single_cell/expression_added_genes.csv")
S4E <- setdiff(S4E, ex$gene)   # a gene already in a family keeps it (none on 2026-11-10)
.s4e_cord_f <- "data/single_cell/cachero_hemilineage_gene_expression_s4e.csv"
if (!file.exists(.s4e_cord_f))
  stop("np_gene_coexpression_wide: ", .s4e_cord_f, " ABSENT -- run python3 python/single_cell/cachero_hemilineage_gene_dcv.py --s4e")
.s4e_cord <- readr::read_csv(.s4e_cord_f, show_col_types = FALSE) %>% dplyr::filter(.data$gene %in% S4E)
if (length(setdiff(S4E, .s4e_cord$gene)))
  warning("np_gene_coexpression_wide: S4e hit(s) not in the cord companion, so absent from the cord facet: ",
          paste(setdiff(S4E, .s4e_cord$gene), collapse = ", "), call. = FALSE)
ex <- dplyr::bind_rows(ex, .s4e_cord)

wd <- ex %>% dplyr::select(hemilineage, gene, pseudobulk) %>%
  tidyr::pivot_wider(names_from = gene, values_from = pseudobulk)
if (nrow(wd) < MIN_HEMI)
  stop("cord arm has only ", nrow(wd), " hemilineages -- under the ", MIN_HEMI,
       " floor, so no correlation is written rather than a noisy one")
# BANC soma DCV as an extra column in its own group (ASB, 2026-09-09), so each gene's correlation
# with vesicle load sits on the same heatmap. Not available for the Allen arm (no DCV per
# subcluster), so it is blank there rather than borrowed from another unit.
.dcv <- readr::read_csv("data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv", show_col_types = FALSE) %>%
  # DENSITY: gene columns are cp10k concentrations, and a vesicle count tracks soma size.
  # Falls back to count, with a warning, if an older summary is on disk.
  dplyr::select(hemilineage, dplyr::any_of(c(`DCV density` = "banc_med_dcv_density",
                                             `DCV count` = "banc_med_dcv")))
.before <- nrow(wd)
wd <- wd %>% dplyr::left_join(.dcv, by = "hemilineage")
# The DCV column's name, resolved from what the summary carries; later code refers to .dcvcol.
.dcvcol <- intersect(c("DCV density", "DCV count"), names(wd))[1]
if (is.na(.dcvcol))
  stop("np_gene_coexpression_wide: the DCV summary carries neither a density nor a count column")
if (identical(.dcvcol, "DCV count"))
  warning("np_gene_coexpression_wide: the DCV summary has NO density column, so the matrix pairs ",
          "per-cell concentrations against a vesicle TOTAL -- the mismatch external review M1 ",
          "identified. Rebuild it via panels_cachero_validation.R.", call. = FALSE)
.n_dcv <- sum(!is.na(wd[[.dcvcol]]))
if (.n_dcv < MIN_HEMI)
  warning("np_gene_coexpression_wide: only ", .n_dcv, " of ", .before, " cord hemilineages carry a ",
          "BANC DCV value -- the DCV column is written from those and is NOISIER than the gene ",
          "columns, not equivalent to them.", call. = FALSE)
message(sprintf("cord: %d of %d hemilineages carry a BANC %s", .n_dcv, .before, .dcvcol))

M <- as.matrix(wd[, -1, drop = FALSE])
# Gene columns must be complete; the DCV column (a few hemilineages lack BANC DCV) only needs
# MIN_HEMI values, and its correlations are pairwise below.
keep <- apply(M, 2, function(x) sum(is.finite(x)) == length(x) && stats::sd(x) > 0)
keep[colnames(M) == .dcvcol] <- sum(is.finite(M[, .dcvcol])) >= MIN_HEMI &&
  stats::sd(M[, .dcvcol], na.rm = TRUE) > 0
M <- M[, keep, drop = FALSE]
# Keep the DCV column through the shared-gene filter (it is never in Allen).
shared <- union(intersect(colnames(M), unique(allen$gene1)),
                intersect(.dcvcol, colnames(M)))
# The S4e hits are carried even though the committed Allen matrix lacks them: .s4e_allen() supplies their pairs.
shared <- union(shared, intersect(S4E, colnames(M)))
message(sprintf("cord: %d hemilineages; %d genes usable; %d shared with Allen",
                nrow(M), ncol(M), length(shared)))
if (length(shared) < 20)
  stop("only ", length(shared), " genes shared between the atlases -- too few for the ",
       "comparison this panel exists to make")
Mc <- M[, shared, drop = FALSE]
# pairwise.complete.obs so the DCV column's 3 missing hemilineages do not delete whole rows
cc <- suppressWarnings(stats::cor(Mc, method = "spearman", use = "pairwise.complete.obs"))
cord <- as.data.frame(as.table(cc)) %>%
  stats::setNames(c("gene1", "gene2", "rho")) %>%
  dplyr::mutate(dplyr::across(c(gene1, gene2), as.character),
                atlas = "Cachero et al. (nerve cord)")

# ---- OPTIC LOBE ARMS: Kurmangaliyev (pupal) and Ozel (adult) ---------------------------------
# Kurmangaliyev (pupal; ASB, 2026-09-09) and Ozel (adult, stage-matched; ASB, 2026-10-16). Both are
# kept: two optic atlases at two stages are a reproducibility check. The optic unit is a cell type,
# which has a connectome soma DCV value, so these arms carry the DCV column. One function serves
# both: read a long (population, gene, pseudobulk) table, join DCV on `population`, correlate.
.optic_dcv <- readr::read_csv("data/derived/single_cell/population_dcv_rich_fraction.csv",
                              show_col_types = FALSE, progress = FALSE) %>%
  dplyr::filter(.data$region == "optic lobe") %>%
  # Same quantity as the cord column (density or count), not just the same name.
  dplyr::select(population,
                dplyr::any_of(stats::setNames(
                  if (identical(.dcvcol, "DCV density")) "med_dcv_density" else "med_dcv_count",
                  .dcvcol)))

.optic_arm <- function(path, atlas, producer) {
  if (!file.exists(path)) {
    warning("np_gene_coexpression_wide: ", path, " ABSENT -- the ", atlas, " ARM IS OMITTED, not ",
            "silently replaced. Build it with ", producer, ".", call. = FALSE)
    return(NULL)
  }
  long <- readr::read_csv(path, show_col_types = FALSE, progress = FALSE)
  # A population table built per numeric CLUSTER (Ozel from the GEO object) cannot join the
  # connectome; say so here rather than letting an all-NA DCV column be dropped without comment.
  if ("unit" %in% names(long) && all(long$unit == "cluster"))
    warning("np_gene_coexpression_wide: every ", atlas, " population is a numeric CLUSTER (",
            path, " was built from an unannotated object), so its DCV row is BLANK. See the ",
            "producer's header for the annotated object.", call. = FALSE)
  ow <- long %>% dplyr::select(population, gene, pseudobulk) %>%
    tidyr::pivot_wider(names_from = gene, values_from = pseudobulk) %>%
    dplyr::left_join(.optic_dcv, by = "population")
  .n_odcv <- sum(!is.na(ow[[.dcvcol]]))
  message(sprintf("%s: %d populations; %d carry a connectome soma %s", atlas, nrow(ow), .n_odcv,
                  .dcvcol))
  if (.n_odcv < MIN_HEMI) {
    warning("np_gene_coexpression_wide: only ", .n_odcv, " ", atlas, " populations carry a DCV ",
            "value -- its DCV column is dropped rather than drawn from too few populations.",
            call. = FALSE)
    ow[[.dcvcol]] <- NULL
  }
  OM <- as.matrix(ow[, -1, drop = FALSE])
  # Same gene set as the other facets; a gene this atlas lacks is left out of its facet only, never zero-filled.
  .have <- intersect(shared, colnames(OM))
  .miss <- setdiff(shared, colnames(OM))
  if (length(.miss))
    message(atlas, ": not in this atlas, so blank in its facet only: ",
            paste(.miss, collapse = ", "))
  OMc <- OM[, .have, drop = FALSE]
  .ok <- apply(OMc, 2, function(x) sum(is.finite(x)) >= MIN_HEMI && stats::sd(x, na.rm = TRUE) > 0)
  OMc <- OMc[, .ok, drop = FALSE]
  occ <- suppressWarnings(stats::cor(OMc, method = "spearman", use = "pairwise.complete.obs"))
  message(sprintf("%s: %d genes usable of the %d shared", atlas, ncol(OMc), length(shared)))
  as.data.frame(as.table(occ)) %>%
    stats::setNames(c("gene1", "gene2", "rho")) %>%
    dplyr::mutate(dplyr::across(c(gene1, gene2), as.character), atlas = atlas)
}
optic <- .optic_arm("data/single_cell/optic_type_gene_pseudobulk.csv",
                    "Kurmangaliyev et al. (optic lobe)", "python/single_cell/optic_type_pseudobulk.py")
ozel <- .optic_arm("data/single_cell/ozel_adult_type_gene_pseudobulk.csv",
                   "Özel et al. (adult optic lobe)", "R/process/ozel_adult_type_pseudobulk.R")

#' Allen pairs involving an S4e hit. The committed Allen matrix (np_gene_crosscorrelation.csv) is over DEPTH-MATCHED
#' expression (`dsexpr_`, binomial thinning to the 10th-centile library size; R/analysis/allen_brain_peptides.R),
#' and the S4e companion cache holds only log1p cp10k (`expr_`). So the S4e counts are recovered from `expr_` and
#' nUMI (checked integral), thinned to the SAME target depth with the same rule (seeded), and averaged over the
#' same depth-matched cells and subclusters (>= 20 cells) as .npx_matrix(). Partners use the current cache's
#' `dsexpr_` columns; the gap between that cache and the one the committed matrix was built from is MEASURED here.
.s4e_allen <- function(partners, min_cells = 20L, q = 0.10, seed = 1L) {
  pb <- dcv_ext("allen_et_al_2026", "allen_percell_expr_brain.csv.gz")
  pa <- sub("[.]csv[.]gz$", "_added.csv.gz", pb)
  if (!file.exists(pa) || file.size(pa) == 0) {
    warning("np_gene_coexpression_wide: ", pa, " absent or an online-only placeholder -- the S4e hits are NOT ",
            "measured in the Allen facet (run Rscript R/process/allen_added_genes_percell.R)", call. = FALSE)
    return(NULL)
  }
  d <- readr::read_csv(pb, col_select = dplyr::any_of(c("cell_id", "nUMI", "depth_matched", "subcluster_clusters",
                                                        paste0("dsexpr_", partners))),
                       show_col_types = FALSE, progress = FALSE)
  a <- readr::read_csv(pa, show_col_types = FALSE, progress = FALSE)
  g <- intersect(S4E, sub("^expr_", "", names(a)))
  if (length(setdiff(S4E, g)))
    warning("np_gene_coexpression_wide: S4e hit(s) not in the Allen companion cache: ",
            paste(setdiff(S4E, g), collapse = ", "), call. = FALSE)
  j <- match(d$cell_id, a$cell_id)
  if (anyNA(j)) stop("np_gene_coexpression_wide: ", sum(is.na(j)), " Allen cells have no row in ", pa)
  target <- as.numeric(stats::quantile(d$nUMI[d$nUMI > 0], q))
  deep <- d$nUMI >= target
  if (!identical(as.logical(d$depth_matched), deep))
    stop("np_gene_coexpression_wide: depth_matched != (nUMI >= the ", q, " quantile) -- not the thinning recipe")
  # the target is the one the partner columns were thinned to: their values are log1p(k / target * 1e4), k integral
  # (the caches print 4 decimals, so a value x carries +-5e-5 and a count k recovered from it +-5e-5 (k + L / 1e4),
  # L the library size: the tolerance is twice that)
  .k <- expm1(as.matrix(d[deep, paste0("dsexpr_", partners[1:5])])) * target / 1e4
  if (any(abs(.k - round(.k)) > 1e-4 * (.k + target / 1e4) + 1e-6, na.rm = TRUE))
    stop("np_gene_coexpression_wide: partner dsexpr values are not integer counts at target ", target)
  cnt <- expm1(as.matrix(a[j, paste0("expr_", g)])) * pmax(d$nUMI, 1) / 1e4
  .tol <- 1e-4 * (cnt + pmax(d$nUMI, 1) / 1e4) + 1e-6
  if (any(abs(cnt - round(cnt)) > .tol))
    stop("np_gene_coexpression_wide: S4e counts recovered from expr_ are not integral (",
         sum(abs(cnt - round(cnt)) > .tol), " entries off)")
  cnt <- round(cnt)
  set.seed(seed)
  thin <- matrix(stats::rbinom(length(cnt), size = as.vector(cnt),
                               prob = rep(ifelse(deep, target / pmax(d$nUMI, 1), 0), times = ncol(cnt))),
                 nrow = nrow(cnt))
  ds <- log1p(thin / target * 1e4); ds[!deep, ] <- NA_real_
  colnames(ds) <- g
  X <- cbind(as.matrix(d[, paste0("dsexpr_", partners)]), ds); colnames(X) <- c(partners, g)
  X <- X[deep, , drop = FALSE]; pop <- d$subcluster_clusters[deep]
  n <- table(pop); keep <- names(n)[n >= min_cells]
  m <- t(vapply(keep, function(p) colMeans(X[pop == p, , drop = FALSE]), numeric(ncol(X))))
  m <- m[, apply(m, 2, function(z) stats::sd(z) > 0), drop = FALSE]
  r <- suppressWarnings(stats::cor(m, method = "spearman", use = "pairwise.complete.obs"))
  # vintage gap: partners x partners from this cache against the committed matrix
  old <- allen %>% dplyr::filter(gene1 %in% partners, gene2 %in% partners, gene1 != gene2)
  new <- r[cbind(match(old$gene1, rownames(r)), match(old$gene2, colnames(r)))]
  message(sprintf(paste("Allen S4e: %d subclusters, %d S4e hits, target depth %.0f UMI; partner pairs from the",
                        "current cache vs the committed matrix: Pearson %.3f, max |diff| %.2f over %d pairs"),
                  length(keep), sum(g %in% colnames(m)), target, stats::cor(old$rho, new, use = "complete.obs"),
                  max(abs(old$rho - new), na.rm = TRUE), sum(is.finite(new))))
  as.data.frame(as.table(r)) %>% stats::setNames(c("gene1", "gene2", "rho")) %>%
    dplyr::mutate(dplyr::across(c(gene1, gene2), as.character), atlas = "Allen et al. (brain)") %>%
    dplyr::filter(.data$gene1 %in% S4E | .data$gene2 %in% S4E)
}
allen_s4e <- .s4e_allen(setdiff(intersect(shared, unique(allen$gene1)), .dcvcol))

out <- dplyr::bind_rows(
  allen %>% dplyr::filter(gene1 %in% shared, gene2 %in% shared),
  allen_s4e, cord, optic, ozel) %>%
  dplyr::left_join(fam %>% dplyr::rename(family1 = family), by = c("gene1" = "gene")) %>%
  dplyr::left_join(fam %>% dplyr::rename(family2 = family), by = c("gene2" = "gene"))
# Families: neuropeptide, machinery, the S4e hits "S4e", everything else "discovery"; the DCV column is its own
# group "DCV" (matched before the catch-all).
.simplify <- function(g, f) dplyr::case_when(g %in% c("DCV count", "DCV density") ~ "DCV",
                                             g %in% S4E ~ "S4e",
                                             f %in% "neuropeptide" ~ "neuropeptide",
                                             f %in% "machinery" ~ "machinery",
                                             TRUE ~ "discovery")
out$family1 <- .simplify(out$gene1, out$family1)
out$family2 <- .simplify(out$gene2, out$family2)
readr::write_csv(out, OUT)
message("wrote ", OUT, " (", nrow(out), " pairs, ", dplyr::n_distinct(out$gene1), " genes, ",
        dplyr::n_distinct(out$atlas), " atlases)")
print(table(out$family1[out$gene1 == out$gene2]))
