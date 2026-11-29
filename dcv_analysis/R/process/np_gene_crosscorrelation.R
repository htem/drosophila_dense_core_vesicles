# Gene x gene cross-correlation of neuropeptides, peptide machinery and other genes across
# single-cell populations (Allen et al. 2026 brain subclusters; Cachero et al. 2026 cord
# hemilineages as a second facet), plus held-out discovery of non-peptide genes that track the
# machinery set, and a held-out score for the tightest co-expressed peptide module. Supplement
# heatmap (ASB request).
# Method: correlate POPULATION means, not cells (per-cell sparse transcripts correlate through
# shared dropout); use depth-matched values (`dsexpr_*`) so sequencing depth does not enter every
# pair. Discovery is selected on a random half of the populations and reported on the other half,
# so the plotted value is not inflated by its own selection.
# Outputs: the five NPX_OUT_* CSVs below.
#   source("R/startup/load_light.R"); source("R/process/np_gene_crosscorrelation.R")
#   build_np_gene_crosscorrelation()

suppressMessages({ library(dplyr); library(tidyr) })

NPX_OUT_COR  <- "data/derived/dcv_appearance/np_gene_crosscorrelation.csv"
NPX_OUT_FAM  <- "data/derived/dcv_appearance/np_gene_families.csv"
NPX_OUT_DISC <- "data/derived/dcv_appearance/np_gene_discovery_heldout.csv"
NPX_OUT_STATS<- "data/derived/dcv_appearance/np_gene_crosscorrelation_stats.csv"
NPX_OUT_MOD  <- "data/derived/dcv_appearance/np_peptide_module_heldout.csv"

# Gene families, declared explicitly. Every gene in the matrix must appear here (the build
# stops otherwise). Order matters: a gene in two families takes the FIRST.
NPX_FAMILIES <- list(
  neuropeptide = c("amn","AstA","AstC","Capa","CCHa1","CNMa","Crz","Dh31","Dh44","Dsk","Eh",
                   "FMRFa","Ilp2","Ilp3","Ilp5","ITP","Lk","Mip","Ms","natalisin","NPF",
                   "Nplp1","Orcokinin","Pdf","Proc","SIFa","sNPF","SP","Tk","Trissin"),
  machinery    = c("amon","svr","Pal1","Pal2","Phm","7B2","Cadps","dimm","CrebA","IA-2"),
  monoamine    = c("Trh","Hn","Ddc","ple","Tbh","Tdc1","Tdc2","Vmat"),
  receptor     = c("AkhR","AstA-R1","AstA-R2","AstC-R1","AstC-R2","CCAP-R","CCHa1-R","CCHa2-R",
                   "CNMaR","CrzR","Dh31-R","Dh44-R1","Dh44-R2","CCKLR-17D1","CCKLR-17D3","ETHR",
                   "FMRFaR","Lgr1","PK2-R1","PK2-R2","InR","Lgr3","Lkr","SPR","MsR1","MsR2",
                   "NPFR","Pdfr","Proc-R","tor","RYa-R","SIFaR","TkR99D","TrissinR","TkR86C",
                   "sNPF-R","rk","CapaR"),
  gap_junction = c("Inx2","Inx3","Inx5","Inx6","Inx7","ogre","shakB","zpg"),
  fast_transmitter = c("ChAT","VAChT","VGlut","Gad1","VGAT"),
  ion_channel  = c("para","Sh","Shab","Shaw","Shal","slo","SK","eag","Hk","sei","cac",
                   "Ca-alpha1D","Ca-alpha1T","Ih","Irk1","Irk2","Irk3","NaCP60E","Nach","ppk"),
  other        = c("rhea","futsch","twit"))

#' Per-population mean depth-matched expression: genes x populations.
.npx_matrix <- function(min_cells = 20) {
  p <- dcv_ext("allen_et_al_2026", "allen_percell_expr_brain.csv.gz")
  if (!file.exists(p))
    stop("np_gene_crosscorrelation: ", p, " ABSENT. It is the Allen et al. 2026 per-cell ",
         "expression export; point DCV_ALLEN_ROOT or data/private/paths.csv at your copy. ",
         "Refusing to build the panel from a substitute.")
  d <- readr::read_csv(p, show_col_types = FALSE, progress = FALSE)

  n_all <- nrow(d)
  d <- d[isTRUE(d$depth_matched) | d$depth_matched %in% c(TRUE, "TRUE"), , drop = FALSE]
  if (!nrow(d))
    stop("np_gene_crosscorrelation: no depth-matched cells. Raw expression would put a ",
         "sequencing-depth component in every correlation, so this is a stop, not a fallback.")
  message(sprintf("  depth-matched cells: %s of %s", format(nrow(d), big.mark = ","),
                  format(n_all, big.mark = ",")))

  gcols <- grep("^dsexpr_", names(d), value = TRUE)
  genes <- sub("^dsexpr_", "", gcols)

  declared <- unlist(NPX_FAMILIES, use.names = FALSE)
  missing  <- setdiff(genes, declared)
  if (length(missing))
    stop("np_gene_crosscorrelation: ", length(missing), " gene(s) in the matrix have no ",
         "family: ", paste(missing, collapse = ", "), ". Add them to NPX_FAMILIES rather ",
         "than letting them fall into an unlabelled band.")

  m <- d %>%
    dplyr::select(dplyr::all_of(c("subcluster_clusters", gcols))) %>%
    dplyr::group_by(pop = .data$subcluster_clusters) %>%
    dplyr::filter(dplyr::n() >= min_cells) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(gcols), mean), .groups = "drop")

  x <- as.matrix(m[, gcols]); rownames(x) <- m$pop; colnames(x) <- genes
  # Drop (and name) genes with no variance across populations: their correlations are all NA.
  v <- apply(x, 2, stats::sd, na.rm = TRUE)
  if (any(v == 0 | is.na(v)))
    message("  dropping ", sum(v == 0 | is.na(v)), " invariant gene(s): ",
            paste(colnames(x)[v == 0 | is.na(v)], collapse = ", "))
  x[, v > 0 & !is.na(v), drop = FALSE]
}

#' Spearman across populations (population means are right-skewed; Pearson would be set by
#' one high-expressing subcluster).
.npx_cor <- function(x) stats::cor(x, method = "spearman", use = "pairwise.complete.obs")

# Build all outputs. `seed` fixes the population split; `top_n` discovery genes are flagged.
build_np_gene_crosscorrelation <- function(seed = 1, top_n = 15) {
  x <- .npx_matrix()
  message(sprintf("  %d populations x %d genes", nrow(x), ncol(x)))

  fam <- tibble::tibble(
    gene = colnames(x),
    family = vapply(colnames(x), function(g) {
      f <- names(NPX_FAMILIES)[vapply(NPX_FAMILIES, function(v) g %in% v, logical(1))]
      f[1]   # first match wins, so NPX_FAMILIES order is meaningful
    }, character(1)))
  readr::write_csv(fam, NPX_OUT_FAM)

  cc <- .npx_cor(x)
  long <- as.data.frame(as.table(cc)) %>%
    setNames(c("gene1", "gene2", "rho")) %>%
    dplyr::mutate(dplyr::across(c(gene1, gene2), as.character),
                  atlas = "Allen et al. (brain)")

  # ---- second atlas: Cachero et al. (nerve cord), ASB 2026-08-21 --------------------------
  # Recomputed on Cachero's cells, over only the genes both atlases carry (Cachero has ten
  # machinery genes and no per-peptide matrix). Aggregated to hemilineages (>= 20 depth-matched
  # cells) so it is at the same population level as Allen's matrix.
  cach <- tryCatch({
    cp <- dcv_ext("cachero_et_al_2026", "cachero_percell_scores.csv.gz")
    if (!file.exists(cp)) stop("cachero_percell_scores.csv.gz absent")
    d <- as.data.frame(readr::read_csv(cp, show_col_types = FALSE, progress = FALSE))
    shared <- intersect(colnames(x), sub("_ds$", "", grep("_ds$", names(d), value = TRUE)))
    if (length(shared) < 4) stop("fewer than 4 shared genes")
    d <- d[d$depth_ok == 1 & !is.na(d$hemilineage) & d$hemilineage != "", , drop = FALSE]
    tb <- table(d$hemilineage); d <- d[d$hemilineage %in% names(tb)[tb >= 20], , drop = FALSE]
    mm <- sapply(shared, function(g) tapply(d[[paste0(g, "_ds")]], d$hemilineage, mean, na.rm = TRUE))
    message(sprintf("  Cachero arm: %d hemilineages x %d shared genes (of %d Allen genes)",
                    nrow(mm), ncol(mm), ncol(x)))
    as.data.frame(as.table(.npx_cor(mm))) %>%
      setNames(c("gene1", "gene2", "rho")) %>%
      dplyr::mutate(dplyr::across(c(gene1, gene2), as.character),
                    atlas = "Cachero et al. (nerve cord)")
  }, error = function(e) {
    warning("np_gene_crosscorrelation: the CACHERO arm FAILED (", conditionMessage(e),
            ") -- writing the Allen arm ALONE. The panel will draw one facet, not two, and ",
            "must not be read as a two-atlas comparison.", call. = FALSE)
    NULL
  })
  long <- dplyr::bind_rows(long, cach)
  readr::write_csv(long, NPX_OUT_COR)

  # Population and gene counts for the panel subtitle (read from file, never typed).
  readr::write_csv(tibble::tibble(n_populations = nrow(x), n_genes = ncol(x)), NPX_OUT_STATS)

  # ---- discovery: selected and measured on DIFFERENT populations -------------------------
  # Candidates (neither peptide nor machinery) are scored by mean partial Spearman against the
  # machinery genes. Machinery, not peptides, is the target: peptides are largely mutually
  # exclusive across populations, machinery genes co-vary. The correlation is partial on each
  # population's total expression, which otherwise correlates every gene with every other.
  set.seed(seed)
  half <- sample(seq_len(nrow(x)), floor(nrow(x) / 2))
  core <- intersect(NPX_FAMILIES$machinery, colnames(x))
  cand <- setdiff(colnames(x), c(NPX_FAMILIES$neuropeptide, NPX_FAMILIES$machinery))
  total <- rowMeans(x, na.rm = TRUE)          # the "expresses everything" axis

  #' Spearman of a against b with `z` partialled out of both (rank-residual form).
  .pcor <- function(a, b, z) {
    ra <- rank(a); rb <- rank(b); rz <- rank(z)
    stats::cor(stats::resid(stats::lm(ra ~ rz)), stats::resid(stats::lm(rb ~ rz)))
  }
  score <- function(rows) {
    z <- total[rows]
    vapply(cand, function(g)
      mean(vapply(core, function(k) .pcor(x[rows, g], x[rows, k], z), numeric(1)),
           na.rm = TRUE), numeric(1))
  }
  s_sel <- score(half)                       # SELECT here
  s_out <- score(setdiff(seq_len(nrow(x)), half))   # REPORT here

  disc <- tibble::tibble(gene = cand,
                         rho_selection_half = unname(s_sel[cand]),
                         rho_heldout_half   = unname(s_out[cand])) %>%
    dplyr::left_join(fam, by = "gene") %>%
    dplyr::arrange(dplyr::desc(rho_selection_half)) %>%
    dplyr::mutate(selected_top = dplyr::row_number() <= top_n)
  readr::write_csv(disc, NPX_OUT_DISC)

  # ---- co-expressed peptide module, same split-half rule ------------------------------------
  # Module = tightest hclust cluster of peptides on the selection half; its mean rho is
  # reported on the held-out half (picking a square off the heatmap by eye would be circular).
  npg <- intersect(NPX_FAMILIES$neuropeptide, colnames(x))
  # Drop (and name) peptides invariant within the selection half: NA correlations break hclust.
  hv <- apply(x[half, npg, drop = FALSE], 2, stats::sd, na.rm = TRUE)
  if (any(hv == 0 | is.na(hv))) {
    message("  peptide module: dropping ", sum(hv == 0 | is.na(hv)),
            " peptide(s) invariant within the selection half: ",
            paste(npg[hv == 0 | is.na(hv)], collapse = ", "))
    npg <- npg[hv > 0 & !is.na(hv)]
  }
  ch <- .npx_cor(x[half, npg, drop = FALSE])
  cl <- stats::cutree(stats::hclust(stats::as.dist(1 - ch), method = "average"), k = 6)
  # the tightest cluster with at least 4 members: a pair always looks tight
  tight <- names(sort(vapply(split(names(cl), cl), function(g)
    if (length(g) < 4) -Inf else mean(ch[g, g][upper.tri(ch[g, g])]), numeric(1)),
    decreasing = TRUE))[1]
  mod <- names(cl)[cl == as.integer(tight)]
  co <- .npx_cor(x[setdiff(seq_len(nrow(x)), half), npg, drop = FALSE])
  mod_out <- mean(co[mod, mod][upper.tri(co[mod, mod])])
  all_out <- mean(co[npg, npg][upper.tri(co[npg, npg])])
  readr::write_csv(tibble::tibble(gene = mod, module_rho_heldout = mod_out,
                                  all_peptides_rho_heldout = all_out), NPX_OUT_MOD)
  message(sprintf(paste0("  peptide module (clustered on the selection half, scored on the ",
                         "held-out half): %d genes, rho %.3f vs %.3f for all %d peptides ",
                         "(%.1fx). Members: %s"),
                  length(mod), mod_out, all_out, length(npg), mod_out / all_out,
                  paste(mod, collapse = " ")))

  sel <- disc$rho_selection_half[disc$selected_top]
  out <- disc$rho_heldout_half[disc$selected_top]
  message(sprintf("  discovery: top %d by the selection half mean rho %.3f; the SAME genes ",
                  top_n, mean(sel)),
          sprintf("score %.3f on the held-out half (shrinkage %.0f%%).",
                  mean(out), 100 * (1 - mean(out) / mean(sel))))
  message("  wrote ", NPX_OUT_COR, ", ", NPX_OUT_FAM, ", ", NPX_OUT_DISC, ", ", NPX_OUT_STATS, ", ", NPX_OUT_MOD)
  invisible(list(cor = cc, families = fam, discovery = disc))
}
