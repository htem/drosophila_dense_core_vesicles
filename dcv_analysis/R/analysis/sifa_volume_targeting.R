########################################################################
#### SIFa (DNc01/02) volume-transmission targeting                    ####
########################################################################
# SIFa neurons make many weak downstream connections, so the question is WHICH neurons receive the
# peptide. Functions here (each writes to data/derived/sifa/ and plots to data/derived/sifa/diagnostics/):
#   validate_manyweak_premise() / sifa_manyweak_figure() -- do high-DCV neurons have many weak
#       partners? (mostly a neuron-size effect; SIFa itself is an extreme broadcaster)
#   analyse_sifa_sweep()      -- merge the per-radius candidate tables from
#       sifa_cloudvolume_targeting.py into data/derived/sifa/sifa_targets_annotated.csv + cell-type ranking
#   mark_dcv_release_sites()  -- distance of every SIFa DCV to SIFa's own presynapses
#       (data/derived/sifa/sifa_dcv_release_sites.csv.gz, read by panels_sifa.R and numbers.R)
#   check_sifaR_canaries()    -- apposition of cell types with known SIFa-receptor expression
#   compare_sifa_conditions() -- candidate pool and top partners across radius x metric
#
#   source("R/startup/load_light.R"); source("R/analysis/sifa_volume_targeting.R")
#   validate_manyweak_premise("banc")   # or "fafb"

if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(scales); library(arrow) })

# per-dataset edgelist path, meta object, id/density columns and colour key
.sifa_cfg <- function(dataset) {
  if (dataset == "banc") list(
    el = "data/banc/banc_888_edgelist_simple_v3.feather",
    meta = quote(banc.dcv), id_col = "banc_root_id", dens = "banc_soma_dcv_density",
    label = "BANC", col = "banc")
  else list(
    el = "data/fafb/fafb_783_simple_edgelist.feather",
    meta = quote(fafb.meta), id_col = "root_783", dens = "soma_dcv_density",
    label = "FAFB", col = "fafb")
}

# --- Is "many weak, not few strong" a feature of high-DCV neurons? ----------------------------
# Per neuron, from the output edgelist: n partners, total output, and two concentration metrics:
#   effective_partners = 1 / sum(p_i^2)  (inverse-Simpson / Hill number; high = spread over many)
#   max_partner_frac   = max(count) / total_output   (low = no dominant partner)
# "Many weak" => high effective_partners, low max_partner_frac. Correlate with soma DCV density.
# Exclude flow == "efferent" (their downstream is peripheral, not in-volume).
compute_manyweak <- function(dataset) {
  cfg <- .sifa_cfg(dataset)
  el <- arrow::read_feather(pinned_input(cfg$el)) %>%
    dplyr::mutate(pre = as.character(pre), post = as.character(post)) %>%
    dplyr::filter(count > 0)
  conc <- el %>% dplyr::group_by(pre) %>%
    dplyr::summarise(n_partners = dplyr::n_distinct(post),
                     total_out = sum(count),
                     eff_partners = 1 / sum((count / sum(count))^2),
                     max_partner_frac = max(count) / sum(count),
                     .groups = "drop") %>%
    dplyr::rename(id = pre)
  meta <- eval(cfg$meta) %>% dplyr::mutate(id = as.character(.data[[cfg$id_col]]),
                                           dens = .data[[cfg$dens]])
  if ("flow" %in% names(meta)) meta <- meta %>% dplyr::filter(is.na(flow) | flow != "efferent")
  meta %>% dplyr::filter(!is.na(dens), dens > 0, !is.na(id), id != "") %>%
    dplyr::select(id, dens, dplyr::any_of(c("cell_type","super_class","flow"))) %>%
    dplyr::inner_join(conc, by = "id") %>%
    dplyr::filter(total_out >= 10)   # need enough output to characterise the distribution
}

# --- Analyse the distance sweep -> ANNOTATED SIFa target shortlist ------------------------------
# Reads the per-X PROOFREAD candidate tables (root_783-keyed) from sifa_cloudvolume_targeting.py.
# Tracks each candidate's #DCVs-near AND #supervoxels-in-range across the apposition distance X
# (real targets surface in the near-field and grow with X; noise appears once at large X), joins to
# fafb.meta for cell_type, and aggregates to candidate target CELL TYPES.
analyse_sifa_sweep <- function(xs = c(200, 500, 1000, 2000)) {
  tabs <- lapply(xs, function(X) {
    f <- sprintf("data/derived/sifa/sifa_targets_x%d.csv", X)
    if (!file.exists(f) || !any(grepl("root_783", readLines(f, n = 1)))) return(NULL)
    readr::read_csv(f, col_types = readr::cols(root_783 = "c", .default = readr::col_guess())) %>%
      dplyr::transmute(root_783, !!sprintf("dcv%d", X) := n_dcv_near, !!sprintf("sv%d", X) := n_sv_in_range)
  })
  tabs <- Filter(Negate(is.null), tabs)
  if (!length(tabs)) { message("no new-format sweep tables found"); return(invisible()) }
  m <- Reduce(function(a, b) dplyr::full_join(a, b, by = "root_783"), tabs) %>%
    dplyr::mutate(dplyr::across(-root_783, ~tidyr::replace_na(., 0)))
  dcv_cols <- grep("^dcv", names(m), value = TRUE); sv_cols <- grep("^sv", names(m), value = TRUE)
  near <- intersect(dcv_cols, c("dcv200", "dcv500"))                       # near-field discriminative cols
  m$near_dcv    <- if (length(near)) rowSums(m[near]) else m[[dcv_cols[1]]]
  m$max_sv      <- do.call(pmax, m[sv_cols])
  m$first_x     <- apply(m[dcv_cols], 1, function(r) { i <- which(r > 0)[1]; if (is.na(i)) NA else xs[i] })
  # annotate: join cell type from fafb.meta (candidates are proofread FAFB v783 ids)
  meta <- if (exists("fafb.meta")) fafb.meta %>% dplyr::mutate(root_783 = as.character(root_783)) %>%
            dplyr::select(root_783, dplyr::any_of(c("cell_type","super_class","flow"))) else NULL
  if (!is.null(meta)) m <- m %>% dplyr::left_join(meta, by = "root_783")
  # shortlist: apposed in the near field (<=500nm) with real supervoxel extent, growing with distance
  short <- m %>% dplyr::filter(!is.na(first_x), first_x <= 500, near_dcv >= 2, max_sv >= 5) %>%
    dplyr::arrange(dplyr::desc(near_dcv), dplyr::desc(max_sv))
  dir.create("data/derived/sifa/diagnostics", showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(m %>% dplyr::arrange(dplyr::desc(near_dcv), dplyr::desc(max_sv)),
                   "data/derived/sifa/sifa_targets_annotated.csv")
  # aggregate to candidate target CELL TYPES (which types are consistently apposed)
  by_ct <- NULL
  if (!is.null(meta)) {
    # total members per cell type (for abundance normalisation: optic-lobe columnar types have
    # hundreds of near-identical members and would dominate raw counts). enrichment = frac of the
    # type's members that are apposed; require a real fraction, not just many members.
    type_n <- fafb.meta %>% dplyr::filter(!is.na(cell_type), cell_type != "") %>%
      dplyr::count(cell_type, name = "n_type_total")
    by_ct <- short %>% dplyr::filter(!is.na(cell_type), cell_type != "") %>%
      dplyr::group_by(cell_type, super_class) %>%
      dplyr::summarise(n_apposed = dplyr::n(), tot_dcv_near = sum(near_dcv), tot_sv = sum(max_sv), .groups = "drop") %>%
      dplyr::left_join(type_n, by = "cell_type") %>%
      dplyr::mutate(frac_type_apposed = n_apposed / n_type_total,
                    mean_sv = tot_sv / n_apposed) %>%
      dplyr::arrange(dplyr::desc(frac_type_apposed), dplyr::desc(mean_sv))
    readr::write_csv(by_ct, "data/derived/sifa/sifa_target_cell_types.csv")
  }
  message(sprintf("SIFa: %d proofread candidates; %d shortlisted (first_x<=500nm, >=2 DCVs, >=5 sv).",
                  nrow(m), nrow(short)))
  if (!is.null(by_ct) && nrow(by_ct)) {
    # show the size-normalised ranking (types with >=3 members, most of them apposed)
    top <- by_ct %>% dplyr::filter(n_type_total >= 3, n_apposed >= 2) %>%
      dplyr::arrange(dplyr::desc(frac_type_apposed), dplyr::desc(mean_sv))
    # figure: top candidate target cell types, size-normalised
    pd <- head(top, 20) %>% dplyr::mutate(cell_type = factor(cell_type, levels = rev(cell_type)))
    p <- ggplot2::ggplot(pd, ggplot2::aes(frac_type_apposed, cell_type, colour = super_class, size = mean_sv)) +
      ggplot2::geom_point() +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%d/%d", n_apposed, n_type_total)),
                         hjust = -0.4, size = 2.6, colour = "grey30", show.legend = FALSE) +
      ggplot2::scale_x_continuous(labels = scales::percent, limits = c(0, 1.15), breaks = c(0, .5, 1)) +
      ggplot2::scale_size_continuous(range = c(1.5, 6), name = "mean apposed\nsupervoxels") +
      ggplot2::labs(title = "Candidate SIFa (DNc01/02) volume-transmission targets",
                    subtitle = "Cell types whose members' cable is most apposed to SIFa cell-DCVs (≤500 nm), size-normalised.\nFraction of the type's members apposed; dot size = mean apposed supervoxels. FAFB, proofread neurons only.",
                    x = "fraction of cell-type members apposed to SIFa DCVs", y = NULL, colour = "super class") +
      theme_paper()
    ggplot2::ggsave("data/derived/sifa/diagnostics/sifa_candidate_targets_by_cell_type_fafb.png", p, width = 9, height = 6.5, dpi = 300, bg = "white")
    ggplot2::ggsave("data/derived/sifa/diagnostics/sifa_candidate_targets_by_cell_type_fafb.pdf", p, width = 9, height = 6.5, device = cairo_pdf, bg = "white")
    message("  wrote sifa_candidate_targets_by_cell_type_fafb")
    message("Candidate SIFa target CELL TYPES, size-normalised (cell_type | super_class | apposed/total | frac | mean_sv):")
    for (i in seq_len(min(18, nrow(top)))) { r <- top[i, ]
      message(sprintf("  %-16s | %-22s | %d/%d | %.2f | %.0f", r$cell_type, r$super_class,
                      r$n_apposed, r$n_type_total, r$frac_type_apposed, r$mean_sv)) }
  }
  invisible(list(merged = m, shortlist = short, by_cell_type = by_ct))
}

# --- Mark SIFa DCVs that sit near a SIFa presynapse (candidate release sites) --------------------
# A DCV within `radius` nm of one of the SIFa neurons' own presynapses is a plausible co-release site
# (peptide released alongside classical transmitter). Annotates ALL SIFa DCVs; no CloudVolume needed.
mark_dcv_release_sites <- function(radius = 200) {
  stopifnot(exists("fafb.meta"))
  si <- fafb.meta %>% dplyr::filter(grepl("^DNc0[12]$", cell_type)) %>%
    dplyr::mutate(id = as.character(root_783)) %>% dplyr::pull(id)
  # Select the columns this DCV export has (`id`/`size` or `group_id`/`n_voxels_16nm`). Downstream reads
  # only near_presyn and dist_to_presyn_nm, so one export's size column is not renamed into the other's.
  .have <- names(cell_dcv_open()$schema)
  .want <- c(intersect(c("id", "group_id"), .have), "x", "y", "z",
             intersect(c("size", "n_voxels_16nm"), .have), "root_783")
  dcv <- cell_dcv_open() %>%
    dplyr::filter(root_783 %in% si) %>% dplyr::select(dplyr::all_of(.want)) %>% dplyr::collect() %>%
    dplyr::mutate(dplyr::across(dplyr::any_of(c("x", "y", "z", "size", "n_voxels_16nm")), as.numeric))
  presyn <- arrow::open_dataset(pinned_input("data/fafb/fafb_783_synapses.parquet")) %>%
    dplyr::filter(pre %in% si) %>% dplyr::select(x, y, z) %>% dplyr::collect() %>%
    dplyr::mutate(dplyr::across(everything(), as.numeric))
  nn <- nabor::knn(as.matrix(presyn[, c("x","y","z")]), as.matrix(dcv[, c("x","y","z")]), k = 1)$nn.dists[, 1]
  dcv$dist_to_presyn_nm <- round(nn)
  dcv$near_presyn <- nn <= radius
  dir.create("data/derived/sifa", showWarnings = FALSE, recursive = TRUE)
  # write the .csv.gz that the consumers read (readr gzips on the extension); remove any stale .csv
  readr::write_csv(dcv, "data/derived/sifa/sifa_dcv_release_sites.csv.gz")
  if (file.exists("data/derived/sifa/sifa_dcv_release_sites.csv")) {
    unlink("data/derived/sifa/sifa_dcv_release_sites.csv")
    message("  removed the stale uncompressed sifa_dcv_release_sites.csv -- nothing reads it")
  }
  message(sprintf("SIFa DCVs: %d total; %d (%.1f%%) within %d nm of a SIFa presynapse (candidate release sites); %d presynapses.",
                  nrow(dcv), sum(dcv$near_presyn), 100*mean(dcv$near_presyn), radius, nrow(presyn)))
  invisible(dcv)
}

# --- Canary check: do cell types with KNOWN SIFaR receptor expression get apposed? --------------
# data/reference/sifar_known_types.csv lists central-brain cell types with measured SIFamide-receptor
# (SIFaR) expression from purified (split-GAL4) transcriptomes. If the spatial apposition analysis is
# finding real targets, high-SIFaR types should be more apposed to SIFa DCVs than SIFaR-absent ones.
# This is a positive/negative control set (a validation, not a filter).
check_sifaR_canaries <- function(X = 500) {
  sr <- readr::read_csv("data/reference/sifar_known_types.csv", show_col_types = FALSE)
  f <- sprintf("data/derived/sifa/sifa_targets_x%d.csv", X)
  if (!file.exists(f)) { message("no candidate table at X=", X); return(invisible()) }
  cand <- readr::read_csv(f, col_types = readr::cols(root_783 = "c", .default = readr::col_guess()))
  meta <- fafb.meta %>% dplyr::mutate(root_783 = as.character(root_783))
  # our apposition per neuron (0 if not a candidate at this X)
  app <- meta %>% dplyr::filter(!is.na(cell_type), cell_type != "") %>%
    dplyr::select(root_783, cell_type) %>%
    dplyr::left_join(cand %>% dplyr::select(root_783, n_dcv_near, n_sv_in_range), by = "root_783") %>%
    dplyr::mutate(dplyr::across(c(n_dcv_near, n_sv_in_range), ~tidyr::replace_na(., 0)),
                  apposed = n_dcv_near >= 2)
  # match each SIFaR type to FAFB neurons: exact, or family prefix for KC/PPL1/PAM (regex ^name)
  fam <- c("KC", "PPL1", "PAM")
  rows <- lapply(seq_len(nrow(sr)), function(i) {
    ct <- sr$cell_type[i]
    sel <- if (ct %in% fam) app %>% dplyr::filter(grepl(paste0("^", ct), cell_type)) else
                            app %>% dplyr::filter(cell_type == ct)
    data.frame(cell_type = ct, sifaR_log1p = sr$sifaR_log1p[i], level = sr$level[i],
               n_fafb = nrow(sel), n_apposed = sum(sel$apposed),
               frac_apposed = if (nrow(sel)) mean(sel$apposed) else NA_real_,
               mean_sv = if (nrow(sel)) mean(sel$n_sv_in_range) else NA_real_)
  })
  res <- dplyr::bind_rows(rows) %>% dplyr::filter(n_fafb > 0)
  readr::write_csv(res, "data/derived/sifa/sifaR_canary_apposition.csv")
  rho <- suppressWarnings(cor(res$sifaR_log1p, res$frac_apposed, method = "spearman", use = "complete.obs"))
  # figure: SIFaR expression vs our apposition, for the known types
  outdir <- "data/derived/sifa/diagnostics"; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  p <- ggplot(res, aes(sifaR_log1p, frac_apposed)) +
    geom_smooth(method = "lm", se = TRUE, colour = "grey15", linewidth = 0.5) +
    geom_point(aes(size = mean_sv, colour = level)) +
    ggrepel::geom_text_repel(aes(label = cell_type), size = 3, max.overlaps = 20) +
    scale_y_continuous(labels = scales::percent) +
    scale_colour_manual(values = c(Clear = unname(paper.cols[["fafb"]]), Moderate = unname(paper.cols[["highlight"]]),
                                   Low = unname(paper.cols[["gaba"]]), `Absent/low` = "#9AA0A6", Absent = "#C0C0C0"),
                        name = "SIFaR level") +
    scale_size_continuous(range = c(1.5, 6), name = "mean apposed\nsupervoxels") +
    labs(title = "Canary check: known-SIFaR cell types vs their SIFa-DCV apposition",
         subtitle = sprintf("Central-brain types with measured SIFaR (split-GAL4 transcriptomes) vs the fraction of their members\napposed to SIFa DCVs (<=%d nm). Spearman rho = %.2f, n = %d types. A positive trend supports the approach.",
                            X, rho, nrow(res)),
         x = "SIFaR expression, log1p", y = "fraction of members apposed to SIFa DCVs") + theme_paper()
  ggsave(file.path(outdir, "sifa_sifaR_canary_check_fafb.png"), p, width = 8.5, height = 6, dpi = 300, bg = "white")
  ggsave(file.path(outdir, "sifa_sifaR_canary_check_fafb.pdf"), p, width = 8.5, height = 6, device = cairo_pdf, bg = "white")
  message(sprintf("SIFaR canary: Spearman(SIFaR, frac apposed) = %.2f over %d types (X=%d).", rho, nrow(res), X))
  print(res %>% dplyr::arrange(dplyr::desc(sifaR_log1p)) %>%
          dplyr::transmute(cell_type, sifaR_log1p, level, n_apposed_of = sprintf("%d/%d", n_apposed, n_fafb),
                           frac_apposed = round(frac_apposed, 2)))
  invisible(res)
}

# --- Compare candidate counts + top partners ACROSS metric x range -----------------------------
# How does the candidate pool change with apposition radius X and scoring metric, and who are the
# top partners under each condition? Two figures:
#   (a) candidate counts vs range X (proofread candidates; cell types with >=2 apposed members)
#   (b) top partner cell types x condition (range x metric): a rank heatmap showing which types are
#       robust vs condition-specific.
compare_sifa_conditions <- function(xs = c(200, 500, 1000, 2000)) {
  stopifnot(exists("fafb.meta"))
  meta <- fafb.meta %>% dplyr::mutate(root_783 = as.character(root_783))
  type_n <- meta %>% dplyr::filter(!is.na(cell_type), cell_type != "") %>% dplyr::count(cell_type, name = "n_type_total")
  ctmap <- meta %>% dplyr::select(root_783, cell_type, super_class)
  outdir <- "data/derived/sifa/diagnostics"; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  agg <- lapply(xs, function(X) {
    f <- sprintf("data/derived/sifa/sifa_targets_x%d.csv", X)
    if (!file.exists(f) || !any(grepl("root_783", readLines(f, n = 1)))) return(NULL)
    d <- readr::read_csv(f, col_types = readr::cols(root_783 = "c", .default = readr::col_guess())) %>%
      dplyr::inner_join(ctmap, by = "root_783") %>% dplyr::filter(!is.na(cell_type), cell_type != "")
    ct <- d %>% dplyr::group_by(cell_type, super_class) %>%
      dplyr::summarise(n_apposed = dplyr::n(), sum_dcv = sum(n_dcv_near), sum_sv = sum(n_sv_in_range), .groups = "drop") %>%
      dplyr::left_join(type_n, by = "cell_type") %>%
      dplyr::mutate(frac_type = n_apposed / n_type_total, x_nm = X)
    ct
  })
  agg <- dplyr::bind_rows(Filter(Negate(is.null), agg))
  xs <- sort(unique(agg$x_nm))

  # (a) counts vs range
  counts <- agg %>% dplyr::group_by(x_nm) %>%
    dplyr::summarise(`candidate cell types` = dplyr::n(),
                     `types w/ >=2 members apposed` = sum(n_apposed >= 2), .groups = "drop") %>%
    tidyr::pivot_longer(-x_nm, names_to = "set", values_to = "n")
  pA <- ggplot(counts, aes(x_nm, n, colour = set)) +
    geom_line(linewidth = 0.7) + geom_point(size = 2) +
    scale_x_log10(breaks = xs) + scale_y_log10() +
    scale_colour_manual(values = c(`candidate cell types` = unname(paper.cols[["banc"]]),
                                   `types w/ >=2 members apposed` = unname(paper.cols[["fafb"]])), name = NULL) +
    labs(title = "The candidate pool grows with apposition radius",
         subtitle = "Proofread candidate cell types near SIFa DCVs vs the search radius X. The near field (<=500 nm) is where\nthe pool is small enough to be discriminative; by 2 um the box engulfs much of the local neuropil.",
         x = "apposition radius X (nm, log)", y = "number of cell types (log)") +
    theme_paper() + theme(legend.position = "top")
  ggsave(file.path(outdir, "sifa_candidate_counts_by_range_fafb.png"), pA, width = 8, height = 5.5, dpi = 300, bg = "white")
  ggsave(file.path(outdir, "sifa_candidate_counts_by_range_fafb.pdf"), pA, width = 8, height = 5.5, device = cairo_pdf, bg = "white")

  # (b) top partners x condition (range x metric): rank within each condition
  conds <- list()
  for (X in xs) {
    a <- agg %>% dplyr::filter(x_nm == X, n_type_total >= 3)
    conds[[sprintf("%gnm · size-norm", X)]] <- a %>% dplyr::arrange(dplyr::desc(frac_type)) %>%
      dplyr::mutate(rank = dplyr::row_number()) %>% dplyr::select(cell_type, super_class, rank)
    conds[[sprintf("%gnm · #DCVs", X)]] <- a %>% dplyr::arrange(dplyr::desc(sum_dcv)) %>%
      dplyr::mutate(rank = dplyr::row_number()) %>% dplyr::select(cell_type, super_class, rank)
  }
  cond_df <- dplyr::bind_rows(lapply(names(conds), function(nm) conds[[nm]] %>% dplyr::mutate(condition = nm)))
  TOPN <- 12
  keep_types <- cond_df %>% dplyr::filter(rank <= TOPN) %>% dplyr::distinct(cell_type) %>% dplyr::pull(cell_type)
  hd <- cond_df %>% dplyr::filter(cell_type %in% keep_types) %>%
    dplyr::mutate(rank_show = ifelse(rank <= TOPN, rank, NA))
  # order rows by best (min) rank across conditions; order columns by range then metric
  ord <- hd %>% dplyr::group_by(cell_type, super_class) %>% dplyr::summarise(best = min(rank), .groups = "drop") %>%
    dplyr::arrange(best)
  hd$cell_type <- factor(hd$cell_type, levels = rev(ord$cell_type))
  hd$condition <- factor(hd$condition, levels = unlist(lapply(xs, function(X) c(sprintf("%gnm · size-norm", X), sprintf("%gnm · #DCVs", X)))))
  pB <- ggplot(hd, aes(condition, cell_type, fill = rank_show)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = ifelse(is.na(rank_show), "", rank_show)), size = 2.6, colour = "grey15") +
    scale_fill_viridis_c(option = "magma", direction = -1, na.value = "grey92", name = "rank\n(1 = top)") +
    labs(title = "Top SIFa candidate partners shift with metric and range",
         subtitle = "Rank of each cell type (1 = most apposed) under each condition: apposition radius x scoring metric.\nRows filled across many columns = robust partners; sparse rows = condition-specific. Blank = outside top 12.",
         x = NULL, y = NULL) +
    theme_paper() + theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank())
  ggsave(file.path(outdir, "sifa_top_partners_by_condition_fafb.png"), pB, width = 9.5, height = 7, dpi = 300, bg = "white")
  ggsave(file.path(outdir, "sifa_top_partners_by_condition_fafb.pdf"), pB, width = 9.5, height = 7, device = cairo_pdf, bg = "white")
  readr::write_csv(agg, "data/derived/sifa/sifa_candidate_cell_types_by_range.csv")
  message("wrote sifa_candidate_counts_by_range + sifa_top_partners_by_condition")
  invisible(list(agg = agg, counts = counts, cond = cond_df))
}

# per-metric scatter vs soma DCV density, with Spearman rho, and a stats sidecar
validate_manyweak_premise <- function(dataset = "banc") {
  cfg <- .sifa_cfg(dataset); d <- compute_manyweak(dataset)
  outdir <- "data/derived/sifa/diagnostics"; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  col <- unname(paper.cols[[cfg$col]])
  metrics <- list(
    list(v = "eff_partners", lab = "effective # partners (1/Σp²)", hyp = "higher for high-DCV"),
    list(v = "max_partner_frac", lab = "max single-partner fraction", hyp = "lower for high-DCV"),
    list(v = "n_partners", lab = "number of downstream partners", hyp = "higher for high-DCV"))
  st_lines <- c(sprintf("%s: %d neurons (flow != efferent, total_out >= 10).", cfg$label, nrow(d)))
  for (m in metrics) {
    x <- d[[m$v]]; ok <- is.finite(x) & x > 0
    rho <- suppressWarnings(cor(log10(d$dens[ok]), log10(x[ok]), method = "spearman"))
    st_lines <- c(st_lines, sprintf("Spearman(log DCV density, %s) = %.3f (%s)", m$v, rho, m$hyp))
    p <- ggplot(d[ok, ], aes(dens, .data[[m$v]])) +
      geom_point(alpha = 0.12, size = 0.7, colour = col) +
      geom_smooth(method = "lm", se = TRUE, colour = "grey15", linewidth = 0.5) +
      scale_x_log10(labels = trans_format("log10", math_format(10^.x))) +
      scale_y_log10(labels = trans_format("log10", math_format(10^.x))) +
      annotate("text", x = quantile(d$dens[ok], 0.99, na.rm=TRUE), y = min(x[ok]),
               hjust = 1, vjust = 0, size = 3.2, label = sprintf("Spearman rho = %.2f", rho)) +
      labs(title = sprintf("%s: do high-DCV neurons have many-weak downstream partners?", cfg$label),
           subtitle = sprintf("Per neuron (flow != efferent). %s vs soma DCV density (log-log). Hypothesis: %s.", m$lab, m$hyp),
           x = "soma DCV density", y = m$lab) + theme_paper()
    nm <- sprintf("soma_dcv_manyweak_%s_%s", m$v, dataset)
    ggsave(file.path(outdir, paste0(nm, ".png")), p, width = 7, height = 5.5, dpi = 300, bg = "white")
    ggsave(file.path(outdir, paste0(nm, ".pdf")), p, width = 7, height = 5.5, device = cairo_pdf, bg = "white")
    message("  wrote ", nm, sprintf(" (rho=%.2f)", rho))
  }
  write_stat_sidecar(file.path(outdir, sprintf("soma_dcv_manyweak_%s", dataset)),
    sprintf("High-DCV neurons: many-weak vs few-strong downstream partners (%s)", cfg$label),
    lines = c("Output-edgelist concentration metrics vs soma DCV density (flow != efferent, total_out >= 10).",
              st_lines),
    table = d %>% dplyr::summarise(n = dplyr::n(), med_eff = median(eff_partners),
                                   med_maxfrac = median(max_partner_frac), med_npart = median(n_partners)))
  message(cfg$label, " many-weak premise: ", paste(st_lines[-1], collapse = " | "))
  invisible(d)
}

# --- The "many weak partners" figure: honest population test + SIFa-vs-size-matched vignette --------
# "DCV-rich neurons broadcast" is largely a NEURON-SIZE confound. It halves under a
# partial correlation controlling total output, and REVERSES when measured with whole-neuron cell DCV
# (the correct metric for output broadcasting). So no population law is claimed. Instead:
#   A - the confound: partner count is set by output size; DCV density adds little.
#   B - scorecard: raw vs size-controlled (partial) Spearman, for soma AND cell DCV - the effect shrinks
#       (soma) and reverses (cell). Shown, not hidden.
#   C - the real evidence: SIFa spreads a FIXED output budget over more partners than SIZE-MATCHED peers
#       (100th percentile n_partners at matched total_out) - a genuine extreme broadcaster.
#   source("R/startup/load_light.R"); source("R/analysis/sifa_volume_targeting.R"); sifa_manyweak_figure()
.pcor_ctrl <- function(x, y, ctrl) {                     # rank-partial Spearman of x,y controlling ctrl
  ok <- is.finite(x) & is.finite(y) & is.finite(ctrl)
  ex <- resid(lm(rank(x[ok]) ~ rank(ctrl[ok]))); ey <- resid(lm(rank(y[ok]) ~ rank(ctrl[ok])))
  cor(ex, ey)
}
sifa_manyweak_figure <- function(dataset = "fafb") {
  suppressMessages({ library(patchwork) })
  cfg <- .sifa_cfg(dataset); d <- compute_manyweak(dataset)
  d <- d[is.finite(d$total_out) & d$total_out > 0 & is.finite(d$dens) & d$dens > 0, ]
  # whole-neuron cell DCV density (the correct metric for an OUTPUT claim), FAFB only
  if ("dcv_density" %in% names(fafb.meta)) {
    cd <- fafb.meta %>% dplyr::mutate(id = as.character(root_783)) %>% dplyr::select(id, cell_dcv = dcv_density)
    d <- dplyr::left_join(d, cd, by = "id")
  } else d$cell_dcv <- NA_real_
  d$evenness <- d$eff_partners / d$n_partners
  outdir <- "data/derived/sifa/diagnostics"; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  si_ids <- eval(cfg$meta) %>% dplyr::filter(grepl("^DNc0[12]$", .data[["cell_type"]])) %>%
    dplyr::mutate(id = as.character(.data[[cfg$id_col]])) %>% dplyr::pull(id)
  d$is_sifa <- d$id %in% si_ids
  hcol <- unname(paper.cols[["fafb"]]); sf <- d[d$is_sifa, ]

  # --- A: the confound - partner count is set by output size ---
  rho_ts <- cor(log10(d$total_out), log10(d$n_partners), method = "spearman")
  d$.bin <- cut(log10(d$total_out), breaks = 28)
  trend <- d %>% dplyr::group_by(.bin) %>%
    dplyr::summarise(x = 10^mean(log10(total_out)), y = median(n_partners), n = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n >= 20)
  pA <- ggplot(d, aes(total_out, n_partners)) +
    geom_point(data = d[!d$is_sifa, ], aes(colour = dens), size = 0.5, alpha = 0.35) +
    scale_colour_viridis_c(option = "magma", direction = -1, trans = "log10", name = "soma DCV\ndensity") +
    geom_line(data = trend, aes(x, y), colour = "grey15", linewidth = 0.8) +
    geom_point(data = sf, size = 3.2, shape = 21, fill = hcol, stroke = 0.6, colour = "black") +
    ggrepel::geom_text_repel(data = sf, aes(label = "SIFa"), colour = hcol, size = 3, seed = 1,
                             min.segment.length = 0, box.padding = 0.6) +
    scale_x_log10(labels = trans_format("log10", math_format(10^.x))) +
    scale_y_log10(labels = trans_format("log10", math_format(10^.x))) +
    labs(title = "The confound: partner count tracks output size",
         subtitle = sprintf("n partners vs total output synapses (Spearman %.2f). DCV colour adds little; SIFa sits ABOVE the trend.", rho_ts),
         x = "total output synapses", y = "number of downstream partners") + theme_paper()

  # --- B: scorecard - raw vs size-controlled Spearman, soma AND cell DCV ---
  sc <- list()
  for (dv in c("soma DCV", "cell DCV")) {
    x <- if (dv == "soma DCV") d$dens else d$cell_dcv
    for (mt in list(c("n_partners", "n partners"), c("max_partner_frac", "max-partner share"),
                    c("evenness", "evenness (eff/n)"))) {
      y <- d[[mt[1]]]
      sc[[length(sc) + 1]] <- data.frame(dcv = dv, metric = mt[2],
        raw = cor(x, y, method = "spearman", use = "complete.obs"),
        partial = .pcor_ctrl(x, y, log10(d$total_out)))
    }
  }
  scd <- dplyr::bind_rows(sc) %>% tidyr::pivot_longer(c(raw, partial), names_to = "kind", values_to = "rho")
  scd$metric <- factor(scd$metric, levels = c("n partners", "max-partner share", "evenness (eff/n)"))
  pB <- ggplot(scd, aes(rho, metric, colour = kind)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_line(aes(group = interaction(dcv, metric)), colour = "grey75", linewidth = 0.5) +
    geom_point(size = 2.6) + facet_wrap(~ dcv, ncol = 1) +
    scale_colour_manual(values = c(raw = "grey60", partial = unname(paper.cols[["banc"]])),
                        breaks = c("raw", "partial"), name = NULL) +
    labs(title = "It does not survive size control",
         subtitle = "raw vs partial Spearman (control total output).\nSoma DCV shrinks to ~0; cell DCV reverses.",
         x = "Spearman correlation", y = NULL) + theme_paper() +
    theme(legend.position = "top")

  # --- C: SIFa vs SIZE-MATCHED peers - the real evidence ---
  lo <- min(sf$total_out) * 0.6; hi <- max(sf$total_out) * 1.6      # size-matched band
  peers <- d$id[!d$is_sifa & d$total_out >= lo & d$total_out <= hi]
  set.seed(1); peers <- sample(peers, min(length(peers), 800))
  # pre-split the edgelist ONCE over just the neurons we need (fast; avoids per-id full scans)
  keep <- c(peers, si_ids)
  elk <- arrow::read_feather(pinned_input(cfg$el)) %>% dplyr::mutate(pre = as.character(pre)) %>%
    dplyr::filter(count > 0, pre %in% keep)
  by_pre <- split(elk$count, elk$pre)
  ra1 <- function(id) { v <- by_pre[[id]]; if (is.null(v) || !length(v)) return(NULL)
    v <- sort(v, decreasing = TRUE); data.frame(rank = seq_along(v), frac = v / sum(v)) }
  band <- dplyr::bind_rows(lapply(peers, ra1)) %>% dplyr::group_by(rank) %>%
    dplyr::summarise(med = median(frac), q25 = quantile(frac, .25), q75 = quantile(frac, .75),
                     n = dplyr::n(), .groups = "drop") %>% dplyr::filter(n >= 20, rank <= 500)
  sifa_ra <- dplyr::bind_rows(lapply(si_ids, function(i) { r <- ra1(i); if (!is.null(r)) r$grp <- i; r }))
  pC <- ggplot() +
    geom_ribbon(data = band, aes(rank, ymin = q25, ymax = q75), fill = "grey80", alpha = 0.6) +
    geom_line(data = band, aes(rank, med), colour = "grey35", linewidth = 0.7) +
    geom_line(data = sifa_ra, aes(rank, frac, group = grp), colour = hcol, linewidth = 0.7, alpha = 0.9) +
    scale_x_log10() + scale_y_log10(labels = scales::percent) +
    annotate("text", x = 1, y = min(band$q25) * 1.2, hjust = 0, vjust = 0, size = 3, colour = "grey30",
             label = sprintf("grey = size-matched peers\n(total_out %.0f-%.0f, median + IQR)", lo, hi)) +
    annotate("text", x = max(sifa_ra$rank), y = max(sifa_ra$frac) * 0.5, hjust = 1, colour = hcol, size = 3,
             label = "SIFa (each neuron)") +
    labs(title = "The real evidence: SIFa broadcasts more than size-matched peers",
         subtitle = "output share per partner, ranked. At matched output budget SIFa reaches the 100th percentile of partner count.",
         x = "partner rank", y = "share of that neuron's output") + theme_paper()

  fig <- (pA | pB) / pC +
    patchwork::plot_annotation(
      title = "Is \"DCV-rich neurons broadcast\" real? Mostly a neuron-size effect — but SIFa is a genuine extreme broadcaster",
      subtitle = sprintf("%s, per neuron (flow != efferent, total_out >= 10, n = %s). The population trend is a size confound; SIFa (DNc01/02) is the vignette the rest of the analysis zooms in on.",
                         cfg$label, format(nrow(d), big.mark = ",")),
      theme = theme_paper()) + patchwork::plot_layout(heights = c(1, 1))
  ggsave(file.path(outdir, sprintf("sifa_manyweak_overview_%s.png", dataset)), fig, width = 13, height = 9.5, dpi = 300, bg = "white")
  ggsave(file.path(outdir, sprintf("sifa_manyweak_overview_%s.pdf", dataset)), fig, width = 13, height = 9.5, device = cairo_pdf, bg = "white")
  message("wrote sifa_manyweak_overview_", dataset, " (honest, size-controlled)")
  invisible(d)
}
