# --- Numbers once PARSED from the stats sidecars of panels that are on no page (2026-10-25) ---
# Sourced by R/text/numbers.R (local = TRUE). ASB: "Calculations for dynamic numbers of the gdoc
# should be consolidated as far as possible into numbers.R." Each helper below computes, from the
# data its panel's producer reads, a value numbers.R used to grep out of that panel's
# `*_stats.txt`, so the panel can retire without taking the number with it (they retired 2026-10-25). The producer is named
# on each helper; where a producer's compute function is PURE it is evaluated from the producer
# file itself (one implementation), otherwise the few lines are reimplemented here.
# EVERY MISSING INPUT WARNS AND RETURNS NA/NULL; the caller then SKIPS the row (numbers.R's
# carry-forward keeps the last value, loudly). Nothing here falls back to a sidecar.
# Defines functions only; no I/O happens at source time.

# Evaluate a producer file's DEFINITIONS into a fresh environment, skipping its top-level
# source() calls and `if (...)` blocks -- i.e. its startup re-source and any "run when called
# directly" build guard -- so loading a helper can never build or save a panel. Returns the env.
.np_defs_from <- function(path) {
  env <- new.env(parent = globalenv())
  if (!file.exists(path)) {
    warning("numbers.R: producer ", path, " ABSENT -- its numbers are SKIPPED.", call. = FALSE)
    return(NULL)
  }
  for (e in parse(path, keep.source = FALSE)) {
    if (is.call(e) && (identical(e[[1]], as.name("source")) || identical(e[[1]], as.name("if")))) next
    eval(e, env)
  }
  env
}
.np_missing <- function(paths, what) {
  absent <- paths[!file.exists(paths)]
  if (length(absent))
    warning("numbers.R: ", paste(absent, collapse = ", "), " ABSENT -- ", what, " SKIPPED.", call. = FALSE)
  length(absent) > 0
}

# ---- cx_np_expr_dcv_rho: Allen CX type-II types, detection fraction vs median soma DCV DENSITY ---
# Producer was R/figures/panels_allen_cx_np_expression.R build_allen_cx_np_panel(), deleted with its
# panel on 2026-10-25 (git history); this is now the only implementation. Same inputs, same
# join: x = fraction of the type's cells with >= 1 read of >= 1 curated neuropeptide gene
# (np_celltype_peptide_fraction.csv, arm CX), for labels that also carry a census (non-machinery)
# row; y = median soma_dcv_density of the FAFB neurons of the label's member types ("FB6E, FB7E"
# pools both; a trailing "*" is the atlas's uncertain-call mark), soma_dcv_density > 0.
# DENSITY, not the count the retired panel drew (ASB 2026-10-25; house rule: transcriptomics
# comparisons use density, since cp10k is a concentration).
.cx_np_rho <- function() {
  cx_ex <- "data/single_cell/allen_cx_typeII_np_expression.csv"
  cx_fr <- "data/derived/single_cell/np_celltype_peptide_fraction.csv"
  if (.np_missing(c(cx_ex, cx_fr), "cx_np_expr_dcv_rho")) return(NA_real_)
  if (!exists("fafb.meta")) { warning("numbers.R: fafb.meta absent -- cx_np_expr_dcv_rho SKIPPED.", call. = FALSE); return(NA_real_) }
  cx_mach <- c("amon", "svr", "Phm", "Pal1", "Pal2", "Cadps", "7B2", "dimm", "CrebA", "IA-2")   # = CX_MACH
  lab <- .rd_csv(cx_ex, show_col_types = FALSE) |>
    dplyr::filter(grouping == "cell_type", cell_type != "Vmat/VAChT", !gene %in% cx_mach) |>
    dplyr::pull(cell_type) |> unique()
  fr <- .rd_csv(cx_fr, show_col_types = FALSE) |>
    dplyr::filter(arm == "CX", cell_type %in% lab) |>
    dplyr::select(cell_type, np = frac_any_peptide)
  fr$f_dcv <- vapply(fr$cell_type, function(l) {
    mem <- trimws(strsplit(trimws(gsub("[*]$", "", l)), ",")[[1]])      # = .cx_members()
    d <- fafb.meta[fafb.meta$cell_type %in% mem & is.finite(fafb.meta$soma_dcv_density) &
                     fafb.meta$soma_dcv_density > 0, , drop = FALSE]
    if (!nrow(d)) NA_real_ else stats::median(d$soma_dcv_density, na.rm = TRUE)
  }, numeric(1))
  fr <- fr[is.finite(fr$f_dcv), , drop = FALSE]
  if (nrow(fr) < 5) {
    warning("numbers.R: only ", nrow(fr), " CX types match FAFB -- cx_np_expr_dcv_rho SKIPPED.", call. = FALSE)
    return(NA_real_)
  }
  round(unname(suppressWarnings(stats::cor(fr$np, fr$f_dcv, method = "spearman"))), 3)
}

# ---- np_<transmitter>_frac: amon-positive fraction per transmitter class, Allen adult brain -----
# Producer: R/figures/panels_transmitter_peptide_crossvalidation.R. Its .tx_transmitter_fractions()
# is pure (reads the two Allen per-cell caches, returns the class table), so it is evaluated from
# the producer file itself. Returns data.frame(transmitter, marker, sc_frac_ds) or NULL.
.tx_np_fractions <- function() {
  env <- .np_defs_from("R/figures/panels_transmitter_peptide_crossvalidation.R")
  if (is.null(env) || !exists(".tx_transmitter_fractions", envir = env, inherits = FALSE)) {
    warning("numbers.R: .tx_transmitter_fractions() not defined by its producer -- np_<transmitter>_frac SKIPPED.", call. = FALSE)
    return(NULL)
  }
  if (.np_missing(c(env$DET_CACHE, env$EXPR_CACHE), "np_<transmitter>_frac")) return(NULL)
  tx <- tryCatch(env$.tx_transmitter_fractions()$classes, error = function(e) {
    warning("numbers.R: .tx_transmitter_fractions() failed (", conditionMessage(e),
            ") -- np_<transmitter>_frac SKIPPED.", call. = FALSE); NULL })
  if (is.null(tx)) return(NULL)
  data.frame(transmitter = tx$transmitter, marker = tx$marker, sc_frac_ds = tx$frac_any_peptide_ds)
}

# ---- mb_arm_rho, mb_aso_types_*: Aso et al. 2019 mushroom-body arm --------------------------------
# Producer: R/figures/panels_mb_np_expression.R. mb_np_expression_data() is pure; evaluated from the
# producer file. Returns list(d, n_sorted) or NULL; cached per run (two blocks read it).
.mb_arm <- local({
  memo <- NULL
  function() {
    if (!is.null(memo)) return(memo)
    env <- .np_defs_from("R/figures/panels_mb_np_expression.R")
    if (is.null(env)) return(NULL)
    if (!exists("fafb.meta")) { warning("numbers.R: fafb.meta absent -- MB-arm rows SKIPPED.", call. = FALSE); return(NULL) }
    d <- suppressMessages(env$mb_np_expression_data())   # warns and returns NULL on a missing input
    if (is.null(d) || nrow(d) < 5) {
      warning("numbers.R: the MB arm has fewer than five usable types -- its rows are SKIPPED.", call. = FALSE)
      return(NULL)
    }
    memo <<- list(d = d, n_sorted = nrow(.rd_csv(env$MB_EXPR, show_col_types = FALSE)))
    memo
  }
})

# ---- dcv_group_*: hemilineage / transmitter x vesicle-profile family (BANC cell types) -------------
# Producers: R/analysis/dcv_group_peptide_lists.R (HANDLE 1a) and R/analysis/nt_x_dcv_family.R
# (Test 1, which HANDLE 1b reuses). Both read data/derived/dcv_appearance/nt_x_dcv_family_banc.csv (written by
# nt_x_dcv_family.R) and the family signature table. The statistics are deterministic except the
# NT permutation p, which is re-run exactly as nt_x_dcv_family.R does: set.seed(42), then B = 20,000
# label permutations, no RNG draw in between -- so it reproduces the recorded p, not a fresh one.
# The global RNG state is restored afterwards so no later row in numbers.R is perturbed.
.dcv_group_bridge <- function() {
  fam_csv <- "data/derived/dcv_appearance/nt_x_dcv_family_banc.csv"
  sig_csv <- "data/derived/dcv_appearance/dcv_profile_groups_signatures_bilateral300v_sol085.csv"
  if (.np_missing(c(fam_csv, sig_csv), "dcv_group_* rows")) return(NULL)
  per_type <- .rd_csv(fam_csv, show_col_types = FALSE)
  sig      <- .rd_csv(sig_csv, show_col_types = FALSE)
  pocket   <- sig$profile_group[sig$n_types < 5]          # merge-artefact pocket family, excluded
  chisq_stat <- function(a, b) suppressWarnings(chisq.test(table(a, b), correct = FALSE)$statistic)
  cramer <- function(x2, a, b) sqrt(as.numeric(x2) / (length(a) * (min(dplyr::n_distinct(a), dplyr::n_distinct(b)) - 1)))
  # HANDLE 1a: placeholders are not hemilineages; only hemilineages with >= 2 types constrain it
  ht <- per_type[!per_type$profile_group %in% pocket & !is.na(per_type$hemilineage) &
                   !per_type$hemilineage %in% c("TBD", "putative_primary"), , drop = FALSE]
  hc <- table(ht$hemilineage)
  ht2 <- ht[ht$hemilineage %in% names(hc)[hc >= 2], , drop = FALSE]
  v_hemi <- cramer(chisq_stat(ht2$hemilineage, ht2$profile_group), ht2$hemilineage, ht2$profile_group)
  # Test 1 / HANDLE 1b: dominant NT x family over every type with an NT call (pocket included)
  tt <- per_type[!is.na(per_type$dominant_nt), , drop = FALSE]
  x2_nt <- chisq_stat(tt$dominant_nt, tt$profile_group)
  v_nt  <- cramer(x2_nt, tt$dominant_nt, tt$profile_group)
  B <- 20000L
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
          else rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(42)
  perm <- replicate(B, chisq_stat(tt$dominant_nt, sample(tt$profile_group)))
  p_nt <- (sum(perm >= x2_nt) + 1) / (B + 1)
  list(v_hemi = round(v_hemi, 3), n_types = nrow(ht2), n_hemi = dplyr::n_distinct(ht2$hemilineage),
       v_nt = round(v_nt, 2), p_nt = round(p_nt, 4))
}

# ---- community_*_types_*: motor / neuroendocrine cell types per figure 2(k) community -------------
# Drawn until 2026-10-25 by R/figures/panels_appearance_cluster_identity.R .s12_count_panel() (retired), from the bank
# data/derived/dcv_appearance/cluster_identity_types.csv (O2 script figure5_cluster_identity.py). Returns
# c(focal = most types in one community, total) or c(NA, NA). Cross-checked against the stats
# bank's total, as the panel does; a disagreement means two producer runs and SKIPS the rows.

# ---- s1l_ol_column_*: left/right reproducibility of the FAFB visual-column DCV maps --------------
# Producer: R/figures/panels_ol_column_dcv.R. ol_column_dcv_table(write = FALSE) and .ol_lr_rho()
# are pure; evaluated from the producer file. Returns list(cell, soma, soma_den) of rho, NA where a
# model could not be built (the producer warns which input was missing).
.ol_column_lr <- function() {
  env <- .np_defs_from("R/figures/panels_ol_column_dcv.R")
  out <- list(cell = NA_real_, soma = NA_real_, soma_den = NA_real_)
  if (is.null(env)) return(out)
  tab <- env$ol_column_dcv_table(write = FALSE)
  if (is.null(tab)) return(out)
  r <- lapply(split(tab, tab$model), env$.ol_lr_rho)
  cm <- r[["cell model (whole arbor)"]] %||% r[["cell model (whole arbour)"]]  # US spelling since 2026-10-31; old sidecars carry the UK form
  # (the `sm <-` assignment below had been swallowed into the comment above by 7ffef318e, so numbers.R died
  # with "object 'sm' not found"; restored on its own line 2026-11-01)
  sm <- r[["soma model (cell body)"]]
  if (!is.null(cm)) out$cell <- unname(cm["rho"])
  if (!is.null(sm)) { out$soma <- unname(sm["rho"]); out$soma_den <- unname(sm["rho_den"]) }
  out
}

# ---- s8e_*: the pilot encoder's bilateral test, tight block --------------------------------------
# Drawn until 2026-10-25 by R/figures/panels_appearance_verification.R build_figure5_s10_encoder_lr(arm =
# "wide_ctx", block = "tight") (retired; git history), from O2 script pilot_lr_test.py's per-type rank table. Returns
# list(types, k, n) = types in the test, held-out types ranked top-1, held-out types; or NULL.
.pilot_lr_counts <- function(arm = "wide_ctx", block = "tight") {
  f <- sprintf("figures/figure_2/links/pilot_lr_similarity_%s_ranks.csv", arm)
  if (.np_missing(f, "s8e_* rows")) return(NULL)
  rk <- .rd_csv(f, show_col_types = FALSE, col_types = readr::cols(.default = "c"))
  rk <- rk[rk$block == block, , drop = FALSE]
  if (!nrow(rk)) { warning("numbers.R: block '", block, "' absent from ", f, " -- s8e_* SKIPPED.", call. = FALSE); return(NULL) }
  rep <- toupper(rk$is_report) %in% "TRUE"
  top <- as.numeric(rk$rank) == 1
  list(types = nrow(rk), k = sum(top & rep), n = sum(rep))
}
