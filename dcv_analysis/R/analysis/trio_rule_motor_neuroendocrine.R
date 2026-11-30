########################################################################
#### The processing-trio rule in MOTOR and NEUROENDOCRINE neurons     ####
########################################################################
# Percentage of motor and neuroendocrine neurons that are neuropeptidergic under the trio rule,
# in the central brain (Allen et al. 2026) and nerve cord (Cachero et al. 2026), beside the BANC EM
# measurement (ASB, 2026-09-21).
#
# Trio rule: >= 2 of amon (PC2 convertase), Pal2 (amidating enzyme), 7B2 (amon's chaperone)
# detected; derived in python/single_cell/three_region_rule_calibration.py. Quote the DEPTH-MATCHED (_ds) call:
# motor neurons are sequenced deeper than other neurons, and detection rises with library size.
# Each atlas's _ds columns are thinned to its OWN target depth (brain 1,071 UMI; cord 6,546 UMI,
# read off `depth_ok`), so never compare one atlas's absolute rate with the other's.
#
# Motor neurons: rhea & futsch & twit all detected (Nguyen et al. 2024 marker call, as in
# motor_neuron_peptides.py); neither atlas annotates them directly.
#
# Neuroendocrine neurons cannot be named in either transcriptome, so those rows are PROXIES
# (proxy = TRUE): dimm+/CrebA+ fate-marker cells, and in the cord hemilineage 27X (18%
# neurosecretory and 67% DCV-rich in BANC). The truly neurosecretory cord hemilineage, 00B, is
# absent from the Cachero atlas (do not substitute 00A: it has no neurosecretory cells). The Allen
# table has cluster ids only, so the brain's insulin-producing cells cannot be selected.
# The dimm x trio row gives enrichment and coverage at cell level, not a test.
#
#   Rscript R/analysis/trio_rule_motor_neuroendocrine.R
# Writes: data/derived/single_cell/trio_rule_motor_neuroendocrine.csv
suppressMessages({ library(dplyr); library(readr) })
source("R/startup/load_light.R")

OUT <- "data/derived/single_cell/trio_rule_motor_neuroendocrine.csv"
TRIO <- c("amon", "Pal2", "7B2")
MIN_AT_LEAST <- 2            # ">= 2 of 3" -- see the calibration script for why not 3
ALLEN_PERCELL  <- dcv_ext("allen_et_al_2026", "allen_percell_brain.csv.gz")
CACHERO_SCORES <- dcv_ext("cachero_et_al_2026", "cachero_percell_scores.csv.gz")
CACHERO_MOTOR  <- dcv_ext("cachero_et_al_2026", "motor_neuron_percell_cachero.csv.gz")

#' One output row: how often a rule fires inside a named group of cells.
#'
#' `deep` is the depth-matched subset; the _ds fractions are computed ON IT ONLY, because a
#' thinned call on a cell too shallow to thin does not exist (thin() excludes, never zeroes).
.grp <- function(atlas, region, group, sel, det, det_ds, deep, proxy = FALSE, note = "") {
  s <- sel & !is.na(sel)
  sd_ <- s & deep
  data.frame(atlas = atlas, region = region, group = group, proxy = proxy,
             n_cells = sum(s), n_cells_depth_matched = sum(sd_),
             frac_trio_raw        = if (sum(s))  mean(det$trio[s])      else NA_real_,
             frac_trio_ds         = if (sum(sd_)) mean(det_ds$trio[sd_]) else NA_real_,
             frac_amon_ds         = if (sum(sd_)) mean(det_ds$amon[sd_]) else NA_real_,
             frac_all3_ds         = if (sum(sd_)) mean(det_ds$all3[sd_]) else NA_real_,
             frac_dimm_ds         = if (sum(sd_)) mean(det_ds$dimm[sd_]) else NA_real_,
             frac_CrebA_ds        = if (sum(sd_)) mean(det_ds$CrebA[sd_]) else NA_real_,
             note = note, stringsAsFactors = FALSE)
}

#' Assemble the detection booleans a run needs, raw and thinned, from per-gene vectors.
.dets <- function(gv) {
  k <- vapply(TRIO, function(g) sum(gv[[g]]), numeric(1))   # force evaluation / NA guard
  stopifnot(all(is.finite(k)))
  n_hit <- Reduce(`+`, lapply(TRIO, function(g) as.integer(gv[[g]])))
  list(trio = n_hit >= MIN_AT_LEAST, all3 = n_hit == length(TRIO),
       amon = gv$amon, dimm = gv$dimm, CrebA = gv$CrebA)
}

rows <- list()

# ---- adult central brain (Allen et al. 2026) -------------------------------------------
# One file carries the motor call and every machinery gene as det_/ds_ booleans.
if (file.exists(ALLEN_PERCELL)) {
  pc <- readr::read_csv(ALLEN_PERCELL, show_col_types = FALSE, progress = FALSE)
  need <- c(paste0("det_", c(TRIO, "dimm", "CrebA", "rhea", "futsch", "twit")),
            paste0("ds_", c(TRIO, "dimm", "CrebA")))
  miss <- setdiff(need, names(pc))
  if (length(miss))
    stop("Allen per-cell table lacks ", paste(miss, collapse = ", "),
         " -- the brain arm is NOT built on a subset of the trio")
  gv_raw <- stats::setNames(lapply(c(TRIO, "dimm", "CrebA"),
                                   function(g) as.logical(pc[[paste0("det_", g)]])),
                            c(TRIO, "dimm", "CrebA"))
  gv_ds  <- stats::setNames(lapply(c(TRIO, "dimm", "CrebA"),
                                   function(g) as.logical(pc[[paste0("ds_", g)]])),
                            c(TRIO, "dimm", "CrebA"))
  d_raw <- .dets(gv_raw); d_ds <- .dets(gv_ds)
  deep <- as.logical(pc$depth_matched)
  motor <- as.logical(pc$det_rhea) & as.logical(pc$det_futsch) & as.logical(pc$det_twit)
  A <- "Allen et al. 2026"; R <- "central brain"
  rows <- c(rows, list(
    .grp(A, R, "all neurons", rep(TRUE, nrow(pc)), d_raw, d_ds, deep),
    .grp(A, R, "motor neurons", motor, d_raw, d_ds, deep,
         note = "rhea & futsch & twit (Nguyen et al. 2024)"),
    .grp(A, R, "non-motor neurons", !motor, d_raw, d_ds, deep),
    .grp(A, R, "dimm+ cells", gv_ds$dimm, d_raw, d_ds, deep, proxy = TRUE,
         note = "PROXY for neuroendocrine: a fate marker, not a cell-type call"),
    .grp(A, R, "dimm- cells", !gv_ds$dimm, d_raw, d_ds, deep, proxy = TRUE),
    .grp(A, R, "CrebA+ cells", gv_ds$CrebA, d_raw, d_ds, deep, proxy = TRUE,
         note = "PROXY for neuroendocrine: the second fate marker")))
  message(sprintf("Allen brain: %s cells, %s motor (%.1f%%), %s depth-matched",
                  format(nrow(pc), big.mark = ","), format(sum(motor), big.mark = ","),
                  100 * mean(motor), format(sum(deep), big.mark = ",")))
} else {
  warning("Allen per-cell table absent -- CENTRAL BRAIN ARM MISSING, not substituted",
          call. = FALSE)
}

# ---- pupal nerve cord (Cachero et al. 2026) --------------------------------------------
# The gene scores and the motor call are in different files with no cell id; both are written
# from the same loom in the same order, so they are joined BY POSITION. That join is only safe
# because hemilineage, stage and nUMI must agree on every row -- keep it a stop(), not a warning.
if (file.exists(CACHERO_SCORES) && file.exists(CACHERO_MOTOR)) {
  sc <- readr::read_csv(CACHERO_SCORES, show_col_types = FALSE, progress = FALSE)
  mn <- readr::read_csv(CACHERO_MOTOR, show_col_types = FALSE, progress = FALSE,
                        col_select = c("hemilineage", "stage", "mature", "nUMI",
                                       "is_motor_neuron")) %>%
    dplyr::filter(mature %in% c(TRUE, 1, "True"),
                  !hemilineage %in% c("NA", "nan", "", "Unclassified"), !is.na(hemilineage))
  ok <- nrow(mn) == nrow(sc) &&
    identical(as.character(mn$hemilineage), as.character(sc$hemilineage)) &&
    identical(as.character(mn$stage), as.character(sc$Stage)) &&
    isTRUE(all.equal(mn$nUMI, sc$nUMI))
  if (!ok)
    stop("motor-neuron table no longer aligns row-for-row with the per-cell score panel -- ",
         "re-run python/single_cell/motor_neuron_peptides.py and cachero_percell_scores.py together")
  need <- c(TRIO, "dimm", "CrebA", paste0(c(TRIO, "dimm", "CrebA"), "_ds"))
  miss <- setdiff(need, names(sc))
  if (length(miss))
    stop("Cachero score panel lacks ", paste(miss, collapse = ", "))
  # stored as log1p(cp10k) and log1p of the thinned counts, so "> 0" is "at least one read"
  gv_raw <- stats::setNames(lapply(c(TRIO, "dimm", "CrebA"), function(g) sc[[g]] > 0),
                            c(TRIO, "dimm", "CrebA"))
  gv_ds  <- stats::setNames(lapply(c(TRIO, "dimm", "CrebA"),
                                   function(g) sc[[paste0(g, "_ds")]] > 0),
                            c(TRIO, "dimm", "CrebA"))
  d_raw <- .dets(gv_raw); d_ds <- .dets(gv_ds)
  deep <- sc$depth_ok == 1
  motor <- as.logical(mn$is_motor_neuron)
  hl <- as.character(sc$hemilineage)
  A <- "Cachero et al. 2026"; R <- "nerve cord"
  rows <- c(rows, list(
    .grp(A, R, "all neurons", rep(TRUE, nrow(sc)), d_raw, d_ds, deep),
    .grp(A, R, "motor neurons", motor, d_raw, d_ds, deep,
         note = "rhea & futsch & twit (Nguyen et al. 2024)"),
    .grp(A, R, "non-motor neurons", !motor, d_raw, d_ds, deep),
    .grp(A, R, "dimm+ cells", gv_ds$dimm, d_raw, d_ds, deep, proxy = TRUE,
         note = "PROXY for neuroendocrine: a fate marker, not a cell-type call"),
    .grp(A, R, "dimm- cells", !gv_ds$dimm, d_raw, d_ds, deep, proxy = TRUE),
    .grp(A, R, "CrebA+ cells", gv_ds$CrebA, d_raw, d_ds, deep, proxy = TRUE,
         note = "PROXY for neuroendocrine: the second fate marker"),
    # the only anatomically matched neuroendocrine proxy in either atlas (enriched, not pure)
    .grp(A, R, "hemilineage 27X", hl == "27X", d_raw, d_ds, deep, proxy = TRUE,
         note = "PROXY for neuroendocrine: 18% neurosecretory and 67% DCV-rich in BANC")))
  message(sprintf("Cachero cord: %s cells, %s motor (%.1f%%), %s depth-matched, 27X n = %s",
                  format(nrow(sc), big.mark = ","), format(sum(motor), big.mark = ","),
                  100 * mean(motor), format(sum(deep), big.mark = ","),
                  format(sum(hl == "27X"), big.mark = ",")))
  # ---- THE SAME CORD ESTIMATE AT FIGURE 2(a)'S DEPTH --------------------------------------
  # Detection rates depend on depth: the same cells give very different rates at this atlas's
  # own target and at figure 2(a)'s much lower cross-atlas common depth. So the cord arm is also
  # re-thinned to the panel's depth, READ from cord_rule_transfer.csv so it cannot drift. Never
  # quote a percentage at one depth beside a panel bar computed at the other.
  .tf <- "data/derived/single_cell/cord_rule_transfer.csv"
  cd <- NA_real_
  if (file.exists(.tf)) {
    nz <- readr::read_csv(.tf, show_col_types = FALSE, progress = FALSE)$normalisation
    cd <- suppressWarnings(as.numeric(sub(".*thinned to ([0-9.]+) UMI.*", "\\1",
                                          grep("thinned", nz, value = TRUE)[1])))
  }
  if (!is.na(cd)) {
    set.seed(1)
    numi <- as.numeric(sc$nUMI)
    keep_cd <- numi >= cd
    gv_cd <- stats::setNames(lapply(c(TRIO, "dimm", "CrebA"), function(g) {
      # log1p(cp10k) -> cp10k -> raw counts -> binomial thinning to the common depth
      cnts <- round(expm1(sc[[g]]) * numi / 1e4)
      stats::rbinom(length(cnts), size = as.integer(pmax(cnts, 0)),
                    prob = ifelse(keep_cd, cd / pmax(numi, 1), 0)) > 0
    }), c(TRIO, "dimm", "CrebA"))
    d_cd <- .dets(gv_cd)
    for (gnm in list(c("all neurons", "all"), c("motor neurons", "motor"),
                     c("non-motor neurons", "nonmotor"), c("hemilineage 27X", "27X"))) {
      selv <- switch(gnm[2], all = rep(TRUE, nrow(sc)), motor = motor,
                     nonmotor = !motor, `27X` = hl == "27X")
      rows <- c(rows, list(.grp(A, paste0("nerve cord @ ", round(cd), " UMI"), gnm[1],
                                selv, d_cd, d_cd, keep_cd,
                                proxy = gnm[2] == "27X",
                                note = paste0("re-thinned to figure 2(a)'s cross-atlas ",
                                              "common depth of ", round(cd), " UMI"))))
    }
    message(sprintf("Cachero cord re-thinned to %d UMI: all %.1f%%, motor %.1f%%, 27X %.1f%% (%.0f%% of cells deep enough)",
                    round(cd), 100 * mean(d_cd$trio[keep_cd]),
                    100 * mean(d_cd$trio[motor & keep_cd]),
                    100 * mean(d_cd$trio[hl == "27X" & keep_cd]), 100 * mean(keep_cd)))
  }
  # The cord's target depth is the smallest nUMI with depth_ok == 1. It is NOT the 10th
  # percentile of this table's nUMI: the producer took its quantile over a wider set of cells.
  message(sprintf(paste("DEPTHS: Cachero target %.0f UMI (%.0f%% of cells deep enough; the",
                        "10th pct of this table's nUMI is %.0f, a DIFFERENT quantity);",
                        "figure 2(a) common depth %s UMI"),
                  min(as.numeric(sc$nUMI[sc$depth_ok == 1])),
                  100 * mean(sc$depth_ok == 1),
                  stats::quantile(as.numeric(sc$nUMI), 0.10, names = FALSE),
                  ifelse(is.na(cd), "unavailable", format(round(cd)))))

  # dimm against the trio rule (cell level, depth-matched): enrichment (trio rate in dimm+ vs
  # dimm-) AND coverage (dimm rate among trio+). A marker can be enriched yet cover few cells.
  # The columns are re-used for these four rates; the row's note says which is which.
  s <- deep
  cross <- data.frame(
    atlas = A, region = R, group = "dimm x trio (depth-matched)", proxy = TRUE,
    n_cells = sum(s), n_cells_depth_matched = sum(s),
    frac_trio_raw = mean(d_ds$trio[s & gv_ds$dimm]),
    frac_trio_ds  = mean(d_ds$trio[s & !gv_ds$dimm]),
    frac_amon_ds  = mean(gv_ds$dimm[s & d_ds$trio]),
    frac_all3_ds  = mean(gv_ds$dimm[s & !d_ds$trio]),
    frac_dimm_ds  = mean(gv_ds$dimm[s]), frac_CrebA_ds = mean(gv_ds$CrebA[s]),
    note = paste("columns re-used: frac_trio_raw = trio rate in dimm+, frac_trio_ds = in dimm-,",
                 "frac_amon_ds = dimm rate among trio+, frac_all3_ds = among trio-"),
    stringsAsFactors = FALSE)
  rows <- c(rows, list(cross))
} else {
  warning("Cachero per-cell tables absent -- NERVE CORD ARM MISSING, not substituted",
          call. = FALSE)
}

# ---- the EM measurement these estimates are compared against ---------------------------
# The EM is the reference (ASB): BANC rows computed here, in the same table, atlas = "BANC (EM)".
.rc <- dcv_rich_cut("banc"); thr <- .rc$cut   # cut on soma NP-DCV density
bx <- banc.dcv %>%
  dplyr::filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0,
                banc_region %in% c("central_brain", "ventral_nerve_cord")) %>%
  dplyr::mutate(reg = ifelse(banc_region == "central_brain", "central brain", "nerve cord"),
                ne = !is.na(cell_sub_class) & grepl("neurosecret", cell_sub_class),
                mo = !is.na(super_class) & super_class == "motor",
                rich = !is.na(.data[[.rc$col]]) & .data[[.rc$col]] > thr)
em <- dplyr::bind_rows(lapply(c("central brain", "nerve cord"), function(r) {
  y <- bx[bx$reg == r, ]
  dplyr::bind_rows(
    data.frame(group = "all neurons", n_cells = nrow(y), frac = mean(y$rich)),
    data.frame(group = "motor neurons", n_cells = sum(y$mo),
               frac = if (any(y$mo)) mean(y$rich[y$mo]) else NA_real_),
    data.frame(group = "neurosecretory cells", n_cells = sum(y$ne),
               frac = if (any(y$ne)) mean(y$rich[y$ne]) else NA_real_)) %>%
    dplyr::mutate(atlas = "BANC (EM)", region = r, proxy = FALSE,
                  n_cells_depth_matched = NA_integer_, frac_trio_raw = NA_real_,
                  frac_trio_ds = NA_real_, frac_amon_ds = NA_real_, frac_all3_ds = NA_real_,
                  frac_dimm_ds = NA_real_, frac_CrebA_ds = NA_real_,
                  note = "DCV-rich = per-neuron soma DCV density above the BANC threshold")
})) %>%
  dplyr::rename(frac_dcv_rich = frac)
rows <- c(rows, list(em))

out <- dplyr::bind_rows(rows)
if (!"frac_dcv_rich" %in% names(out)) out$frac_dcv_rich <- NA_real_
out <- out %>% dplyr::select(atlas, region, group, proxy, n_cells, n_cells_depth_matched,
                            frac_dcv_rich, frac_trio_raw, frac_trio_ds, frac_amon_ds,
                            frac_all3_ds, frac_dimm_ds, frac_CrebA_ds, note)
stopifnot(nrow(out) > 0)
readr::write_csv(out, OUT)
message("wrote ", OUT, " (", nrow(out), " rows)")
print(as.data.frame(out %>% dplyr::select(atlas, region, group, n_cells,
                                          n_cells_depth_matched, frac_dcv_rich, frac_trio_ds,
                                          frac_amon_ds, frac_dimm_ds, frac_CrebA_ds)),
      row.names = FALSE, digits = 3)
