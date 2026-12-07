# --- Antennal-lobe projection neurons: NP-DCV load at T-bars onto receptor neurons (Figure 3k, 3p; Figure S11j) ---------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` via add_row). Inputs: data/derived/al_glom_lr/class/
# (R/analysis/al_glom_lr_class.R), az_robust/ (R/analysis/al_pn_load_rn_az_robust.R), tbar_distance/
# (R/analysis/al_pn_load_tbar_dcv_distance.R) and glom_enrich/ (R/analysis/al_pn_load_glom_rn_enrich30.R). A missing table SKIPS its rows.
local({
  f2 <- function(x) sprintf("%.2f", x)
  sg <- function(v, d) sub("\\.$", "", trimws(formatC(signif(v, d), format = "fg", digits = d, flag = "#")))   # d significant figures, trailing zero kept
  interval <- function(lo, hi) {   # "lo-hi" with an en dash at two significant figures; three when two would print both ends
    # alike, or would print an end as 1.0 (no preference) although the interval excludes 1
    d <- if (sg(lo, 2) == sg(hi, 2) || ((lo > 1 || hi < 1) && "1.0" %in% c(sg(lo, 2), sg(hi, 2)))) 3 else 2
    list(text = paste0(sg(lo, d), "\u2013", sg(hi, d)),
         digits_words = if (d == 2) "two significant figures" else "three significant figures, because at two the two ends are the same or an end of an interval that excludes 1 is printed as 1.0")
  }
  put <- function(n, x, desc) df <<- add_row(df, n, x, desc = desc)
  one <- function(d, ...) { k <- Reduce(`&`, Map(function(col, val) d[[col]] == val, names(list(...)), list(...))); stopifnot(sum(k) == 1); d[k, ] }
  POP <- paste("antennal-lobe projection neurons (uniglomerular and multiglomerular) with at least 30 antennal-lobe synapse rows,",
               "dendritic T-bars with an identified partner")

  # Class-level fold (Figure 3k)
  fs <- file.path("data/derived/al_glom_lr/class", "al_glom_lr_class_variants.csv")
  if (!file.exists(fs)) warning("numbers_al_glom_lr: missing ", fs, " -- class-level rows skipped") else {
    v <- utils::read.csv(fs, stringsAsFactors = FALSE)
    for (ds in c("fafb", "banc")) { D2 <- toupper(ds)
      a <- one(v, dataset = ds, stratum = "all", readout = "load_250", variant = "a_pooled")
      put(sprintf("glom_lr_cls_pooled_%s", ds), f2(a$value), sprintf(paste(
        "%s: pooled within-neuron fold of NP-DCV load at T-bars onto receptor neurons over the same neurons' other T-bars, for %s."), D2, POP))
      iv <- interval(a$lo, a$hi)   # the interval goes in the legend, in a row of its own
      put(sprintf("glom_lr_cls_pooled_%s_ci", ds), iv$text, sprintf(paste(
        "%s: 95%% bootstrap interval over projection neurons (columns lo, hi of %s; R/analysis/al_glom_lr_class.R) of the pooled within-neuron fold of",
        "NP-DCV load at T-bars onto receptor neurons over the same neurons' other T-bars, for %s; as low\u2013high, to %s. Figure legend."), D2, fs, POP, iv$digits_words))
      put(sprintf("glom_lr_cls_n_pn_%s", ds), a$n_pn, sprintf(paste(
        "%s: %s, entering the pooled fold of NP-DCV load at T-bars onto receptor neurons over other T-bars; count of neurons."), D2, POP))
    }
  }

  # Planned robustness variants (Figure 3p robustness forest)
  fa <- "data/derived/al_glom_lr/az_robust/al_pn_load_rn_az_robust.csv"
  if (!file.exists(fa)) warning("numbers_al_glom_lr: missing ", fa, " -- robustness rows skipped") else {
    v <- utils::read.csv(fa, stringsAsFactors = FALSE, encoding = "UTF-8")
    r9 <- v[v$order <= 9, ]; rb <- tapply(r9$robust_both, r9$order, all)
    put("glom_lr_azr_n_robust", sum(rb), "Number of planned robustness variants (9 rows, including an olfactory-receptor-neuron-only variant) of the antennal-lobe projection-neuron fold of NP-DCV load at T-bars onto receptor neurons over other T-bars, with fold above 1 and 95% CI excluding 1 in both FAFB and BANC.")
    put("glom_lr_azr_n_tested", length(rb), "Number of planned robustness variants of the antennal-lobe projection-neuron fold of NP-DCV load at T-bars onto receptor neurons over other T-bars tested in both FAFB and BANC.")
  }

  # T-bar distance check: where the receptor-neuron excess sits
  ft <- "data/derived/al_glom_lr/tbar_distance/al_tbar_distance_onset.csv"
  if (!file.exists(ft)) warning("numbers_al_glom_lr: missing ", ft, " -- T-bar distance rows skipped") else {
    on <- utils::read.csv(ft, stringsAsFactors = FALSE)
    EXCESS <- paste("antennal-lobe projection-neuron T-bars onto receptor neurons hold more of the neuron's own NP-DCVs than the",
                    "same neurons' other T-bars (95% CI of the fold above 1). T-bar distance check.")
    for (ds in c("fafb", "banc")) { o <- on[on$dataset == ds & on$cls == "rn_vs_other" & on$measure == "RN / other fold, np", ]
      put(sprintf("glom_lr_tdd_rn_first_nm_%s", ds), o$first_excess_nm,
          sprintf("%s: inner edge, in nm from the T-bar, of the first 50 nm distance bin where %s", toupper(ds), EXCESS))
      put(sprintf("glom_lr_tdd_rn_end_nm_%s", ds), o$run_end_nm,
          sprintf("%s: outer edge, in nm from the T-bar, of the run of 50 nm distance bins where %s", toupper(ds), EXCESS)) }
  }

  # Glomeruli with at least 30 PN -> RN T-bars in both datasets (Figure 3p)
  fg <- file.path("data/derived/al_glom_lr/glom_enrich", paste0("al_pn_load_glom_rn_enrich30_", c("set", "rho"), ".csv"))
  if (!all(file.exists(fg))) warning("numbers_al_glom_lr: missing enrich30 tables -- Figure 3p glomerulus rows skipped") else {
    st <- utils::read.csv(fg[1], stringsAsFactors = FALSE); rr <- utils::read.csv(fg[2], stringsAsFactors = FALSE)
    put("glom_lr_ge30_n_glom", nrow(st), "Antennal-lobe glomeruli (uniglomerular projection neurons, sides pooled) with at least 30 projection-neuron dendritic T-bars onto receptor neurons in both FAFB and BANC.")
    x <- rr[rr$band == "az" & rr$comparison == "fb_pooled", ]; stopifnot(nrow(x) == 1)
    put("glom_lr_ge30_rho_az_fb_pooled", f2(x$rho), "Spearman rho, across antennal-lobe glomeruli with at least 30 projection-neuron T-bars onto receptor neurons in both datasets, between FAFB and BANC of the log2 fold of NP-DCV occupancy within 0.2 um of T-bars onto receptor neurons over other T-bars (sides pooled).")
  }
})
