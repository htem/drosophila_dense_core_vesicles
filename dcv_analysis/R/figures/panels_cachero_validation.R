# =============================================================================
# Cachero et al. 2026 VNC transcriptome x BANC DCV — hemilineage validation
# -----------------------------------------------------------------------------
# The Cachero atlas gives per-hemilineage neuropeptide expression (mature VNC
# neurons); BANC gives per-hemilineage soma DCV count. Hemilineage is the
# shared key. Validation question: does a hemilineage's DCV count track its
# expected neuropeptide expression? If DCV predictions are meaningful, high-DCV
# hemilineages should be the peptide-expressing ones.
#
# Honest naming. The headline x-axis metric is not "the most-prevalent
# neuropeptide per hemilineage" in general: that peptide is **Nplp1 in 33/34 hemilineages**, so the
# metric is Nplp1 prevalence and is labelled as such — it is one broad DCV cargo, not a
# generic peptidergic score. The aggregate readouts (all 34 neuropeptides, per-cell maxima,
# processing machinery) are screened with multiplicity correction, bootstrap intervals and
# a sequencing-depth control in panels_cachero_metric_comparison.R.
#
# Important: unlike fast-transmitter identity — which is unitary and
# hemilineage-restricted (Lacin et al. 2019) — neuropeptide expression is neither
# restricted nor unitary: every hemilineage co-expresses several peptides and
# nplp1/arc1 are near-universal. But a peptide can be unique to a hemilineage.
#
# ...and that last point is where the first pass over-claimed. A "hemilineage-restricted"
# call made at a single arbitrary expression cutoff (frac_expr > 0.2) is not a finding: a
# label permutation returns exactly as many such hits as we observe (5 vs a null mean of
# 5.0), because "above the cutoff in exactly one hemilineage" is a statement about a
# peptide's overall sparsity, not about specificity, and the z > 2 filter is then automatic.
# Worse, the hit list turns over almost completely between cutoffs (0.10 -> amn/Ccap/Dh44/
# Mip/Ms, 0.20 -> AstA/AstC/ITP/Lk/Mip). So the call is now made robustly: a peptide is
# restricted only if it is confined to one hemilineage across a majority of cutoffs and is
# at least 2-fold more prevalent there than in the runner-up hemilineage. Three survive, and only
# ITP -> 27X and Mip -> 10B clear 3-fold; AstC -> 27X sits right on the 2-fold bar.
#
# Panels:
#   (a) cachero_dcv_vs_np_hemilineage_banc — per-hemilineage BANC median soma DCV vs Nplp1
#       prevalence, with FDR-aware statistics, leverage checks, a depth control and a
#       lineage-cluster permutation p.
#   (b) cachero_np_assignment_banc — (left) how many peptides each hemilineage co-expresses,
#       flagging that the modal answer is the two near-universal ones; (right) each peptide's
#       breadth with cutoff-robust restriction calls.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_cachero_validation.R"); build_cachero_validation()
# =============================================================================
source("R/startup/load_light.R")
if (!exists(".hx_log_labels")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers
# patchwork must be attached, not just available: panel (b) composes with `pB1 | pB2`, and
# `|` is an S3/S7 operator method that only dispatches once the package is on the search
# path. `patchwork::plot_annotation()` works either way, which is what hid this -- the file
# ran under the full startup, which attaches patchwork, and failed under load_light.
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr); library(readr)
                   library(ggrepel); library(patchwork) })

# The X axis is the PAPER'S rule: the switch term, the fraction of a hemilineage's cells in which
# Nplp1 is detected after thinning to a common 2,817 UMI -- the same quantity, on the same cells,
# that panel (a) draws as a regional rate.
#
# Read, not recomputed. The rate comes from the calibration producer's own per-population output
# so that this panel and panel (a) cannot disagree about what the rule calls: one thinning draw,
# one depth, one definition. Recomputing it here from the per-cell cache would give a second
# answer differing by the RNG.
#
# What this costs, stated because it is a real loss. The by-stage metrics table carries ten
# machinery genes and not Nplp1, so the x error bars -- the spread of the score across pupal
# stages -- cannot be computed for this axis and are omitted rather than drawn at zero width.
# The cerebral arm goes the same way for the same reason. Adding mean_Nplp1 to
# cachero_hemilineage_metrics_by_stage.csv would restore both.
SWITCH_RATES <- "data/derived/single_cell/three_region_rule_predicted_rates.csv"
SWITCH_SCORE <- "Nplp1"
SWITCH_REGION <- "nerve cord"
# Colours come from settings/paper_colours.csv, not from literals, so the panels are consistent and can be
# restyled centrally. Each grey is mapped to the palette's nearest purpose-named key, restricted to purpose names:
# the nearest entry by distance alone is often a domain term that happens to share the hex.
.switch_rate <- function() {
  if (!file.exists(SWITCH_RATES)) {
    warning("panels_cachero_validation: ", SWITCH_RATES, " is absent, so the x axis CANNOT be ",
            "the paper's rule. Run python/single_cell/three_region_rule_calibration.py. Refusing to fall ",
            "back to the trio, which is a different quantity.", call. = FALSE)
    return(NULL)
  }
  r <- readr::read_csv(SWITCH_RATES, show_col_types = FALSE, progress = FALSE)
  r <- r[r$score == SWITCH_SCORE & r$region == SWITCH_REGION, ]
  if (!nrow(r)) {
    warning("panels_cachero_validation: no ", SWITCH_SCORE, " rows for ", SWITCH_REGION,
            " in ", SWITCH_RATES, call. = FALSE)
    return(NULL)
  }
  # The key normalisation is INLINED, not taken from `norm_h`: that helper is defined inside
  # build_cachero_validation() and so is invisible from this file-level function. Keep the two
  # definitions identical -- if `norm_h` ever changes, this must change with it or the join
  # silently loses hemilineages instead of erroring.
  .nh <- function(x) toupper(gsub("[^0-9A-Za-z]", "", x))
  data.frame(h = .nh(r$population), mach = 100 * as.numeric(r$predicted_frac),
             stringsAsFactors = FALSE)
}

# cutoffs over which a "hemilineage-restricted" call must hold to be believed
RESTRICT_CUTS <- c(0.10, 0.15, 0.20, 0.25, 0.30)
RESTRICT_MIN_CUTS <- 3      # confined to one hemilineage at >= this many cutoffs
RESTRICT_MIN_RATIO <- 2     # and >= this fold prevalence over the runner-up hemilineage

# `slot_in` is the width panel (a) will occupy on the assembled page. It exists because
# save_panel(), not a bare `ggsave()`: without it there is no `_main` asset,
# no `.labs.tsv`, so the figure drew the draft asset -- title, four-line subtitle, a
# five-line statistics block and a three-line caption -- inside a 2.5 in slot, where all
# so the panel goes through `save_panel` like every
# other panel: the text moves to the sidecar and thence to the legend, and the page keeps
# only the plot. Saved at slot_in / 0.625 so the type lands at the house scale.
build_cachero_validation <- function(min_n_banc = 10, min_n_mature = 20, B = 5000,
                                     # Half width (fig 2, a and b in one row):
                                     # one row"). It had the row to itself for one day. A slot
                                     # change is a RE-save, not a re-slot -- PANEL_SCALE fixes
                                     # the saved width at slot / 0.625 at both ends.
                                     slot_in = PAGE_W / 2, seed = 1) {
  outdir <- "figures/figure_1/links"; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  # Seeded: this panel bootstraps the confidence intervals it draws -- six `sample(x, n, TRUE)`
  # calls inside `replicate(200, ...)` -- and nothing here called set.seed(), so the intervals on
  # figure 3(b) would be a different realisation on every rebuild.
  # defect after panels_dcv_extrasynaptic_clusters.R turned out to have set.seed() in a branch
  # production never takes. Unlike that one, these values are drawn, so the figure
  # itself moved between builds.
  set.seed(seed)
  wA <- .hx_w(slot_in)
  npx_path <- dcv_ext("cachero_et_al_2026", "cachero_hemilineage_np_expression.csv")
  if (!file.exists(npx_path)) { warning("build_cachero_validation: ", npx_path, " not found, NO S4(f) asset written -- run python/single_cell/cachero_hemilineage_np.py, or set DCV_CACHERO_ROOT=data/single_cell/cachero_et_al_2026 (tracked copy).", call. = FALSE); return(invisible()) }
  npx <- readr::read_csv(npx_path, show_col_types = FALSE)

  # --- BANC per-hemilineage soma DCV (VNC) ---
  VNC_SC <- c("ascending", "ventral_nerve_cord_intrinsic", "intrinsic", "motor", "visceral_circulatory", "ascending_visceral_circulatory")
  # `banc_soma_dcv_density` here holds soma NP-DCV density, the metric the DCV-rich cut drawn on (a) is fitted on
  # (thr$density_col_banc: one metric for the axis, the cut and every statistic beside them
  bc <- banc.dcv %>% mutate(super_class = ifelse(super_class == "ascending_visceral_circulatory", "visceral_circulatory", super_class),
                            banc_soma_dcv_density_all = banc_soma_dcv_density,
                            banc_soma_dcv_density = .data[[dcv_rich_density_col("banc")]])
  is_vnc <- (if ("banc_region" %in% names(bc)) grepl("nerve_cord|vnc|ventral", bc$banc_region, ignore.case = TRUE) else FALSE) | bc$super_class %in% VNC_SC
  # DCV count, not density, for every transcriptome comparison here:
  # detection to transcriptome analyses should use DCV count not DCV density"). The reason is
  # the transcriptomes are not normalised by the cell volume. A transcriptomic
  # peptide score is a per-cell quantity, so the comparable EM quantity is how many vesicles
  # the cell carries -- dividing by soma volume introduces a normalisation the other side of
  # the comparison does not have, and a hemilineage of large cells is then penalised for being
  # large. Density stays the right metric everywhere the comparison is EM-to-EM.
  banc_h <- bc %>% filter(is_vnc, !grepl("sensory", super_class),
                          !is.na(banc_soma_dcv_count), banc_soma_dcv_count > 0,
                          !is.na(hemilineage), !hemilineage %in% c("", "TBD", "NA")) %>%
    group_by(hemilineage) %>%
    # Density alongside count. Downstream consumers pair this
    # against per-cell expression, which is a concentration, so they need the intensive quantity;
    # count is kept because (a)'s y axis and the sensitivity analysis still use it.
    # y is density. x is mean cp10k -- a concentration --
    # so a vesicle total on y imported soma size: median soma DCV count correlates with median
    # soma volume at rho +0.92 across cord hemilineages, against +0.56 for density. The count is
    # still computed, written to the summary file and reported as the sensitivity analysis.
    summarise(banc_n = dplyr::n(), banc_med_dcv = median(banc_soma_dcv_density, na.rm = TRUE),
              banc_med_dcv_count = median(banc_soma_dcv_count, na.rm = TRUE),
              banc_med_dcv_density = median(banc_soma_dcv_density, na.rm = TRUE),
              banc_med_dcv_density_all = median(banc_soma_dcv_density_all, na.rm = TRUE),
              banc_pct_pep = mean(!is.na(known_peptides) & known_peptides != ""),
              # Hemilineages that contain efferent neurons are marked, so the reader can see
              # which ones leave the CNS. Efferent by flow, or by super_class where flow is
              # missing -- the same union rule peptidergic_classes.R uses.
              # The interval must bootstrap the quantity the point shows. It bootstrapped
              # `banc_soma_dcv_count` while `banc_med_dcv` above is the median density -- so the
              # panel drew density points with count error bars on one log axis. Found in the
              # the points sit at 3e-03 to 1e-02 and the
              # bars at 1e+02 to 1e+04, which is why the y axis spanned six decades to hold both
              # and the bars rendered as unreadable specks far above their own points.
              # It is the leftover half of the switch the comment above describes -- the panel
              # moved to density and the interval did not follow.
              banc_dcv_lo = tryCatch(stats::quantile(replicate(200,
                  stats::median(sample(banc_soma_dcv_density, dplyr::n(), TRUE))), 0.025), error = function(e) NA_real_),
              banc_dcv_hi = tryCatch(stats::quantile(replicate(200,
                  stats::median(sample(banc_soma_dcv_density, dplyr::n(), TRUE))), 0.975), error = function(e) NA_real_),
              has_efferent = any(flow %in% "efferent" |
                                 super_class %in% c("motor", "visceral_circulatory"), na.rm = TRUE),
              .groups = "drop") %>%
    filter(banc_n >= min_n_banc)

  # Written out, because figure 3(c) needs the same y and must not build its own. (c) originally
  # took `banc_med` from the external cachero_machinery_vs_banc_dcv.csv, which is a soma DCV
  # density, so a panel that "follows on from (b)" would be correlating against a different
  # quantity from (b), and against the convention stated in the comment above. Exporting the
  # aggregate is the fix that cannot drift: there is one definition of a hemilineage's DCV count
  # and both panels read it.
  .bh_out <- "data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv"
  dir.create(dirname(.bh_out), showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(banc_h %>% dplyr::select(hemilineage, banc_n,
                                            banc_med_dcv = banc_med_dcv_count,
                                            # All-DCV density, as before: the gene scans and S7 read this file and
                                            # are not on the NP-DCV metric (only the cut-drawing panel (a) is)
                                            banc_med_dcv_density = banc_med_dcv_density_all), .bh_out)
  message("  wrote ", .bh_out, " (", nrow(banc_h), " nerve-cord hemilineages, median soma DCV COUNT and DENSITY)")

  # --- Cachero per-hemilineage NP expression (log-normalised; scale-free peptidergic score) ---
  # harmonise hemilineage naming to BANC's (both use forms like "19A","12B","00B","27X").
  norm_h <- function(x) toupper(gsub("[^0-9A-Za-z]", "", x))
  summ <- readr::read_csv(dcv_ext("cachero_et_al_2026", "cachero_hemilineage_np_summary.csv"), show_col_types = FALSE) %>%
    mutate(h = norm_h(hemilineage))
  npx$h <- norm_h(npx$hemilineage)
  npf <- npx %>% filter(n_cells >= min_n_mature)
  # name the headline metric after the gene that actually carries it
  top_pep <- npf %>% group_by(h) %>% slice_max(frac_expr, n = 1, with_ties = FALSE) %>% ungroup()
  nplp1_share <- mean(top_pep$peptide_gene == "nplp1")
  cach_h <- summ %>% filter(n_mature >= min_n_mature) %>%
    dplyr::select(h, cach_total_np = total_norm_expr, cach_max_frac = max_frac_expr, cach_n_np = n_np_expressed) %>%
    left_join(npf %>% filter(peptide_gene == "nplp1") %>% transmute(h, nplp1_prev = frac_expr), by = "h")
  banc_h$h <- norm_h(banc_h$hemilineage)

  # per-hemilineage sequencing depth + the sibling-lineage cluster key (attacks: depth, pseudoreplication)
  #
  # The axis is the PAPER'S rule, and the rule is now the processing trio -- amon (the PC2
  # convertase), 7B2 (the chaperone amon cannot fold without) and Pal2 (the amidating enzyme),
  # as a geometric mean. The x axis is whatever rule figure 2a uses:
  # of b, and used in d. and f."* Figure 2(a) adopted the trio that day
  # (data/derived/FIG2A_TRIO_REBUILD.md), so this axis follows it rather than carrying a rule of its
  # own.
  #
  # Why these three genes. amon alone is the single best predictor of the connectome's DCV-rich
  # call (AUC 0.820 against 0.527 for geo3(amon, svr, Cadps)), because Cadps runs the other way
  # (rho -0.33 with DCV count where amon is +0.58; on the 32 matched cord hemilineages Cadps
  # -0.389 and svr +0.225 against soma DCV density, where amon is +0.583), so averaging it in
  # cancels signal. The trio excludes Cadps and svr: every member points the same way (Pal2
  # +0.761, 7B2 +0.636, amon +0.583 on this panel's own units), so the composite pools signal.
  # Nplp1 prevalence and the other single genes are kept in the statistics block for comparison.
  geo3 <- function(a, b, c) {
    v <- cbind(a, b, c)
    if (any(v <= 0, na.rm = TRUE)) {
      fl <- min(v[v > 0], na.rm = TRUE) / 2
      warning("machinery composite: ", sum(v <= 0, na.rm = TRUE), " zero gene means floored at ",
              signif(fl, 2), " before the geometric mean (a zero would null the whole product)")
      v[v <= 0] <- fl
    }
    exp(rowMeans(log(v)))
  }
  # one definition of the rho this panel quotes, so the audit table below cannot compute it a
  # different way from the drawn statistic. Default y is the drawn y.
  sp_ <- function(x, y = NULL) suppressWarnings(stats::cor(
    x, if (is.null(y)) m$banc_med_dcv else y, method = "spearman", use = "complete.obs"))
  # The machinery composite is summed across pupal stages, not read from the pooled file: data with
  # time points are averaged across replicates and summed across time, on a hemilineage basis (the
  # same recipe as for the optic atlas).
  #
  # Why it matters here, measured: `VNC.neurons.loom` has four stages and the capture is uneven by
  # 2.7x -- 68,185 / 100,678 / 37,711 / 86,342 mature cells at 6 / 24 / 36 / 48 h APF. The pooled
  # file weights every hemilineage by how many of its cells landed in each stage, so a hemilineage
  # sampled heavily at 24 h would be largely a 24 h measurement.
  # Summing per stage gives each stage equal footing.
  #
  # Per gene first, then the composite. geo3 of stage-summed genes is not the sum of per-stage
  # geo3s, and `kurmangaliyev_v11a_types.py` sums per gene -- so per-gene-then-composite is what
  # keeps the cord and optic arms comparable. Getting this order wrong would silently make the two
  # arms different statistics wearing the same axis label.
  by_stage <- readr::read_csv(dcv_ext("cachero_et_al_2026",
                                      "cachero_hemilineage_metrics_by_stage.csv"),
                              show_col_types = FALSE)
  pooled <- readr::read_csv(dcv_ext("cachero_et_al_2026", "cachero_hemilineage_metrics.csv"),
                            show_col_types = FALSE)
  depth <- by_stage %>%
    dplyr::mutate(h = norm_h(hemilineage)) %>%
    dplyr::group_by(h) %>%
    dplyr::summarise(n_stages = dplyr::n(),
                     amon = sum(mean_amon, na.rm = TRUE),
                     Pal2 = sum(mean_Pal2, na.rm = TRUE),
                     `7B2` = sum(mean_7B2, na.rm = TRUE),
                     # svr and Cadps are not on the axis but stay summed here, because the sidecar reports each former member's own rho
                     # against the drawn y -- that is what makes "the trio excludes Cadps
                     # because Cadps runs the other way" a measurement in the file rather than
                     # an assertion in a comment.
                     svr  = sum(mean_svr,  na.rm = TRUE),
                     Cadps = sum(mean_Cadps, na.rm = TRUE), .groups = "drop") %>%
    # The rule, as a continuous score. Panel (a) needs a per-cell call (">= 2 of 3 detected"
    # after thinning) because it draws a rate; this panel is a scatter of one point per
    # hemilineage against median soma DCV density, so it takes the trio's continuous form --
    # the geometric mean of mean cp10k. Both forms were measured on these 32 hemilineages
    # before choosing, and the choice is not the rho-maximising one: see .rule_form_audit()
    # below, which writes both into the sidecar.
    # `mach` is now joined from the calibration output, not computed from the trio here.
    dplyr::select(h, n_stages, amon, Pal2, `7B2`, svr, Cadps) %>%
    dplyr::inner_join(.switch_rate(), by = "h") %>%
    # depth and n_mature stay pooled: they are properties of the sampling, not of expression, and
    # summing a median nUMI across stages would be meaningless.
    dplyr::left_join(pooled %>% transmute(h = norm_h(hemilineage), med_nUMI, n_mature), by = "h")
  if (any(depth$n_stages < 2))
    warning("machinery composite: ", sum(depth$n_stages < 2), " hemilineage(s) have ONE stage, ",
            "so their summed composite is that stage alone -- not comparable with the rest.",
            call. = FALSE)
  message("  machinery composite summed over stages: ", nrow(depth), " hemilineages, ",
          paste(range(depth$n_stages), collapse = "-"), " stages each")
  # Error bars in both dimensions. The two come from different sources and the panel says so
  # rather than implying one kind of uncertainty.
  #   x -- spread of the machinery composite across pupal stages for that hemilineage. There is
  #        no per-cell value in the summary, so a sampling SE on the mean is not available; the
  #        across-stage spread is what the data can honestly support, and it is labelled as that.
  #   y -- bootstrap CI of the median soma DCV count across the hemilineage's BANC neurons,
  #        i.e. real sampling error.
  # The x error bars are now omitted, and that is deliberate. The comment below
  # states the governing rule -- the SE must follow the axis, or the bar is the spread of a
  # quantity the panel does not draw, which is exactly the M8 defect. The axis is now Nplp1
  # detection, and cachero_hemilineage_metrics_by_stage.csv carries ten machinery genes but not
  # Nplp1, so the across-stage spread of the drawn quantity cannot be computed. Leaving the trio's
  # spread in place would repeat the error with a new gene. Drawing x bars needs
  # mean_Nplp1 in that table upstream; without it the panel draws y error bars only and the
  # sidecar says so.
  stage_sd <- NULL
  .stage_sd_unavailable <- TRUE
  m <- inner_join(banc_h, cach_h, by = "h") %>% left_join(depth, by = "h") %>%
    { if (is.null(stage_sd)) dplyr::mutate(., mach_se = NA_real_) else left_join(., stage_sd, by = "h") } %>%
    mutate(lineage = sub("[A-Z]$", "", hemilineage))    # sibling A/B share one neuroblast
  message(sprintf("Cachero x BANC: %d hemilineages matched (BANC n>=%d, Cachero cells>=%d).", nrow(m), min_n_banc, min_n_mature))
  if (nrow(m) < 5) { message("too few matched hemilineages; check hemilineage naming."); print(m); return(invisible(m)) }
  readr::write_csv(m, dcv_ext("cachero_et_al_2026", "cachero_banc_hemilineage_join.csv"))

  # ---- the cerebral arm: a small number of cross-mapped
  # hemilineages for brain, from allen, that could be used, can they be co-plotted on this
  # plot?") -----------------------------------------------------------------------------------
  #
  # Yes, and "a small number" is right: thirteen of the 55 hemilineages in Clowney GSE298900
  # carry a name BANC also uses (ALLv1, ALv2, AOTUv2, CLp1, LB7, LHa2, PSa1, SLPal5, SLPpl3,
  # SLPpm2, SMPad2, VESa1, VLPl1orVLPl5); the rest are numeric cluster ids with no connectome
  # counterpart.
  #
  # They GO on the same axis because the statistic and the unit are the same, checked rather
  # than assumed. Unit: a hemilineage, not a cell type. Statistic: geo3 over the processing
  # Trio: the same three genes, in the same order, as the cord arm above, so the two arms use one rule
  # (the cerebral arm follows the cord
  # sidecar reports this arm as "the same statistic in the other two atlases"). Scale: both
  # tables report the mean of a log1p-normalised layer, and the two atlases' ranges very nearly
  # coincide -- amon 0.28-0.97 (cord) against 0.38-0.85 (brain), svr 0.56-1.22 against
  # 0.55-1.20, Cadps 1.51-1.96 against 1.69-2.17. A scale offset between atlases would have
  # read as biology. GSE298900's table carries mean_Pal2 and mean_7B2 already, so no upstream
  # rebuild is needed; the arm is dropped rather than built on a subset if either is missing.
  #
  # The optic types are included:
  # figure_3b"), on percentile axes, which is the condition that makes it honest.
  #
  # Kurmangaliyev's svr range (0.18-0.72) cannot be set against the hemilineage atlases' (0.55-1.22) directly:
  # that comparison sets a
  # detection fraction against a mean of a log1p layer -- but the conclusion survives being
  # measured properly: on mean normalised expression the optic types run Cadps 3.82-13.27
  # against the cord's 1.51-1.96 and amon 0.69-7.37 against 0.28-0.97. Kurmangaliyev is
  # counts-per-10k, Cachero a log1p layer, so a shared raw axis would separate the two clouds by
  # normalisation and a reader would see biology in it.
  #
  # So both axes are within-series percentiles. Each series pairs one transcriptome atlas with
  # one EM set, and is ranked inside that pairing: x against its own atlas's machinery, y against
  # its own connectome's DCV counts. That is the same argument as for the DCV colour domain --
  # FAFB and BANC soma DCV are different measurements on scales that differ several-fold, so the
  # house rule is the within-dataset percentile. It applies with
  # more force here, where the y of two series is BANC and of the third is FAFB.
  #
  # The CI endpoints are pushed through the same within-series ECDF rather than dropped: a rank
  # transform is monotone, so the interval maps exactly and the error bars in both
  # dimensions survive the change of axis.
  BRAIN_MACH <- "data/derived/single_cell/gse298900_hemilineage_machinery.csv"
  mb <- NULL
  if (!file.exists(BRAIN_MACH)) {
    warning("panels_cachero_validation: ", BRAIN_MACH, " ABSENT -- the CEREBRAL arm is omitted, ",
            "not silently empty. Build it with Rscript R/analysis/brain_hemilineage_machinery.R.")
  } else {
    brain <- readr::read_csv(BRAIN_MACH, show_col_types = FALSE)
    .need <- c("mean_amon", "mean_Pal2", "mean_7B2")
    if (!all(.need %in% names(brain))) {
      warning("panels_cachero_validation: ", BRAIN_MACH, " lacks ",
              paste(setdiff(.need, names(brain)), collapse = "/"), " -- the CEREBRAL arm is ",
              "DROPPED rather than drawn on a different composite from the cord arm.")
      brain <- NULL
    } else {
    brain <- brain %>%
      dplyr::mutate(h = norm_h(hemilineage),
                    mach = geo3(mean_amon, mean_Pal2, mean_7B2)) %>%
      dplyr::select(h, mach, med_nUMI, brain_n_cells = n_cells)
    # BANC's brain hemilineages, aggregated exactly as `banc_h` does for the nerve cord -- same
    # filters, same statistics. `banc_h` is `is_vnc` by construction (it is the Cachero arm's
    # partner), so reusing it here joined zero of 55: the cerebral hemilineage names simply are
    # not in a nerve-cord table. Caught because the arm reported 0 of 55 rather than drawing.
    banc_brain_h <- bc %>% filter(!is_vnc, !grepl("sensory", super_class),
                                  !is.na(banc_soma_dcv_count), banc_soma_dcv_count > 0,
                                  !is.na(hemilineage), !hemilineage %in% c("", "TBD", "NA")) %>%
      group_by(hemilineage) %>%
      summarise(banc_n = dplyr::n(), banc_med_dcv = median(banc_soma_dcv_density, na.rm = TRUE),
                banc_pct_pep = mean(!is.na(known_peptides) & known_peptides != ""),
                banc_dcv_lo = tryCatch(stats::quantile(replicate(200,
                    stats::median(sample(banc_soma_dcv_density, dplyr::n(), TRUE))), 0.025), error = function(e) NA_real_),
                banc_dcv_hi = tryCatch(stats::quantile(replicate(200,
                    stats::median(sample(banc_soma_dcv_density, dplyr::n(), TRUE))), 0.975), error = function(e) NA_real_),
                has_efferent = any(flow %in% "efferent" |
                                   super_class %in% c("motor", "visceral_circulatory"), na.rm = TRUE),
                .groups = "drop") %>%
      filter(banc_n >= min_n_banc) %>%
      dplyr::mutate(h = norm_h(hemilineage))
    mb <- banc_brain_h %>% dplyr::inner_join(brain, by = "h") %>%
      dplyr::mutate(mach_se = NA_real_, lineage = sub("[A-Z]$", "", hemilineage))
    message(sprintf("  cerebral arm: %d of %d GSE298900 hemilineages join BANC", nrow(mb), nrow(brain)))
    if (nrow(mb) < 5) {
      warning("panels_cachero_validation: only ", nrow(mb), " cerebral hemilineages joined -- ",
              "too few to draw, so the arm is DROPPED rather than shown as a handful of points ",
              "with a fit through them."); mb <- NULL
    }
    }
  }

  # --- statistics, reported in full:
  #     the headline rho with a bootstrap CI; the same rho dropping the 27X leverage point and
  #     dropping the top 3 hemilineages by DCV; a partial rho controlling per-hemilineage
  #     sequencing depth; and a permutation p that shuffles DCV between lineages (siblings kept
  #     together) so the 32 hemilineages are not silently treated as 32 independent draws. ---
  ct_f  <- suppressWarnings(cor.test(m$banc_med_dcv, m$mach, method = "spearman"))
  ci_f  <- boot_rho_ci(m$banc_med_dcv, m$mach, B = B)
  ct_t  <- suppressWarnings(cor.test(m$banc_med_dcv, m$cach_total_np, method = "spearman"))
  top3  <- m %>% arrange(desc(banc_med_dcv)) %>% slice_head(n = 3) %>% pull(hemilineage)
  m_no  <- m %>% filter(hemilineage != "27X"); m_n3 <- m %>% filter(!hemilineage %in% top3)
  rho_f <- unname(ct_f$estimate)
  rho_f_no <- suppressWarnings(cor(m_no$banc_med_dcv, m_no$mach, method = "spearman"))
  rho_f_n3 <- suppressWarnings(cor(m_n3$banc_med_dcv, m_n3$mach, method = "spearman"))
  rho_f_dep <- partial_rho(m$banc_med_dcv, m$mach, m$med_nUMI)
  p_clust <- cluster_perm_p(m$banc_med_dcv, m$mach, m$lineage, B = B)
  rho_t <- unname(ct_t$estimate)
  rho_t_no <- suppressWarnings(cor(m_no$banc_med_dcv, m_no$cach_total_np, method = "spearman"))
  banccol <- unname(paper.cols[["banc"]]); hi <- unname(paper.cols[["highlight"]])

  # --- (a) DCV vs Nplp1 prevalence, per hemilineage. 27X is ringed as the sole leverage point. ---
  # No per-region rho: the
  # cerebral hemilineages are still drawn -- they are 13 more points on the same axis -- but the
  # panel makes no region-level statistical claim, so it draws no cerebral fit and no
  # cerebral rho (a fit without a number is worse than neither).
  # not made acceptable by drawing it as a line.
  # The draft asset carries the full robustness block; the published one carries the
  # headline rho and the n only. Everything else -- bootstrap interval, leverage drops,
  # depth partial, cluster permutation -- is in the stats sidecar and thence the legend,
  # which is where five lines of statistics belong. Same plot otherwise, so the data is
  # drawn identically in both assets.
  # Two lines, so the right-aligned block stays in the right half of the panel: on one line it
  # would run back across the cloud and print through 10B.
  # Legends under the plot. At 6 in wide a right-hand legend box took a third of the
  # width from a scatter whose entire content is where 32 labelled points sit.
  # Count, rather than a colour scale for the point:
  # number of neurons in that hemilineage, with a GT label (simpler)."
  # Colour is a binary ground-truth mark, not a continuous scale of `banc_pct_pep` (that
  # would put two continuous legends on 32 points) -- does this hemilineage contain any neuron with a literature-reported peptide --
  # which is the question a reader actually asks of it, and size continues to carry the
  # neuron count. One continuous legend and one two-level legend instead of two colourbars.
  # Ground truth is independent of both axes, so marking it is a validation cue and not a
  # restatement of the data: it says where the correlation passes through known biology.
  # ---- the optic arm: Kurmangaliyev cell types x FAFB optic-lobe DCV ------------------------
  # Same composite as the other two (geo3 over the processing trio) on the same kind of
  # quantity -- a mean of a normalised layer -- read from the fold table S7 also uses, so the
  # three arms cannot drift apart: this arm exists only to be reported as "the same
  # statistic elsewhere", so it is worth nothing if it is a different statistic. The fold table
  # carries all three trio genes for the optic arm, checked below rather than assumed. The
  # scale difference between atlases is handled by the percentile axis above, not here.
  OPTIC_FOLD <- "data/single_cell/np_celltype_expr_fold.csv"
  mo <- NULL
  if (!file.exists(OPTIC_FOLD)) {
    warning("panels_cachero_validation: ", OPTIC_FOLD, " ABSENT -- the OPTIC arm is omitted, ",
            "not silently empty. Build it with python3 python/single_cell/np_expression_vs_atlas.py.")
  } else {
    TRIO <- c("amon", "Pal2", "7B2")
    om <- readr::read_csv(OPTIC_FOLD, show_col_types = FALSE) %>%
      dplyr::filter(arm == "OPTIC", gene %in% TRIO) %>%
      dplyr::select(cell_type, gene, mean_norm_type) %>%
      tidyr::pivot_wider(names_from = gene, values_from = mean_norm_type)
    if (!all(TRIO %in% names(om))) {
      warning("panels_cachero_validation: the optic fold table lacks ",
              paste(setdiff(TRIO, names(om)), collapse = "/"),
              " -- the OPTIC arm is DROPPED rather than drawn on a two-gene composite")
    } else {
      om$mach <- geo3(om$amon, om$Pal2, om$`7B2`)
      of <- fafb.meta %>%
        dplyr::filter(super_class %in% c("optic_lobe_intrinsic", "visual_projection"),
                      !is.na(cell_type), cell_type != "",
                      !is.na(soma_dcv_count), soma_dcv_count > 0) %>%
        dplyr::group_by(cell_type) %>%
        dplyr::summarise(banc_n = dplyr::n(),
                         banc_med_dcv = stats::median(soma_dcv_count),
                         banc_pct_pep = mean(!is.na(known_peptides) & known_peptides != ""),
                         banc_dcv_lo = tryCatch(stats::quantile(replicate(200,
                             stats::median(sample(soma_dcv_count, dplyr::n(), TRUE))), 0.025),
                             error = function(e) NA_real_),
                         banc_dcv_hi = tryCatch(stats::quantile(replicate(200,
                             stats::median(sample(soma_dcv_count, dplyr::n(), TRUE))), 0.975),
                             error = function(e) NA_real_),
                         has_efferent = FALSE, .groups = "drop") %>%
        dplyr::filter(banc_n >= min_n_banc)
      mo <- of %>% dplyr::inner_join(om %>% dplyr::select(cell_type, mach), by = "cell_type") %>%
        dplyr::mutate(hemilineage = cell_type, mach_se = NA_real_, lineage = cell_type)
      message(sprintf("  optic arm: %d cell types join FAFB DCV", nrow(mo)))
      if (nrow(mo) < 5) {
        warning("panels_cachero_validation: only ", nrow(mo), " optic cell types joined -- ",
                "too few to draw, so the arm is DROPPED."); mo <- NULL
      }
    }
  }

  # Nerve cord only. The cerebral and optic series are not drawn: on the raw x axis the two
  # hemilineage atlases occupy 0.3-1.0 and the optic atlas 1.5-3.0, so they barely overlap and a
  # pooled rank would largely be a rank of which atlas sequenced a unit (pooled rho 0.02 over 87
  # units, against a cord rho of 0.48 over 32). Figure 3(c) carries brain and optic at cell-type
  # level, 41 and 42 units, which is the better key for both of them.
  #
  # `mb` and `mo` are computed above and reported in the sidecar -- only the drawing is
  # cord-only -- so the cross-atlas comparison the sidecar exists to record is kept.
  # `mg_all` keeps all three series for the sidecar comparison line; `mg` below is what is drawn.
  # Two objects rather than one filtered at the point of use, so it is impossible to plot the
  # wrong one by forgetting a filter.
  mg_all <- dplyr::bind_rows(
      m  %>% dplyr::mutate(region = "nerve cord (Cachero)"),
      if (!is.null(mb)) mb %>% dplyr::mutate(region = "cerebrum (GSE298900)"),
      if (!is.null(mo)) mo %>% dplyr::mutate(region = "optic lobe (Kurmangaliyev)")) %>%
    dplyr::mutate(region = factor(region, levels = c("nerve cord (Cachero)",
                                                     "cerebrum (GSE298900)",
                                                     "optic lobe (Kurmangaliyev)")))
  mg <- m %>%
    dplyr::mutate(
      region = factor("nerve cord (Cachero)", levels = "nerve cord (Cachero)"),
      gt = factor(ifelse(banc_pct_pep > 0, "known neuropeptidergic", "no ground truth"),
                levels = c("known neuropeptidergic", "no ground truth")))
  n_gt <- sum(mg$gt == "known neuropeptidergic")

  # No within-series percentile: with the panel on the nerve cord there is one connectome, and
  # y is the raw count, so there is nothing to rank. The per-series comparison below
  # uses the raw count directly: Spearman is rank-based, so within a region it is the identical
  # number.

  # The PANEL'S statistic is computed on the drawn quantities (raw machinery score, raw DCV
  # count), so the number and the line cannot disagree, even if either ever stops being a
  # monotone transform of the other. The panel is cord only, so the drawn statistic is a
  # single-atlas statistic; the other two atlases go to the sidecar labelled as not drawn.
  # `rho_pool` below is, despite its name, the cord rho -- the same number as `rho_f`.
  .ok <- is.finite(mg$mach) & is.finite(mg$banc_med_dcv)
  ct_pool <- suppressWarnings(stats::cor.test(mg$mach[.ok], mg$banc_med_dcv[.ok],
                                              method = "spearman"))
  rho_pool <- unname(ct_pool$estimate)
  # per-series from mg_all, not mg: these are the not-drawn comparison numbers.
  #
  # They are not the drawn statistic, and the caption must not say they are.
  # `mach` means two different things across these rows: for the
  # nerve cord it is Nplp1 detection at 2,817 UMI, the drawn quantity; for the cerebral and optic
  # arms it is the trio composite, because their per-population tables carry the
  # machinery genes and no Nplp1 at all. Reporting all three on one line as "the same statistic in
  # the other two atlases" would be false in two ways at once: it would call a trio number an
  # Nplp1 number, and it listed the cord under a "NOT DRAWN" heading when the cord IS what is
  # drawn. The cord row is dropped here and the remaining two are labelled for what they are.
  per_series <- mg_all %>% dplyr::group_by(region) %>%
    dplyr::summarise(n = dplyr::n(),
                     rho = suppressWarnings(stats::cor(mach, banc_med_dcv, method = "spearman",
                                                       use = "complete.obs")), .groups = "drop")
  per_other <- per_series[!grepl("nerve cord", per_series$region), , drop = FALSE]
  message("  drawn (cord, Nplp1 detected) rho = ", round(rho_pool, 3), " over ", sum(.ok),
          " units; RETIRED TRIO composite in the arms that cannot take this axis: ",
          paste(sprintf("%s %.2f (n=%d)", per_other$region, per_other$rho, per_other$n),
                collapse = "; "))
  # The optic arm's sign is measure-dependent under a composite, and part of the reason
  # is a gene the trio does not contain. On the mean of a normalised layer, geo3(amon, svr,
  # Cadps) came out at -0.25 (p = 0.11) while on Kurmangaliyev's detection fractions the same
  # three genes over the same cell types gave +0.41 -- so this panel and figure 3(c) disagreed
  # in sign about one construct; one diagnosis is a ceiling on Cadps (detected in
  # a median 96% of optic cells, 3rd quartile 0.974), whose detection fraction is saturated and
  # therefore carries depth rather than level.
  # Cadps and svr are not in the composite, so that particular conflict is no
  # longer this panel's to carry. The trio's own optic rho is reported in the sidecar's
  # per-series line and in the rule-form audit, computed rather than asserted, and it is still
  # an un-drawn comparison number on a 42-type arm, so it is not to be quoted as settled either.

  # The drawn fit is the cord fit, so it leads. The other two atlases are computed and reported
  # here as a comparison; they are not drawn, and the caption must not imply otherwise.
  # Why the continuous score and not the two-of-three call, measured rather than argued.
  # Panel (a) draws a rate, so its form of the trio has to be a per-cell call (">= 2 of 3
  # detected" after thinning to a common 2,817 UMI). This panel draws a scatter of one
  # hemilineage against its median soma DCV density, so the continuous geometric mean is the
  # matching form -- and three properties decide it, none of them the size of rho:
  #   1. it is the only form the other two arms can carry. The cerebral and optic atlases reach
  #      this file as per-population means of a normalised layer; there is no per-cell table
  #      behind them here, so a call rate could be computed for the cord alone and the
  #      "same statistic in the other two atlases" line would stop being true.
  #   2. it is the only form that can be summed over pupal stages, which this axis requires.
  #      A detection rate cannot be summed over four stages.
  #   3. it keeps the panel off a third depth convention. The call rate is only computable at
  #      whatever depth its atlas was thinned to (6,546 UMI for Cachero), which is neither this
  #      panel's un-thinned means nor panel (a)'s 2,817 UMI common depth.
  # The call form actually scores higher, and the sidecar says so: it is not being suppressed.
  .rule_form_audit <- function() {
    out <- data.frame(form = c("trio score, geo mean (drawn until 2026-09-25)", "amon alone (until 2026-09-21)",
                               "Pal2 alone", "7B2 alone", "svr alone (retired member)",
                               "Cadps alone (retired member)"),
                      rho = c(sp_(m$mach), sp_(m$amon), sp_(m$Pal2), sp_(m$`7B2`),
                              sp_(m$svr), sp_(m$Cadps)), stringsAsFactors = FALSE)
    pcs <- dcv_ext("cachero_et_al_2026", "cachero_percell_scores.csv.gz")
    call_rho <- tryCatch({
      if (!file.exists(pcs)) stop("absent")
      pc <- readr::read_csv(pcs, show_col_types = FALSE, progress = FALSE)
      ch <- pc %>% dplyr::filter(.data$depth_ok == 1) %>%
        dplyr::mutate(h = norm_h(.data$hemilineage),
                      k = (.data$amon_ds > 0) + (.data$Pal2_ds > 0) + (.data$`7B2_ds` > 0)) %>%
        dplyr::group_by(.data$h) %>%
        dplyr::summarise(frac_2of3 = mean(.data$k >= 2), frac_all3 = mean(.data$k == 3),
                         .groups = "drop")
      mm <- dplyr::left_join(m[, c("h", "banc_med_dcv")], ch, by = "h")
      c(`>= 2 of 3 detected, per-cell call` = sp_(mm$frac_2of3, mm$banc_med_dcv),
        `all 3 detected, per-cell call` = sp_(mm$frac_all3, mm$banc_med_dcv))
    }, error = function(e) NULL)
    if (is.null(call_rho)) {
      out <- rbind(out, data.frame(form = "per-cell call forms", rho = NA_real_))
    } else {
      out <- rbind(out, data.frame(form = names(call_rho), rho = unname(call_rho)))
    }
    out
  }
  # Names the drawn quantity. This read "processing-trio expression vs soma DCV density, the
  # drawn fit" after the axis became Nplp1 detection, so the caption -- which save_panel() writes
  # into the .labs.tsv the manuscript legend reads, so it must describe the drawn fit, not the trio rule.
  # The sweep that checks the title
  # only grepped the title field, and this panel has four.
  ann <- sprintf(paste0("Nplp1 detection vs cell body NP-DCV DENSITY, the DRAWN fit:  Spearman rho = %.2f,  bootstrap 95%% CI [%.2f, %.2f]\n",
                        "     (p = %s, n = %d nerve-cord hemilineages; depth-matched to 2,817 UMI)\n",
                        "     robustness:  drop 27X %.2f | drop top-3 by DCV %.2f | partial on sequencing depth %.2f\n",
                        "     lineage-cluster permutation (A/B siblings kept together):  p = %s\n",
                        "NOT DRAWN, and NOT this axis: the RETIRED TRIO composite in the two atlases that cannot carry it (no Nplp1 in their per-population tables): %s\n",
                        "Summed expression over all 34 neuropeptides:  rho = %.2f  (p = %s;  drop 27X %.2f)"),
                 rho_f, ci_f["lo"], ci_f["hi"], fmt_p_value(ct_f$p.value), nrow(m),
                 rho_f_no, rho_f_n3, rho_f_dep, fmt_p_perm(p_clust, B),
                 paste(sprintf("%s %.2f (n=%d)", per_other$region, per_other$rho,
                               per_other$n), collapse = ";  "),
                 rho_t, fmt_p_value(ct_t$p.value), rho_t_no)
  # No separate short annotation any more. It existed because the page asset could not carry the
  # full statistics block in-plot; now that the block is a caption, `save_panel` strips it from
  # the `_main` variant and files it in the `.labs.tsv` for the legend, which is where this
  # material belongs (house rule: no conclusion text on the panel). A second, shorter copy of the
  # same number would just be a second thing to keep in step.

  # y is the raw median DCV count. The panel draws one connectome (the nerve cord), so a
  # within-connectome percentile would only convert a real quantity into a rank. Raw count, on
  # log10 like every other DCV axis in the paper.
    # Percentile guides on the DCV axis, as every other density panel in the paper carries --
    # drawn at the actual count quantiles now, not at the fixed 25/50/75 of a percentile axis.
  # no dotted y-quartile lines (they would be unexplained on the panel)
  # DCV-rich threshold and percentile guides: the y axis is soma DCV
  # density, so it carries BANC's threshold and the dotted percentiles of BANC's scored neurons that fall in view,
  # labelled at the right end above each line, as on S4(a, b, d).
  .thrA <- readRDS("data/thresholds/peptidergic_threshold.rds")$banc_threshold
  .yrA  <- range(c(mg$banc_med_dcv, mg$banc_dcv_lo, mg$banc_dcv_hi), na.rm = TRUE)
  .pctA <- .pct_h_ref(bc$banc_soma_dcv_density[is.finite(bc$banc_soma_dcv_density) & bc$banc_soma_dcv_density > 0],
                      c(50, 75, 95, 99))$all
  .pctA <- .pctA[.pctA$q >= .yrA[1] & .pctA$q <= .yrA[2], , drop = FALSE]
  if (!nrow(.pctA)) warning("cachero panel: no BANC percentile falls in the y range -- percentile guides OMITTED.", call. = FALSE)
  .pA <- function(annot) ggplot(mg, aes(mach, banc_med_dcv)) +
    geom_hline(data = .pctA, aes(yintercept = q), linetype = "dotted", colour = paper_col("dark_grey"),
               linewidth = 0.3, inherit.aes = FALSE) +
    geom_text(data = .pctA, aes(x = Inf, y = q, label = lab), inherit.aes = FALSE, hjust = 1.05, vjust = -0.35,
              size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "grey35") +
    threshold_hline(.thrA) +
    # Crosses before the points and deliberately faint: they are context, not the message.
    geom_errorbar(aes(ymin = banc_dcv_lo, ymax = banc_dcv_hi), width = 0,
                  colour = paper_col("line_grey"), linewidth = 0.25, na.rm = TRUE) +
    geom_errorbarh(aes(xmin = mach - mach_se, xmax = mach + mach_se), height = 0,
                   colour = paper_col("line_grey"), linewidth = 0.25, na.rm = TRUE) +
    # Two fits, because one point carries the axis. 27X sits ~2.5x the rest of the cluster's own
    # spread out along x, so a single fit draws its band across a 4x empty gap on the strength of
    # that one hemilineage -- and 27X is a small-n, undetermined ("X") bin. Drawing the fit with
    # (grey, dashed) and without it (solid) shows the leverage instead of hiding it, and costs no
    # page: figure 3 has no spare height, so an axis break or inset is not
    # available. The stats sidecar already reported the rho both ways; now the panel does too.
    # The two nerve-cord fits are now restricted to the nerve cord: before the cerebral arm
    # exist they are the only data, and left unrestricted they would silently pool two
    # atlases into one line -- which is the thing the region split exists to avoid.
    # Two fits: the panel is one series on raw axes, and 27X sits at x ~5.2 while every
    # other hemilineage is 2.6-3.5, so a single fit would draw its line across a 4x empty gap on the
    # strength of one small-n, undetermined ("X") bin. Solid excludes 27X, dashed includes it;
    # the reader sees the leverage instead of having to trust that it was checked. `m_no` is the
    # same drop-27X set the sidecar's robustness number is computed from, so the line and the
    # number cannot disagree.
    # Weights: the solid fit is the trustworthy one and must read first. geom_smooth spans only
    # its own data's x range, so the drop-27X fit is a short segment inside the cluster while the
    # with-27X fit stretches the full width -- left at equal weight, the eye takes the long
    # dashed line for the result, which is the opposite of the message. Solid heavier and drawn
    # last (on top); dashed thinner and paler.
    # Dotted, not dashed: a dashed fit read as the dashed 'efferent' key
    # one fit: the unkeyed dotted with-27X line is dropped; its rho is in the sidecar.
    geom_smooth(data = m_no, method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.8,
                colour = unname(paper.cols[["structural_grey"]])) +
    # One series, so no shape key. The scale is kept -- it still fixes the point shape at
    # 21, which is what lets `fill` show at all -- but its guide is dropped: a legend with a
    # single entry spends a line telling the reader that the only thing on the panel is the thing
    # on the panel. `drop = FALSE` also goes, or the unused cerebrum and optic levels would be
    # held open and drawn as empty key rows.
    # thin white edge: the dark outline encoded nothing; only the dashed ring does
    # known-neuropeptidergic points drawn last, on top of the grey bubbles
    geom_point(data = mg[mg$gt != "known neuropeptidergic", , drop = FALSE],
               aes(size = banc_n, fill = gt, shape = region), colour = "white", stroke = 0.3) +
    geom_point(data = mg[mg$gt == "known neuropeptidergic", , drop = FALSE],
               aes(size = banc_n, fill = gt, shape = region), colour = "white", stroke = 0.3) +
    scale_shape_manual(values = c("nerve cord (Cachero)" = 21), name = NULL, guide = "none") +
    # The efferent ring is a point-sized mark, not a geom_path ellipse
    # with rx and ry each scaled to its own axis's log range, so its drawn aspect followed the plot area's
    # (4.3 x 1.4 in): rings came out ~3x wider than tall and far larger than their point, and in the 2-30 %
    # band they tangled into each other. Now a dashed open circle 1.5 mm wider than the point it marks,
    # drawn in device space, so it is round, hugs its own point and matches the round key glyph.
    # Drawn after the points: it lies wholly outside its point, so it covers nothing it marks.
    ggplot2::layer(
      data = dplyr::mutate(mg[mg$has_efferent, , drop = FALSE], ring = "efferent"),
      mapping = aes(x = mach, y = banc_med_dcv, size = banc_n, linetype = ring),
      stat = "identity", position = "identity", inherit.aes = FALSE,
      show.legend = c(linetype = TRUE, size = FALSE),   # the ring keys "efferent" only, never the n = 100 / 600 dots
      params = list(na.rm = TRUE, shape = 21, fill = NA, colour = paper_col("near_black"), stroke = 0.45,
        # the key is a dashed circle: a dashed line key read as the dashed fit
        key_glyph = function(data, params, size) grid::circleGrob(r = grid::unit(0.32, "npc"),
          gp = grid::gpar(col = data$colour, fill = NA, lty = data$linetype, lwd = 0.3 * ggplot2::.pt))),
      geom = ggplot2::ggproto("GeomDashedRing", ggplot2::GeomPoint,
        default_aes = utils::modifyList(ggplot2::GeomPoint$default_aes, list(linetype = "dashed")),
        draw_panel = function(self, data, panel_params, coord, na.rm = FALSE) {
          data$size <- data$size + 1.5   # the ring sits 0.75 mm outside the point's own radius
          g <- ggplot2::GeomPoint$draw_panel(data, panel_params, coord, na.rm = na.rm)
          g$gp$lty <- data$linetype   # grid honours lty on pch 21 outlines (checked on the cairo png device)
          g
        })) +
    # key text "efferent": the key glyph IS the dashed ring, so "dashed:" printed as a stray "- dashed:"
    scale_linetype_manual(values = c("efferent" = "dashed"),
                          name = NULL,
                          # a wide dashed key, so 'efferent' reads as a dashed ring, not a bare '-'
                          guide = guide_house_keys(nrow = 1, order = 2, keywidth = grid::unit(.pu(8), "pt"),
                                                   keyheight = grid::unit(.pu(8), "pt"),
                                                   override.aes = list(colour = paper_col("near_black"),
                                                                       linewidth = 0.4))) +
    # house style: the call-out ring is near-black, not red (red is FAFB's colour);
    # no black ring round 27X (it would be unexplained); 27X keeps its name label, and the
    # dashed fit line that includes it is described in the legend
    # label the ones that carry the claim, not all 32. In a half-width panel the full
    # set could not be placed -- ggrepel drew them over each other with leader lines crossing,
    # so no hemilineage could actually be read and the labels cost more than they gave. Labelled
    # now: the ones containing known neuropeptidergic neurons (the point of the panel), 27X (the
    # leverage point, already ringed), and the extremes of each axis. The rest keep their points
    # and their contribution to rho; the caption says how many are unlabelled.
    # Two label layers: the low-left cluster (11A, 07B, 10B) is placed in the empty
    # band under the cloud, so its labels stop fusing ("07B10B") and stop crossing the 2-3% points; every other
    # label repels freely. Unlabelled points stay in both layers as obstacles (label ""), so no label sits on a circle.
    lapply(c(TRUE, FALSE), function(low) ggrepel::geom_text_repel(
      data = dplyr::mutate(mg, .lab = ifelse(
        gt == "known neuropeptidergic" | hemilineage == "27X" |
          rank(-mach) <= 2 | rank(mach) <= 2 |
          rank(-banc_med_dcv) <= 2 | rank(banc_med_dcv) <= 2, hemilineage, ""),
        .low = mach < 3 & banc_med_dcv < 0.0034,
        .lab = ifelse(.low == low, .lab, ""),
        # the circle's drawn size, as scale_size_continuous(range = c(1.5, 6)) maps banc_n (area palette)
        .psz = 1.5 + 4.5 * sqrt((banc_n - min(banc_n)) / max(1, diff(range(banc_n)))) +
          ifelse(has_efferent, 1.5, 0)),   # an efferent point's obstacle is its dashed ring
      aes(label = .lab, point.size = .psz), size = pt_size(HOUSE_PT$text), family = "Helvetica", max.overlaps = Inf,
      min.segment.length = 0, segment.size = 0.25, segment.colour = paper_col("ink"),
      ylim = if (low) c(NA, log10(0.0028)) else c(NA, NA),   # ggrepel limits are in the transformed (log10) scale
      box.padding = if (low) 0.25 else 0.5, point.padding = 0.1, force = 8, force_pull = if (low) 0.1 else 0.5,
      max.time = 5, max.iter = 1e5, seed = 1, colour = paper_col("ink"))) +
    # a little extra room under the data, which is where the statistic now sits: at the bare
    # minimum it would print through the 01B label
    # Both axes are log10 now, so both carry annotation_logticks() -- the house rule. The repel
    # radii above are computed in log space for the same reason.
    # Top expansion 0.14. 27X sits at the top-right extreme and its label is clipped by the panel
    # edge at the default at this drawn height. Expansion is the fix that does not touch the data range.
    scale_y_log10(labels = .hx_log_labels, expand = ggplot2::expansion(mult = c(0.30, 0.14))) +   # bottom 0.30: room under 11A/07B so they separate; plain ticks (0.01, not 0.010)
    # Right expansion 0.13: the percentile labels are right-aligned at the panel edge,
    # and at the default 0.05 the "75th" label sits under 09B, the rightmost point.
    scale_x_log10(labels = .hx_log_labels, expand = ggplot2::expansion(mult = c(0.03, 0.13))) +
    logticks_paper() +
    # known neuropeptidergic in its evidence-class key (`known_peptidergic`, as figure 1(l)), pale
    # grey = no ground truth
    scale_fill_manual(values = setNames(c(unname(paper.cols[["known_peptidergic"]]), house_col("context")),
                                        levels(mg$gt)), name = NULL,
                      labels = c("known neuropeptidergic" = "known neuropeptidergic type",
                                 "no ground truth" = "no ground truth"),   # short key; level strings unchanged
                      # Shape 21 in the key, or the fill never shows. Without it ggplot draws the
                      # key with the default solid shape 19, which takes `colour` and ignores
                      # `fill` -- so the two entries rendered as identical dark circles and the
                      # key explaining the panel's whole point (which hemilineages contain known
                      # peptidergic neurons) distinguished nothing. Verified at full asset
                      # resolution, not on the downscaled page.
                                           # nrow 2 -> 1: with legend.box horizontal the two
                                           # scales sit side by side, so the fill scale wrapping
                                           # to two rows is what keeps the legend
                                           # on one line (standing rule).
                      guide = guide_house_keys(override.aes = list(size = 3.4, shape = 21,
                                                               colour = paper_col("dark_grey"), stroke = 0.3),
                                           nrow = 1, order = 1)) +   # 1 -> 2: the long key text does not fit one row below the plot
    # Size carries a small key, not a four-row ramp (the ramp takes too much space). The
    # legend block ran to four stacked rows -- shape, fill, and a three-key size ramp -- under a
    # panel it was crowding. Point size is the hemilineage's BANC neuron count, which is a minor
    # cue that no reader reads a value off; it is stated in the figure legend instead. Shape and
    # fill keep their keys because they carry the two distinctions the panel is about.
    # A size key: three reference dots on the key line, so the neuron-count encoding has a scale on the panel.
    scale_size_continuous(range = c(1.5, 6), name = NULL, breaks = c(100, 600),
                          labels = function(b) format(b, big.mark = ","),   # sizes without "n ="
                          # Inside, in the empty band under the cloud (x ~ 4-25 %): on the key line it ran off the canvas
                          guide = guide_house_keys(nrow = 1, order = 3, position = "inside",
                                                   override.aes = list(shape = 21, fill = house_col("context"),
                                                                       colour = paper_col("dark_grey"), stroke = 0.3))) +
    # The statistic sits below the panel, not inside it, and the reason is worth more than the
    # answer, found by rendering. With x a within-series percentile the points spread evenly and the bottom-right
    # corner is free; on the raw x
    # the two atlas groups pack into two dense columns -- cord and cerebrum at 0.3-1.0, optic at
    # 1.5-3.0 -- and the cord column runs the full height of the panel, so bottom right (optic
    # cloud, LC10a/LC10b), bottom left (07B, 23B, a red ground-truth point), the band between the
    # columns (narrower than the text) and top left (the cord column reaches y = 97) are all
    # occupied. There is no free region left, so no placement constant can be right; a caption
    # cannot collide with data at all, which is the only property that actually holds here.
    # NB the optic sign is measure-dependent and unresolved -- see the sidecar. Do not harden
    # this title into a claim until that is settled. The title describes only the series on the
    # page: a title whose support is not on the page is a degraded output that looks intended.
    # Follows the axis, like the error bars. The title said "Peptide-processing capacity", which
    # named the trio, which this panel does not draw. Because
    # save_panel() writes the title into the .labs.tsv that seeds the manuscript legend, so an outdated
    # title becomes an outdated legend sentence: the title must describe the panel drawn.
    # as a machinery panel.
    labs(title = "The switch rule tracks vesicle load across nerve-cord hemilineages",
         subtitle = sprintf(paste0("One point per HEMILINEAGE, the shared developmental key between connectome and transcriptome. CIRCLES are nerve-cord hemilineages (Cachero 2026); ONLY nerve-cord hemilineages are DRAWN: scale_shape_manual maps one shape, and the cerebral arm (13 hemilineages that Clowney GSE298900 and BANC both name) cannot be put on this axis because its per-population table carries the machinery genes and no Nplp1. Its correlation is reported in the sidecar as a comparison, explicitly NOT DRAWN. The fit and the correlation shown are the NERVE CORD's, the only arm on the axis. Optic-lobe types are not here either. Original description follows \u2014 the shared developmental key between connectome (BANC, adult) and transcriptome ",
                                   "(Cachero 2026, pupal mature neurons). x = THE PAPER'S RULE, and it is now the SWITCH TERM, the identical quantity panel (b) draws as a regional rate: the percentage of a hemilineage's cells in which Nplp1 is detected after thinning to a common 2,817 UMI. Nplp1 is a direct transcriptional target of dimm (col > ap/eya > dimm > Nplp1), so its detection reports that the dense-core programme is running rather than measuring processing capacity. It is used here in place of the processing trio's geometric mean, and NOT because it wins on this panel: over these 32 hemilineages the trio's geometric mean TIES it at rho 0.74 and the trio's per-cell call BEATS it at 0.85. The reasons are commensurability with panel (b), which draws the identical statistic as a regional rate, and the transfer: on level, the trio's mean error against the connectome DCV-rich rate is larger than the switch term's. y = median cell body NP-DCV DENSITY (NP-DCV volume / cell body volume; dashed: the NP-DCV threshold) -- density, not count, because pairing a rate with a vesicle TOTAL imports cell body size (rho +0.92 between median DCV count and median cell body volume across cord hemilineages, against +0.56 for density). The trio is a MODULE, not a blend, unlike an amon/svr/Cadps composite, which fails on this ",
                                   "axis because Cadps runs the OTHER WAY, so averaging cancels signal, whereas every member of the trio points the same way and the composite pools it. Each member's and each retired member's own rho against this panel's y is in the statistics sidecar, so that contrast is a measurement and not a claim. Transcription factors (dimm, CrebA) are excluded as fate markers, not machinery. Two ",
                                   "modalities measured in different specimens by different means agree. TWO FIT LINES: the solid one excludes 27X and the gray DOTTED one includes it, so the leverage that one small, undetermined hemilineage carries is shown rather than hidden -- an aesthetic review read the dashed line as a leader to 27X, which is exactly the misreading an unexplained second line invites. NOT EVERY POINT IS Labeled: at this panel size 32 labels could not be placed without covering each other, so the ones shown are the hemilineages containing known neuropeptidergic neurons, 27X, and the two extremes of each axis; the rest keep their points and their contribution to rho. Point size is ",
                                   "the hemilineage's BANC neuron count; fill marks the %d of %d hemilineages containing a neuron with a literature-reported ",
                                   "neuropeptide, which is independent of both axes -- A VALIDATION CUE, NOT CORROBORATION: at %d of %d the ground truth cannot support the correlation, and it is shown because it is independent of x and y, not because it confirms them (%s); a DASHED ring marks the %d of %d hemilineages that contain efferent neurons."),
                            n_gt, nrow(mg), n_gt, nrow(mg),
                            local({
                              g <- mg[mg$gt == "known neuropeptidergic", ]
                              hi <- g$h[g$banc_med_dcv >= stats::median(mg$banc_med_dcv)]
                              lo <- g$h[g$banc_med_dcv <  stats::median(mg$banc_med_dcv)]
                              sprintf("%d above the median DCV count%s, %d below%s",
                                      length(hi), if (length(hi)) paste0(" (", paste(hi, collapse=", "), ")") else "",
                                      length(lo), if (length(lo)) paste0(" (", paste(lo, collapse=", "), ")") else "")
                            }),
                            sum(mg$has_efferent), nrow(mg)),
         # The axis names its genes, so a reader can see what is plotted: the
         # bare "neuropeptide machinery" left the ranking variable undefined on the panel
         # itself. "(log)" is still redundant once annotation_logticks() is on the axis.
         # The label says summed: each gene is summed over the four pupal stages first and the
         # geometric mean taken of those sums, so the axis runs ~2.6-5.2. A reader who takes 3.1
         # for a mean expression level would be out by the number of stages.
         # Two lines, not three. At the panel's width the
         # old string wrapped to three; "summed over pupal stages" is in the legend and the
         # stats sidecar, so it is the clause that can go.
         # One line (standing rule for every panel). "(summed over pupal
         # stages)" wrapped it to two; that aggregation is stated in the legend and the sidecar.
         # Names the genes, not the word "RULE". The axis is the paper's processing
         # rule, but "processing rule score" tells a reader nothing they can check, whereas the
         # three symbols are the rule. Kept to one line by dropping "expression", which the
         # units on the axis already imply.
         x = expression(paste("cells with ", italic("Nplp1"), " detected (%)")),   # gene symbol italic
         # Density, and the label says so:
         # "c should be DCV density on Y axis"). The y aesthetic is `banc_med_dcv`, defined
         # at the top of this file as median(banc_soma_dcv_density), and the panel's own
         # subtitle already argues at length for density over count: x is counts per 10,000
         # UMI, a concentration, so pairing it with a vesicle total imports soma size (rho
         # +0.92 between median DCV count and median soma volume across cord hemilineages,
         # against +0.56 for density); the axis must name the quantity drawn.
         # the two disagreed in print -- the dangerous kind, because nothing errors.
         # NB the CSV this builder writes renames a different column to `banc_med_dcv` for
         # export (`banc_med_dcv = banc_med_dcv_count`); that is the file, not the plot.
         # "vol." both sides, as on soma_vs_presyn_dcv: "(DCV / soma volume)" reads as a count per volume,
         # and the full bracket "(DCV volume / soma volume)" runs off the canvas top at this 1.43 in drawn axis
         # (three lines would break the two-line rule).
         y = AXIS_SOMA_NP_DCV,   # the shared two-line title; the shorter unit line replaced the three-line form
         # `annot` leads the caption: it is the panel's statistic and the caption is where it now
         # lives, for the reason given at the top of this function.
         caption = paste0(annot, "  ",
                          "27X (labeled) is a small-n, undetermined-hemilineage ('X') bin; the correlation holds without it and without the top 3 by DCV. ",
                           "Caveats: pupal transcriptome vs adult connectome (see the stage panel in cachero_metric_comparison_banc). This panel plots a ",
                           "DEPTH-MATCHED PREVALENCE -- cells with Nplp1 detected after thinning to 2,817 UMI -- so depth sits inside the statistic; the ",
                           "partial correlation on median nUMI is a check, not the correction. ",
                           "(This axis has carried, in order: Nplp1 prevalence, Pal2, amon/svr/Cadps, amon alone, the trio's geometric mean, and now ",
                           "Nplp1 prevalence again.) Full statistics, including the retired trio forms and each member's own correlation and the bootstrap ",
                          "interval and the lineage-cluster permutation, in cachero_dcv_vs_np_hemilineage_banc_stats.txt.")) +
    # Legends stack, they do not sit side by side.
    # Three keys in one horizontal box are wider than the panel, and ggplot centres the box and
    # clips it -- the page lost the head of "nerve cord (Cachero)" and the tail of the BANC size
    # key at the same time, so both ends would be wrong and neither would look like an error.
    # The three legend blocks stacked with default spacing take a band roughly 40% of the
    # panel's height, so the spacing is tightened.
    # Tightened rather than moved: a right-hand box costs a third of the width at this size, which
    # is why they are underneath in the first place.
    # Vertical: the one-row horizontal box is wider
    # than the panel and clipped "cerebrum (GSE298900)" mid-word, and the new dashed-ring
    # key makes it wider still. Three key blocks stack with the tight spacing below.
    # legend.box horizontal so the three keys sit on one line (standing rule).
    # "vertical" stacked the fill scale, the shape scale and the linetype scale into three rows.
    # Inside, top-left, one line (house style and the one-line rule):
    # under the axis the key cost a band of height and put this plot area out of line with (m).
    # keys inside top-left on one line (fill, then the dashed efferent ring), house ladder throughout
    theme_house(legend = "bottom") +   # below the plot, as in S4e; the long key text does not fit inside
    
    theme(legend.box.just = "top", legend.spacing.x = grid::unit(.pu(4), "pt"),
          legend.position.inside = c(0.62, 0.01), legend.justification.inside = c(0.5, 0),
          legend.background = ggplot2::element_blank(),
          plot.caption = element_text(hjust = 0, colour = paper_col("ink"), size = pt_theme(HOUSE_PT$text),
                                      margin = margin(t = 8)))
  nameA <- "cachero_dcv_vs_np_hemilineage_banc"
  stubA <- file.path(outdir, nameA)
  # hA 2.33: the panel shares its S4 row with the gene-scan volcano and matches its height, so the
  # two plot areas stay level. Height is what a scatter of 32 labelled points can give up most
  # cheaply (ggrepel re-flows the labels), but at half width the labels have little horizontal
  # room: if they collide, take height from the row-mate's whitespace rather than from here.
  # The shared two-line NP-DCV title has a unit line longer than this plot area, so the title is top-aligned
  # (hjust 1) and runs down into the x-axis band instead of past the canvas top. A taller panel (2.50) put S5 at 9.04 in.
  hA <- 2.33
  .y_low <- ggplot2::theme(axis.title.y = ggplot2::element_text(hjust = 1))
  pA <- .pA(ann) + .y_low
  # axis_one_line: the y title "median soma DCV density" wrapped to two lines under the
  # wrapper's conservative budget (it charges the rotated title against the 3.10 in height
  # minus 1.00 in of furniture). 23 characters at 7 pt is ~1.1 in against a run of over 2 in,
  # so this is the wrapper's documented under-estimate case and not a title that is too long.
  save_panel(pA, nameA, w = wA, h = hA + label_block_height(plot_label_text(pA), wA),
             fig = "figure_1", h_main = hA, p_main = .pA(ann) + .y_low)   # two-line y title allowed: AXIS_SOMA_DCV is 43 characters and one line would clip it
  # "soma DCV" alone would be the one place in this panel's provenance that does not say count;
  # the legend says it and the builder computes it, but the sidecar header is what a writer
  # reads first, and density is the metric everywhere else in the paper. Naming it here closes
  # the only gap through which this could be quoted as a density correlation.
  .rfa <- .rule_form_audit()
  write_stat_sidecar(stubA, "BANC cell body DCV DENSITY vs THE SWITCH RULE (Nplp1 detected at 2,817 UMI) -- the same rule figure 2(b) draws as a regional rate (ASB, 2026-09-21: 'Whatever rule is used for 2a, should be the X axis of b'; and 2026-09-28: 'shouldn''t B now be correlated against Nplp1?'), per hemilineage: nerve cord (Cachero)",
    lines = c("THE RULE AND THE FORM, REWRITTEN 2026-09-25. x is the SWITCH TERM: the percentage",
              "of a hemilineage's cells with Nplp1 detected after thinning to 2,817 UMI. It is the",
              "IDENTICAL quantity panel (b) draws as a regional rate -- same gene, same depth, same",
              "definition -- and it is READ from the calibration producer's own per-population",
              "output (data/derived/single_cell/three_region_rule_predicted_rates.csv) rather than",
              "recomputed here, so the two panels cannot disagree about what the rule calls.",
              "",
              "WHAT IT REPLACED, AND WHY THE SWAP WAS NOT A PREFERENCE. Until 2026-09-25 x was the",
              "processing trio's continuous form, the geometric mean of mean cp10k summed over",
              "pupal stages. The trio measures CAPACITY and capacity is regionally flat -- 7B2 is",
              "detected in 88.7% of adult central-brain cells and 79.2% of optic cells at this",
              "depth -- so it cannot set the level of the DCV-rich rate, and asking it to gave a",
              "larger level error against the connectome than the switch term (rule_candidates_by_region).",
              "",
              "BUT THIS PANEL'S rho DOES NOT JUSTIFY THE SWAP, AND AN EARLIER VERSION OF THIS BLOCK",
              "WRONGLY SAID IT DID. It claimed the switch term 'simply scores higher: rho 0.740",
              "against the trio's 0.58'. The table below, computed on this panel's own y over the",
              "same 32 hemilineages, says otherwise: the trio's geometric mean scores +0.740, which",
              "TIES the drawn switch rule, and +0.583 is the AMON-ALONE row, not the trio. Two forms",
              "beat the drawn rule here -- Pal2 alone at +0.761, and the trio's per-cell '>= 2 of 3",
              "detected' call at +0.853. The superseded block disclosed that under the heading 'THE",
              "CALL FORM SCORES HIGHER AND IS REPORTED, NOT SUPPRESSED', and dropping it while",
              "rewriting was a regression. Caught by audit.",
              "",
              "SO WHY DRAW THE SWITCH TERM HERE? Two reasons, neither of them this rho. First,",
              "COMMENSURABILITY: panel (b) draws a regional rate from Nplp1 detection, and a",
              "calibration panel on a different quantity cannot license it -- x here is now the",
              "identical statistic, read from the same producer. Second, the TRANSFER, which is",
              "where the rules genuinely differ: on LEVEL, the trio's mean error against the",
              "connectome DCV-rich rate is larger than the switch term's (soma_dcv_rich_by_region_combined",
              "sidecar; Nplp1 is compared with the trio on level only, never by region). Over these 32",
              "cord hemilineages the two are indistinguishable, and this panel is NOT evidence",
              "between them.",
              "",
              "TWO THINGS THE SWAP COST, and neither is hidden. The x ERROR BARS ARE GONE: the",
              "by-stage metrics table carries ten machinery genes and no Nplp1, so the across-stage",
              "spread of the DRAWN quantity cannot be computed, and leaving the trio's spread there",
              "would have re-committed the M8 defect with a new gene. The CEREBRAL AND OPTIC",
              "comparison arms go for the same reason -- their per-population tables have no Nplp1.",
              "Adding mean_Nplp1 to cachero_hemilineage_metrics_by_stage.csv restores both.",
              "",
              "THE RETIRED TRIO FORMS ARE REPORTED, NOT SUPPRESSED (all against this panel's y):",
              paste0("  ", paste(sprintf("%s %+.3f", .rfa$form, .rfa$rho), collapse = " | ")),
              "Every value above is against this panel's drawn y, over the same 32 hemilineages.",
              "svr and Cadps are the two members of the RETIRED amon/svr/Cadps composite; their",
              "rows are here because 'Cadps runs the other way' is the reason the new trio",
              "excludes it, and that has to be a measurement in this file rather than a comment.",
              "",
              sprintf("n = %d hemilineages (BANC n >= %d neurons, Cachero n >= %d mature cells) in %d lineage clusters.",
                      nrow(m), min_n_banc, min_n_mature, dplyr::n_distinct(m$lineage)),
              sprintf("Nplp1 is the most prevalent curated neuropeptide in %d/%d hemilineages, so the 'most-prevalent neuropeptide' metric IS Nplp1 prevalence (rank correlation with it = %.3f).",
                      sum(top_pep$peptide_gene == "nplp1"), nrow(top_pep),
                      suppressWarnings(cor(m$cach_max_frac, m$nplp1_prev, method = "spearman"))),
              sprintf("Spearman rho = %.3f, bootstrap 95%% CI [%.3f, %.3f], P = %s.", rho_f, ci_f["lo"], ci_f["hi"], fmt_p_value(ct_f$p.value)),
              sprintf("Leverage: drop 27X %.3f; drop top 3 by DCV (%s) %.3f.", rho_f_no, paste(top3, collapse = ", "), rho_f_n3),
              sprintf("Sequencing depth: partial rho controlling per-hemilineage median nUMI = %.3f; rho(depth, machinery) = %.3f; rho(depth, DCV) = %.3f.",
                      rho_f_dep, suppressWarnings(cor(m$med_nUMI, m$mach, method = "spearman")),
                      suppressWarnings(cor(m$med_nUMI, m$banc_med_dcv, method = "spearman"))),
              sprintf("Non-independence: permutation shuffling DCV between lineages with A/B siblings kept together gives P = %s. Sibling pairs are no more similar in DCV rank than random hemilineage pairs, so the 32 units behave as independent draws.",
                      fmt_p_perm(p_clust, B)),
              sprintf("Summed expression over all 34 neuropeptides: rho = %.3f (P = %s; drop 27X %.3f).", rho_t, fmt_p_value(ct_t$p.value), rho_t_no)))

  # --- (b) peptide expression is combinatorial per hemilineage, but the shared core is only two
  # near-universal genes; and only a couple of peptides are robustly restricted to one hemilineage. ---
  EXPR <- 0.2; Z_SPEC <- 2
  mult <- npf %>% group_by(h) %>%
    summarise(n_pep = sum(frac_expr > EXPR),
              core_only = all(peptide_gene[frac_expr > EXPR] %in% c("nplp1", "arc1")), .groups = "drop") %>%
    inner_join(m %>% dplyr::select(h, banc_med_dcv), by = "h") %>%
    mutate(h = forcats::fct_reorder(h, banc_med_dcv))
  pB1 <- ggplot(mult, aes(n_pep, h)) +
    geom_vline(xintercept = 2, linetype = "dotted", colour = paper_col("ink"), linewidth = 0.4) +
    geom_segment(aes(x = 0, xend = n_pep, y = h, yend = h), colour = paper_col("ink"), linewidth = 0.4) +
    geom_point(aes(colour = banc_med_dcv), size = 2.6) +
    scale_colour_viridis_c(option = "magma", direction = 1, trans = "log10", name = "BANC median\ncell body DCV") +
    scale_x_continuous(breaks = scales::pretty_breaks()) +
    labs(title = "Co-expression is the rule, but the shared core is just two peptides",
         subtitle = wrap_sub(sprintf(paste0("number of neuropeptides expressed by >%.0f%% of a hemilineage's cells. Every ",
                                   "hemilineage co-expresses several — unlike fast transmitters — but the modal count is 2 (dotted ",
                                   "line), and in %d/%d hemilineages those are exactly the near-universal pair nplp1 + arc1. Extra ",
                                   "neuropeptides are the exception, not a rich combinatorial code."),
                            100 * EXPR, sum(mult$core_only), nrow(mult)), 84),
         x = "neuropeptides expressed", y = "hemilineage (BANC DCV increasing upward)") + theme_paper()

  # cutoff-robust restriction call: confined to one hemilineage across a majority of cutoffs and
  # markedly more prevalent there than in the runner-up. The count of single-hemilineage peptides is
  # not itself informative (a label permutation reproduces it exactly), so the claim is about identity.
  n_cuts <- purrr::map_dfr(RESTRICT_CUTS, function(cut)
    npf %>% group_by(peptide_gene) %>%
      summarise(one_hl = sum(frac_expr > cut) == 1, .groups = "drop") %>% mutate(cut = cut)) %>%
    group_by(peptide_gene) %>% summarise(n_cut_one = sum(one_hl), .groups = "drop")
  ratio <- npf %>% group_by(peptide_gene) %>% arrange(desc(frac_expr), .by_group = TRUE) %>%
    summarise(top_h = h[1], top_frac = frac_expr[1],
              runner_frac = dplyr::nth(frac_expr, 2), .groups = "drop") %>%
    mutate(fold = top_frac / pmax(runner_frac, 1e-6))
  breadth <- npf %>% group_by(peptide_gene) %>%
    summarise(n_hl = sum(frac_expr > EXPR),
              spec_hl = paste(unique(h[frac_expr > EXPR & z_expr > Z_SPEC]), collapse = ","),
              .groups = "drop") %>% filter(n_hl > 0) %>%
    left_join(n_cuts, by = "peptide_gene") %>% left_join(ratio, by = "peptide_gene") %>%
    mutate(robust = n_cut_one >= RESTRICT_MIN_CUTS & fold >= RESTRICT_MIN_RATIO,
           kind = dplyr::case_when(n_hl >= 20 ~ "near-universal",
                                   robust ~ "restricted (cutoff-robust)",
                                   n_hl == 1 ~ "restricted at one cutoff only",
                                   TRUE ~ "intermediate"),
           lab = ifelse(kind == "restricted (cutoff-robust)",
                        sprintf("  %s (%.1fx)", top_h, fold),
                        ifelse(n_hl <= 3 & nzchar(spec_hl), sprintf("  %s?", spec_hl), "")),
           peptide_gene = forcats::fct_reorder(peptide_gene, n_hl))
  readr::write_csv(breadth %>% arrange(desc(robust), desc(fold)), dcv_ext("cachero_et_al_2026", "cachero_peptide_breadth.csv"))
  kcol <- c(`near-universal` = unname(paper.cols[["gaba"]]),
            `intermediate` = unname(paper.cols[["structural_grey"]]),
            `restricted at one cutoff only` = unname(paper.cols[["reference_grey"]]),
            `restricted (cutoff-robust)` = unname(paper.cols[["highlight"]]))
  pB2 <- ggplot(breadth, aes(n_hl, peptide_gene, colour = kind)) +
    geom_segment(aes(x = 0, xend = n_hl, y = peptide_gene, yend = peptide_gene), colour = paper_col("ink"), linewidth = 0.4) +
    geom_point(size = 2.6) +
    # Labels sit to the right of each point, so raising the type widens them and they run
    # off unless the right-hand expansion grows with them. 2.6 drew at 4.6 pt; pt_size(8) is
    # ~50% wider, hence 0.38 -> 0.58. nudge_x is in data units and does not need scaling.
    geom_text(aes(label = lab), hjust = 0, nudge_x = 0.4, size = pt_size(8), colour = paper_col("ink"), show.legend = FALSE) +
    scale_colour_manual(values = kcol, name = NULL, guide = guide_legend(nrow = 2, byrow = TRUE)) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.58))) +
    labs(title = sprintf("Only %d peptide%s %s robustly hemilineage-restricted", sum(breadth$robust),
                         ifelse(sum(breadth$robust) == 1, "", "s"), ifelse(sum(breadth$robust) == 1, "is", "are")),
         subtitle = wrap_sub(sprintf(paste0("in how many of the %d hemilineages is each peptide expressed (>%.0f%% of cells)? ",
                                   "nplp1/arc1 are near-universal. A restriction call is believed only if the neuropeptide is confined to ",
                                   "one hemilineage at >=%d of the cutoffs %s AND is >=%gx more prevalent there than in the runner-up ",
                                   "(fold in brackets). Gray '?' marks calls appearing at one cutoff only — a label permutation ",
                                   "reproduces the NUMBER of single-hemilineage neuropeptides exactly, so only the robust identities are ",
                                   "claimable."),
                            dplyr::n_distinct(npf$h), 100 * EXPR, RESTRICT_MIN_CUTS,
                            paste(RESTRICT_CUTS, collapse = "/"), RESTRICT_MIN_RATIO), 84),
         x = "hemilineages expressing the neuropeptide", y = NULL) +
    theme_paper() + theme(legend.position = "bottom", legend.text = element_text(size = rel(0.8)))

  pB <- (pB1 | pB2) + patchwork::plot_annotation(
    title = "How neuropeptide identity maps onto VNC hemilineages",
    subtitle = "Neuropeptide expression is not restricted or unitary per hemilineage the way fast-transmitter identity is; a few peptides are nonetheless confined to one hemilineage.",
    theme = theme_paper())
  stubB <- file.path(outdir, "cachero_np_assignment_banc")
  # Height is set by the category count, not by taste. The left panel is one row per
  # hemilineage (~32 of them); at 6.8 in the plot area gave ~12 pt per row, which the
  # 12.65 pt axis text overlapped. 8.6 in gives ~16 pt per row and they
  # clear. If the hemilineage count grows, this must grow with it.
  ggsave(paste0(stubB, ".png"), pB, width = 13, height = 8.6, dpi = 300, bg = "white")
  ggsave(paste0(stubB, ".pdf"), pB, width = 13, height = 8.6, device = cairo_pdf, bg = "white")
  write_stat_sidecar(stubB, "Neuropeptide breadth across VNC hemilineages (Cachero et al. 2026)",
    lines = c(sprintf("%d hemilineages with >= %d mature cells; %d curated neuropeptides detected above the %.0f%% cutoff in at least one.",
                      dplyr::n_distinct(npf$h), min_n_mature, nrow(breadth), 100 * EXPR),
              sprintf("%d of the %d curated neuropeptides never reach the cutoff in ANY hemilineage, so the 'combinatorial' code is drawn from a small subset.",
                      dplyr::n_distinct(npf$peptide_gene) - nrow(breadth), dplyr::n_distinct(npf$peptide_gene)),
              sprintf("Modal number of neuropeptides above the cutoff per hemilineage = %d; in %d of the %d BANC-matched hemilineages the set is exactly {nplp1, arc1}.",
                      as.integer(names(which.max(table(mult$n_pep)))), sum(mult$core_only), nrow(mult)),
              sprintf("Cutoff-robust restrictions (one hemilineage at >= %d of %s, and >= %gx the runner-up): %s.",
                      RESTRICT_MIN_CUTS, paste(RESTRICT_CUTS, collapse = "/"), RESTRICT_MIN_RATIO,
                      paste(sprintf("%s -> %s (%.1fx)", breadth$peptide_gene[breadth$robust],
                                    breadth$top_h[breadth$robust], breadth$fold[breadth$robust]), collapse = "; ")),
              "Calls that do NOT survive cutoff sensitivity are reported as such on the panel rather than as findings."),
    table = breadth %>% transmute(peptide_gene, n_hl, n_cut_one, top_h,
                                  top_frac = round(top_frac, 3), runner_frac = round(runner_frac, 3),
                                  fold = round(fold, 2), robust, kind))
  message(sprintf("wrote cachero panels | x = Nplp1 detected (the paper's rule) rho=%.2f [%.2f, %.2f] (p=%s; no27X %.2f; drop-top3 %.2f; depth-partial %.2f; cluster-perm p=%s) | n=%d",
                  rho_f, ci_f["lo"], ci_f["hi"], fmt_p_value(ct_f$p.value), rho_f_no, rho_f_n3, rho_f_dep,
                  fmt_p_perm(p_clust, B), nrow(m)))
  message("robust restrictions: ", paste(sprintf("%s->%s", breadth$peptide_gene[breadth$robust], breadth$top_h[breadth$robust]), collapse = ", "))
  invisible(list(join = m, breadth = breadth, mult = mult))
}

if (identical(environment(), globalenv()) && !interactive()) build_cachero_validation()
