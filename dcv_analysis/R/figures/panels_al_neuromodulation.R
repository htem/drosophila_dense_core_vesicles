## Figure 7, antennal-lobe portion: the model, and what postsynaptic gain and the time constant do
## to the odour categories reaching the lateral horn and the mushroom body.
##
## The figure shows the phenomenon in the units it happens in (influence, time, and a count of cells), as a
## visually interpretable thought experiment; the rank statistics live in the sidecars and the supplement.
##
## The pipeline: derive W from the connectome, input-normalise it,
## apply the knob for the DCV-rich cell type under investigation, solve influence, and read
## out the re-ranking of sensory channels at a population that is neither the knob nor its direct
## partners. Two knobs: postsynaptic gain read at steady state, and the time
## constant read as latency to half-maximum (no presynaptic gain).
##
## Why latency to half-maximum and not time-to-peak. Chosen on two criteria, scored in
## data/derived/fig6_tau_readout_choice.csv: it is the only temporal readout whose re-orderings are
## organised by cell_function_detailed above a label-permutation null (eta2 0.228 vs null 0.183,
## p = 0.020; time-to-peak p = 0.095), and it discriminates modulators far better (diversity 0.697
## vs 0.525). Time-to-peak moves more ranks and flips the first-arriving channel more often, but
## does so similarly whichever modulator is used -- more sensitive, less specific.
##
## the control that makes the timing panel clean. The time constant is the only knob that is not a
## change to W; it never enters the operator and so cannot move the steady state. Measured on this
## network: Pearson and Spearman correlation between the tau = 1 and tau = 10 asymptotes are both
## 1.00000000, and the same manipulation that moves 89.5% of latency ranks moves exactly 0.000% of
## amplitude ranks. So a timing shift here carries no amplitude confound.
##
## no titles on the panels: save_panel() strips a title into the legend (house convention).

# Relative to the REPO root, which is the house convention (panels_rule_candidates.R does the
# same); no REPO variable is defined anywhere in this repo.
F6AL_RV   <- "data/derived"
# Signed or unsigned influence: one switch, one code path. The environment variable
# figure look, if we used unsigned, rather than signed influence?" The environment variable
# F6_INFLUENCE, read when this file is sourced, selects which review tables every builder in this
# file and in panels_f7al_{flavour,glomflavour,differential}.R reads, and which figure directory
# save_panel() writes to:
#   "signed"           data/derived/influence/al_neuromod_<name>.csv            -> figures/figure_7_signed_unsil/links/
#   "unsigned"         data/derived/al_neuromod_<name>_unsigned.csv   -> figures/figure_7_unsigned/links/
# The unsigned tables are written by python/al_neuromod_tables_unsigned.py (not in this repo) from the unsigned sweep
# (python/al_neuromod_unsigned_sweeps.py (not in this repo): |W| pinned to the signed radius 0.8517, gain ladder /1.2 ..
# x1.2 -- the largest symmetric ladder stable for all 13 modulators, see
# python/al_neuromod_unsigned_ladder.py (not in this repo); tau ladder unchanged). The builders are not copied; f7al_rv()
# is the only place the suffix exists. Set the variable before sourcing (Sys.setenv or the shell),
# e.g. F6_INFLUENCE=unsigned Rscript R/figures/build_f7al_unsigned.R (not in this repo).
#
# The flavour tables are the exception, and deliberately. Their quantity is the share of reachable
# (readout, channel) pairs that are net excited; unsigned every reached pair is excited, so the
# share is 100% everywhere and its shift identically 0 (data/derived/al_neuromod_odour_profiles_unsigned.csv
# is on file to show it). Unsigned, those three builders therefore read the _unsigned_adj variant,
# whose pct_*/pp_shift columns hold the mean adjusted influence (log units) over reached pairs
# rather than a percentage -- same schema, different quantity, and the panel's strength labels are
# then in log units, which the sidecar states.
#
# The silencing rule is a second dimension of the same switch (every sensory channel other than the stimulated
# one is silenced, paper-wide). F6_SILENCED=1 selects the tables
# solved under the rule on the 22-modulator pool (python/influence/al_neuromod_sweeps_sil.py + al_neuromod_tables_sil.py):
#   signed   + silenced   data/derived/influence/al_neuromod_<name>_sil.csv            -> figures/figure_7_sil/links/
#   unsigned + silenced   data/derived/influence/al_neuromod_<name>_unsigned_sil.csv   -> figures/figure_7/links/  (the default)
# (flavour tables unsigned -> _unsigned_sil_adj for the gain knob, _unsigned_sil_tau for the time
# constant). The suffix is the only thing that differs, so the two bases can never be read into one panel.
# The defaults are unsigned + silenced. The paper-wide convention (basis, silencing, pin, both ladders) is
# written in settings/influence_convention.csv (pin 0.8517 = the signed radius: pin 0.99 cannot carry the
# x1.34 gain ladder on the silenced unsigned AL operator, 4 of 22 modulators unstable). Under the defaults the main
# assets go to figures/figure_7/links/; the signed unsilenced assets are in figures/figure_7_signed_unsil/links/
# for the signed-vs-unsigned comparison supplement. The other two combinations have their own
# directories (figure_7_sil = signed silenced, figure_7_unsigned = unsigned unsilenced).
F6_INFLUENCE <- Sys.getenv("F6_INFLUENCE", "unsigned")
F6_SILENCED  <- Sys.getenv("F6_SILENCED", "1") %in% c("1", "true", "TRUE", "yes")
stopifnot(F6_INFLUENCE %in% c("signed", "unsigned"))
# The flavour tables come in two knobs. The three profile tables are per-category departures under
# one knob: `knob = "gain"` reads the gain-top table (unsigned: the _adj mean-adjusted-influence
# variant, see below), `knob = "tau"` the _tau table -- mean latency to half-maximum over reached
# pairs at tau x3 minus baseline, in base time constants (python/influence/al_neuromod_tables_sil.py). The time
# constant is the primary knob of the figure (on a non-negative operator a uniform gain is close
# to a Perron-mode rescaling and reorders little), so the main
# flavour panel reads "tau" and the gain version is a supplement panel.
F6AL_PROFILE_TABLES <- c("odour_profiles", "glomerulus_profiles", "glomerulus_flavour")
f7al_suffix <- function(name = "", knob = "gain") {
  suf <- if (F6_INFLUENCE == "unsigned") "_unsigned" else ""
  if (F6_SILENCED) suf <- paste0(suf, "_sil")
  if (name %in% F6AL_PROFILE_TABLES) {
    stopifnot(knob %in% c("gain", "tau"))
    if (knob == "tau") suf <- paste0(suf, "_tau")
    else if (F6_SILENCED) suf <- paste0(suf, "_logfold")   # gain knob: mean log-fold over reached pairs (both bases)
    else if (F6_INFLUENCE == "unsigned") suf <- paste0(suf, "_adj")   # the unsilenced unsigned run's older variant
  }
  suf
}
f7al_rv <- function(name, knob = "gain") {
  f <- file.path(F6AL_RV, sprintf("influence/al_neuromod_%s%s.csv", name, f7al_suffix(name, knob)))
  if (!file.exists(f)) stop("f7al_rv: no table ", f, " for F6_INFLUENCE=", F6_INFLUENCE, " F6_SILENCED=", F6_SILENCED)
  f
}
F6AL_PAGE <- PAGE_W

# ---- shared: the modulator's cell_class, and its colour ---------------------------------------
# Points in g and labels in h coloured by cell_class, as well as
# in e (show legend only in the first location for this, i.e. at e)."
#
# The class is looked up, not inferred from the name. data/reference/al_modulator_classes.csv is written
# by python/fig7_modulator_class.py (removed in aeac5733bf) from data/fafb/fafb_783_meta_np.csv `cell_class`, for the
# modulator list it finds in the sweep caches and the panel tables (not a hardcoded count) -- so
# VP2+Z_lvPN resolves through the cell type actually swept (CB3623, an
# antennal_lobe_projection_neuron) rather than through a hemibrain name, and the ORN forms resolve
# through ORN_DM1 / ORN_DM5. One lookup, used by (e), (g), (h).
#
# Four classes, not three: the AL DCV-rich manipulation pool includes
# allowed to include DCV-rich antennal lobe centrifugal neurons as well"): the nine types of
# data/derived/influence/al_neuromod_centrifugal_pool.csv are labelled `AL centrifugal` whatever their FAFB class.
F6AL_CLASS_CSV <- "data/reference/al_modulator_classes.csv"

# display names for the classes, and the one order they are shown in
F6AL_CLASS_LABELS <- c(antennal_lobe_local_neuron      = "AL local neuron",
                       antennal_lobe_projection_neuron = "AL projection neuron",
                       olfactory_receptor_neuron       = "olfactory receptor neuron",
                       thermosensory_receptor_neuron   = "thermosensory receptor neuron",   # TRN_VP3b, Figure 7c
                       lateral_horn_neuron             = "lateral horn, pooled by cluster",  # LH_C*, Figure 7c
                       `AL centrifugal`                = "AL centrifugal")

#' cell_class for each modulator name; errors on an unknown modulator rather than returning NA.
f7al_modulator_class <- function(modulator) {
  d <- utils::read.csv(F6AL_CLASS_CSV, stringsAsFactors = FALSE)
  k <- d$cell_class[match(modulator, d$modulator)]
  if (anyNA(k))
    stop("f7al_modulator_class: not in ", F6AL_CLASS_CSV, ": ",
         paste(unique(modulator[is.na(k)]), collapse = ", "))
  k
}

#' The class colours, keyed by cell_class. The keys are the classes' own palette entries
#' (antennal_lobe_local_neuron, antennal_lobe_projection_neuron, olfactory_receptor_neuron, and
#' `centrifugal` for the AL centrifugal pool), all present in settings/paper_colours.csv and all
#' far from the two readout colours (CIE dE 43-131 against lateral_horn_output_neuron and KCab; the
#' closest pair is centrifugal deep pink vs KCab purple at 43, still well apart). Known limit,
#' two of the four are light: the ORN yellow has a 1.3:1 contrast on white
#' and the LN peach 1.8:1 -- so as text they are faint; the PN rust (3.8:1) and the centrifugal
#' pink (3.6:1) are fine. Points carry an ink outline for this reason.
# AL modulator class in its palette hues ("AL modulator class" named).
f7al_class_colours <- function() {
  v <- c(antennal_lobe_local_neuron      = paper_col("alln"),
         antennal_lobe_projection_neuron = paper_col("antennal_lobe_projection_neuron"),
         olfactory_receptor_neuron       = paper_col("olfactory_receptor_neuron"),
         thermosensory_receptor_neuron   = paper_col("thermosensory_receptor_neuron"),
         lateral_horn_neuron             = paper_col("lateral_horn_neuron"),
         `AL centrifugal`                = paper_col("centrifugal"))
  stopifnot(identical(names(v), names(F6AL_CLASS_LABELS)))
  v
}

#' The class legend, drawn once on the page, at (e). A manual colour scale on a dummy aesthetic
#' is not available for axis text, so the legend is a zero-size point layer the caller adds.
f7al_class_scale <- function(guide = "none", present = names(F6AL_CLASS_LABELS)) {
  br <- intersect(names(F6AL_CLASS_LABELS), present)   # key lists only the classes a panel draws
  ggplot2::scale_colour_manual(values = f7al_class_colours(), labels = F6AL_CLASS_LABELS[br],
                               breaks = br, name = NULL, guide = guide)
}

# ---- (a2) the model written out, and where the two knobs enter ---------------------------------
# A panel after a that gives the equations used and highlights how gain
# is implemented and how tau is changed (not the steady-state version, as we cannot use that for the
# Tau tweaks)."
#
# The last clause is the point of the panel. The fixed point x* = (I - W)^-1 s does not contain tau,
# so no steady-state formulation can express a time-constant change at all. That is
# why the dynamics are written as an ode here and why the readouts differ between the two knobs:
# gain is read at the fixed point, the time constant only on the route to it. The panel says so in
# its last two rows rather than leaving the reader to notice.
#
# Drawn with plotmath; every expression was parse-checked before composing.

build_f7al_equations <- function(slot_in = F6AL_PAGE * 4 / 12) {
  rows <- data.frame(
    # Five rows: the explanatory last line is not drawn.
    # text 'go gain ...'." Replacing only the label with NULL left 6 y positions against 5 labels
    # and data.frame() refuses to recycle them, so the y and hl vectors have to lose their entry
    # too. The remaining rows are spread back over the same vertical extent.
    y  = c(6, 4.9, 3.7, 2.5, 1.2),
    lab = c(
      "tau[i] ~~ frac(d*x[i], d*t) ~~ '=' ~~ -x[i] + sum(W[ij]*x[j], j) + s[i]",
      # Unsigned: no transmitter sign sigma; the operator
      # is |W|, pinned to the signed operator's radius 0.852 (settings/influence_convention.csv).
      "W[ij] ~~ '=' ~~ c[ij] / sum(c[ik], k) * ',' ~~ lambda[max](W) ~~ '=' ~~ 0.852",
      # arrow and element-of as real Unicode characters in quoted strings: plotmath's symbol('\\256') and %in% use the
      # Symbol font, which the PDF/cairo device does not carry here, so they drew as empty squares.
      "'gain' ~~ W[ij] ~~ '\u2192' ~~ g*W[ij] ~~ 'for' ~~ i ~~ '\u2208' ~~ M",
      "'time constant' ~~ tau[i] ~~ '=' ~~ tau ~~ 'for' ~~ i ~~ '\u2208' ~~ M",
      # Silencing: channel k is solved on W[k], the operator with every other sensory
      # neuron removed, so x* is channel k's alone.
      # no "has no tau" note (explanatory text); the legend says influence does not depend on tau
      "x[k]^'*' ~~ '=' ~~ (I - W[k])^-1 ~~ s[k]"),
    stringsAsFactors = FALSE)
  # No filled boxes (house furniture): the two knob rows would be the page's only filled boxes; they
  # are the manipulations, which the lead names. Plotmath sets sub- and superscripts at 0.7 x, so the equations
  # print at 5 / 0.7 = 7.1 pt: the 7 pt title size with indices at the 5 pt floor (at 7.0 they printed 4.9 pt).
  ggplot2::ggplot(rows, ggplot2::aes(0, y)) +
    house_text(ggplot2::aes(label = lab), parse = TRUE, pt = HOUSE_PT$dense / 0.7, hjust = 0.5) +
    ggplot2::coord_cartesian(xlim = c(-1.08, 1.08), ylim = c(0.90, 6.4), clip = "off") +
    ggplot2::theme_void()
}


# Signed adjusted influence: the exact transform.
#
# The legend wrote it "sign(x) . log|x| + 24", which is not what the pipeline computes and is not
# reproducible: with the constant outside, every value would land near 24 +/- 16 and none could be
# negative, whereas the plotted baselines run -6.82 to +10.53. The constant is inside:
#
#     adjusted_signed(x) = sign(x) * ( log|x| + ADJUSTMENT_CONSTANT ),   non-finite -> 0
#     ADJUSTMENT_CONSTANT = 24
#
# Verified, not inferred. Re-solving the baseline steady state from handoff/f6_setup.npz and
# handoff/f6_Jp.npz and applying that expression reproduces the stored
# handoff/f6_adj_signed_base.npy (6,394 readouts x 53 channels) with a maximum absolute difference
# of 0.0e+00 over all 338,882 entries, including all 371 exact zeros. The two alternative readings
# -- sign(x)*log|x| + 24, and the unsigned log|x| + 24 -- miss by 48.0 and 46.1 respectively.
#
# Where the 24 comes from. It is the house ADJUSTMENT_CONSTANT, inherited from the influence-maps
# recipe (connectome_influence_maps/python/01_function_bodypart_influence.py line 46:
# ADJUSTMENT_CONSTANT = 24; adjusted_influence = log(median_influence) + 24, non-finite -> 0), and
# it is the same constant R/startup/influence_norm.R and R/figures/panels_influence_function_heatmap.R
# already use. Its job is to keep log influence positive: raw influences run down to about e^-24,
# so the constant places the transform's zero at |x| = e^-24 = 3.8e-11 and the readable range above
# it. It is a house convention for a floor, not an arbitrary offset.
#
# The DCV implementation differs from the inherited recipe in one respect, and it matters. The
# recipe is unsigned: influence is positive, so log() is taken directly. This model is signed --
# 48.7% of baseline readout influences are negative -- so the transform is taken on |x| and the
# sign is restored outside the bracket. That makes it a symmetric-log: monotone increasing in x
# over the whole observed domain (|x| > e^-24 for every non-zero entry), with +-e^-24 both mapping
# to 0. The review's objection that "sign(x).log|x| diverges at |x| = 1 and is not monotone
# through zero" is correct about the legend's wording and does not apply to the code.
#
# And the constant does not cancel in the difference panel d plots, which is the other half of F18.
# A category's value is a mean over (readout neuron x channel) pairs of the signed quantity, so
#     mean_i sign_i * (log|x_i| + 24) = mean_i sign_i * log|x_i| + 24 * mean_i(sign_i),
# and a manipulation that flips the sign of any pair moves the second term. The 24 would cancel in
# a difference of unsigned adjusted values; here it does not, and the axis is a genuine difference
# of two signed means rather than a difference of logs.

# ---- row 3: the four matrices, magma, one shared Ward order ------------------------------------
# The heatmaps, magma colour scales:
# columns of both plots, determined by Ward's clustering on the Tau plot, and let's use the magma
# colour scale. Use the word 'gain' rather than the word 'loud'. I think we also need separate
# heatmaps for LHONs and KCs as the readout."
#
# One order for all four panels, from Ward linkage (ward.D2 equivalent, scipy) on 1 - rho of the
# time-constant matrix averaged over the two readouts, as instructed. It is not a set-size sort --
# rho(Ward position, set size) = -0.72 -- and the clustering independently recovers something the
# panel wants to say: the unmanipulated network's nearest neighbour is v2LN32, the 58-neuron set
# that barely acts.
#
# Magma is already the house scale for continuous quantities in this repo (five existing panels use
# scale_*_viridis_c(option = "magma")), so it does not conflict with the settings-only colour rule,
# which governs entity colours rather than perceptual ramps.

.f7al_matrix <- function(knob_name, readouts = c("lateral horn", "Kenyon cell")) {
  # Each matrix clusters on itself: the two need not share an ordering
  # h and i." The two orders really do differ -- Spearman of position between them is -0.433 -- so
  # a shared order would impose the time constant's structure on the gain panel. Both still
  # independently put the unmanipulated network next to v2LN32, the 58-neuron set that barely acts.
  cc <- read.csv(f7al_rv("matrices"), stringsAsFactors = FALSE)
  # Ward order computed here, from this knob's own matrix (distance 1 - rho, averaged over the two
  # readouts): a precomputed ward_order table could drift from the matrix it orders.
  cc <- cc[cc$knob == knob_name, ]
  D <- stats::xtabs((1 - rho) ~ lab_a + lab_b, stats::aggregate(rho ~ lab_a + lab_b, cc, mean))
  lv <- rownames(D)[stats::hclust(stats::as.dist(D), "ward.D2")$order]
  cc$a <- factor(cc$lab_a, levels = lv)
  cc$b <- factor(cc$lab_b, levels = rev(lv))
  # Readouts as an argument: the main page carries one matrix per knob (lateral
  # horn), the Kenyon-cell matrices go to the supplement.
  cc <- cc[cc$readout %in% readouts, ]
  cc$readout <- factor(cc$readout, levels = c("lateral horn", "Kenyon cell"))
  cc
}

.f7al_mat_plot <- function(cc, legend_name, y_labels = TRUE) {
  # Black text, class as a colour bar:
  # the class can be indicated by a colour bar on the plot?"). The bar is a one-cell-wide strip of tiles
  # just outside the matrix on the left and along the bottom, filled by modulator class via a second
  # fill scale (ggnewscale), so the labels stay legible and the class is still read at a glance.
  la <- levels(cc$a); lb <- levels(cc$b)
  known <- utils::read.csv(F6AL_CLASS_CSV, stringsAsFactors = FALSE)$modulator
  safe_cls <- function(lab) { base <- sub("\\s+[(+-].*$", "", lab); out <- rep(NA_character_, length(lab))
                              hit <- base %in% known; out[hit] <- f7al_modulator_class(base[hit]); out }   # "unmanipulated" -> NA -> grey
  cls_a <- safe_cls(la); cls_b <- safe_cls(lb)
  bar_x <- data.frame(a = factor(la, la), b = factor("class", c("class", lb)), cls = cls_a)
  bar_y <- data.frame(a = factor("class", c("class", la)), b = factor(lb, lb), cls = cls_b)
  cc$a <- factor(as.character(cc$a), c("class", la)); cc$b <- factor(as.character(cc$b), c("class", lb))
  bar_x$a <- factor(as.character(bar_x$a), c("class", la)); bar_y$b <- factor(as.character(bar_y$b), c("class", lb))
  ggplot2::ggplot(cc, ggplot2::aes(a, b, fill = rho)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::facet_wrap(~ readout) +
    # The house grey ramp: magma is reserved for the DCV percentile, and a similarity is not one.
    # Dark = similar.
    # Key at the bottom, one-line title
    # three ticks with one decimal count ("0.94 0.96 0.98 1" runs together)
    scale_fill_paper_seq(limits = range(cc$rho), name = gsub("\n", " ", legend_name),
                         breaks = .hx_three_breaks(range(cc$rho)), labels = function(b) formatC(b, format = "f", digits = 2),
                         guide = guide_house_bar(width_in = 0.5)) +
    ggnewscale::new_scale_fill() +
    ggplot2::geom_tile(data = bar_x, ggplot2::aes(a, b, fill = cls), inherit.aes = FALSE, colour = "white", linewidth = 0.2, height = 0.6) +
    ggplot2::geom_tile(data = bar_y, ggplot2::aes(a, b, fill = cls), inherit.aes = FALSE, colour = "white", linewidth = 0.2, width = 0.6) +
    ggplot2::scale_fill_manual(values = f7al_class_colours(), na.value = "white", name = NULL, guide = "none") +   # unmanipulated: no class
    # Names without the "(n)" set size: at 21 rows the "name (n)" labels touched;
    # the set sizes go to the caption (they are in the matrices table's lab_* columns).
    # ORN_<glom>_src is the source-form key; display the type, as (e) and S25(a) do (panels_al_modulator_flavour.R)
    ggplot2::scale_x_discrete(labels = function(x) ifelse(x == "class", "", sub("_src$", "", .hx_drop_n(x))), drop = FALSE) +
    ggplot2::scale_y_discrete(labels = function(x) ifelse(x == "class", "", sub("_src$", "", .hx_drop_n(x))), drop = FALSE) +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_house(dense = TRUE) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, colour = paper_col("ink")),
                   legend.position = "bottom",
                   panel.grid = ggplot2::element_blank(),
                   panel.spacing.x = grid::unit(0.055, "in"),
                   axis.text.y  = if (y_labels) ggplot2::element_text(colour = paper_col("ink"))
                                  else ggplot2::element_blank(),
                   axis.ticks.y = if (y_labels) ggplot2::element_line() else ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   # row/column names at the dense 5 pt and strips at 7 pt bold come from theme_house(dense = TRUE)
                   strip.text = ggplot2::element_text(margin = ggplot2::margin(b = 2), face = "plain"),   # plain
                   axis.line = ggplot2::element_blank())
}
# local helpers (candidates for R/startup/house_plots.R)
.hx_drop_n <- function(x) sub("\\s*\\(\\d[0-9,]*\\)$", "", x)
.hx_three_breaks <- function(r) { b <- round(seq(r[1], r[2], length.out = 3), 2); b[1] <- max(b[1], ceiling(r[1] * 100) / 100)
                                  b[3] <- min(b[3], floor(r[2] * 100) / 100); unique(b) }

build_f7al_mat_gain <- function(slot_in = F6AL_PAGE * 6 / 12, readouts = c("lateral horn", "Kenyon cell"))
  # the legend names the statistic. On the silenced tables gain similarity is Spearman of the
  # |influence| patterns -- the family the tau matrices use -- not the cosine on
  # sign(x)(log|x| + 24), whose constant makes it blind (settings/influence_convention.csv).
  .f7al_mat_plot(.f7al_matrix("gain", readouts),
                 if (F6_SILENCED) "Spearman,\nabs. influence" else
                 if (F6_INFLUENCE == "unsigned") "cosine,\nadjusted\n(unsigned)" else "cosine,\nsigned\nadjusted")

build_f7al_mat_tau <- function(slot_in = F6AL_PAGE * 6 / 12, y_labels = TRUE, readouts = c("lateral horn", "Kenyon cell")) {
  cc <- .f7al_matrix("time constant", readouts)
  if (!y_labels) {
    # Reorder to the gain PANEL'S rows, because that is whose labels will be printed. The Ward
    # order in data/derived/al_neuromod_ward_order.csv is computed per knob, so the two matrices do not
    # share a row order by default; drawing this one in its own order beneath the gain panel's
    # single label column would mislabel every row. Sharing labels is only sound once the rows
    # are forced to match.
    lv <- levels(.f7al_matrix("gain")$a)
    cc$a <- factor(as.character(cc$a), levels = lv)
    # rev(lv), as the gain half has. With
    # levels = lv the tau half's y axis ran bottom-to-top in the gain half's top-to-bottom order,
    # so its self-similarity diagonal ran the other way and every one of its rows sat beside the
    # wrong shared label -- the exact mislabelling the comment above warns against, introduced
    # by the branch meant to prevent it. Visible at a glance once looked for: the two halves'
    # diagonals pointed in opposite directions.
    cc$b <- factor(as.character(cc$b), levels = rev(lv))
  }
  .f7al_mat_plot(cc, "Spearman,\nlatency", y_labels = y_labels)
}
