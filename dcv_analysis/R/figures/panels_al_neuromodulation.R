## Figure 7, antennal-lobe portion: the model, and what postsynaptic gain and the time constant do
## to the odour categories reaching the lateral horn and the mushroom body.
##
## REWRITTEN 2026-09-30 after ASB: "we need visually highly interpretable figures for a thought
## experiment figure, not over-metricised abstract plots as far as possible. Supporting plots can go
## into the supplement." The first version of this file plotted mean-rank-shift against
## mean-rank-shift, which is exactly that. Every panel now shows the phenomenon in the units it
## happens in -- influence, time, and a count of cells -- and the rank statistics live in the
## sidecars and the supplement.
##
## BUILT 2026-09-30 to ASB's settled pipeline: derive W from the connectome, input-normalise it,
## apply the knob for the DCV-rich cell type under investigation, solve signed influence, and read
## out the RE-RANKING of sensory channels at a population that is neither the knob nor its direct
## partners. Two knobs survive the analysis: postsynaptic gain read at steady state, and the time
## constant read as latency to half-maximum. ASB 2026-09-30: "For simplicity we can drop the presyn
## gain, and focus only on postsyn gain."
##
## WHY LATENCY TO HALF-MAXIMUM AND NOT TIME-TO-PEAK. Chosen on ASB's two criteria, scored in
## data/derived/fig6_tau_readout_choice.csv: it is the only temporal readout whose re-orderings are
## organised by cell_function_detailed above a label-permutation null (eta2 0.228 vs null 0.183,
## p = 0.020; time-to-peak p = 0.095), and it discriminates modulators far better (diversity 0.697
## vs 0.525). Time-to-peak moves MORE ranks and flips the first-arriving channel more often, but
## does so similarly whichever modulator is used -- more sensitive, less specific.
##
## THE CONTROL THAT MAKES THE TIMING PANEL CLEAN. The time constant is the only knob that is not a
## change to W; it never enters the operator and so cannot move the steady state. Measured on this
## network: Pearson and Spearman correlation between the tau = 1 and tau = 10 asymptotes are both
## 1.00000000, and the same manipulation that moves 89.5% of latency ranks moves EXACTLY 0.000% of
## amplitude ranks. So a timing shift here carries no amplitude confound.
##
## NO TITLES on the panels: save_panel() strips a title into the legend (house convention).

# RELATIVE TO THE REPO ROOT, which is the house convention (panels_rule_candidates.R does the
# same); no REPO variable is defined anywhere in this repo.
F6AL_RV   <- "data/derived"
# SIGNED OR UNSIGNED INFLUENCE -- ONE SWITCH, ONE CODE PATH. ASB 2026-10-07: "How would the whole
# figure look, if we used unsigned, rather than signed influence?" The environment variable
# F6_INFLUENCE, read when this file is SOURCED, selects which review tables every builder in this
# file and in panels_f7al_{flavour,glomflavour,differential}.R reads, and which figure directory
# save_panel() writes to:
#   "signed"           data/derived/influence/al_neuromod_<name>.csv            -> figures/figure_7_signed_unsil/links/
#   "unsigned"         data/derived/al_neuromod_<name>_unsigned.csv   -> figures/figure_7_unsigned/links/
# The unsigned tables are written by python/al_neuromod_tables_unsigned.py (not in this repo) from the unsigned sweep
# (python/al_neuromod_unsigned_sweeps.py (not in this repo): |W| pinned to the signed radius 0.8517, gain ladder /1.2 ..
# x1.2 -- the largest symmetric ladder stable for all 13 modulators, see
# python/al_neuromod_unsigned_ladder.py (not in this repo); tau ladder unchanged). The builders are NOT copied; f7al_rv()
# is the only place the suffix exists. Set the variable before sourcing (Sys.setenv or the shell),
# e.g. F6_INFLUENCE=unsigned Rscript R/figures/build_f7al_unsigned.R (not in this repo).
#
# THE FLAVOUR TABLES ARE THE EXCEPTION, AND DELIBERATELY. Their quantity is the share of reachable
# (readout, channel) pairs that are NET EXCITED; unsigned every reached pair is excited, so the
# share is 100% everywhere and its shift identically 0 (data/derived/al_neuromod_odour_profiles_unsigned.csv
# is on file to show it). Unsigned, those three builders therefore read the _unsigned_adj variant,
# whose pct_*/pp_shift columns hold the MEAN ADJUSTED INFLUENCE (log units) over reached pairs
# rather than a percentage -- same schema, different quantity, and the panel's strength labels are
# then in log units, which the sidecar states.
#
# THE SILENCING RULE IS A SECOND DIMENSION OF THE SAME SWITCH (ASB 2026-10-07: "other sensory channel
# from the one being stimulated must be silenced ... paper-wide"). F6_SILENCED=1 selects the tables
# solved under the rule on the 22-modulator pool (python/influence/al_neuromod_sweeps_sil.py + al_neuromod_tables_sil.py):
#   signed   + silenced   data/derived/influence/al_neuromod_<name>_sil.csv            -> figures/figure_7_sil/links/
#   unsigned + silenced   data/derived/influence/al_neuromod_<name>_unsigned_sil.csv   -> figures/figure_7/links/  (THE DEFAULT)
# (flavour tables unsigned -> _unsigned_sil_adj for the gain knob, _unsigned_sil_tau for the time
# constant). The suffix is the only thing that differs, so the two bases can never be read into one panel.
# THE DEFAULTS ARE UNSIGNED + SILENCED. ASB: "Let's go to unsigned then, and
# rebuild the main figure and supplemental analyses around unsigned (with un-used sensory channels
# silenced)." The paper-wide convention -- basis, silencing, pin, both ladders -- is written in
# settings/influence_convention.csv (pin 0.8517 = the signed radius: pin 0.99 cannot carry the
# x1.34 gain ladder on the silenced unsigned AL operator, 4 of 22 modulators unstable; measured in
# python/influence/al_neuromod_pin_check.py (removed in aeac5733bf)). Under the defaults the MAIN assets go to figures/figure_7/links/;
# the signed unsilenced assets that used to live there are in figures/figure_7_signed_unsil/links/
# for the signed-vs-unsigned comparison supplement. The other two combinations keep their earlier
# directories (figure_7_sil = signed silenced, figure_7_unsigned = unsigned unsilenced).
F6_INFLUENCE <- Sys.getenv("F6_INFLUENCE", "unsigned")
F6_SILENCED  <- Sys.getenv("F6_SILENCED", "1") %in% c("1", "true", "TRUE", "yes")
stopifnot(F6_INFLUENCE %in% c("signed", "unsigned"))
# THE FLAVOUR TABLES COME IN TWO KNOBS. The three profile tables are per-category departures under
# ONE knob: `knob = "gain"` reads the gain-top table (unsigned: the _adj mean-adjusted-influence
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
    else if (F6_SILENCED) suf <- paste0(suf, "_logfold")   # gain knob: mean log-fold over reached pairs (2026-10-09, both bases)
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
# ASB 2026-10-07: "Colour points in g by cell_class. Colour labels in h by cell_class. As well as
# in e (show legend only in the first location for this, i.e. at e)."
#
# THE CLASS IS LOOKED UP, NOT INFERRED FROM THE NAME. data/reference/al_modulator_classes.csv is written
# by python/fig7_modulator_class.py (removed in aeac5733bf) from data/fafb/fafb_783_meta_np.csv `cell_class`, for the
# modulator list it finds in the sweep caches and the panel tables (not a hardcoded count) -- so
# VP2+Z_lvPN resolves through the cell type actually swept (CB3623, an
# antennal_lobe_projection_neuron) rather than through a hemibrain name, and the ORN forms resolve
# through ORN_DM1 / ORN_DM5. ONE lookup, used by (e), (g), (h).
#
# FOUR CLASSES, NOT THREE, since ASB 2026-10-07 ("Our AL DCV-rich manipulation pool should be
# allowed to include DCV-rich antennal lobe centrifugal neurons as well"): the nine types of
# data/derived/influence/al_neuromod_centrifugal_pool.csv are labelled `AL centrifugal` whatever their FAFB class.
F6AL_CLASS_CSV <- "data/reference/al_modulator_classes.csv"

# display names for the classes, and the ONE order they are shown in
F6AL_CLASS_LABELS <- c(antennal_lobe_local_neuron      = "AL local neuron",
                       antennal_lobe_projection_neuron = "AL projection neuron",
                       olfactory_receptor_neuron       = "olfactory receptor neuron",
                       thermosensory_receptor_neuron   = "thermosensory receptor neuron",   # TRN_VP3b, Figure 7c (2026-11-12)
                       lateral_horn_neuron             = "lateral horn, pooled by cluster",  # LH_C*, Figure 7c (2026-11-12)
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

#' The class colours, keyed by cell_class. THE KEYS ARE THE CLASSES' OWN palette entries
#' (antennal_lobe_local_neuron, antennal_lobe_projection_neuron, olfactory_receptor_neuron, and
#' `centrifugal` for the AL centrifugal pool), all present in settings/paper_colours.csv and all
#' far from the two readout colours (CIE dE 43-131 against lateral_horn_output_neuron and KCab; the
#' closest pair is centrifugal deep pink vs KCab purple at 43, still well apart). KNOWN LIMIT,
#' measured 2026-10-07: two of the four are light -- the ORN yellow has a 1.3:1 contrast on white
#' and the LN peach 1.8:1 -- so as TEXT they are faint; the PN rust (3.8:1) and the centrifugal
#' pink (3.6:1) are fine. Points carry an ink outline for this reason.
# AL MODULATOR CLASS IN ITS PALETTE HUES (ASB, 2026-10-16: restore category colours, "AL modulator class"
# named; the morning's one-accent-three-greys version was reverted the same day).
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

#' The class legend, drawn ONCE on the page, at (e). A manual colour scale on a dummy aesthetic
#' is not available for axis text, so the legend is a zero-size point layer the caller adds.
f7al_class_scale <- function(guide = "none", present = names(F6AL_CLASS_LABELS)) {
  br <- intersect(names(F6AL_CLASS_LABELS), present)   # key lists only the classes a panel draws
  ggplot2::scale_colour_manual(values = f7al_class_colours(), labels = F6AL_CLASS_LABELS[br],
                               breaks = br, name = NULL, guide = guide)
}

# ---- (a2) the model written out, and where the two knobs enter ---------------------------------
# ASB 2026-10-01: "a new panel after a that gives the equations we are using and highlights how gain
# is implemented and how tau is changed (not the steady-state version, as we cannot use that for the
# Tau tweaks)."
#
# THE LAST CLAUSE IS THE POINT OF THE PANEL. The fixed point x* = (I - W)^-1 s does not contain tau,
# so no steady-state formulation can express a time-constant change at all. That is
# why the dynamics are written as an ODE here and why the readouts differ between the two knobs:
# gain is read at the fixed point, the time constant only on the route to it. The panel says so in
# its last two rows rather than leaving the reader to notice.
#
# Drawn with plotmath; every expression was parse-checked before composing.

build_f7al_equations <- function(slot_in = F6AL_PAGE * 4 / 12) {
  rows <- data.frame(
    # FIVE ROWS, NOT SIX. ASB 2026-10-02: "In panel b, we can drop the last line of explanative
    # text 'go gain ...'." Replacing only the label with NULL left 6 y positions against 5 labels
    # and data.frame() refused to recycle them -- the y and hl vectors have to lose their entry
    # too. The remaining rows are spread back over the same vertical extent.
    y  = c(6, 4.9, 3.7, 2.5, 1.2),
    lab = c(
      "tau[i] ~~ frac(d*x[i], d*t) ~~ '=' ~~ -x[i] + sum(W[ij]*x[j], j) + s[i]",
      # UNSIGNED SINCE 2026-10-09 (ASB: "Let's go to unsigned"): no transmitter sign sigma; the operator
      # is |W|, pinned to the SIGNED operator's radius 0.852 (settings/influence_convention.csv).
      "W[ij] ~~ '=' ~~ c[ij] / sum(c[ik], k) * ',' ~~ lambda[max](W) ~~ '=' ~~ 0.852",
      # arrow and element-of as real Unicode characters in quoted strings: plotmath's symbol('\\256') and %in% use the
      # Symbol font, which the PDF/cairo device does not carry here, so they drew as empty squares (ASB 2026-11-03, 7a).
      "'gain' ~~ W[ij] ~~ '\u2192' ~~ g*W[ij] ~~ 'for' ~~ i ~~ '\u2208' ~~ M",
      "'time constant' ~~ tau[i] ~~ '=' ~~ tau ~~ 'for' ~~ i ~~ '\u2208' ~~ M",
      # SILENCING: channel k is solved on W[k], the operator with every other sensory
      # neuron removed, so x* is channel k's alone.
      # "has no tau" dropped (review 2026-11-09: explanatory text); the legend says influence does not depend on tau
      "x[k]^'*' ~~ '=' ~~ (I - W[k])^-1 ~~ s[k]"),
    stringsAsFactors = FALSE)
  # NO FILLED BOXES (review 2026-11-09, house furniture): the two knob rows were the page's only filled boxes; they
  # are the manipulations, which the lead names. Plotmath sets sub- and superscripts at 0.7 x, so the equations
  # print at 5 / 0.7 = 7.1 pt: the 7 pt title size with indices at the 5 pt floor (at 7.0 they printed 4.9 pt).
  ggplot2::ggplot(rows, ggplot2::aes(0, y)) +
    house_text(ggplot2::aes(label = lab), parse = TRUE, pt = HOUSE_PT$dense / 0.7, hjust = 0.5) +
    ggplot2::coord_cartesian(xlim = c(-1.08, 1.08), ylim = c(0.90, 6.4), clip = "off") +
    ggplot2::theme_void()
}

# ---- (a3) the exemplar's connectivity, at cell-class level -------------------------------------
# ASB 2026-10-01: "a panel showing the cell-type-level connectivity of the example cell type used
# for current panels b and c."
#
# AND IT ANSWERS ASB's OTHER QUESTION. "Given we are using signed influence, I am a bit surprised
# that everything gets louder in B." The reason is on this panel: 45.6% of lLN2P's output synapses
# land on OLFACTORY RECEPTOR NEURONS and a further 37.8% on projection neurons, so its modulated set
# is 89.6% the sensory front end -- 1,488 of the subnetwork's 2,271 ORNs and 371 of its 685
# projection neurons. Raising postsynaptic gain on that set raises the gain of the olfactory INPUT
# STAGE, so everything downstream gets louder because the amplified neurons ARE the input. It is the
# classic antennal-lobe local-neuron motif (presynaptic inhibition of receptor terminals) rather
# than anything misbehaving in the signed model.
#
# Drawn as a paired input/output bar per cell class, because the quantity that explains the result
# is a SHARE of the modulator's synapses and a share is what a reader can take off a bar.

build_f7al_connectivity <- function(slot_in = F6AL_PAGE * 4 / 12) {
  # STACKED BY CELL TYPE, per ASB 2026-10-02: "can you the top cell type input/output segmented out
  # on each bar, i.e. as a stack, to give the impression of cell type level connectivity?"
  #
  # Each class bar is divided into its three largest cell types plus the remainder, with segment
  # transparency stepping down by rank. The division carries information the class totals hide: the
  # AL centrifugal input is essentially ONE cell type (AL-MBDL1, 15.1% of all input synapses),
  # whereas the ORN output is diffuse -- the three largest ORN types take only 3.2%, 2.6% and 2.3%
  # with 37.4% spread across the rest. So this modulator is driven by a named individual and acts
  # on a broad population, which is the asymmetry the panel now shows.
  d <- read.csv("data/derived/influence/al_neuromod_connectivity_segmented.csv", stringsAsFactors = FALSE)
  tots <- stats::aggregate(pct ~ cell_class + direction, d, sum)
  outo <- tots[tots$direction == "output from lLN2P", ]
  d$cell_class <- factor(d$cell_class, levels = outo$cell_class[order(outo$pct)])
  d$direction <- factor(d$direction, levels = c("input to lLN2P", "output from lLN2P"))
  # STACK ALONG x, SEPARATE THE TWO DIRECTIONS BY AN EXPLICIT y OFFSET. A first attempt used
  # position_dodge2, which cannot also stack -- it split every segment into its own thin bar and
  # ggplot warned about overlapping x intervals. Offsetting y by hand and stacking within each
  # offset bar gives one bar per direction per class, divided by cell type.
  d <- d[order(d$direction, d$cell_class, -d$pct), ]
  d$rank <- stats::ave(d$pct, d$direction, d$cell_class, FUN = function(x) rank(-x))
  d$shade <- c(1, 0.74, 0.56, 0.34)[pmin(as.integer(d$rank), 4)]
  d$ypos <- as.numeric(d$cell_class) + ifelse(d$direction == "input to lLN2P", -0.19, 0.19)
  d$seg_order <- as.integer(d$rank)
  # Label only the single largest segment of each bar, and only where it is big enough to read --
  # the point is the ONE dominant input (AL-MBDL1) against the diffuse output.
  # NAMED TYPES ONLY in the labels: the rank-1 segment of the ORN output bar is the "other types"
  # remainder (37.4%), and labelling that says nothing. Skipping it is also what makes the
  # asymmetry legible -- the only bar with a named dominant segment is the AL centrifugal input.
  d$bartot <- stats::ave(d$pct, d$direction, d$cell_class, FUN = sum)
  lab <- d[d$rank == 1 & d$pct >= 6 & d$seg != "other types", ]
  # geom_col needs orientation = "y" HERE, and the first attempt showed why: with a continuous y
  # (the hand-made offset) ggplot infers a vertical bar chart and draws a thin bar at every x
  # value instead of one horizontal bar per y. Stated explicitly, segments sharing a ypos stack.
  # NAMED TYPES AT THE BASE, the "other types" remainder always last. Ranking purely by size puts
  # the remainder first wherever it is the biggest segment (the ORN output bar, 37.4%), which
  # pushes every named type to the far end of the bar and hides the structure the panel is for.
  d$stack_key <- ifelse(d$seg == "other types", 99, as.integer(d$rank))
  d <- d[order(d$direction, d$cell_class, d$stack_key), ]
  d$seg <- factor(d$seg, levels = unique(d$seg[order(d$stack_key)]))
  d$shade <- c(1, 0.74, 0.56, 0.34)[pmin(d$stack_key, 4)]
  ggplot2::ggplot(d, ggplot2::aes(x = pct, y = ypos, fill = direction, alpha = shade)) +
    ggplot2::geom_col(orientation = "y", width = 0.34, colour = "white", linewidth = 0.15) +
    ggplot2::geom_text(data = lab, ggplot2::aes(x = bartot + 1.2, y = ypos, label = seg),
                       size = pt_size(HOUSE_PT$text), family = "Helvetica", hjust = 0, alpha = 1, inherit.aes = FALSE,
                       colour = paper_col("ink")) +
    ggplot2::scale_y_continuous(breaks = seq_along(levels(d$cell_class)),
                                labels = levels(d$cell_class),
                                expand = ggplot2::expansion(add = 0.55)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.01, 0.22))) +
    # RELABELLED AT DISPLAY ONLY. The bare names are FILTER KEYS against the data table's
    # `direction` column; renaming them there made every filter miss and killed the builder.
    # `labels =` changes what the legend prints without touching what the code matches on.
    # The modulated set is lLN2P_b alone -- _a and _c are not DCV-rich and were never modulators,
    # so the legend must not read as the whole cell type.
    ggplot2::scale_fill_manual(values = c(`input to lLN2P` = paper_col("mid_grey"),
                                          `output from lLN2P` = paper_col("dcv")),
                               labels = c("input to lLN2P_b", "output from lLN2P_b"),
                               name = NULL) +
    ggplot2::scale_alpha_identity(guide = "none") +
    ggplot2::guides(fill = guide_house_keys(nrow = 2)) +   # one row was 0.02 in too wide for 4/12
    # the shade steps (largest partner cell types) are keyed in the (c) legend entry ("segments, largest partner
    # types"); the grey on-panel note that said so was cut 2026-11-04 (aesthetic review: explanatory prose on a panel)
    ggplot2::labs(x = "share of its synapses (%)", y = NULL) +
    theme_house(legend = "bottom")
}

# SIGNED ADJUSTED INFLUENCE -- THE EXACT TRANSFORM. CLOSES REVIEW FINDING F18.
#
# The legend wrote it "sign(x) . log|x| + 24", which is not what the pipeline computes and is not
# reproducible: with the constant OUTSIDE, every value would land near 24 +/- 16 and none could be
# negative, whereas the plotted baselines run -6.82 to +10.53. The constant is INSIDE:
#
#     adjusted_signed(x) = sign(x) * ( log|x| + ADJUSTMENT_CONSTANT ),   non-finite -> 0
#     ADJUSTMENT_CONSTANT = 24
#
# VERIFIED, not inferred. Re-solving the baseline steady state from handoff/f6_setup.npz and
# handoff/f6_Jp.npz and applying that expression reproduces the stored
# handoff/f6_adj_signed_base.npy (6,394 readouts x 53 channels) with a maximum absolute difference
# of 0.0e+00 over all 338,882 entries, including all 371 exact zeros. The two alternative readings
# -- sign(x)*log|x| + 24, and the unsigned log|x| + 24 -- miss by 48.0 and 46.1 respectively.
#
# WHERE THE 24 COMES FROM. It is the house ADJUSTMENT_CONSTANT, inherited from the influence-maps
# recipe (connectome_influence_maps/python/01_function_bodypart_influence.py line 46:
# ADJUSTMENT_CONSTANT = 24; adjusted_influence = log(median_influence) + 24, non-finite -> 0), and
# it is the same constant R/startup/influence_norm.R and R/figures/panels_influence_function_heatmap.R
# already use. Its job is to keep log influence positive: raw influences run down to about e^-24,
# so the constant places the transform's zero at |x| = e^-24 = 3.8e-11 and the readable range above
# it. It is a house convention for a floor, not an arbitrary offset.
#
# THE DCV IMPLEMENTATION DIFFERS FROM THE INHERITED RECIPE IN ONE RESPECT, AND IT MATTERS. The
# recipe is unsigned: influence is positive, so log() is taken directly. This model is signed --
# 48.7% of baseline readout influences are negative -- so the transform is taken on |x| and the
# sign is restored outside the bracket. That makes it a symmetric-log: monotone increasing in x
# over the whole observed domain (|x| > e^-24 for every non-zero entry), with +-e^-24 both mapping
# to 0. The review's objection that "sign(x).log|x| diverges at |x| = 1 and is not monotone
# through zero" is correct about the legend's wording and does not apply to the code.
#
# AND THE CONSTANT DOES NOT CANCEL IN THE DIFFERENCE PANEL d PLOTS, which is the other half of F18.
# A category's value is a MEAN over (readout neuron x channel) pairs of the signed quantity, so
#     mean_i sign_i * (log|x_i| + 24) = mean_i sign_i * log|x_i| + 24 * mean_i(sign_i),
# and a manipulation that flips the sign of any pair moves the second term. The 24 would cancel in
# a difference of UNSIGNED adjusted values; here it does not, and the axis is a genuine difference
# of two signed means rather than a difference of logs.

# ---- row 3: the four matrices, magma, one shared Ward order ------------------------------------
# ASB 2026-10-01: "the heatmaps, magma colour scales... let's have the same order on both rows and
# columns of both plots, determined by Ward's clustering on the Tau plot, and let's use the magma
# colour scale. Use the word 'gain' rather than the word 'loud'. I think we also need separate
# heatmaps for LHONs and KCs as the readout."
#
# ONE ORDER FOR ALL FOUR PANELS, from Ward linkage (ward.D2 equivalent, scipy) on 1 - rho of the
# TIME-CONSTANT matrix averaged over the two readouts, as instructed. It is not a set-size sort --
# rho(Ward position, set size) = -0.72 -- and the clustering independently recovers something the
# panel wants to say: the unmanipulated network's nearest neighbour is v2LN32, the 58-neuron set
# that barely acts.
#
# MAGMA IS ALREADY THE HOUSE SCALE FOR CONTINUOUS QUANTITIES in this repo (five existing panels use
# scale_*_viridis_c(option = "magma")), so it does not conflict with the settings-only colour rule,
# which governs ENTITY colours rather than perceptual ramps.

.f7al_matrix <- function(knob_name, readouts = c("lateral horn", "Kenyon cell")) {
  # EACH MATRIX CLUSTERS ON ITSELF, per ASB 2026-10-02: "We do not need the same ordering between
  # h and i." The two orders really do differ -- Spearman of position between them is -0.433 -- so
  # a shared order was imposing the time constant's structure on the gain panel. Both still
  # independently put the unmanipulated network next to v2LN32, the 58-neuron set that barely acts.
  cc <- read.csv(f7al_rv("matrices"), stringsAsFactors = FALSE)
  # WARD ORDER COMPUTED HERE, from this knob's own matrix (distance 1 - rho, averaged over the two
  # readouts): a precomputed ward_order table could drift from the matrix it orders.
  cc <- cc[cc$knob == knob_name, ]
  D <- stats::xtabs((1 - rho) ~ lab_a + lab_b, stats::aggregate(rho ~ lab_a + lab_b, cc, mean))
  lv <- rownames(D)[stats::hclust(stats::as.dist(D), "ward.D2")$order]
  cc$a <- factor(cc$lab_a, levels = lv)
  cc$b <- factor(cc$lab_b, levels = rev(lv))
  # READOUTS as an argument: the main page carries one matrix per knob (lateral
  # horn), the Kenyon-cell matrices go to the supplement (ASB: "gain-version-of-h, then h (third row)").
  cc <- cc[cc$readout %in% readouts, ]
  cc$readout <- factor(cc$readout, levels = c("lateral horn", "Kenyon cell"))
  cc
}

.f7al_mat_plot <- function(cc, legend_name, y_labels = TRUE) {
  # BLACK TEXT, CLASS AS A COLOUR BAR (ASB 2026-10-12: "In g-h can we have text in black, actually, and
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
    # THE HOUSE GREY RAMP: magma is reserved for the DCV percentile, and a similarity is not one.
    # Dark = similar.
    # KEY AT THE BOTTOM, ONE-LINE TITLE
    # THREE TICKS with one decimal count ("0.94 0.96 0.98 1" runs together)
    scale_fill_paper_seq(limits = range(cc$rho), name = gsub("\n", " ", legend_name),
                         breaks = .hx_three_breaks(range(cc$rho)), labels = function(b) formatC(b, format = "f", digits = 2),
                         guide = guide_house_bar(width_in = 0.5)) +
    ggnewscale::new_scale_fill() +
    ggplot2::geom_tile(data = bar_x, ggplot2::aes(a, b, fill = cls), inherit.aes = FALSE, colour = "white", linewidth = 0.2, height = 0.6) +
    ggplot2::geom_tile(data = bar_y, ggplot2::aes(a, b, fill = cls), inherit.aes = FALSE, colour = "white", linewidth = 0.2, width = 0.6) +
    ggplot2::scale_fill_manual(values = f7al_class_colours(), na.value = "white", name = NULL, guide = "none") +   # unmanipulated: no class
    # NAMES WITHOUT THE "(n)" SET SIZE (aesthetic review 2026-10-21): at 21 rows the "name (n)" labels touched;
    # the set sizes go to the caption (they are in the matrices table's lab_* columns).
    # ORN_<glom>_src is the source-form key; display the type, as (e) and S25(a) do (panels_al_modulator_flavour.R; ASB 2026-11-03)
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
                   strip.text = ggplot2::element_text(margin = ggplot2::margin(b = 2), face = "plain"),   # plain (ASB 2026-11-12)
                   axis.line = ggplot2::element_blank())
}
# local helpers (house migration 2026-10-21; candidates for R/startup/house_plots.R)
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
    # REORDER TO THE GAIN PANEL'S ROWS, because that is whose labels will be printed. The Ward
    # order in data/derived/al_neuromod_ward_order.csv is computed PER KNOB, so the two matrices do not
    # share a row order by default; drawing this one in its own order beneath the gain panel's
    # single label column would mislabel every row. Sharing labels is only sound once the rows
    # are forced to match.
    lv <- levels(.f7al_matrix("gain")$a)
    cc$a <- factor(as.character(cc$a), levels = lv)
    # rev(lv), AS THE GAIN HALF HAS. Found 2026-10-07 on the 13-modulator rebuild: with
    # levels = lv the tau half's y axis ran bottom-to-top in the gain half's TOP-to-bottom order,
    # so its self-similarity diagonal ran the other way and every one of its rows sat beside the
    # wrong shared label -- the exact mislabelling the comment above warns against, introduced
    # by the branch meant to prevent it. Visible at a glance once looked for: the two halves'
    # diagonals pointed in opposite directions.
    cc$b <- factor(as.character(cc$b), levels = rev(lv))
  }
  .f7al_mat_plot(cc, "Spearman,\nlatency", y_labels = y_labels)
}

# ---- DEPARTURE GRID: statistic x basis, replacing the matrices in main (ASB 2026-10-12) ---------
#
# "we can have rank for tau, and share and rank for gain. Correct? And there is signed and unsigned ...
# This could be its own row, replacing position g-h." Six facets: columns = (tau, rank departure),
# (gain, rank departure), (gain, share moved); rows = unsigned, signed. Every statistic is WITHIN
# NEURON -- computed per readout neuron, then averaged -- because the pooled Spearman over
# (neuron x channel) pairs mixes neuron reordering with channel reordering.
# Table: data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_sil.csv (python, from the silenced sweep caches).

F6AL_WITHIN_RV <- "data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_sil.csv"

.f7al_within <- function() {
  d <- read.csv(F6AL_WITHIN_RV, stringsAsFactors = FALSE)
  d$cls <- f7al_modulator_class(d$modulator)
  d$panel <- factor(paste(d$knob, d$statistic, sep = "\n"),
                    levels = c("time constant\nrank departure", "gain\nrank departure", "gain\nshare moved"))
  # UNSIGNED ONLY. ASB: "remove the signed-influence stuff from the manuscript entirely ...
  # re-pitch the influence score as a measure of network distance". A signed score behaves like an
  # activity simulation, which is not what the figure asks; the signed rows stay in the table, unused.
  d <- d[d$basis == "unsigned", ]
  d$basis <- factor(d$basis, levels = "unsigned")
  d
}

build_f7al_departure_grid <- function(slot_in = F6AL_PAGE, nrow = 1) {
  d <- .f7al_within()
  frame <- do.call(rbind, lapply(split(d, list(d$basis, d$panel), drop = TRUE), function(x) {
    lim <- max(x$lhon, x$kc) * 1.08
    data.frame(basis = x$basis[1], panel = x$panel[1], lhon = c(0, lim), kc = c(0, lim))
  }))
  ggplot2::ggplot(d, ggplot2::aes(lhon, kc, colour = knob)) +
    ggplot2::geom_blank(data = frame, ggplot2::aes(lhon, kc), inherit.aes = FALSE) +
    # nrow = 1: six square facets across the full page width (a 2 x 3 block left white margins
    # either side and cost 0.7 in of height); basis then reads left-to-right, unsigned first.
    # each strip names the knob, then the quantity with its unit (review 2026-11-09): the third facet plots a different
    # quantity (share of drive moved) from the first two, so the unit cannot live in a shared axis title
    ggplot2::facet_wrap(~ panel, nrow = nrow, scales = "free", drop = FALSE,
                        labeller = ggplot2::as_labeller(c("time constant\nrank departure" = "time constant\nrank departure (1 \u2212 \u03c1)",
                                                          "gain\nrank departure" = "gain\nrank departure (1 \u2212 \u03c1)",
                                                          "gain\nshare moved" = "gain\nshare moved (fraction)"))) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.3, colour = house_col("ref")) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(size = n_set, fill = cls), shape = 21, colour = paper_col("ink"), stroke = 0.25) +
    ggplot2::scale_fill_manual(values = f7al_class_colours(), guide = "none") +
    # fit lines in ink: the knob is already named by the facet strip, and blue is BANC.
    ggplot2::scale_colour_manual(values = c(gain = house_col("ink"), `time constant` = house_col("ink")), guide = "none") +
    ggplot2::scale_size_continuous(range = c(0.4, 1.8), limits = c(30, 2200), guide = "none") +   # keyed in (f), same limits
    ggplot2::scale_x_continuous(breaks = scales::pretty_breaks(3), labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) +
    ggplot2::scale_y_continuous(breaks = scales::pretty_breaks(3), labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) +
    # the axis says what it measures (ASB 2026-11-01); one line each (2026-11-04: "departure at / Kenyon cells" wrapped).
    # Units differ by facet (rank: 1 - Spearman; share: fraction of drive), so the strip names the measure.
    ggplot2::labs(x = "lateral horn", y = "Kenyon cells") +   # the readout per axis; the quantity and unit are in each strip
    theme_house(legend = "none") +
    # ASPECT FREED 2026-11-04 (aesthetic review): square facets at h_main 1.45 filled only ~3.5 of the 4.46 in slot, a 0.94 in
    # dead band at the right of row 3. The facets now take the slot's width; the axes keep equal limits (0 to 1.08 x max),
    # so the dashed line is still x = y, drawn shallower than 45 degrees.
    ggplot2::theme(strip.text = ggplot2::element_text(face = "plain", lineheight = 0.9, margin = ggplot2::margin(1, 0, 2, 0)),   # plain (ASB 2026-11-12: no bold titles on plots)
                   panel.spacing = grid::unit(0.1, "in"), plot.margin = ggplot2::margin(4, .pu(6), 4, 4))   # last x tick clear of the edge
}

f7al_departure_grid_sidecar <- function() {
  d <- .f7al_within()
  lines <- c("Departure of the channel ranking from the unmanipulated network, per readout neuron then",
    "averaged, at the lateral horn (x) and the Kenyon cells (y), for each of the 20 AL modulators. Unsigned",
    "operator, other sensory channels silenced, pin 0.852; gain x1.3416, time constant x3. Dashed = equality.",
    "Table: data/derived/influence/al_neuromod_lhon_vs_kc_within_neuron_sil.csv (unsigned rows).")
  for (p in levels(d$panel)) {
    x <- d[d$panel == p, ]; if (!nrow(x)) next
    lines <- c(lines, sprintf("  %-28s n=%d | lateral horn more %2d, Kenyon cells more %2d | Wilcoxon p=%.2g | Spearman(LH, KC) %.2f",
      gsub("\n", ", ", p), nrow(x), sum(x$lhon > x$kc), sum(x$kc > x$lhon),
      stats::wilcox.test(x$lhon, x$kc, paired = TRUE)$p.value, stats::cor(x$lhon, x$kc, method = "spearman")))
  }
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7al_departures"), "Figure S20: departure of the channel ranking from the unmanipulated network", lines)
}

# ---- (f) KNOB CORRELATION: a modulator's tau departure against its gain departure, per readout ----
#
# ASB 2026-10-12: "in current position f, we put a plot that correlates a neuron's effect on re-ranking
# by tau, versus re-ranking by gain in the LH, and MB?" Unsigned basis, within-neuron rank departure
# for both knobs (the one statistic both knobs share); one facet per readout.

build_f7al_knobs <- function(slot_in = F6AL_PAGE * 4 / 12) {
  d <- .f7al_within(); d <- d[d$basis == "unsigned" & d$statistic == "rank departure", ]
  w <- merge(d[d$knob == "time constant", c("modulator", "n_set", "cls", "lhon", "kc")],
             d[d$knob == "gain", c("modulator", "lhon", "kc")], by = "modulator", suffixes = c("_tau", "_gain"))
  long <- rbind(data.frame(w[, c("modulator", "n_set", "cls")], readout = "lateral horn", tau = w$lhon_tau, gain = w$lhon_gain),
                data.frame(w[, c("modulator", "n_set", "cls")], readout = "Kenyon cells", tau = w$kc_tau, gain = w$kc_gain))
  long$readout <- factor(long$readout, levels = c("lateral horn", "Kenyon cells"))
  # ONE PANEL (ASB: "f does not need to be split LH vs. KCs, as they look very similar").
  # Both readouts share the axes, told apart by marker shape (circle = lateral horn, triangle = Kenyon
  # cells) and joined per modulator, with one fit through all 40 points.
  ggplot2::ggplot(long, ggplot2::aes(gain, tau)) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, colour = house_col("ink")) +   # ink, as (g)'s fits
    ggplot2::geom_line(ggplot2::aes(group = modulator), linewidth = 0.2, colour = paper_col("pale_grey")) +
    ggplot2::geom_point(ggplot2::aes(size = n_set, fill = cls, shape = readout), colour = paper_col("ink"), stroke = 0.25) +
    ggplot2::scale_shape_manual(values = c(`lateral horn` = 21, `Kenyon cells` = 24), name = NULL,
                                guide = guide_house_keys(order = 1, position = "bottom", override.aes = list(size = 1.6, fill = "white"))) +
    # CLASS KEY ONLY AT (e) (review 2026-11-09: one key per figure; (e)'s key decodes the class fills of d-g)
    ggplot2::scale_fill_manual(values = f7al_class_colours(), guide = "none") +
    # SIZE KEYED HERE (aesthetic review 2026-11-04: size = modulated set had no key); (g) uses the same scale and its
    # legend refers to this key. Limits fixed so the two panels map n_set to one size.
    ggplot2::scale_size_continuous(range = c(0.4, 1.8), limits = c(30, 2200), breaks = c(50, 500, 2000),
                                   labels = c("50", "500", "2,000"), name = "partners",
                                   guide = guide_house_keys(order = 2, position = "bottom",
                                                            override.aes = list(shape = 21, fill = "white"))) +
    # plain ticks (0, 0.1, 0.2), as (g) beside it
    ggplot2::scale_x_continuous(breaks = scales::pretty_breaks(3), labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) +
    ggplot2::scale_y_continuous(breaks = scales::pretty_breaks(3), labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) +
    # the quantity named once per axis (2026-11-04: bare "departure" was undefined); 1 - Spearman is in the legend,
    # because "(1 - rho)" in the title wrapped it to two lines at 4/12
    # knob named in words, as (g) and the lead, with the unit (review 2026-11-09)
    ggplot2::labs(x = "rank departure, gain \u00d71.34 (1 \u2212 \u03c1)", y = "rank departure, time\u00a0constant\u00a0\u00d73\u00a0(1\u00a0\u2212\u00a0\u03c1)") +   # no-break spaces: the wrap breaks after "departure,"
    # shape and size keys below the axis, one line each (on one line they ran 0.3 in past the 4/12 edge)
    theme_house(legend = "bottom") +
    ggplot2::theme(legend.location = "plot", legend.justification.bottom = "left", legend.box = "vertical",
                   legend.box.just = "left", legend.spacing.y = grid::unit(.pu(1), "pt"))
}

f7al_knobs_sidecar <- function() {
  d <- .f7al_within(); d <- d[d$basis == "unsigned" & d$statistic == "rank departure", ]
  lines <- c("(f) Knob correlation: per modulator, within-neuron rank departure under tau x3 (y) against gain x1.34 (x),",
             "unsigned silenced basis, one facet per readout. Fill = class, size = modulated set.", "")
  for (rd in c("lhon", "kc")) {
    a <- d[d$knob == "time constant", ]; g <- d[d$knob == "gain", ]; g <- g[match(a$modulator, g$modulator), ]
    lines <- c(lines, sprintf("  %-12s Spearman(tau, gain) over %d modulators = %.3f", c(lhon = "lateral horn", kc = "Kenyon cells")[rd], nrow(a),
                              stats::cor(a[[rd]], g[[rd]], method = "spearman")))
  }
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7al_knobs"), lines)
}
