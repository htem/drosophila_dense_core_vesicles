# NEW FIGURE 6 -- afferent neurons (ASB 2026-10-24: "Figure 4 is on intrinsic neurons, and figure 5 is on efferent
# neurons. We could have a figure on afferent neurons, a new six, and bump the current figure 6 to a figure 7 ...
# We could aim at first, at least, to have this as a half-page figure.")
#
# Panels live in figures/figure_5/links (a, b in figures/figure_1/links). Sourced
# by R/figures/assemble_manuscript.R; built by build_figures("6") / ("5_supplement").
#
#   a cell_dcv_sensory_peptidergic_types_banc  (was S4g; R/figures/panels_peptidergic_classes.R)        8/12 (row 1, with c)
#   b cell_dcv_sensory_examples_banc           (was S4h; same producer)                                  5/12
#   c afferent_wiring_targets_banc             (R/figures/panels_afferent_wiring.R)                      4/12
#   d sensory_rank_dcv_rho_banc_region         (R/figures/panels_sensory_rank_dcv.R, region build)     3.5/12
#   e efferent_rank_dcv_rho_banc               (R/figures/panels_efferent_rank_dcv.R)                  3.5/12
# The efferent panel (backward influence from efferent cell_sub_classes) is the sensory panel's twin: the same readout on
# the same rho axis, from the output side. Two 35-row lollipops cannot be legible at half width under 2.2 in tall, so
# they sit side by side in full-height columns.
# The sensory panel solves every labelled channel with >= 1 seed in the graph (35; 34 reach a target and are
# ranked), so the CB0991 aorta neurons (2 seeds) and the AC thermosensory haemolymph neurons (3) are in, flagged by an
# open point and "n = k". The efferent panel draws the 30 efferent classes with >= 4 neurons; all 44 are in the table and sidecar.
#
# SUPPLEMENT figure_5_supplement() -> figures/figure_5/figure_S17.{png,pdf}:
#   a sensory_rank_dcv_spec_banc_region   specificity profiles, internal organs + each external modality's largest region
#   b efferent_rank_dcv_spec_banc         specificity profiles, neurosecretory and motor classes
#   c afferent_wiring_inputs_banc | d afferent_wiring_targets_fafb | e afferent_wiring_inputs_fafb   (4/12 each)
#
#   Rscript R/process/sensory_seed_audit.R                                     # seed coverage + aorta DCV audit
#   DCV_MODALITY_GROUPING=function_region Rscript R/process/sensory_modality_rank_influence.R   # (e) input, ~6 min
#   Rscript R/process/efferent_class_backward_influence.R                      # (f) input, ~7 min
#   source("R/startup/load_light.R"); source("R/figures/panels_sensory_rank_dcv.R"); source("R/figures/panels_efferent_rank_dcv.R")
#   build_rank_dcv_twins(); source("R/figures/panels_afferent_wiring.R"); build_afferent_wiring_panels()
#   source("R/figures/assemble_manuscript.R"); source("R/figures/assemble_afferent_page.R")
#   figure_5(); figure_5_supplement()

figure_5 <- function() {
  .seq_reset()
  # 2026-11-09 (ASB, on (b)): "can the neuron meshes be larger and the EM cut outs be larger ... To make space, could a and
  # c share a row? But still be labelled a and c." Row 1: (a) 8/12 | (c) 4/12. Row 2: (b) 5/12 (one column of four views, each
  # the neuron cropped to its own extent with its EM disc to the right; review 2026-11-09: the 2 x 2 grid of squares grew the
  # meshes only ~15%) | (d) 3.5/12 | (e) 3.5/12, all three re-saved at those widths; (d) re-saved so its axis meets (e)'s. The 4/12 + 4/12 + 4/12
  # alternative kept (b)'s views at their old size, since a 2-column grid at 4/12 caps each square at ~1 in printed.
  # (2026-11-04, ASB: "Figure 5b is unnecessary. Remove, and reduce height of a" -- the sub-class violins left then.)
  A <- panel("cell_dcv_sensory_peptidergic_types_banc", dir = "figure_1", slot_in = 8 / 12 * PAGE_W,
             text = "Axonal DCV density of BANC sensory neurons; DCV-rich types named. VCN, ventral cervical nerve.")
  B <- panel("cell_dcv_sensory_examples_banc", dir = "figure_1", slot_in = 5 / 12 * PAGE_W,
             text = paste("Four DCV-rich afferent types: the neuron's mesh (gray), its whole-cell DCVs (gold) and its presynapses (red), with one",
                          "marker size per view, not to scale; each view has its own scale bar. Right of each, EM of one axonal bouton:",
                          "DCV masks on the section (gold), and dashed, those on the sections immediately above and below; bar 500 nm."))
  C <- panel("afferent_wiring_targets_banc", dir = "figure_5", slot_in = 4 / 12 * PAGE_W,
             text = "Afferent DCV density against that of its intrinsic targets.")
  D <- panel("sensory_rank_dcv_rho_banc_region", dir = "figure_5", slot_in = 3.5 / 12 * PAGE_W,
             text = paste("Per sensory channel: influence onto downstream neurons against their DCV density. Internal-organ channels",
                         "in the visceral hue of (a) and (c); open circles, channels with fewer than 4 seeds;",
                         "bold, channels named in the text."))
  E <- panel("efferent_rank_dcv_rho_banc", dir = "figure_5", slot_in = 3.5 / 12 * PAGE_W,
             text = paste("Per efferent class: influence of upstream neurons onto it against their DCV density. Neurosecretory cells",
                         "(NSC) in the visceral / circulatory super-class hue."))
  # 24 columns: (d) and (e) take 7 each. Area letters follow the panel letters, so patchwork's sorted-letter assignment
  # matches plots = (a, b, c, d, e) although (c) reads before (b).
  design <- "
AAAAAAAAAAAAAAAACCCCCCCC
BBBBBBBBBBDDDDDDDEEEEEEE
"
  hs <- rows_in(c(row_h(c("cell_dcv_sensory_peptidergic_types_banc", "afferent_wiring_targets_banc"), c(8, 4) / 12),
                  row_h(c("cell_dcv_sensory_examples_banc", "sensory_rank_dcv_rho_banc_region", "efferent_rank_dcv_rho_banc"),
                        c(5, 3.5, 3.5) / 12)))
  plots <- list(A, B, C, D, E)   # letters: a (types), b (examples), c (targets), d (channels), e (efferent classes)
  .check_design(design, length(plots), "figure_5", heights = hs)
  fig <- Reduce(`+`, plots) + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_5")
  .save(.tags(fig), "5", PAGE_W, sum(hs),
        title = "DCV-rich afferents and networks of internal senses and endocrine outputs",
        lead = paste("Afferent (sensory) neurons in BANC. A few types, mostly internal-organ and nociceptive sensors, carry",
                     "many DCVs in their axons and wire onto DCV-rich targets; the neurons nearest internal-organ channels",
                     "(d), and the neurons upstream of neurosecretory and visceral-motor outputs (e), are DCV-rich too."))
  invisible(hs)
}

figure_5_supplement <- function() {
  .seq_reset()
  A <- panel("sensory_rank_dcv_spec_banc_region", dir = "figure_5", slot_in = PAGE_W,
             text = paste("DCV-rich share along each sensory channel's specificity rank: every internal-organ channel, and each",
                          "external modality's largest body region. Dotted line, the share among all neurons; \u2020, channels with",
                          "fewer than 4 seeds."))
  B <- panel("efferent_rank_dcv_spec_banc", dir = "figure_5", slot_in = PAGE_W,
             text = paste("DCV-rich share along each efferent class's backward specificity rank: neurosecretory and visceral-motor",
                          "classes, and skeletal-motor classes with \u2265 20 neurons. Dotted line, the share among all neurons."))
  C <- panel("afferent_wiring_inputs_banc", dir = "figure_5", slot_in = 4 / 12 * PAGE_W,
             text = "Afferent DCV density against that of its intrinsic presynaptic inputs (BANC).")
  D <- panel("afferent_wiring_targets_fafb", dir = "figure_5", slot_in = 4 / 12 * PAGE_W,
             text = "Afferent DCV density against that of its intrinsic targets (FAFB; as main panel c).")
  E <- panel("afferent_wiring_inputs_fafb", dir = "figure_5", slot_in = 4 / 12 * PAGE_W,
             text = "Afferent DCV density against that of its intrinsic presynaptic inputs (FAFB; as c).")
  design <- "
AAAAAAAAAAAA
BBBBBBBBBBBB
CCCCDDDDEEEE
"
  hs <- rows_in(c(row_h("sensory_rank_dcv_spec_banc_region", 1), row_h("efferent_rank_dcv_spec_banc", 1),
                  row_h(c("afferent_wiring_inputs_banc", "afferent_wiring_targets_fafb", "afferent_wiring_inputs_fafb"), 4 / 12)))
  plots <- list(A, B, C, D, E)
  .check_design(design, length(plots), "figure_5_supplement", heights = hs)
  fig <- Reduce(`+`, plots) + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_5_supplement")
  .save(.tags(fig), "5_supplement", PAGE_W, sum(hs), file = "supplement-17",
        title = "Supplement to Figure 5: specificity profiles and the input / FAFB scatters",
        lead = paste("Specificity (influence from or onto one channel minus the mean of the others) separates internal from",
                     "external sensory channels and neurosecretory from skeletal-motor outputs more sharply than raw influence."))
  invisible(hs)
}
