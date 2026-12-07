########################################################################
#### placement_slot_resave.R -- re-save the Figure 3 panels at their slots   ####
# #### (aesthetic layout)                                                 ####
########################################################################
# Re-saves, through each panel's own producer, only the Figure 3 stems (a multi-page builder's other assets are
# not rewritten), in the order the inputs need (c reads a's saved height). Page letters are given beside each stem:
#   ab  cell_dcv_example_neuron_fafb, cell_dcv_example_neuron_density_fafb     panels_example_neuron_mesh.R (5.5/28 each)
#   c   cell_dcv_v4_compartment_volume_banc (page letter g; the shares bar cell_dcv_v4_compartment_shares_combined is off
#       the page)                                                              compartment_panels.R (5/28)
#   de  cell_dcv_v4_cytoneme_density_banc (page letter c, 11/28; cytoneme share against cell body NP-DCV density,
#       build_census_panels(), which also writes the S9(a) FAFB twin cell_dcv_s11_cytoneme_density_fafb), cell_dcv_v4_cytoneme_gallery_alt (page letter d, 6/28)
#                                                                              panels_cytoneme_survey.R
#   fgj cell_dcv_v4_pn_strips_fafb (page letter e, 9/28), cell_dcv_v4_pn_packet_features_combined (page letter f, 6/28 and BANC
#       only)                                                                  panels_primary_neurite.R; and page letter i,
#       cell_dcv_v4_pn_presyn_density_banc (9/28; cell_dcv_v4_pn_pile_clump_fafb is off the page)
#                                                                              panels_primary_neurite_vs_presyn.R
#   i   cell_dcv_v4_omega_em_fafb (build_omega_fig3, 10/28: locator + EM; page letter l), and on S12 the zoom
#       it gave up (cell_dcv_s11_omega_zoom_fafb, 14/28; S12b) and the five-site gallery (cell_dcv_s12v3_omega_em_fafb, square
#       600 nm fields; S12a, one full-width row)                          panels_omega_flywire_profile.R
# The membrane-apposition panels are not in Figure 3 or S11 (the paper shows exemplars found by people); their producer
# (panels_membrane_density.R) stays for the ground-truth work. Figure 3k (cell_dcv_v3_two_pools_by_type_fafb) is
# 18/28 in its own producer (panels_two_pools_by_type.R). build_paper.sh stage 4R runs this file after np_placement_resave.R.
#   k   cell_dcv_enrichment_decay_fafb (page letter h)                         panels_within_neuron_placement.R (replayed; 8/28)
#   l   cell_dcv_v4_band_oe_by_type_fafb (page letter j)                       tbar_bands_panels.R (19/28)
# One section per process (the producers define overlapping globals):
#   for s in ab c de fgj i k l; do Rscript R/figures/placement_slot_resave.R $s; done
# then: source("R/startup/load_light.R"); source("R/figures/assemble_manuscript.R"); figure_3()
what <- commandArgs(TRUE)
stopifnot(length(what) == 1, what %in% c("ab", "c", "de", "fgj", "i", "k", "l"))
suppressMessages(library(patchwork))
if (what %in% c("ab", "de", "k")) source("R/startup/load_light.R")
if (what == "ab") {
  source("R/figures/panels_example_neuron_mesh.R")
  # The cache holds the NP-DCVs both panels draw. It is written here from data/derived/presynapse/example_np_dcv.csv.gz
  # (the active NP-DCV call) on every run: left to a cache of an earlier call, 3b drew that call's NP-DCVs under a
  # sidecar naming this one (found 4 December 2026: 21,517 drawn, 22,851 in the table).
  build_example_cache_swc()
  if (is.null(build_example_neuron_mesh_panel())) stop("placement_slot_resave ab: the example-neuron panels were SKIPPED (see the warning above)")
}
if (what == "c") {
  source("R/figures/compartment_panels.R")      # guarded runner; panel_comp_shares() reads a's saved height
  panel_comp_volume()
}
if (what == "de") {
  source("R/figures/panels_cytoneme_survey.R")
  build_census_panels()          # 3c (cell_dcv_v4_cytoneme_density_banc) and S9(a) (cell_dcv_s11_cytoneme_density_fafb)
  build_cytoneme_gallery_alt()   # 3d
}
if (what == "fgj") {
  source("R/figures/panels_primary_neurite.R")  # guarded runner
  panel_pn_strips(); panel_wc_features()
  source("R/figures/panels_primary_neurite_vs_presyn.R")      # guarded runner
  build_pn_presyn_panel()   # page letter i
}
if (what == "i") {
  source("R/figures/panels_omega_flywire_profile.R")   # guarded runner
  build_omega_fig3(slot_in = 10 / 28 * PAGE_W)                                             # Figure 3l (10/28)
  # S12: a = the five-site gallery as one full-width row, b = the zoom, taller
  # (same 92 um width, so the same scale) so the SIFa omega panel (c) and the fusion bands (d, cytoneme_membrane_slot_resave.R "fusion") stack beside it
  build_omega_gallery(slot_in = PAGE_W, h_print = 1.33, design = "ABCDEF")                 # S12 (a), 28/28
  build_omega_zoom(slot_in = 14 / 28 * PAGE_W, h_print = 2.61, zoom_um = 74, zoom_aspect = 1.25)   # S12 (b)
}
if (what == "k") {
  source("R/figures/panels_arbor_placement_resave.R")
  pl <- .s13v3_capture("R/figures/panels_within_neuron_placement.R")
  # 8/28 (row 2 = e strips 9 | f packets 6 | g volume 5 | h decay 8), the captured width, re-set explicitly
  a <- attr(pl, "save_args"); a[["cell_dcv_enrichment_decay_fafb"]][[1]] <- house_w(8 / 28 * PAGE_W); attr(pl, "save_args") <- a
  .s13v3_replay(pl, "cell_dcv_enrichment_decay_fafb")
}
if (what == "l") {
  source("R/figures/tbar_bands_panels.R")      # guarded runner
  panel_band_oe_by_type()
}
message("placement_slot_resave: ", what, " done")
