########################################################################
# #### np_placement_resave.R -- re-save the figure 3 / S12 panels of f3r_np   ####
########################################################################
# Every figure 3 analysis is on NP-DCVs, and a panel on NP-DCVs says "NP-DCV" in its axis titles and keys.
# Re-saves, through each panel's own producer and at its existing slot and h_main, only these stems
# (nothing else those producers draw is rewritten):
#   3b  cell_dcv_example_neuron_density_fafb         panels_example_neuron_mesh.R  build_example_neuron_density_panel()
#   3c  cell_dcv_enrichment_decay_fafb               panels_within_neuron_placement.R (replayed save_panel + sidecar)
#   S12a cell_dcv_placement_axes_fafb + cell_dcv_s13v3_placement_axes_fafb
#   S12b cell_dcv_transit_excess_fafb + cell_dcv_s13v3_transit_excess_fafb
#   S11b cell_dcv_size_distance_fafb  + cell_dcv_s13v3_size_distance_fafb   (O2 table of O2 script npdcv/run_all.sh stage sizedist)
#   S12f cell_dcv_cluster_exemplar_ipc_fafb, and 3d/3e cell_dcv_cluster_exemplar_{pn,fb1a}_fafb (key "NP-DCVs ...", shared
#        .cxm_key_strip(); the S12e FB1A re-save draws no key and is not rebuilt)
# Reads committed derived tables and the example caches in data/cache/.
#   Rscript R/figures/np_placement_resave.R
suppressMessages(library(patchwork))
source("R/startup/load_light.R")
source("R/figures/panels_arbor_placement_resave.R")       # also sources panels_dcv_size_distance.R
pl <- .s13v3_capture("R/figures/panels_within_neuron_placement.R")
.s13v3_replay(pl, c("cell_dcv_enrichment_decay_fafb", "cell_dcv_placement_axes_fafb", "cell_dcv_transit_excess_fafb"))
build_fig3_dcv_size_distance()                                # before d, which copies its sidecar
build_fig3_v3_s13_panels(only = c("a", "b", "d"), pl = pl)   # after the replay: a and b copy the base sidecars
source("R/figures/panels_example_neuron_mesh.R")
build_example_neuron_density_panel()
source("R/figures/panels_cluster_exemplar_mesh.R")
build_cluster_exemplar_mesh_panels()
build_ipc_cluster_panels()
message("np_placement_resave: done")
