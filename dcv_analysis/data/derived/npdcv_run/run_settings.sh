# run_settings.sh -- the switches the O2 half (run_all.sh) and the laptop half (laptop_rebuild.sh) must share; sourced by both.
# DCV_TWIG_PRUNE_UM (um): terminal twigs shorter than this are pruned at every SWC read; set it empty or 0 for no pruning.
export DCV_TWIG_PRUNE_UM=${DCV_TWIG_PRUNE_UM-0.5}
# DCV_VOLUME_PUBLISHED_SPLIT (laptop half; datasets, comma-separated; empty = none): Figure 3g takes the compartment volumes of
# these datasets from the PUBLISHED split skeletons (authors' ruling, December 2026: banc), the held tables
# data/derived/compartment/compartment_volume_inputs_banc.csv.gz and compartment_cone_volume_banc.csv.gz (data/derived/npdcv_run/held_inputs.tsv).
# R reads the same default (R/startup/skeleton_source.R volume_published_split()), so a panel built outside laptop_rebuild.sh agrees.
export DCV_VOLUME_PUBLISHED_SPLIT=${DCV_VOLUME_PUBLISHED_SPLIT-banc}
