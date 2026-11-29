# load_meta.R -- load per-neuron metadata for both datasets by sourcing the two loaders:
#   R/startup/fafb_load_meta.R  ->  fafb.meta  (FAFB v783, keyed root_783)
#   R/startup/banc_load_meta.R  ->  banc.dcv   (BANC v888, keyed banc_id)
# Neuropeptide labels come from CSVs written by R/process/build_np_labels.R, joined in each loader.
#
#   source("R/startup/startup.R"); source("R/startup/load_meta.R")   # full (adds meshes)
#   source("R/startup/load_light.R")                                  # meta only, no meshes

source("R/startup/fafb_load_meta.R")
source("R/startup/banc_load_meta.R")
