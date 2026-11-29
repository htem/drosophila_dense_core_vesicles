# Lightweight load path: fafb.meta + banc.dcv + colours + theme, without startup.R's
# mesh/registration packages. Use for data panels and R/process/ scripts.
#   source("R/startup/load_light.R")
# For mesh/anatomy work: source("R/startup/startup.R"); source("R/startup/load_meta.R")

suppressMessages({
  library(dplyr); library(readr); library(arrow); library(reticulate)
  library(rlang); library(tidyr); library(ggplot2); library(scales)
})

# sets local_data_root and gcs_data_path
source("R/startup/gcs_functions.R")
source("R/startup/get_colours.R")
source("R/startup/np_symbols.R")
source("R/startup/get_gene_panels.R")
source("R/startup/theme.R")
source("R/startup/stats_sidecar.R")
source("R/startup/influence_norm.R")
# the FAFB cell-DCV detection table (v2) and its helpers
source("R/startup/cell_dcv_source.R")
# DCV_ASSEMBLY_ONLY=1 (page assembly from saved panels, build_paper.sh stage 5): skip the meta loaders.
# Each loader global becomes an active binding that stops with the reason, so code that needs the
# metadata fails loudly instead of running on nothing (get0()/exists() see the binding as present).
if (identical(Sys.getenv("DCV_ASSEMBLY_ONLY"), "1") && !exists("fafb.meta") && !exists("banc.dcv")) {
  message("load_light.R: DCV_ASSEMBLY_ONLY=1 -- meta loaders SKIPPED; fafb.meta, banc.dcv and the other ",
          "loader globals stop if read")
  for (.nm in c("fafb.meta", "fafb.ct.meta", "fafb.edgelist", "fafb.supplement", "banc.dcv", "banc.dcv.all",
                "banc.meta", "banc.meta.all", "banc.has.annotations")) local({
    nm <- .nm
    makeActiveBinding(nm, function(v) stop(nm, " is not loaded: this session started with DCV_ASSEMBLY_ONLY=1, ",
                                            "which skips the meta loaders (page assembly only). Unset ",
                                            "DCV_ASSEMBLY_ONLY to build anything that reads the metadata.",
                                            call. = FALSE), globalenv())
  })
  rm(.nm)
} else if (!exists("fafb.meta") && !exists("banc.dcv")) {
  # fafb.meta, banc.dcv, banc.dcv.all and the loaders' other globals: from the meta cache when every
  # input and the loader code are unchanged (R/startup/meta_cache.R; DCV_NO_META_CACHE=1 turns it off)
  source("R/startup/meta_cache.R")
  dcv_load_meta_cached()
} else {
  if (!exists("fafb.meta"))   source("R/startup/fafb_load_meta.R")
  if (!exists("banc.dcv"))  source("R/startup/banc_load_meta.R")
}
