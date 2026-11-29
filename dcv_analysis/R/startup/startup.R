# startup.R -- full session start-up: packages, helper functions, colours, theme, parameters, GCS
# access and saalfeldlab registrations. Use with load_meta.R for mesh/anatomy work; data-only
# scripts can use the lighter load_light.R.
#   source("R/startup/startup.R"); source("R/startup/load_meta.R")

# Make the project root the working directory, wherever the script is called from
if (!file.exists("R/startup/packages.R")) {
  # Walk up until a directory containing R/startup/packages.R is found
  root <- getwd()
  while (root != dirname(root)) {
    if (file.exists(file.path(root, "R", "startup", "packages.R"))) break
    root <- dirname(root)
  }
  if (file.exists(file.path(root, "R", "startup", "packages.R"))) {
    setwd(root)  # nolint: undesirable_function_linter. Documented entry point (ASB 2026-11-08: keep).
    message("Working directory set to project root: ", root)
  } else {
    stop("Could not find project root. Please setwd() to the dcv project directory.")
  }
}
path <- getwd()
source("R/startup/packages.R")
source("R/startup/functions.R")
source("R/startup/get_colours.R")
source("R/startup/np_symbols.R")
source("R/startup/get_gene_panels.R")
source("R/startup/theme.R")
# write_stat_sidecar(), called by panels after save_panel(); must be loaded on both start-up paths
source("R/startup/stats_sidecar.R")
# influence_norm_log() and .assert_adjusted_influence(); load_light.R sources it too
source("R/startup/influence_norm.R")
source("R/startup/parameters.R")
source("R/startup/gcs_functions.R")
register_saalfeldlab_registrations()

# Machine-specific locations, needed only for the full mesh/anatomy start-up (not load_light).
# Set keys hemibrainr_data and connectomes_dir in data/private/paths.csv (or DCV_<KEY>); no machine
# default, so an unset key warns by name. HEMIBRAINR_DATA is still honoured for older setups.
.hb_data <- Sys.getenv("HEMIBRAINR_DATA")
if (!nzchar(.hb_data)) .hb_data <- dcv_path("hemibrainr_data") %||% ""
if (nzchar(.hb_data)) options(Gdrive_hemibrain_data = .hb_data)
# SQLite skeleton/synapse databases (full mesh path only).
.dcv_conn_dir <- dcv_path("connectomes_dir") %||% NA_character_
fafb.sqlite               <- Sys.getenv("FAFB_SQLITE",    file.path(.dcv_conn_dir, "fafb_783_data.sqlite"))
franken.sqlite            <- Sys.getenv("FRANKEN_SQLITE", file.path(.dcv_conn_dir, "frankenbrain_v.1.6_data.sqlite"))
franken.influence.sqlite  <- Sys.getenv("FRANKEN_INFLUENCE_SQLITE", fafb.sqlite)
franken.influence.table   <- "frankenbrain_v_1_6_influence"

# knitr chunk defaults (for any .Rmd that sources this file)
knitr::opts_chunk$set(echo = FALSE,
                      include = TRUE,
                      message = FALSE,
                      warning = FALSE,
                      fig.path='figures/images/',
                      dev = c('pdf', 'png'),
                      fig_caption = TRUE,
                      fig.align = 'center',
                      fig.height = 6,
                      fig.width = 8,
                      dpi = 300,
                      pdf.options(encoding = "ISOLatin9.enc"),
                      rgl=TRUE)


# Warn if dplyr verbs are masked. MASS and plyr are attached after dplyr, so a bare select() is
# MASS::select and count() is plyr::count; re-running library(dplyr) does not fix it. Qualify
# call sites (dplyr::select) instead.
local({
  masked <- vapply(c("select", "count", "filter", "mutate", "summarise", "rename", "arrange"),
                   function(f) {
                     e <- tryCatch(environmentName(environment(get(f))), error = function(e) NA_character_)
                     if (is.na(e) || identical(e, "dplyr")) NA_character_ else paste0(f, "() <- ", e)
                   }, character(1))
  masked <- masked[!is.na(masked)]
  if (length(masked))
    warning("startup.R: these dplyr verbs are MASKED by a package attached later -- ",
            paste(masked, collapse = "; "),
            ". Bare calls to them will fail with 'unused arguments'. Qualify the call site ",
            "(dplyr::select, dplyr::count); note that `library(dplyr)` will NOT fix it, ",
            "because re-attaching an already-attached package is a no-op.",
            call. = FALSE)
})
