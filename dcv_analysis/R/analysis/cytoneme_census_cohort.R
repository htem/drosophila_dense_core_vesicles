#### Cohort of the mesh-based soma-process census (ASB 2026-11-13; python/cytonemes/cytoneme_mesh_census.py on O2) ####
# Per dataset, from the survey's neuron table (python/cytonemes/cytoneme_survey.py; primary neurite found, typed, not afferent; BANC
# "auto:" names pooled):
#   rich       every neuron of a DCV-rich type: the paper's rule (R/analysis/celltype_rich_current.R) applied to the survey's
#              soma DCV density -- a type is DCV-rich when its median soma DCV density (neurons with density > 0) exceeds
#              the dataset threshold in data/thresholds/peptidergic_threshold.rds
#   reference  a non-DCV-rich reference sample of the same size: neurons drawn at random (seed 20261113) from the other types
#   named      every neuron of the types named in 3d / 3e / the S11 rank panel that are not DCV-rich (mesh-checked types,
#              clock neurons, the 3e tiles); at most NAMED_CAP (150) per type, drawn at random (large optic-lobe types)
# Run: Rscript R/analysis/cytoneme_census_cohort.R  ->  data/derived/cytoneme_census/cohort_{fafb,banc}.csv
thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
source("R/startup/np_dcv_density.R")
mc <- read.csv("data/derived/cytoneme_survey/cytoneme_mesh_check_fafb.csv")
NAMED <- unique(c("DNc01", "DNc02", "s-LNv_a", "s-LNv_b", "l-LNv", "DN1pA", "KCg-m", "OCC02b", "Dm20", "IbSpsP", "TmY15", "T1", "CB2919",
                  setdiff(unique(mc$group), "random")))
NAMED_CAP <- 150
set.seed(20261113)
for (ds in c("fafb", "banc")) {
  N <- read.csv(sprintf("data/derived/cytoneme_survey/cytoneme_survey_neurons_%s.csv.gz", ds), colClasses = c(id = "character"))
  N <- N[N$pn_ok %in% c(TRUE, "True") & !is.na(N$cell_type) & N$cell_type != "" & N$flow != "afferent", ]
  N$cell_type <- sub("^auto:", "", N$cell_type)
  # the cut is on soma NP-DCV density: survey density x the neuron's NP share (R/startup/np_dcv_density.R)
  if (is.null(thr[[paste0("density_col_", ds)]])) stop("cytoneme_census_cohort: the threshold RDS predates the NP-DCV switch.")
  th <- if (ds == "fafb") thr$threshold else thr$banc_threshold
  N <- attach_np_dcv_density(N, ds, id_col = "id", dens_col = "dcv_density_score", out_col = "np_dcv_density", share_col = "np_share")
  sc <- N[N$dcv_density_score > 0 & !is.na(N$np_dcv_density), ]
  m <- tapply(sc$np_dcv_density, sc$cell_type, median); rich <- names(m)[m > th]
  R <- N[N$cell_type %in% rich, ]; R$group <- "rich"
  pool <- N[!N$cell_type %in% rich, ]
  F <- pool[sample(nrow(pool), nrow(R)), ]; F$group <- "reference"
  X <- pool[pool$cell_type %in% NAMED & !pool$id %in% F$id, ]
  X <- do.call(rbind, lapply(split(X, X$cell_type), function(x) x[sample(nrow(x), min(nrow(x), NAMED_CAP)), ])); X$group <- "named"
  out <- rbind(R, F, X)[, c("id", "cell_type", "side", "group", "dcv_density_score", "R_um")]
  out$rich_type <- out$cell_type %in% rich
  write.csv(out, sprintf("data/derived/cytoneme_census/cohort_%s.csv", ds), row.names = FALSE)
  cat(ds, "threshold", th, "| rich types", length(rich), "| rich", nrow(R), "| reference", nrow(F), "| named extra", nrow(X),
      "| named types", paste(sort(unique(c(X$cell_type, intersect(NAMED, rich)))), collapse = ","), "\n")
}
