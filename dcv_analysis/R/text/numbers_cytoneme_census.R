# --- Cytonemes: how common they are, and how that rises with cell body NP-DCV density (Figure 3C BANC, Figure S9A FAFB) --------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row).
# Computation: R/analysis/cytoneme_density.R (the same functions the panels use), on the census tables of
# python/cytonemes/cytoneme_mesh_census.py (O2) -> python/cytonemes/cytoneme_census_summary.py and the survey population.
# Descriptive: no DCV-rich vs non-DCV-rich comparison (ASB 2026-12-06). Skips with a warning when an input is absent.
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  big <- function(v) format(v, big.mark = ",", trim = TRUE)
  # two significant figures; 0 reads "0", and a non-finite value gives NA with a warning
  r2 <- function(v) {
    if (length(v) != 1 || !is.finite(v)) { warning("numbers_cytoneme_census: non-finite value (", paste(v, collapse = ", "), ") -- the row is NA", call. = FALSE); return(NA_character_) }
    s <- signif(v, 2); if (s == 0) return("0")
    d <- max(0, 1 - floor(log10(abs(s)))); sprintf(paste0("%.", d, "f"), s)
  }
  p2 <- function(x) { r <- r2(100 * x); if (is.na(r)) NA_character_ else paste0(r, "%") }
  dir <- "data/derived/cytoneme_census"
  need <- c(file.path(dir, c("census_neurons_fafb.csv.gz", "census_neurons_banc.csv.gz", "census_processes_fafb.csv.gz", "census_processes_banc.csv.gz")),
            sprintf("data/derived/cytoneme_survey/cytoneme_survey_neurons_%s.csv.gz", c("fafb", "banc")))
  if (!all(file.exists(need))) { warning("numbers_cytoneme_census: ", paste(need[!file.exists(need)], collapse = ", "), " ABSENT -- cytoneme rows SKIPPED", call. = FALSE); return(invisible(NULL)) }
  source("R/analysis/cytoneme_density.R", local = TRUE)
  cdef <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE)
  kmin <- as.integer(cdef$value[cdef$key == "min_np"]); krob <- as.integer(cdef$value[cdef$key == "robust_np"])
  put("cyt_min_np", as.character(kmin), "Minimum NP-DCVs on one cell body process for it to count as a cytoneme (settings/cytoneme_definition.csv). Results, Methods, Figure 3C and S9A legends.")
  put("cyt_robust_np", as.character(krob), "Stricter cytoneme cut (NP-DCVs on one cell body process) for the threshold-robustness line. Methods.")
  put("cyt_min_length_um", cdef$value[cdef$key == "min_length_um"], "Minimum length (um) of a cell body process, set on the known cytoneme-bearing types (settings/cytoneme_definition.csv). Methods, Figure 3C legend.")
  put("cyt_min_radius_um", cdef$value[cdef$key == "min_radius_um"], "Minimum equivalent cross-section radius (um) of a cell body process, set on the known cytoneme-bearing types (settings/cytoneme_definition.csv). Methods, Figure 3C legend.")
  src <- "R/analysis/cytoneme_density.R on data/derived/cytoneme_census and data/derived/cytoneme_survey."
  A <- list(); K <- list()
  for (ds in c("fafb", "banc")) {
    a <- cyt_density_analysis(ds, kmin); A[[ds]] <- a; kr <- cyt_density_analysis(ds, krob); K[[ds]] <- kr
    D <- toupper(ds); nm <- function(x) sprintf("cyt_%s_%s", x, ds); I <- a$info
    put(nm("census_neurons"), big(sum(I$status[names(I$status) == "ok"])), paste(D, "neurons whose cell body processes were counted on the mesh (census cohort: every neuron of the DCV-rich types, a random sample of the other neurons and extra neurons of named types). Methods.", src))
    put(nm("population_neurons"), big(I$population), paste(D, "neurons in the population the cytoneme shares describe: typed, non-afferent neurons with a primary neurite found by the cytoneme survey. Methods, Figure 3C / S9A legend.", src))
    put(nm("random_weight"), sprintf("%.1f", I$w_ref), paste(D, "weight of each measured neuron of the random-sample stratum (population neurons outside the DCV-rich types / neurons measured in that stratum). Methods.", src))
    put(nm("share_all_neurons"), p2(a$all[["share"]]), sprintf("%s: share of all population neurons with a cytoneme (a cell body process carrying >= %d NP-DCVs), weighted by sampling stratum. Results. %s", D, kmin, src))
    put(nm("share_all_neurons_ci"), sprintf("%s–%s", p2(a$all[["lo"]]), p2(a$all[["hi"]])), paste(D, ": its 95% CI (linearised over the strata weights). Results.", src))
    put(nm("share_lower_half"), p2(a$half[["share"]]), paste(D, ": share of neurons with a cytoneme among neurons in the lower half of cell body NP-DCV density (percentiles within the population). Results, Figure 3C / S9A.", src))
    put(nm("share_top_tenth"), p2(a$high[["share"]]), paste(D, ": share of neurons with a cytoneme among neurons in the highest tenth of cell body NP-DCV density. Results, Figure 3C / S9A.", src))
    put(nm("density_or"), r2(a$or), paste(D, ": odds ratio of a cytoneme per 10-fold increase in cell body NP-DCV density (weighted logistic fit on log10 density). Figure 3C / S9A legend.", src))
    put(nm("density_or_ci"), sprintf("%s–%s", r2(a$or_lo), r2(a$or_hi)), paste(D, ": its 95% CI (sandwich standard errors for the strata weights). Figure 3C / S9A legend.", src))
    put(nm("density_or_neurons"), big(a$n_used_dens), paste(D, ": neurons in that fit (measured, sampled, positive cell body NP-DCV density). Figure 3C / S9A legend.", src))
    put(nm("any_process_share"), p2(a$any_proc[["share"]]), paste(D, ": share of population neurons with any cell body process, whatever its NP-DCVs (weighted). Not compared across connectomes: meshes differ. Results.", src))
    put(nm("any_process_rho"), r2(a$any_proc_rho), paste(D, ": Spearman correlation of having any cell body process with the neuron's cell body NP-DCV density percentile (sampled neurons). Results.", src))
    put(nm("process_load_rho"), r2(a$load_rho), paste(D, ": among neurons with a cell body process, Spearman correlation of NP-DCVs per um of process with cell body NP-DCV density. Results.", src))
    put(nm("process_load_neurons"), big(a$load_n), paste(D, ": neurons with a cell body process in that correlation. Results.", src))
    put(nm("k10_share_all_neurons"), p2(kr$all[["share"]]), sprintf("%s: share of population neurons with a cell body process carrying >= %d NP-DCVs (stricter cut). Methods.", D, krob))
    put(nm("k10_share_lower_half"), p2(kr$half[["share"]]), sprintf("%s: the same at >= %d NP-DCVs, lower half of cell body NP-DCV density. Methods.", D, krob))
    put(nm("k10_share_top_tenth"), p2(kr$high[["share"]]), sprintf("%s: the same at >= %d NP-DCVs, highest tenth of cell body NP-DCV density. Methods.", D, krob))
    lo <- cyt_density_analysis(ds, kmin, strict = FALSE)
    put(nm("share_all_neurons_mesh_rule"), p2(lo$all[["share"]]), sprintf("%s: share of population neurons with a cytoneme under the census's own mesh rule (no length / radius cut), the sensitivity line for the process rule. Methods.", D))
    put(nm("any_process_share_mesh_rule"), p2(lo$any_proc[["share"]]), sprintf("%s: share of population neurons with any cell body process under the census's own mesh rule (no length / radius cut). Methods.", D))
    # the known cytoneme-bearing types (s-LNv, ref. 108; the SIFa neurons DNc01 and DNc02), every measured neuron of them
    kn <- cyt_density_neurons(ds, kmin, strict = TRUE); kn <- kn[sub("_[a-z]$", "", kn$cell_type) %in% c("s-LNv", "DNc01", "DNc02"), ]
    sl <- kn[grepl("^s-LNv", kn$cell_type), ]; sf <- kn[kn$cell_type %in% c("DNc01", "DNc02"), ]
    put(nm("slnv_pos"), sprintf("%d of %d", sum(sl$pos), nrow(sl)), sprintf("%s: s-LNv neurons (s-LNv_a + s-LNv_b) with a cytoneme, of those measured. Results.", D))
    put(nm("sifa_pos"), sprintf("%d of %d", sum(sf$pos), nrow(sf)), sprintf("%s: SIFa neurons (DNc01 + DNc02) with a cytoneme, of those measured. Results.", D))
    put(nm("type_rho"), r2(a$type_rho), sprintf("%s: Spearman correlation, over cell types with >= %d measured neurons, of the share with a cytoneme against the type's median cell body NP-DCV density. Figure 3C / S9A legend.", D, CYT_TOP_MIN_N))
    put(nm("type_rho_types"), big(a$type_rho_n), sprintf("%s: cell types in that correlation. Figure 3C / S9A legend.", D))
  }
  put("cyt_census_failed_fafb", big(sum(A$fafb$info$status[names(A$fafb$info$status) != "ok"])), "FAFB census cohort neurons whose mesh measurement failed (left out). Methods.")
  top <- cyt_top_types(A$banc, A$fafb)
  and <- function(x) if (length(x) < 2) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
  put("cyt_top_types", and(top$cell_type), sprintf("Cell types with a cytoneme in at least %s of their neurons in both connectomes (types with >= %d measured neurons in each), by the smaller share. Results.", p2(CYT_TOP_MIN_SHARE), CYT_TOP_MIN_N))
  put("cyt_top_types_min_share", p2(CYT_TOP_MIN_SHARE), "Share of a type's neurons with a cytoneme, in each connectome, for the named top types. Results.")
  put("cyt_top_types_min_neurons", as.character(CYT_TOP_MIN_N), "Measured neurons per connectome a type needs to be named a top cytoneme type. Results.")
})
