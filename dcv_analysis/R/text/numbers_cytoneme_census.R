# --- Mesh-based soma-process census (Figure 3d, S11 rank panel; ASB 2026-11-13: describe, not test) ------------------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row).
# Inputs: data/derived/cytoneme_census/census_summary.json, census_types_{fafb,banc}.csv (python/cytonemes/cytoneme_mesh_census.py on O2 ->
# python/cytonemes/cytoneme_census_summary.py). Skips with a warning when absent.
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  big <- function(v) format(v, big.mark = ",", trim = TRUE)
  pct <- function(x) paste0(round(100 * x), "%")
  dir <- "data/derived/cytoneme_census"; jf <- file.path(dir, "census_summary.json")
  if (!file.exists(jf)) { warning("numbers_cytoneme_census: ", jf, " ABSENT -- census rows SKIPPED", call. = FALSE); return(invisible(NULL)) }
  S <- jsonlite::fromJSON(jf); src <- sprintf("%s (python/cytonemes/cytoneme_mesh_census.py, O2; python/cytonemes/cytoneme_census_summary.py).", jf)
  for (ds in intersect(c("fafb", "banc"), names(S))) {
    s <- S[[ds]]; D <- toupper(ds); k <- function(n) sprintf("cyt_census_%s_%s", n, ds)
    T <- utils::read.csv(file.path(dir, sprintf("census_types_%s.csv", ds)))
    put(k("neurons"), big(s$n_ok), paste(D, "neurons whose soma processes were counted on the mesh (neurons of DCV-rich types, a DCV-poor reference sample and named types). Methods."))
    put(k("rich_neurons"), big(s$rich_neurons), paste(D, "neurons of DCV-rich types in the census. Methods.", src))
    put(k("rich_share"), pct(s$rich_share[1]), paste(D, ": share of DCV-rich-type neurons with >= 1 soma process carrying >= 1 NP-DCV. Results.", src))
    put(k("rich_share_ci"), sprintf("%s-%s", pct(s$rich_share[2]), pct(s$rich_share[3])), paste(D, ": its 95% Wilson CI. Results.", src))
    put(k("ref_neurons"), big(s$ref_neurons), paste(D, "neurons in the DCV-poor reference sample. Methods.", src))
    put(k("ref_share"), pct(s$ref_share[1]), paste0(D, ": percentage of neurons in the DCV-poor reference sample with at least 1 soma process carrying at least 1 NP-DCV. Results."))
    put(k("ref_share_ci"), sprintf("%s-%s", pct(s$ref_share[2]), pct(s$ref_share[3])), paste(D, ": its 95% Wilson CI.", src))
    put(k("types"), big(s$n_types_measured), paste(D, "cell types measured (DCV-rich and named). Methods.", src))
    put(k("proc_len_median"), sprintf("%.1f", s$proc_len_median_um), paste(D, ": median soma-process length, um (stand-off from the soma). Results.", src))
    for (t in c("DNc01", "DNc02", "s-LNv_a", "s-LNv_b")) {
      r <- T[T$cell_type == t, ]; if (!nrow(r)) next
      put(k(paste0("share_", gsub("-", "", t))), sprintf("%d/%d", r$n_pos, r$n), sprintf("%s %s: neurons with >= 1 NP-DCV-carrying soma process / measured. Results. %s", D, t, src))
    }
  }
})
