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
  S <- jsonlite::fromJSON(jf)
  # the cutoff itself (settings/cytoneme_definition.csv; ASB 2026-11-29); the summary JSON records the cut it was built at
  cdef <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE); kmin <- as.integer(cdef$value[cdef$key == "min_np"])
  krob <- as.integer(cdef$value[cdef$key == "robust_np"])
  if (!identical(as.integer(S$fafb$min_np), kmin)) warning("numbers_cytoneme_census: census_summary.json was built at min_np = ", S$fafb$min_np,
    " but settings/cytoneme_definition.csv says ", kmin, " -- rerun python/cytonemes/cytoneme_census_summary.py --merged", call. = FALSE)
  put("cyt_min_np", as.character(kmin), "Minimum NP-DCVs on one soma process for it to count as a cytoneme (settings/cytoneme_definition.csv; ASB 2026-11-29). Results, Methods, Figure 3c and S10a legends.")
  put("cyt_robust_np", as.character(krob), "Stricter cytoneme cut (NP-DCVs on one soma process) for the robustness line. Methods.")
  src <- sprintf("%s (python/cytonemes/cytoneme_mesh_census.py, O2; python/cytonemes/cytoneme_census_summary.py).", jf)
  for (ds in intersect(c("fafb", "banc"), names(S))) {
    s <- S[[ds]]; D <- toupper(ds); k <- function(n) sprintf("cyt_census_%s_%s", n, ds)
    T <- utils::read.csv(file.path(dir, sprintf("census_types_%s.csv", ds)))
    put(k("neurons"), big(s$n_ok), paste(D, "neurons whose soma processes were counted on the mesh (neurons of DCV-rich types, a DCV-poor reference sample and named types). Methods."))
    put(k("rich_neurons"), big(s$rich_neurons), paste(D, "neurons of DCV-rich types in the census. Methods.", src))
    put(k("rich_share"), pct(s$rich_share[1]), paste0(D, ": share of DCV-rich-type neurons with >= 1 cytoneme (soma process carrying >= ", kmin, " NP-DCVs). Results. ", src))
    put(k("rich_share_ci"), sprintf("%s-%s", pct(s$rich_share[2]), pct(s$rich_share[3])), paste(D, ": its 95% Wilson CI. Results.", src))
    put(k("ref_neurons"), big(s$ref_neurons), paste(D, "neurons in the DCV-poor reference sample. Methods.", src))
    put(k("ref_share"), pct(s$ref_share[1]), paste0(D, ": percentage of neurons in the DCV-poor reference sample with at least 1 cytoneme (soma process carrying at least ", kmin, " NP-DCVs). Results."))
    put(sprintf("cyt_k10_rich_share_%s", ds), pct(s$rich_share_robust[1]), paste0(D, ": robustness line: share of DCV-rich-type neurons with >= 1 soma process carrying >= ", krob, " NP-DCVs. Methods. ", src))
    put(sprintf("cyt_k10_ref_share_%s", ds), pct(s$ref_share_robust[1]), paste0(D, ": robustness line: share of DCV-poor reference neurons with >= 1 soma process carrying >= ", krob, " NP-DCVs. Methods. ", src))
    put(k("ref_share_ci"), sprintf("%s-%s", pct(s$ref_share[2]), pct(s$ref_share[3])), paste(D, ": its 95% Wilson CI.", src))
    put(k("types"), big(s$n_types_measured), paste(D, "cell types measured (DCV-rich and named). Methods.", src))
    put(k("proc_len_median"), sprintf("%.1f", s$proc_len_median_um), paste(D, ": median soma-process length, um (stand-off from the soma). Results.", src))
    # named call-out labels, pooled over their connectivity types (SIFa = DNc01 + DNc02, s-LNv = s-LNv_a + s-LNv_b): neurons
    # measured (n) and neurons with >= 1 cytoneme, for "observed vs expected (n = ...)" in the Results
    NAMED_LAB <- list(sifa = c("DNc01", "DNc02"), slnv = c("s-LNv_a", "s-LNv_b"), dn1pa = "DN1pA", occ02b = "OCC02b", dm20 = "Dm20", epg = "EPG", llnv = "l-LNv")
    for (lab in names(NAMED_LAB)) {
      r <- T[T$cell_type %in% NAMED_LAB[[lab]], ]; if (!nrow(r)) next
      put(sprintf("cyt_named_n_%s_%s", lab, ds), as.character(sum(r$n)), sprintf("%s %s (%s): neurons measured in the soma-process census. Results. %s", D, lab, paste(NAMED_LAB[[lab]], collapse = " + "), src))
      put(sprintf("cyt_named_pos_%s_%s", lab, ds), sprintf("%d of %d", sum(r$n_pos), sum(r$n)), sprintf("%s %s (%s): neurons with >= 1 cytoneme (>= %d NP-DCVs on one soma process), of those measured. Results. %s", D, lab, paste(NAMED_LAB[[lab]], collapse = " + "), kmin, src))
    }
    # robustness line: pooled s-LNv (s-LNv_a + s-LNv_b) neurons with a soma process carrying >= krob NP-DCVs, from the process
    # table de-duplicated on (id, proc)
    Nn <- utils::read.csv(file.path(dir, sprintf("census_neurons_%s.csv.gz", ds)), colClasses = c(id = "character"))
    Pp <- utils::read.csv(file.path(dir, sprintf("census_processes_%s.csv.gz", ds)), colClasses = c(id = "character"))
    Pp <- Pp[!duplicated(Pp[, c("id", "proc")]), ]; mx <- tapply(Pp$n_np, Pp$id, max)
    sl <- Nn[Nn$status == "ok" & Nn$group != "reference" & Nn$cell_type %in% c("s-LNv_a", "s-LNv_b"), ]
    if (nrow(sl)) put(sprintf("cyt_k10_slnv_%s", ds), sprintf("%d of %d", sum(mx[sl$id] >= krob, na.rm = TRUE), nrow(sl)),
                      paste0(D, " s-LNv (s-LNv_a + s-LNv_b): neurons with a soma process carrying >= ", krob, " NP-DCVs, of those measured (robustness line). Methods. ", src))
    for (t in c("DNc01", "DNc02", "s-LNv_a", "s-LNv_b")) {
      r <- T[T$cell_type == t, ]; if (!nrow(r)) next
      put(k(paste0("share_", gsub("-", "", t))), sprintf("%d/%d", r$n_pos, r$n), sprintf("%s %s: neurons with >= 1 cytoneme (>= %d NP-DCVs on one soma process) / measured. Results. %s", D, t, kmin, src))
    }
  }
})
