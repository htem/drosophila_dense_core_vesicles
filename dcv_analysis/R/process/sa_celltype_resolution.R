#!/usr/bin/env Rscript
# Resolve FAFB's "SA_" sensory labels to BANC cell types (ASB 2026-08-11: match to BANC, else drop).
# SA_ labels are nerve-bundle groupings, not cell types: an axon entering the brain through the
# neck may be a sensory afferent or an ascending neuron with its soma in the cord, which only BANC
# can tell apart. Mapping is per neuron, through BANC's per-neuron `fafb_match` (NOT
# `fafb_cell_type`, which just returns the SA_ string). Unmatched or ambiguous neurons get NA and
# are dropped downstream.
# Run here rather than in fafb_load_meta.R, which would make the FAFB and BANC loaders circular.
#   Rscript R/process/sa_celltype_resolution.R
# Output: data/fafb/fafb_sa_celltype_from_banc.csv

suppressMessages({ library(dplyr) })
source("R/startup/load_light.R")

OUT <- "data/fafb/fafb_sa_celltype_from_banc.csv"
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)

sa <- fafb.meta %>%
  dplyr::filter(grepl("^SA_", cell_type)) %>%
  dplyr::transmute(root_783 = as.character(root_783), sa_label = cell_type)
if (!nrow(sa)) stop("no SA_ cell types in fafb.meta -- has the label convention changed?")
message(sprintf("FAFB SA_ neurons: %s across %d labels",
                format(nrow(sa), big.mark = ","), dplyr::n_distinct(sa$sa_label)))

# banc.meta.all, not banc.meta: matched ascending neurons may lack a BANC nucleus, and the mapping
# needs only the annotation.
src <- if (exists("banc.meta.all")) banc.meta.all else banc.meta
need <- c("fafb_match", "cell_type")
if (!all(need %in% names(src)))
  stop("BANC meta lacks ", paste(setdiff(need, names(src)), collapse = ", "),
       " -- cannot resolve SA_ labels; do NOT fall back to fafb_cell_type, it returns the ",
       "SA_ string itself.")

bm <- src %>%
  dplyr::filter(!is.na(fafb_match), fafb_match != "",
                !is.na(cell_type), cell_type != "") %>%
  dplyr::transmute(root_783 = as.character(fafb_match), banc_cell_type = cell_type) %>%
  dplyr::distinct()

# A FAFB root matched to two BANC types is ambiguous: drop it (counted), never pick one.
amb <- bm %>% dplyr::filter(root_783 %in% sa$root_783) %>%
  dplyr::count(root_783) %>% dplyr::filter(n > 1)
bm <- bm %>% dplyr::filter(!root_783 %in% amb$root_783)

out <- sa %>% dplyr::left_join(bm, by = "root_783")
n_ok <- sum(!is.na(out$banc_cell_type))
message(sprintf("resolved %s of %s (%.0f%%); %s SA_ roots ambiguous (>1 BANC type for one FAFB root); %s dropped in total",
                format(n_ok, big.mark = ","), format(nrow(out), big.mark = ","),
                100 * n_ok / nrow(out), format(nrow(amb), big.mark = ","),
                format(sum(is.na(out$banc_cell_type)), big.mark = ",")))

res <- out %>% dplyr::filter(!is.na(banc_cell_type))
if (nrow(res)) {
  pre <- sub("[0-9].*$", "", res$banc_cell_type)
  message("BANC classes the resolved neurons fall into (prefix, top 6):")
  print(utils::head(sort(table(pre), decreasing = TRUE), 6))
  n_an <- sum(grepl("^AN", res$banc_cell_type))
  message(sprintf("  %s of %s (%.0f%%) resolve to AN* ASCENDING neurons, not peripheral sensory",
                  n_an, nrow(res), 100 * n_an / nrow(res)))
  message(sprintf("  %d SA_ labels pool more than one BANC cell type",
                  sum(tapply(res$banc_cell_type, res$sa_label, dplyr::n_distinct) > 1)))
  # BANC's own placeholders (SApp, SAxx) are not identified types; count them out loud.
  n_ph <- sum(grepl("^SA(pp|xx)", res$banc_cell_type))
  if (n_ph) message(sprintf("  NB %d of the resolved names are BANC's own placeholders (SApp/SAxx), not identified types", n_ph))
}

readr::write_csv(out, OUT)
message("wrote ", OUT)
