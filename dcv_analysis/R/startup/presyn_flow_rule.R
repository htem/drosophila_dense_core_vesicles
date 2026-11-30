# =============================================================================
# presyn_flow_rule.R -- paper-wide rule (ASB 2026-11-19, verbatim): "efferent neurons should not be used in analyses that
# focus on presynapses, since their axons are missing from the dataset. Execute this, and make a note of it in figure
# legends."
#
# Scope: every analysis whose measure depends on a neuron's OWN presynapses (distance to own presynapse, near / away
# splits, NP-DCVs per presynapse or per um near presynapses, T-bar bands / occupancy, partner loads, packets at own
# presynapses). Analyses that do not use own presynapses (soma density, compartment shares, cytoneme census, membrane
# apposition overall rate) keep efferents.
# Definition: flow == "efferent" in the dataset metadata, read RAW from data/banc/banc_888_meta.feather (banc_888_id and root_id) and
# data/fafb/fafb_783_meta.feather (fafb_783_id). The loaders' relabels (FAFB ISN -> afferent, BANC SLP444 -> intrinsic)
# never touch "efferent". In both datasets efferent = super_class motor, visceral_circulatory (and BANC
# ascending_visceral_circulatory, 2 sensory).
# Python twin: python/common/presyn_flow_rule.py (same constant, same files).
#
#   source("R/startup/presyn_flow_rule.R")
#   d <- presyn_drop_efferent(d, what = "3g")        # data frame with dataset + id (or pass dataset = "fafb")
#   presyn_rule_line(d)                              # one sidecar line: n excluded neurons and types, per dataset
#   PRESYN_FLOW_LEGEND                               # the legend sentence
# =============================================================================
EXCLUDE_FLOW <- "efferent"
PRESYN_FLOW_LEGEND <- paste("Efferent neurons (motor, neurosecretory, other efferent) are excluded: their axons leave the dataset,",
                            "so their own presynapses are incomplete.")

presyn_efferent_ids <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      # BANC: banc_888_id is the v888 id every analysis table carries (root_id is the CURRENT root; both kept, union)
      b <- arrow::read_feather("data/banc/banc_888_meta.feather", col_select = c("banc_888_id", "root_id", "flow"))
      f <- arrow::read_feather("data/fafb/fafb_783_meta.feather", col_select = c("fafb_783_id", "flow"))
      cache <<- list(banc = unique(as.character(c(b$banc_888_id[b$flow %in% EXCLUDE_FLOW], b$root_id[b$flow %in% EXCLUDE_FLOW]))),
                     fafb = unique(as.character(f$fafb_783_id[f$flow %in% EXCLUDE_FLOW])))
      stopifnot(length(cache$banc) > 500, length(cache$fafb) > 100)
    }
    cache
  }
})

# TRUE where the neuron is efferent (by raw metadata). dataset: column values "banc"/"fafb" (case-insensitive) or one string.
presyn_is_efferent <- function(id, dataset) {
  E <- presyn_efferent_ids(); ds <- tolower(rep_len(dataset, length(id))); id <- as.character(id)
  (ds == "banc" & id %in% E$banc) | (ds == "fafb" & id %in% E$fafb)
}

# Drops efferent neurons; the excluded count (neurons, types, per dataset) rides along as attr "presyn_excluded".
presyn_drop_efferent <- function(d, id_col = "id", dataset_col = "dataset", type_col = "cell_type", dataset = NULL, what = "") {
  ds <- if (!is.null(dataset)) dataset else d[[dataset_col]]
  ef <- presyn_is_efferent(d[[id_col]], ds)
  dsv <- tolower(rep_len(ds, nrow(d)))
  ex <- do.call(rbind, lapply(sort(unique(dsv)), function(k) {
    s <- ef & dsv == k
    data.frame(dataset = k, n_neurons = length(unique(d[[id_col]][s])),
               n_types = if (type_col %in% names(d)) length(unique(stats::na.omit(d[[type_col]][s]))) else NA_integer_,
               types = if (type_col %in% names(d)) paste(sort(unique(stats::na.omit(d[[type_col]][s]))), collapse = ", ") else "")
  }))
  out <- d[!ef, , drop = FALSE]
  attr(out, "presyn_excluded") <- ex
  if (nzchar(what)) message(sprintf("presyn_flow_rule [%s]: excluded efferent %s", what,
                                    paste(sprintf("%s %d neurons / %s types", toupper(ex$dataset), ex$n_neurons, ex$n_types), collapse = "; ")))
  out
}

# One sidecar line from presyn_drop_efferent()'s attribute (or the data frame ex itself).
presyn_rule_line <- function(x, max_types = 40) {
  ex <- if (is.data.frame(x) && !is.null(attr(x, "presyn_excluded"))) attr(x, "presyn_excluded") else x
  part <- vapply(seq_len(nrow(ex)), function(i) {
    ty <- strsplit(ex$types[i], ", ", fixed = TRUE)[[1]]
    sprintf("%s %d neurons, %s types%s", toupper(ex$dataset[i]), ex$n_neurons[i], ex$n_types[i],
            if (length(ty) && nzchar(ty[1])) sprintf(" (%s%s)", paste(head(ty, max_types), collapse = ", "),
                                                     if (length(ty) > max_types) sprintf(", +%d more", length(ty) - max_types) else "") else "")
  }, "")
  paste0("Efferent rule (ASB 2026-11-19; R/startup/presyn_flow_rule.R, flow == \"efferent\" in raw dataset metadata): excluded ",
         paste(part, collapse = "; "), ". Legend: ", PRESYN_FLOW_LEGEND)
}
