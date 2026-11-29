# get_gene_panels.R -- the single definition of the neuropeptide gene sets, peptide-receptor pairs
# and peptide display names, read from settings/ CSVs (never re-list genes at a call site).
# Gene tiers answer different questions and must not be averaged together:
#   fate       committed to a peptidergic phenotype?    (dimm, CrebA)
#   processing can it mature a prepropeptide?           (amon, Fur1/2, 7B2, svr, Phm, Pal1/2)
#   vesicle    does it build and prime DCVs?            (Cadps, IA-2)
#   gene_panel("processing") -> character vector;  gene_panels() -> the whole table
# Sourced by startup.R and load_light.R.

GENE_PANEL_CSV <- "settings/peptide_gene_panels.csv"

# The gene-panel table (no hardcoded fallback if the CSV is missing)
gene_panels <- function(path = GENE_PANEL_CSV) {
  if (!file.exists(path)) {
    stop("gene_panels: ", path, " is MISSING. It is the single source of truth for the ",
         "fate/processing/vesicle gene sets -- there is deliberately no hardcoded fallback, ",
         "because a silent fallback is how the six competing definitions arose.")
  }
  readr::read_csv(path, show_col_types = FALSE)
}

#' Genes in one panel, in pathway order.
#' Tiers ("fate", "processing", "vesicle", "all") say where a gene acts in the secretory route.
#' Named rules cross tiers:
#'   "core" (amon, svr, Cadps): broad peptidergic panel. amon (PC2) and svr (CPD) act on every
#'     prohormone; Cadps is the closest proxy for the DCVs seen in EM. Excludes amidation genes
#'     (Phm/Pal2 would drop ~34% of precursor genes).
#'   "manuscript_rule" (amon, svr, Pal2, Phm): the set the manuscript names as "genes required for
#'     NP processing"; it must track the manuscript text, not our preferred panel.
#'
#' @param panel one of "processing", "fate", "vesicle", "all", "core", "manuscript_rule"
gene_panel <- function(panel = c("processing", "fate", "vesicle", "all",
                                 "core", "manuscript_rule"),
                       path = GENE_PANEL_CSV) {
  panel <- match.arg(panel)
  g <- gene_panels(path)
  g <- switch(panel,
    all            = g,
    core           = g[g$in_core, , drop = FALSE],
    manuscript_rule = g[g$in_manuscript_rule, , drop = FALSE],
    {
      if (!panel %in% g$tier) {
        stop("gene_panel: tier '", panel, "' is not in ", path,
             " (have: ", paste(unique(g$tier), collapse = ", "), ")")
      }
      g[g$tier == panel, , drop = FALSE]
    })
  if (!nrow(g)) stop("gene_panel: panel '", panel, "' selected NO genes from ", path)
  g <- g[order(g$step), , drop = FALSE]
  g$gene
}

#' Peptide -> receptor pairs from settings/peptide_receptor_pairs.csv (all census peptides).
#' Pairings come from the deorphanisation literature, gene symbols checked against our census and
#' FCA tables, but not yet expert-reviewed: read `confidence` and `basis`, and treat "low" as a
#' question. Peptides with no confident receptor (e.g. ITP, Orcokinin, the Nplps) have receptor NA.
#'
#' @param min_confidence keep only pairs at or above this level ("low"/"medium"/"high")
#' @param drop_orphans drop peptides with no assigned receptor (default FALSE -- the orphans
#'   are usually the interesting rows)
peptide_receptor_pairs <- function(min_confidence = c("low", "medium", "high"),
                                   drop_orphans = FALSE,
                                   path = "settings/peptide_receptor_pairs.csv") {
  min_confidence <- match.arg(min_confidence)
  if (!file.exists(path)) {
    stop("peptide_receptor_pairs: ", path, " is MISSING. There is deliberately no hardcoded ",
         "fallback -- an invented peptide-receptor pairing is worse than an error.")
  }
  d <- readr::read_csv(path, show_col_types = FALSE)
  rank <- c(low = 1L, medium = 2L, high = 3L)
  bad <- setdiff(d$confidence, names(rank))
  if (length(bad)) {
    stop("peptide_receptor_pairs: unknown confidence value(s): ", paste(bad, collapse = ", "))
  }
  d <- d[rank[d$confidence] >= rank[[min_confidence]], , drop = FALSE]
  if (drop_orphans) d <- d[!is.na(d$receptor) & d$receptor != "NA", , drop = FALSE]
  d
}


# Peptide display names (Nassel & Zandawala 2019 abbreviations; ASB, 2026-09-02), for DRAWING only.
# Defined here, not in functions.R, so the load_light.R path has it too.
# settings/peptide_display_names.csv is generated from drosophila_neuropeptides
# gt_sources/zandawala_2024/neuropeptide_meta.csv; regenerate it there, do not hand-edit.
# Mapping is a case fold of the symbol. Never relabel data columns before a join.
np_display_names <- function() {
  if (!is.null(.np_display_cache$v)) return(.np_display_cache$v)
  f <- file.path("settings", "peptide_display_names.csv")
  if (!file.exists(f)) {
    warning("np_display(): settings/peptide_display_names.csv is ABSENT, so peptide labels are ",
            "passed through UNCHANGED and will not match Nassel & Zandawala. Regenerate it from ",
            "drosophila_neuropeptides/gt_sources/zandawala_2024/neuropeptide_meta.csv.")
    .np_display_cache$v <- character(0)
    return(.np_display_cache$v)
  }
  d <- utils::read.csv(f, stringsAsFactors = FALSE)
  v <- stats::setNames(d$display, d$key)
  .np_display_cache$v <- v
  v
}
.np_display_cache <- new.env(parent = emptyenv())

# Relabel peptide symbols for drawing; unknown symbols pass through unchanged.
np_display <- function(x) {
  v <- np_display_names()
  if (!length(v)) return(x)
  out <- unname(v[tolower(trimws(as.character(x)))])
  ifelse(is.na(out), as.character(x), out)
}

#' Match wanted gene symbols to an atlas's gene names (ASB ruling, 2026-11-04).
#' THE one rule for every single-cell atlas script; the python twin is resolve_gene_symbols() in
#' python/build_single_cell_np_tables.py.
#'   1. exact match of the wanted symbol, then of each alias (in order);
#'   2. only if none matches exactly: a case-insensitive match, accepted only when it identifies
#'      ONE atlas gene, and warned about loudly;
#'   3. anything unresolved or ambiguous is reported by name (warning), never silently dropped.
#' Exact first because atlases carry unrelated case-distinct genes (Phm/phm, Trh/trh, Hdc/hdc,
#' DAT/Dat, Caps/caps).
#'
#' @param wanted   symbols as our panels spell them
#' @param available the atlas's gene names (rownames of the counts, loom Gene, features column)
#' @param aliases  optional named list {wanted = c(alternate spellings)}, tried exactly first
#' @param context  label for the log line, e.g. "Allen central brain"
#' @return named character vector (names = wanted, values = atlas symbol, NA when not resolved),
#'   with attribute "how" (exact / alias / case_insensitive / ambiguous / unresolved).
#'   `resolved[!is.na(resolved)]` gives the usable pairs.
# Symbols whose case-folded twin is a DIFFERENT gene: never rescued case-insensitively. 'tor' (torso, the PTTH
# receptor) folds onto 'Tor' (Target of rapamycin) in atlases that lack torso (Ozel); found by the 2026-11-04 audit.
GENE_NO_CASE_FOLD <- c("tor")
resolve_gene_symbols <- function(wanted, available, aliases = NULL, context = "") {
  wanted <- unique(as.character(wanted))
  available <- as.character(available)
  avail_set <- unique(available)
  avail_low <- tolower(avail_set)
  out <- stats::setNames(rep(NA_character_, length(wanted)), wanted)
  how <- stats::setNames(rep("unresolved", length(wanted)), wanted)
  ambiguous <- list()
  for (w in wanted) {
    spellings <- unique(c(w, setdiff(as.character(aliases[[w]]), c("", NA))))
    hit <- spellings[spellings %in% avail_set]
    if (length(hit)) {
      out[[w]] <- hit[[1]]
      how[[w]] <- if (hit[[1]] == w) "exact" else "alias"
      next
    }
    cands <- if (w %in% GENE_NO_CASE_FOLD) character(0) else sort(unique(avail_set[avail_low %in% tolower(spellings)]))
    if (length(cands) == 1L) {
      out[[w]] <- cands
      how[[w]] <- "case_insensitive"
    } else if (length(cands) > 1L) {
      how[[w]] <- "ambiguous"
      ambiguous[[w]] <- cands
    }
  }
  tag <- paste0("[gene symbols", if (nzchar(context)) paste0(": ", context), "]")
  message(tag, " ", sum(!is.na(out)), " of ", length(out), " resolved (",
          sum(how == "exact"), " exact, ", sum(how == "alias"), " alias, ",
          sum(how == "case_insensitive"), " case-insensitive)")
  ci <- how == "case_insensitive"
  if (any(ci))
    warning(tag, " resolved CASE-INSENSITIVELY (no exact match, one candidate): ",
            paste(sprintf("%s->%s", names(out)[ci], out[ci]), collapse = ", "), call. = FALSE)
  if (length(ambiguous))
    warning(tag, " AMBIGUOUS, not used: ",
            paste(sprintf("%s -> %s", names(ambiguous),
                          vapply(ambiguous, paste, "", collapse = "/")), collapse = "; "),
            call. = FALSE)
  if (any(how == "unresolved"))
    warning(tag, " NOT in this atlas, not used: ",
            paste(names(out)[how == "unresolved"], collapse = ", "), call. = FALSE)
  attr(out, "how") <- how
  out
}

#' {gene = alt spellings} from settings/np_gene_panel.csv's `alt` column.
np_panel_aliases <- function(path = "settings/np_gene_panel.csv") {
  p <- utils::read.csv(path, stringsAsFactors = FALSE)
  p <- p[!is.na(p$alt) & nzchar(p$alt), , drop = FALSE]
  stats::setNames(lapply(p$alt, function(a) trimws(strsplit(a, ";")[[1]])), p$gene)
}

#' Non-peptide control gene sets from settings/control_gene_sets.csv (ASB 2026-11-24): `glycogen` (GlyS, GlyP,
#' Glycogenin) and `mevalonate` (Hmgs), each its own labelled set, never merged into machinery. The python twin is
#' control_gene_sets() in python/build_single_cell_np_tables.py.
#' @return data.frame gene, set, alt (";"-separated alternate spellings, e.g. Glycogenin -> Gyg), description
control_gene_sets <- function(path = "settings/control_gene_sets.csv") {
  utils::read.csv(path, stringsAsFactors = FALSE, na.strings = character(0))
}

#' {gene = alt spellings} for the control sets, in the form resolve_gene_symbols() takes.
control_gene_aliases <- function(cs = control_gene_sets()) {
  cs <- cs[nzchar(cs$alt), , drop = FALSE]
  stats::setNames(lapply(cs$alt, function(a) trimws(strsplit(a, ";")[[1]])), cs$gene)
}
