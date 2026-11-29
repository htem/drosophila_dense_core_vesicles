# np_symbols.R -- write neuropeptide names as FlyBase does (ASB, 2026-10-16), for panel labels.
#   np_symbol(c("snpf", "DH44", "orcokinin"))  ->  "sNPF" "Dh44" "Orcokinin"
# Symbols come from data/external/Neuropeptide_meta.xlsx (column `Symbol`); NP_ALIAS lists only spellings that
# are not a case variant of a Symbol. Matching is case-insensitive; an unknown name is returned as
# given and named in a warning. Peptide names are upright; gene names italic (set face = "italic").

NP_META_XLSX <- "data/external/Neuropeptide_meta.xlsx"
NP_ALIAS <- c(dilp1 = "Ilp1", dilp2 = "Ilp2", dilp3 = "Ilp3", dilp5 = "Ilp5", dilp7 = "Ilp7", dilp8 = "Ilp8",
              fmrf = "FMRFa", ntl = "Natalisin", ok = "Orcokinin", sk = "Dsk", acp70a = "SP",
              arc1 = "Arc1", amn = "amn",
              ilp = "Ilp")   # the pooled insulin-like peptides (ilp2/3/5 -> one key, S10(c), S11(b))

# Lower-case name -> FlyBase symbol lookup, read from the xlsx once and cached
.np_flybase <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      if (!file.exists(NP_META_XLSX)) stop("np_symbol(): ", NP_META_XLSX, " ABSENT", call. = FALSE)
      s <- readxl::read_excel(NP_META_XLSX)$Symbol
      s <- s[!is.na(s)]
      cache <<- c(stats::setNames(s, tolower(s)), NP_ALIAS)
    }
    cache
  }
})

# Character or factor of peptide names in -> FlyBase spellings out (factor levels renamed in place)
np_symbol <- function(x) {
  if (is.factor(x)) { levels(x) <- np_symbol(levels(x)); return(x) }
  key <- tolower(trimws(as.character(x)))
  out <- unname(.np_flybase()[key])
  miss <- is.na(out) & !is.na(x) & nzchar(key)
  if (any(miss)) warning("np_symbol(): no FlyBase symbol for ", paste(unique(x[miss]), collapse = ", "),
                         " -- drawn as given. Add it to ", NP_META_XLSX, " or NP_ALIAS.", call. = FALSE)
  ifelse(is.na(out), as.character(x), out)
}
