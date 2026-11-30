########################################################################
#### Supplemental Data 5: neuropeptide -> receptor pairs, cited     ####
########################################################################
#
# Supplemental Data 5: cited neuropeptide -> receptor pairs (the receptor counterpart of the
# neuropeptide sheet, Supplemental Data 3; also scored by python/single_cell/autocrine_peptide_receptor.py, S6b).
# Edit the source, data/reference/peptide_receptor_pairs.csv, not this script: it only selects, renames
# and orders, and strips project-internal sentences from `note` to make the public `comment`.
# Output: data/derived/supplemental_data/supplemental_data_3_peptide_receptor_pairs.csv
#
#   Rscript R/process/peptide_receptor_table.R
suppressMessages({ library(dplyr) })
source("R/startup/get_gene_panels.R")

OUT <- "data/derived/supplemental_data/supplemental_data_3_peptide_receptor_pairs.csv"

# Drop sentences about the project rather than the pairing. Sentence split skips "et al." and
# requires a following capital, so citations are not cut in half.
.internal <- "ROADMAP|ASB|scored|Atlas symbol|this project"

.public_note <- function(x) {
  vapply(x, function(s) {
    if (is.na(s)) return(NA_character_)
    parts <- trimws(unlist(strsplit(s, "(?<!et al)(?<=\\.)\\s+(?=[A-Z])", perl = TRUE)))
    parts <- parts[!grepl(.internal, parts)]
    if (!length(parts) || identical(parts, "As above.")) return(NA_character_)
    paste(parts, collapse = " ")
  }, character(1), USE.NAMES = FALSE)
}

main <- function() {
  d <- peptide_receptor_pairs()
  need <- c("evidence", "citation", "pmid", "doi", "reference")
  miss <- setdiff(need, names(d))
  if (length(miss)) stop("peptide_receptor_table: settings table lacks ", paste(miss, collapse = ", "))
  STATUS <- c(deorphanised = "established", contested = "contested", orphan = "no known receptor")
  if (any(is.na(STATUS[d$basis]))) stop("peptide_receptor_table: unknown basis value(s): ",
                                        paste(setdiff(d$basis, names(STATUS)), collapse = ", "))
  out <- d %>%
    dplyr::mutate(receptor = dplyr::na_if(receptor, "NA"),
                  status = unname(STATUS[basis]),
                  comment = .public_note(note)) %>%
    dplyr::transmute(neuropeptide = peptide, receptor, status, confidence, evidence,
                     citation, pmid, doi, reference, comment) %>%
    dplyr::arrange(factor(status, unname(STATUS)), tolower(neuropeptide), receptor)
  dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(out, OUT, na = "")
  message(sprintf("wrote %s: %d rows (%s)", OUT, nrow(out),
                  paste(sprintf("%s %d", names(table(out$status)), table(out$status)), collapse = ", ")))
  invisible(out)
}

if (sys.nframe() == 0L) main()
