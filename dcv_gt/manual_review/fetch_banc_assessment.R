#!/usr/bin/env Rscript
##############################################################################
#### BANC_soma_DCV_assessment (Google Sheet) -> DCV_assessment_SC_banc.csv ####
##############################################################################
# The BANC counterpart to DCV_assessment_SC_fafb.csv: one human reviewer shown one image per
# neuron and asked a single question -- does this soma contain dense core vesicles? The BANC
# sample list was built by build_banc_review_sample.R and matched to the FAFB 1,000 on cell
# type and side; this is the reviewer's answer coming back.
#
# WHY A FETCHER AND NOT A PASTED CSV. The answers live in a Sheet the reviewer owns and may
# correct, so the CSV in this repo is a SNAPSHOT and has to say when it was taken and from
# what. Re-running this is how you take a new one; the diff is then reviewable, which a
# hand-pasted file never is.
#
# THE KEY IS THE NUCLEUS ID, NOT A ROOT ID, whatever the Sheet's header says. Its first column
# is headed `root_888` and its values are `soma_<nucleus_id>` -- e.g. soma_72198606806844001,
# which is the `nucleus_id` of 1000_sample_meta_banc.csv, not a BANC root id (those are
# 720575941... and live in `banc_root_id`). Joining on the header's promise instead of the
# column's content would miss every row, silently. The prefix is stripped and the result is matched against nucleus_id.
#
#   Rscript manual_review/fetch_banc_assessment.R            # fetch and write
#   Rscript manual_review/fetch_banc_assessment.R --check    # compare, write nothing
suppressMessages({ library(dplyr); library(readr); library(googlesheets4) })

# Id of the reviewer's Sheet (BANC_soma_DCV_assessment): set DCV_ASSESSMENT_SHEET_ID.
SHEET <- Sys.getenv("DCV_ASSESSMENT_SHEET_ID")
if (!nzchar(SHEET)) stop("fetch_banc_assessment: set DCV_ASSESSMENT_SHEET_ID to the id of the assessment Sheet")
META  <- "manual_review/1000_sample_meta_banc.csv"
OUT   <- "manual_review/DCV_assessment_SC_banc.csv"
check_only <- "--check" %in% commandArgs(trailingOnly = TRUE)

# Google account that can read the Sheet: set DCV_GSHEET_EMAIL (unset: googlesheets4 asks).
gs4_auth(email = if (nzchar(Sys.getenv("DCV_GSHEET_EMAIL"))) Sys.getenv("DCV_GSHEET_EMAIL") else NULL)
raw <- read_sheet(SHEET, col_types = "c")
message("sheet: ", nrow(raw), " row(s), ", ncol(raw), " column(s) -- ",
        paste(names(raw), collapse = " | "))

# The sheet carries a blank spacer column between the id and the two answer columns.
nm <- names(raw)
id_col  <- nm[1]
yes_col <- nm[grepl("^Yes$", nm, ignore.case = TRUE)]
no_col  <- nm[grepl("^No$",  nm, ignore.case = TRUE)]
if (length(yes_col) != 1 || length(no_col) != 1)
  stop("expected exactly one 'Yes' and one 'No' column; got: ", paste(nm, collapse = ", "))

d <- raw %>%
  transmute(raw_id = .data[[id_col]],
            Yes = suppressWarnings(as.integer(.data[[yes_col]])),
            No  = suppressWarnings(as.integer(.data[[no_col]]))) %>%
  filter(!is.na(raw_id), raw_id != "") %>%
  mutate(nucleus_id = sub("^soma_", "", raw_id))

# GUARDS, because a silently-empty answer is indistinguishable from a "No" once written out.
bad <- d %>% filter(is.na(Yes) | is.na(No) | (Yes + No) != 1L)
if (nrow(bad))
  stop(nrow(bad), " row(s) do not carry exactly one of Yes/No -- first: ",
       paste(utils::head(bad$raw_id, 3), collapse = ", "))
if (any(!grepl("^[0-9]+$", d$nucleus_id)))
  stop("some ids are not numeric after stripping the soma_ prefix")
if (anyDuplicated(d$nucleus_id))
  stop(sum(duplicated(d$nucleus_id)), " duplicated nucleus_id(s) in the sheet")

m <- read_csv(META, show_col_types = FALSE, col_types = cols(nucleus_id = col_character()))
hit <- sum(d$nucleus_id %in% m$nucleus_id)
message(sprintf("join against %s: %d of %d reviewed ids match a sampled nucleus_id (%.1f%%)",
                basename(META), hit, nrow(d), 100 * hit / nrow(d)))
message(sprintf("  sample rows not reviewed: %d of %d",
                sum(!m$nucleus_id %in% d$nucleus_id), nrow(m)))
if (hit / nrow(d) < 0.5)
  stop("fewer than half the reviewed ids match the sample -- wrong key, refusing to write")

out <- d %>% select(nucleus_id, Yes, No) %>% arrange(nucleus_id)
message(sprintf("calls: Yes %d, No %d (%.1f%% Yes)",
                sum(out$Yes), sum(out$No), 100 * mean(out$Yes == 1L)))

if (check_only) {
  if (file.exists(OUT)) {
    old <- read_csv(OUT, show_col_types = FALSE, col_types = cols(nucleus_id = col_character()))
    message(if (isTRUE(all.equal(as.data.frame(old), as.data.frame(out)))) "IDENTICAL" else "DIFFERS")
  } else message("no existing ", OUT, " -- would create")
} else {
  write_csv(out, OUT)
  message("wrote ", OUT, " -- ", nrow(out), " rows")
}
