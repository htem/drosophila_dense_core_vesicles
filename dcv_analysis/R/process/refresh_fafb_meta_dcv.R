#!/usr/bin/env Rscript
# Refresh the DCV columns of the FAFB neuron table (data/fafb/fafb_783_meta_np.csv) to the paper's v2 values, so the
# full table can be deposited (manifest row B2; ASB 2026-11-27: "Deposit full, why do we need stale columns? Just
# update them."). Every other column is copied through as text, unchanged.
#
# Replaced, per neuron (root_783), from Supplemental Data 2 (manuscript/supplemental_data/supplemental_data_file_2.csv,
# built by R/process/build_supplemental_data.R from the v2 exports with the loader's exclusions):
#   soma_dcv_density  DCV volume / soma volume (soma model); blank for afferent and ascending neurons
#   soma_dcv_count    3D soma DCV count
#   dcv_density       DCV volume / cell volume (whole-cell model)
#   dcv_count         whole-cell DCV count
#   soma_dcv_99 ... soma_dcv_01, soma_dcv_bracket, dcv_99 ... dcv_01, dcv_bracket
#                     percentile brackets within FAFB, by the rule in R/startup/fafb_load_meta.R (density >= the
#                     dataset quantile; quantiles over every neuron in Supplemental Data 2)
# Added: soma_np_share, soma_np_share_source, soma_np_dcv_density (ASB 2026-11-29), copied from Supplemental Data 2 and
#                     placed after soma_dcv_density: the neuron's triage NP share, whether it was taken over soma or whole-neuron
#                     DCVs, and soma_dcv_density x share, the density the DCV-rich call is made on
#        dcv_rich     the paper's cell-type call: type median soma NP-DCV density above data/thresholds/peptidergic_threshold.rds;
#                     afferent neurons (no soma score) use the axonal whole-cell call of data/thresholds/cell_dcv_threshold.rds
# Dropped (no current equivalent): cell_dcv_density_um, cell_dcv_density_um3, dcv_avg_size, soma_dcv_density_scaled
#   and the per-type mean blocks soma_dcv_density_ct_mean ... dcv_ct_bracket (the paper's type statistic is dcv_rich).
# Dropped (not data): the two *_embargoed columns (empty) and the SeaTable bookkeeping columns (_id, _locked,
#   _locked_by, _archived, _creator, _ctime, _last_modifier, _mtime), which hold editor account ids.
# Ids: FAFB_nucleus_id is written as a whole number (it was '7335842.0').
# Neurons absent from Supplemental Data 2 get NA in the replaced columns.
#
# Reads : data/fafb/fafb_783_meta_np_annotation_20260322.csv (the 22 Mar 2026 annotation snapshot, local only)
#         manuscript/supplemental_data/supplemental_data_file_2.csv
# Writes: data/fafb/fafb_783_meta_np.csv (the deposited file; data/sources/data_sources.csv holds its size and md5)
#   Rscript R/process/refresh_fafb_meta_dcv.R
SRC <- "data/fafb/fafb_783_meta_np_annotation_20260322.csv"
SD2 <- "manuscript/supplemental_data/supplemental_data_file_2.csv"
OUT <- "data/fafb/fafb_783_meta_np.csv"
for (f in c(SRC, SD2)) if (!file.exists(f)) stop("refresh_fafb_meta_dcv: ", f, " is absent")

meta <- readr::read_csv(SRC, col_types = readr::cols(.default = "c"), na = character(), progress = FALSE)
sd2  <- readr::read_csv(SD2, col_types = readr::cols(root_id = "c", nucleus_id = "c", .default = readr::col_guess()),
                        progress = FALSE)
sd2_txt <- readr::read_csv(SD2, col_types = readr::cols(.default = "c"), na = "", progress = FALSE)  # values copied as written
stopifnot(!anyDuplicated(meta$root_783), !anyDuplicated(sd2$root_id), identical(sd2$root_id, sd2_txt$root_id))
n_in <- dim(meta)

m <- match(meta$root_783, sd2$root_id)
message("refresh_fafb_meta_dcv: ", sum(!is.na(m)), " of ", nrow(meta), " neurons found in Supplemental Data 2; ",
        sum(is.na(m)), " get NA DCV columns")
if (mean(is.na(m)) > 0.05) warning("refresh_fafb_meta_dcv: more than 5% of neurons are absent from Supplemental Data 2")

txt <- function(col) { x <- sd2_txt[[col]][m]; ifelse(is.na(x), "NA", x) }
lgl <- function(x) ifelse(is.na(x), "NA", ifelse(x, "TRUE", "FALSE"))

#' Bracket flags and label for one density column, by the loader's rule, quantiles over all of Supplemental Data 2.
brackets <- function(x_all, x, prefix) {
  q <- stats::quantile(x_all, c(0.99, 0.95, 0.75, 0.50, 0.25, 0.05, 0.01), na.rm = TRUE)
  tags <- c("99", "95", "75", "50", "25", "05", "01")
  labs <- c("99th", "95th", "75th", "50th", "25th", "5th", "1st")
  out <- list()
  for (i in seq_along(tags)) out[[paste0(prefix, "_", tags[i])]] <- lgl(x >= q[[i]])
  lab <- rep("<1st", length(x))
  for (i in rev(seq_along(tags))) lab[!is.na(x) & x >= q[[i]]] <- labs[i]
  lab[is.na(x)] <- "NA"
  out[[paste0(prefix, "_bracket")]] <- lab
  out
}

soma <- sd2$soma_dcv_density[m]; cell <- sd2$dcv_density[m]
new <- c(list(soma_dcv_density = txt("soma_dcv_density"), soma_dcv_count = txt("soma_dcv_count"),
              dcv_density = txt("dcv_density"), dcv_count = txt("dcv_count")),
         brackets(sd2$soma_dcv_density, soma, "soma_dcv"),
         brackets(sd2$dcv_density, cell, "dcv"))
for (nm in names(new)) {
  if (!nm %in% names(meta)) stop("refresh_fafb_meta_dcv: expected column ", nm, " is missing from ", SRC)
  meta[[nm]] <- new[[nm]]
}

drop <- c("cell_dcv_density_um", "cell_dcv_density_um3", "dcv_avg_size", "soma_dcv_density_scaled",
          grep("_ct_", names(meta), value = TRUE),
          grep("_embargoed$", names(meta), value = TRUE),   # empty in this snapshot; embargoed fields never ship
          grep("^_", names(meta), value = TRUE))             # SeaTable bookkeeping: row id, lock, editor account, times
emb <- grep("_embargoed$", names(meta), value = TRUE)
if (any(meta[emb] != "NA" & meta[emb] != "")) warning("refresh_fafb_meta_dcv: an embargoed column is not empty; it is dropped")
message("refresh_fafb_meta_dcv: dropping ", length(drop), " columns: ", paste(drop, collapse = ", "))
meta <- meta[, setdiff(names(meta), drop)]

# dcv_rich goes after dcv_bracket, where the per-type blocks were
rich <- lgl(as.logical(sd2$dcv_rich[m]))
at <- match("dcv_bracket", names(meta))
meta <- cbind(meta[, seq_len(at)], dcv_rich = rich, meta[, -seq_len(at)], stringsAsFactors = FALSE)

# per-neuron NP-DCV columns, after soma_dcv_density (ASB 2026-11-29)
NP_COLS <- c("soma_np_share", "soma_np_share_source", "soma_np_dcv_density")
if (length(setdiff(NP_COLS, names(sd2_txt)))) stop("refresh_fafb_meta_dcv: ", SD2, " lacks ", paste(setdiff(NP_COLS, names(sd2_txt)), collapse = ", "))
at <- match("soma_dcv_density", names(meta))
meta <- cbind(meta[, seq_len(at)], stats::setNames(lapply(NP_COLS, txt), NP_COLS), meta[, -seq_len(at)], stringsAsFactors = FALSE)

meta$FAFB_nucleus_id <- sub("\\.0$", "", meta$FAFB_nucleus_id)
bad <- meta$FAFB_nucleus_id[meta$FAFB_nucleus_id != "NA" & !grepl("^[0-9]+$", meta$FAFB_nucleus_id)]
if (length(bad)) warning("refresh_fafb_meta_dcv: ", length(bad), " FAFB_nucleus_id values are not whole numbers, e.g. ", bad[1])

stopifnot(nrow(meta) == n_in[1], ncol(meta) == n_in[2] - length(drop) + 1 + length(NP_COLS))
tmp <- paste0(OUT, ".tmp")
readr::write_csv(meta, tmp, na = "")
if (!file.rename(tmp, OUT)) stop("refresh_fafb_meta_dcv: could not move ", tmp, " to ", OUT)
message("refresh_fafb_meta_dcv: wrote ", OUT, ": ", nrow(meta), " rows, ", ncol(meta), " columns; size ",
        file.size(OUT), " bytes, md5 ", unname(tools::md5sum(OUT)))
