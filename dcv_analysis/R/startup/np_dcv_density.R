# NP-DCV soma density (ASB 2026-11-28): the metric the DCV-rich threshold is fitted on.
# soma NP-DCV density = the loader's soma DCV density x the neuron's NP share, the fraction of its sampled whole-cell DCVs
# that the per-DCV triage network calls neuropeptidergic (soma-compartment share when >= 10 sampled soma DCVs, else the
# whole-neuron share; triage training-type neurons scored out-of-fold). Shares come from
# data/derived/dcv_calls/np_dcv_soma_density_<ds>.csv.gz (O2 script fig2_final/triage/np_soma_density.py; PROVENANCE.tsv).
# The product is taken HERE, on the loader's own density, so the loader's exclusions (rule 17) carry over: a neuron whose soma
# density is NA has NA NP-DCV density. Joined on root id as text (rule 18). Misses warn with their rate (rule 37).
attach_np_dcv_density <- function(df, dataset, id_col, dens_col, out_col, share_col) {
  path <- sprintf("data/derived/dcv_calls/np_dcv_soma_density_%s.csv.gz", dataset)
  if (!file.exists(path)) {
    warning(sprintf("np_dcv_density: %s is ABSENT -- FALLING BACK to %s = NA for every %s neuron. Every DCV-rich call ",
                    path, out_col, toupper(dataset)),
            "and threshold comparison on NP-DCV density will be empty. Build it with np_soma_density.py (PROVENANCE.tsv).",
            call. = FALSE)
    df[[out_col]] <- NA_real_; df[[share_col]] <- NA_real_
    return(df)
  }
  if (!id_col %in% names(df)) {
    warning(sprintf("np_dcv_density: %s has no `%s` column -- FALLING BACK to %s = NA.", toupper(dataset), id_col, out_col),
            call. = FALSE)
    df[[out_col]] <- NA_real_; df[[share_col]] <- NA_real_
    return(df)
  }
  # ids as text (rule 18). Base R's gzfile reader, not readr: readr dies on .csv.gz on O2 ("cannot create std::vector larger
  # than max_size()"), which stopped every O2 load_light() once this join entered the loader.
  # The PATH, not a gzfile() connection (read.csv decompresses .gz itself): meta_cache.R's read trace records a path only.
  np <- utils::read.csv(path, colClasses = "character", check.names = FALSE, na.strings = c("", "NA"))
  for (.c in c("soma_dcv_density", "np_share", "n_sampled", "soma_np_dcv_density")) np[[.c]] <- as.numeric(np[[.c]])
  np <- np[!duplicated(np$root_id), c("root_id", "np_share", "np_share_source", "soma_dcv_density")]
  names(np)[names(np) == "soma_dcv_density"] <- ".np_file_density"
  key <- as.character(df[[id_col]])
  m <- match(key, np$root_id)
  share <- np$np_share[m]
  df[[share_col]] <- share
  df[[paste0(share_col, "_source")]] <- np$np_share_source[m]
  df[[out_col]] <- as.numeric(df[[dens_col]]) * share
  has <- !is.na(df[[dens_col]]) & df[[dens_col]] > 0
  miss <- has & is.na(share)
  rate <- if (any(has)) mean(miss[has]) else NA_real_
  msg <- sprintf("%s NP-DCV soma density (%s): %s of %s neurons with soma DCV density have an NP share; %s (%.1f%%) have none -> NA",
                 toupper(dataset), out_col, format(sum(has & !is.na(share)), big.mark = ","), format(sum(has), big.mark = ","),
                 format(sum(miss), big.mark = ","), 100 * rate)
  if (is.na(rate) || rate > 0) warning("np_dcv_density: ", msg, call. = FALSE) else message(msg)
  # vintage check: the share was computed beside a soma density; if today's density differs, the soma export moved
  fd <- np$.np_file_density[m]
  both <- has & !is.na(fd) & fd > 0
  moved <- both & abs(log(df[[dens_col]] / fd)) > 1e-4
  if (any(both) && mean(moved[both]) > 0.01)
    warning(sprintf(paste("np_dcv_density: %s soma DCV density differs from the density stored beside the NP share for %.1f%%",
                          "of neurons: the soma export moved since %s was built. Rebuild it (np_soma_density.py build)."),
                    toupper(dataset), 100 * mean(moved[both]), path), call. = FALSE)
  df
}
