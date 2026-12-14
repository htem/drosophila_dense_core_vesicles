#!/usr/bin/env Rscript
########################################################################
#### Producer: data/derived/sifa/sifar_vs_dnc_connectivity.csv              ####
########################################################################
# Per VNC hemilineage: DNc01/02 (SIFa) output synapses and partner counts in BANC, beside the
# hemilineage's SIFaR expression (read by panels_sifar_vnc.R).
#
# The row set matches the committed file, but its values come from an earlier BANC annotation in which
# fewer post neurons lacked a hemilineage. The default run only compares and writes nothing; `--write`
# regenerates on the current annotation and changes two numbers.R values quoted in the paper.
#
#   Rscript R/analysis/sifa_dnc_vnc_connectivity.R            # compare, write nothing
#   Rscript R/analysis/sifa_dnc_vnc_connectivity.R --write    # regenerate (moves paper numbers)
#
# Inputs : data/banc/banc_888_edgelist_simple_v3.feather (pre/post/count)
#          banc_load_meta.R for region + hemilineage
#          data/derived/sifa/sifar_vnc_hemilineage.csv (written by panels_sifar_vnc.R; defines the row set
#          and supplies n/sifar_pct/mean_expr; only n_partners/syn/syn_frac are computed here)
# Output : data/derived/sifa/sifar_vs_dnc_connectivity.csv (only with --write)
########################################################################
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr) })

OUT      <- "data/derived/sifa/sifar_vs_dnc_connectivity.csv"
EDGELIST <- "data/banc/banc_888_edgelist_simple_v3.feather"
SIBLING  <- "data/derived/sifa/sifar_vnc_hemilineage.csv"

sifa_dnc_vnc_connectivity <- function(write = FALSE) {
  if (!file.exists(EDGELIST))
    stop("sifa_dnc_vnc_connectivity: ", EDGELIST, " absent. It is the BANC edgelist; see ",
         "data/README.md for where to fetch it. Refusing to write a table from a missing input.")
  if (!exists("banc.dcv.all"))
    stop("sifa_dnc_vnc_connectivity: banc.dcv.all not found -- source R/startup/load_meta.R first.")

  meta <- banc.dcv.all
  dnc  <- meta %>% filter(grepl("^DNc0[12]$", cell_type)) %>% pull(banc_root_id) %>% unique()
  # found by cell_type, never hardcoded ids; stop if the name does not match
  if (!length(dnc))
    stop("sifa_dnc_vnc_connectivity: no DNc01/02 found by cell_type. The name may have been ",
         "consolidated upstream, as the MANd -> EFFabg rename did; look it up before assuming ",
         "the neurons are gone.")
  message("  DNc01/02: ", length(dnc), " root id(s)")

  el  <- arrow::read_feather(pinned_input(EDGELIST))
  out <- el %>% filter(as.character(pre) %in% as.character(dnc))
  post <- meta %>% dplyr::select(banc_root_id, region, hemilineage) %>%
    mutate(banc_root_id = as.character(banc_root_id))
  vnc <- out %>% mutate(post = as.character(post)) %>%
    left_join(post, by = c("post" = "banc_root_id")) %>%
    filter(region %in% "ventral_nerve_cord")

  # The denominator is EVERY VNC output synapse, including those on posts with no hemilineage,
  # while rows cover annotated posts only -- so syn_frac deliberately does not sum to 1.
  denom <- sum(vnc$count)
  agg <- vnc %>% filter(!is.na(hemilineage), hemilineage != "") %>%
    group_by(hemilineage) %>%
    summarise(n_partners = n_distinct(post), syn = sum(count), .groups = "drop")

  if (!file.exists(SIBLING))
    stop("sifa_dnc_vnc_connectivity: ", SIBLING, " absent -- it carries hemilineage/n/sifar_pct/",
         "mean_expr and is written by panels_sifar_vnc.R. Build that panel first.")
  sib <- readr::read_csv(SIBLING, show_col_types = FALSE)
  # Left join onto the sibling's rows: a hemilineage with DNc01/02 input but no sibling row is
  # DROPPED, so warn and name them rather than lose them silently.
  lost <- setdiff(agg$hemilineage, sib$hemilineage)
  if (length(lost))
    warning("sifa_dnc_vnc_connectivity: ", length(lost), " hemilineage(s) receive DNc01/02 input ",
            "but are absent from ", SIBLING, " and are DROPPED from the output: ",
            paste(lost, collapse = ", "), " (", sum(agg$syn[agg$hemilineage %in% lost]),
            " synapses). The sibling defines the row set; these are outside it.", call. = FALSE)
  keep <- intersect(c("hemilineage", "n", "sifar_pct", "mean_expr"), names(sib))
  res <- sib %>% dplyr::select(all_of(keep)) %>%
    left_join(agg, by = "hemilineage") %>%
    mutate(syn = ifelse(is.na(syn), 0L, syn),      # a hemilineage with no input gets 0 synapses
           n_partners = n_partners,                # ... but NA partners, as the committed file has
           syn_frac = syn / denom)

  message("  denominator ", denom, " | rows ", nrow(res),
          " | sum(syn) ", sum(res$syn), " | sum(n_partners) ",
          sum(res$n_partners, na.rm = TRUE))

  if (file.exists(OUT)) {
    old <- readr::read_csv(OUT, show_col_types = FALSE)
    message("  COMMITTED: rows ", nrow(old), " | sum(syn) ", sum(old$syn),
            " | sum(n_partners) ", sum(old$n_partners, na.rm = TRUE),
            " | denominator ", round(sum(old$syn) / sum(old$syn_frac)))
    if (nrow(old) != nrow(res) || sum(old$syn) != sum(res$syn))
      message("  DIFFERS, which is expected -- see this script's header. The committed values ",
              "belong to an older BANC annotation vintage and are not recoverable by tuning.")
  }

  if (write) {
    readr::write_csv(res, OUT)
    message("  WROTE ", OUT, " -- numbers.R rows that quote it will move on the next run.")
  } else {
    message("  wrote nothing (pass --write to regenerate; it moves paper numbers).")
  }
  invisible(res)
}

if (sys.nframe() == 0L) {
  source("R/startup/startup.R"); source("R/startup/load_meta.R")
  sifa_dnc_vnc_connectivity(write = "--write" %in% commandArgs(TRUE))
}
