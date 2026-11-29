#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Writes per-neuron cluster names for the connectivity clusters (names approved by ASB,
# 2026-08-25). Keyed on root id (and BANC nucleus_id) rather than cell type, because type names
# are renamed between releases and a type-keyed table would silently lose rows.
# Inputs : data/derived/clusters/cluster_names.csv                  (the approved names, hand-authored)
#          data/banc/banc_dcv_connectivity_umap_joint.rds   (R/figures/panels_dcv_connectivity_umap.R)
#          banc.dcv / fafb.meta via R/startup/load_meta.R
# Outputs: data/derived/clusters/banc_neuron_clusters.csv
#          data/derived/clusters/fafb_neuron_clusters.csv
#          data/derived/clusters/cluster_membership_summary.csv, data/derived/clusters/cluster_names.fingerprint
# Run    : Rscript R/process/cluster_names.R
# ---------------------------------------------------------------------------
suppressMessages({
  source("R/startup/startup.R")
  source("R/startup/load_meta.R")
})

DIR   <- "data/derived/clusters"
NAMES <- file.path(DIR, "cluster_names.csv")
UMAP  <- "data/banc/banc_dcv_connectivity_umap_joint.rds"
stopifnot(file.exists(NAMES), file.exists(UMAP))

nm <- readr::read_csv(NAMES, show_col_types = FALSE)
u  <- readRDS(UMAP)
cl <- u$df %>%
  dplyr::filter(!is.na(cluster), cluster != "other") %>%
  dplyr::transmute(dataset, cell_type = as.character(cell_type),
                   cluster = as.character(cluster))

# Every cluster needs a name; a surplus name means the embedding changed under the table.
miss <- setdiff(unique(cl$cluster), nm$cluster)
extra <- setdiff(nm$cluster, unique(cl$cluster))
if (length(miss))  stop("cluster(s) with no approved name: ", paste(miss, collapse = ", "))
if (length(extra)) warning("named cluster(s) absent from the UMAP space: ",
                           paste(extra, collapse = ", "),
                           " -- the space has changed since the names were approved")

# --- BANC: one row per neuron -----------------------------------------------------------
# A neuron matches if ANY of fafb_cell_type, cell_type or manc_cell_type matches a clustered type:
# nerve-cord types have no fafb_cell_type and many MANC names were renamed upstream since the
# embedding was computed. Neurons whose names point at two different clusters are reported.
b0 <- banc.dcv %>%
  dplyr::mutate(root_id = as.character(banc_root_id),
                nucleus_id = if ("banc_id" %in% names(.)) as.character(banc_id) else NA_character_,
                .n1 = as.character(fafb_cell_type), .n2 = as.character(cell_type),
                .n3 = if ("manc_cell_type" %in% names(.)) as.character(manc_cell_type) else NA_character_) %>%
  dplyr::filter(!is.na(root_id), root_id != "") %>%
  dplyr::select(root_id, nucleus_id, side, super_class, .n1, .n2, .n3)
cl_b <- cl %>% dplyr::filter(dataset == "BANC") %>% dplyr::select(-dataset)
b_long <- b0 %>%
  tidyr::pivot_longer(c(.n1, .n2, .n3), values_to = "cell_type", names_to = NULL) %>%
  dplyr::filter(!is.na(cell_type), cell_type != "") %>%
  dplyr::distinct() %>%
  dplyr::inner_join(cl_b, by = "cell_type")
amb <- b_long %>% dplyr::distinct(root_id, cluster) %>% dplyr::count(root_id) %>%
  dplyr::filter(n > 1)
if (nrow(amb))
  warning(sprintf("%d BANC neuron(s) match TWO different clusters through different name columns; the first is kept. Example: %s",
                  nrow(amb), paste(utils::head(amb$root_id, 3), collapse = ", ")), call. = FALSE)
b <- b_long %>%
  dplyr::distinct(root_id, .keep_all = TRUE) %>%
  dplyr::left_join(nm, by = "cluster")

# --- FAFB: one row per neuron -----------------------------------------------------------
f <- fafb.meta %>%
  dplyr::mutate(root_id = as.character(root_783), cell_type = as.character(cell_type)) %>%
  dplyr::filter(!is.na(root_id), root_id != "", !is.na(cell_type), cell_type != "") %>%
  dplyr::select(root_id, cell_type, side, super_class) %>%
  dplyr::inner_join(cl %>% dplyr::filter(dataset == "FAFB") %>% dplyr::select(-dataset),
                    by = "cell_type") %>%
  dplyr::left_join(nm, by = "cluster") %>%
  dplyr::distinct(root_id, .keep_all = TRUE)

for (d in list(list(x = b, w = "BANC"), list(x = f, w = "FAFB"))) {
  if (nrow(d$x) < 500)
    stop(d$w, ": only ", nrow(d$x), " neurons mapped to a cluster -- check the id types (root ",
         "ids are 18 digits and MUST be read as character) and the cell-type key")
  message(sprintf("%s: %s neurons across %d clusters (%d cell types)", d$w,
                  format(nrow(d$x), big.mark = ","), dplyr::n_distinct(d$x$cluster),
                  dplyr::n_distinct(d$x$cell_type)))
}

# --- Reconcile against the embedding's own per-type neuron counts, and report mismatches ---
# Compare per-type neuron counts in `x` with the embedding roster for dataset `ds`; warn on gaps.
reconcile <- function(x, ds) {
  roster <- u$df %>% dplyr::filter(dataset == ds, !is.na(cluster), cluster != "other") %>%
    dplyr::transmute(cell_type = as.character(cell_type), n_roster = n)
  got <- x %>% dplyr::count(cell_type, name = "n_here")
  cmp <- dplyr::full_join(roster, got, by = "cell_type") %>%
    dplyr::mutate(n_roster = tidyr::replace_na(n_roster, 0L),
                  n_here = tidyr::replace_na(n_here, 0L))
  miss <- cmp %>% dplyr::filter(n_here == 0, n_roster > 0)
  diff <- cmp %>% dplyr::filter(n_here > 0, n_here != n_roster)
  if (nrow(miss))
    warning(sprintf("%s: %d clustered cell type(s) (%d neurons) have NO neuron in this table -- %s",
                    ds, nrow(miss), sum(miss$n_roster),
                    paste(utils::head(miss$cell_type, 8), collapse = ", ")), call. = FALSE)
  if (nrow(diff))
    message(sprintf("  %s: %d type(s) differ in neuron count from the embedding's own roster (net %+d). Expected where BANC's annotation has moved since the embedding was computed.",
                    ds, nrow(diff), sum(diff$n_here - diff$n_roster)))
  invisible(cmp)
}
reconcile(b, "BANC"); reconcile(f, "FAFB")

readr::write_csv(b %>% dplyr::select(root_id, nucleus_id, cell_type, side, super_class,
                                     cluster, cluster_name, confidence),
                 file.path(DIR, "banc_neuron_clusters.csv"))
readr::write_csv(f %>% dplyr::select(root_id, cell_type, side, super_class,
                                     cluster, cluster_name, confidence),
                 file.path(DIR, "fafb_neuron_clusters.csv"))

summ <- dplyr::bind_rows(dplyr::mutate(b, dataset = "BANC"),
                         dplyr::mutate(f, dataset = "FAFB")) %>%
  dplyr::group_by(cluster, cluster_name, confidence, dataset) %>%
  dplyr::summarise(n_neurons = dplyr::n(), n_cell_types = dplyr::n_distinct(cell_type),
                   .groups = "drop") %>%
  tidyr::pivot_wider(names_from = dataset, values_from = c(n_neurons, n_cell_types),
                     values_fill = 0) %>%
  dplyr::arrange(as.integer(sub("^C", "", cluster)))
readr::write_csv(summ, file.path(DIR, "cluster_membership_summary.csv"))

# Fingerprint: md5 of the cluster -> cell-type membership. cluster_names() (theme.R) refuses to
# apply the approved names to any other membership, so running this script is the act that
# re-approves the names for the current embedding. Membership, not cluster count, because a
# rebuilt embedding can renumber clusters while keeping their number.
fp <- digest::digest(sort(unique(paste0(as.character(u$df$cluster), "\t",
                                        as.character(u$df$cell_type)))), algo = "md5")
writeLines(fp, file.path(DIR, "cluster_names.fingerprint"))
message("wrote cluster_names.fingerprint (", substr(fp, 1, 8), "...) -- the names in ",
        basename(NAMES), " are now blessed for THIS membership only")
print(as.data.frame(summ))
message("wrote ", DIR, "/{banc,fafb}_neuron_clusters.csv and cluster_membership_summary.csv")
