#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# RECORD of how the refitted connectivity clusters relate to the pre-refit ones (ASB 2026-11-28/29, ROADMAP §790).
# The DCV-rich call moved to soma NP-DCV density and the joint embedding of DCV-rich types was refitted
# (R/figures/panels_dcv_connectivity_umap.R, same parameters and seeds). ASB's ruling: "New clusters, new names" -- the
# refit keeps its own C1..Cn (centroid-dendrogram order, the production numbering) and its own names
# (data/derived/clusters/cluster_names.csv, written from the members' evidence). NOTHING here relabels or names a
# cluster. This only writes the old -> new correspondence the Doc lane needs to remap every C-number in the text.
#
# Members are (dataset, cell type) rows. For every old x new pair: shared members, Jaccard, share of each side.
# `best_new` is each old cluster's highest-Jaccard refit cluster; `hungarian_new` its partner in a one-to-one assignment
# maximising total Jaccard (clue::solve_LSAP). Split / merge flags: an old cluster is SPLIT when >= 2 refit clusters each
# hold >= 25% of its members; a refit cluster is a MERGE when it holds >= 25% of each of >= 2 old clusters.
#
# ONE-SHOT RECORD (§790 review fix): the pre-refit membership is a tracked CSV, written once from commit e401c116b (the last
# pre-refit embedding, 2026-10-24 fit + 2026-11-12 assignment, and its approved names), so the record no longer needs that commit.
# build_paper.sh skips this step once cluster_refit_match.csv exists. The rds is rewritten only with --write.
# Inputs : data/banc/banc_dcv_connectivity_umap_joint.rds          (the refit)
#          data/derived/clusters/cluster_membership_pre_refit.csv  (pre-refit dataset, cell_type, cluster, cluster_name)
#          data/derived/clusters/cluster_names.csv                  (the refit's names)
# Outputs: data/derived/clusters/cluster_refit_match.csv     (one row per old cluster, then per refit cluster)
#          data/derived/clusters/cluster_refit_overlap.csv   (every non-zero old x refit overlap)
#          $cluster_match in the rds (the same record; labels untouched), only with --write
#   Rscript R/process/cluster_match_refit.R [--write]
# ---------------------------------------------------------------------------
suppressMessages({ library(dplyr) })

OLD_REF <- "e401c116b"   # provenance only: the commit the pre-refit CSV was written from (never read here)
OLD_MEM <- "data/derived/clusters/cluster_membership_pre_refit.csv"
WRITE_RDS <- "--write" %in% commandArgs(trailingOnly = TRUE)
UMAP    <- "data/banc/banc_dcv_connectivity_umap_joint.rds"
NAMES   <- "data/derived/clusters/cluster_names.csv"
OUT_MAT <- "data/derived/clusters/cluster_refit_match.csv"
OUT_OVL <- "data/derived/clusters/cluster_refit_overlap.csv"
SHARE   <- 0.25

old_mem <- readr::read_csv(OLD_MEM, col_types = readr::cols(.default = readr::col_character()))
if (nrow(old_mem) == 0) stop("cluster_match_refit: ", OLD_MEM, " is empty")
old <- list(df = old_mem)
old_names <- dplyr::distinct(old_mem, cluster, cluster_name)
u <- readRDS(UMAP)
if (!is.null(u$membership_update)) stop("cluster_match_refit: ", UMAP, " carries a membership_update -- it is not a refit")
new_names <- readr::read_csv(NAMES, show_col_types = FALSE)

key <- function(d) paste0(d$dataset, "|", as.character(d$cell_type))
om <- data.frame(row = key(old$df), cl = as.character(old$df$cluster)) %>% dplyr::filter(cl != "other")
nm <- data.frame(row = key(u$df), cl = as.character(u$df$cluster)) %>% dplyr::filter(cl != "other")
num <- function(x) x[order(as.integer(sub("^C", "", x)))]
o_lv <- num(unique(om$cl)); n_lv <- num(unique(nm$cl))
O <- table(factor(om$cl, o_lv)); N <- table(factor(nm$cl, n_lv))
both <- dplyr::inner_join(om, nm, by = "row", suffix = c("_old", "_new"))
I <- as.matrix(table(factor(both$cl_old, o_lv), factor(both$cl_new, n_lv)))
J <- I / (outer(as.numeric(O), as.numeric(N), "+") - I)

k <- max(length(o_lv), length(n_lv))
Jsq <- matrix(0, k, k); Jsq[seq_along(o_lv), seq_along(n_lv)] <- J
asg <- as.integer(clue::solve_LSAP(Jsq, maximum = TRUE))[seq_along(o_lv)]
hung <- ifelse(asg <= length(n_lv), n_lv[pmin(asg, length(n_lv))], NA_character_)

sh_old <- sweep(I, 1, as.numeric(O), "/"); sh_new <- sweep(I, 2, as.numeric(N), "/")
onm <- stats::setNames(old_names$cluster_name, old_names$cluster)
nnm <- stats::setNames(new_names$cluster_name, new_names$cluster)
bo <- apply(J, 1, which.max); bn <- apply(J, 2, which.max)
old_tab <- data.frame(
  side = "old", cluster = o_lv, name = unname(onm[o_lv]), n_types = as.integer(O),
  n_still_rich = as.integer(rowSums(I)),
  best_match = n_lv[bo], best_match_name = unname(nnm[n_lv[bo]]), best_jaccard = J[cbind(seq_along(o_lv), bo)],
  best_share = sh_old[cbind(seq_along(o_lv), bo)],
  hungarian_match = hung, hungarian_jaccard = ifelse(is.na(hung), NA_real_, J[cbind(seq_along(o_lv), match(hung, n_lv))]),
  split_into = apply(sh_old, 1, function(r) if (sum(r >= SHARE) >= 2) paste(n_lv[r >= SHARE], collapse = "+") else ""),
  merged_from = "", stringsAsFactors = FALSE)
new_tab <- data.frame(
  side = "refit", cluster = n_lv, name = unname(nnm[n_lv]), n_types = as.integer(N), n_still_rich = NA_integer_,
  best_match = o_lv[bn], best_match_name = unname(onm[o_lv[bn]]), best_jaccard = J[cbind(bn, seq_along(n_lv))],
  best_share = sh_new[cbind(bn, seq_along(n_lv))],
  hungarian_match = o_lv[match(n_lv, hung)], hungarian_jaccard = NA_real_,
  split_into = "",
  merged_from = apply(sh_old, 2, function(cc) if (sum(cc >= SHARE) >= 2) paste(o_lv[cc >= SHARE], collapse = "+") else ""),
  stringsAsFactors = FALSE)
new_tab$hungarian_jaccard <- ifelse(is.na(new_tab$hungarian_match), NA_real_,
                                    J[cbind(match(new_tab$hungarian_match, o_lv), seq_along(n_lv))])
tab <- dplyr::bind_rows(old_tab, new_tab)
readr::write_csv(tab, OUT_MAT)

ovl <- as.data.frame(as.table(I), stringsAsFactors = FALSE) %>% stats::setNames(c("old_cluster", "new_cluster", "n_shared")) %>%
  dplyr::filter(n_shared > 0) %>%
  dplyr::mutate(old_name = unname(onm[old_cluster]), new_name = unname(nnm[new_cluster]),
                n_old = as.integer(O[old_cluster]), n_new = as.integer(N[new_cluster]),
                jaccard = n_shared / (n_old + n_new - n_shared), share_of_old = n_shared / n_old, share_of_new = n_shared / n_new) %>%
  dplyr::arrange(as.integer(sub("^C", "", old_cluster)), dplyr::desc(jaccard))
readr::write_csv(ovl, OUT_OVL)

u$cluster_match <- list(date = format(Sys.Date()), script = "R/process/cluster_match_refit.R", old_ref = OLD_REF,
                        note = "record only: the refit keeps its own numbers and names (ASB 2026-11-29)",
                        jaccard = J, intersect = I, table = tab,
                        n_old_rows = nrow(om), n_new_rows = nrow(nm), n_rows_both = nrow(both))
if (WRITE_RDS) {
  saveRDS(u, UMAP); message("wrote $cluster_match into ", UMAP)
} else message("left ", UMAP, " untouched (pass --write to store $cluster_match in it)")
message(sprintf("old %d clusters / %d rows; refit %d clusters / %d rows; %d rows in both", length(o_lv), nrow(om),
                length(n_lv), nrow(nm), nrow(both)))
print(as.data.frame(old_tab[, c("cluster", "name", "n_types", "best_match", "best_match_name", "best_jaccard", "best_share", "split_into")]),
      row.names = FALSE, digits = 2)
message("wrote ", OUT_MAT, " and ", OUT_OVL, " (record only; no cluster relabelled)")
