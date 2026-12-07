########################################################################
#### Share of ALL mapped NP-DCVs by compartment (figure 3 row 1):   ####
#### pooled, per neuron, by class                                     ####
########################################################################
#
# INPUT   data/derived/compartment/compartment_measure_{fafb,banc}.csv.gz  (R/process/compartment_shares_measure.R on O2:
#         one row per root with >= 1 NP-DCV on the triage NP-DCV call, settings/np_dcv_source.csv)
#         Super class / cell type / flow from the UNFILTERED meta feathers (never look annotation up in
#         a table already filtered on annotation): FAFB fafb.meta.cache (fafb_783_meta.feather, 144,837 roots), BANC
#         banc.cache.path (banc_888_annotations_cache.feather, 188,508 roots). A root absent from the feather is `not in meta`; one with no super class `unannotated`.
# CATEGORIES (stack order) soma, primary_neurite, linker, dendrite, axon, unsplit (an unsplit neuron's non-soma NP-DCVs, plus
#         NP-DCVs on unlabelled nodes of split neurons), no_skeleton (no SWC, or an SWC with < 2 nodes).
# OUTPUTS data/derived/compartment/
#   compartment_per_neuron.csv.gz   per root: dataset, id, annotation, status, label set, counts per category
#   compartment_pooled.csv          dataset x arm x category: NP-DCVs, pooled share, per-neuron median / mean share
#                                arms (all on NEURONS: roots annotated glia / trachea / not_a_neuron are left out, except
#                                in all_roots):
#                                  main           the SWC labels as written (a one-sided neuron -- only axon or only
#                                                 dendrite labels, e.g. FAFB descending / sensory, BANC motor -- keeps them)
#                                  all_roots      main, non-neurons included
#                                  strict_split   a neuron is split only if it carries BOTH axon (2) and dendrite (3)
#                                                 labels; one-sided neurons' non-soma NP-DCVs become `unsplit`
#                                  soma_afferent  no soma rule for neurons with no soma in the volume (
#                                                 flow afferent, plus FAFB ascending); their soma-rule NP-DCVs take the
#                                                 label of their nearest node
#                                  skeleton_only  main, no_skeleton dropped from the denominator
#   compartment_by_super_class.csv  dataset x super class x category: pooled share, median per-neuron share
#   compartment_checks.csv          sanity checks (soma vs outside-neuropil table; presyn_pools comp-sum reproduction)
#   Rscript R/analysis/compartment_shares.R    (repo root)

suppressMessages(source("R/startup/load_light.R"))
suppressPackageStartupMessages(library(data.table))
DIR <- "data/derived/compartment"
CATS <- c("soma", "primary_neurite", "linker", "dendrite", "axon", "unsplit", "no_skeleton")
LAB2CAT <- c(`1` = "soma", `2` = "axon", `3` = "dendrite", `4` = "linker", `7` = "primary_neurite")

meta <- rbind(
  data.table::as.data.table(arrow::read_feather(fafb.meta.cache, col_select = c("fafb_783_id", "super_class", "cell_type", "flow")))[
    , .(dataset = "fafb", id = as.character(fafb_783_id), super_class, cell_type, flow)],
  data.table::as.data.table(arrow::read_feather(banc.cache.path, col_select = c("root_id", "super_class", "cell_type", "flow")))[
    , .(dataset = "banc", id = as.character(root_id), super_class, cell_type, flow)])
stopifnot(!anyDuplicated(meta[, .(dataset, id)]), all(nchar(meta$id) == 18))

m <- rbindlist(lapply(c("fafb", "banc"), function(ds)
  fread(file.path(DIR, sprintf("compartment_measure_%s.csv.gz", ds)), colClasses = c(id = "character"))), fill = TRUE)
stopifnot(all(nchar(m$id) == 18), !anyDuplicated(m[, .(dataset, id)]))
err <- m[grepl("^error", status)]
if (nrow(err)) warning(nrow(err), " roots ended in an R error on O2 and are counted as no_skeleton: ",
                       paste(head(unique(err$status), 3), collapse = " | "))
meta[, in_meta := TRUE]
m <- merge(m, meta, by = c("dataset", "id"), all.x = TRUE)
# SKELETON USE RULE (R/startup/skeleton_source.R), per-cable scope: compartments are skeleton labels, so BANC neurons whose skeleton
# is for cell-body / whole-cell measures only leave every arm (the line goes into compartment_checks.csv)
source("R/startup/skeleton_source.R")
m <- skeleton_use_drop(m, "per_cable", what = "compartment_shares"); SKEL_USE_LINE <- skeleton_use_line(m); SKEL_USE_N <- attr(m, "skeleton_excluded")$n_neurons
m[is.na(super_class) | super_class == "", super_class := ifelse(is.na(in_meta), "not in meta", "unannotated")]
m[, skel := status == "ok"]
for (v in grep("^n_|^pools_|^cable_", names(m), value = TRUE)) m[is.na(get(v)), (v) := 0]
m[, `:=`(c_soma = n_soma, c_primary_neurite = n_primary_neurite, c_linker = n_linker, c_dendrite = n_dendrite,
         c_axon = n_axon, c_unsplit = n_unsplit + n_unsplit_node, c_no_skeleton = ifelse(skel, 0, n_np))]
stopifnot(all(m[, rowSums(.SD), .SDcols = paste0("c_", CATS)] == m$n_np))
m[, label_set := gsub(":[0-9]+", "", swc_labels)]

NONNEURON <- c("glia", "trachea", "not_a_neuron")
m[, neuron := !super_class %in% NONNEURON]
m[, `:=`(has_axon_label = grepl("(^|;)2(;|$)", label_set), has_dendrite_label = grepl("(^|;)3(;|$)", label_set))]

# SENSITIVITY soma_afferent: neurons with no soma in the volume (rule 17's soma exclusion: flow afferent, plus FAFB
# ascending) get no soma rule; their soma-rule NP-DCVs go back to the label of their nearest node (label-only soma DCVs,
# none seen, would stay soma).
m[, soma_in_volume := !(flow %in% "afferent" | (dataset == "fafb" & super_class == "ascending"))]
mv <- m[skel & soma_in_volume == FALSE & !is.na(lab_soma_rule) & nzchar(lab_soma_rule), .(dataset, id, split, lab_soma_rule)]
mv <- mv[, .(kv = strsplit(lab_soma_rule, ";", fixed = TRUE)[[1]]), by = .(dataset, id, split)]
mv[, `:=`(lab = sub(":.*", "", kv), n = as.numeric(sub(".*:", "", kv)))]
mv[, cat := unname(LAB2CAT[lab])][is.na(cat), cat := "unsplit"][split == FALSE & cat != "soma", cat := "unsplit"]
mv <- dcast(mv[cat != "soma"], dataset + id ~ cat, value.var = "n", fun.aggregate = sum, fill = 0)
s2 <- copy(m)
for (cn in setdiff(names(mv), c("dataset", "id"))) {
  add <- mv[s2, on = c("dataset", "id"), get(cn)]; add[is.na(add)] <- 0
  set(s2, j = paste0("c_", cn), value = s2[[paste0("c_", cn)]] + add)
  set(s2, j = "c_soma", value = s2$c_soma - add)
}
stopifnot(all(s2[, rowSums(.SD), .SDcols = paste0("c_", CATS)] == s2$n_np), all(s2$c_soma >= 0))

summ <- function(d, arm, cats = CATS) {
  rbindlist(lapply(split(d, d$dataset), function(x) {
    tot <- sum(x$n_np); per <- x[skel == TRUE]
    rbindlist(lapply(cats, function(cn) {
      v <- x[[paste0("c_", cn)]]; den <- if (arm == "skeleton_only") sum(per$n_np) else tot
      sh <- per[[paste0("c_", cn)]] / per$n_np; big <- per$n_np >= 100
      data.table(dataset = x$dataset[1], arm = arm, category = cn, n_np = sum(v), share = sum(v) / den,
                 n_neurons_any = sum(v > 0), median_share = if (cn == "no_skeleton") NA_real_ else stats::median(sh),
                 mean_share = if (cn == "no_skeleton") NA_real_ else mean(sh),
                 median_share_ge100 = if (cn == "no_skeleton") NA_real_ else stats::median(sh[big]),
                 n_roots = nrow(x), n_roots_skel = nrow(per), n_roots_skel_ge100 = sum(big), n_np_total = den)
    }))
  }))
}
# SENSITIVITY strict_split: one-sided neurons (no axon label or no dendrite label) count as unsplit
s3 <- copy(m)
os <- s3$skel & !(s3$has_axon_label & s3$has_dendrite_label)
s3[os, c_unsplit := c_unsplit + c_axon + c_dendrite + c_linker + c_primary_neurite]
s3[os, `:=`(c_axon = 0, c_dendrite = 0, c_linker = 0, c_primary_neurite = 0)]
stopifnot(all(s3[, rowSums(.SD), .SDcols = paste0("c_", CATS)] == s3$n_np))
pooled <- rbind(summ(m[neuron == TRUE], "main"), summ(m, "all_roots"), summ(s3[neuron == TRUE], "strict_split"),
                summ(s2[neuron == TRUE], "soma_afferent"),
                summ(m[neuron == TRUE & skel == TRUE], "skeleton_only", setdiff(CATS, "no_skeleton")))

by_sc <- rbindlist(lapply(split(m, by = c("dataset", "super_class")), function(x) {
  tot <- sum(x$n_np); per <- x[skel == TRUE]
  rbindlist(lapply(CATS, function(cn) data.table(dataset = x$dataset[1], super_class = x$super_class[1], category = cn,
    n_roots = nrow(x), n_roots_skel = nrow(per), n_roots_unsplit = sum(per$split == FALSE, na.rm = TRUE),
    n_np_class = tot, n_np = sum(x[[paste0("c_", cn)]]), share = sum(x[[paste0("c_", cn)]]) / tot,
    median_share = if (cn == "no_skeleton" || !nrow(per)) NA_real_ else stats::median(per[[paste0("c_", cn)]] / per$n_np))))
}))
by_sc <- merge(by_sc, m[, .(n_np_dataset = sum(n_np)), by = dataset], by = "dataset")
by_sc[, share_of_dataset_np := n_np_class / n_np_dataset]

# ---------------------------------------------------------------------------------------------------- sanity checks
chk <- list()
# (1) soma share vs the outside-neuropil table (DIFFERENT RULE: all detections, is_rep rows, 2 um cube neuropil vote;
#     O2 script cell_dcv_outside_soma_per_neuron.py). Not-in-neuropil is the soma + cortex + nerve share there.
for (ds in c("fafb", "banc")) {
  f <- c(fafb = "data/fafb/fafb_783_cell_dcv_outside_soma.csv.gz", banc = "data/banc/banc_888_cell_dcv_outside_soma.csv.gz")[[ds]]
  o <- fread(f, colClasses = c(root_id = "character"))
  x <- m[dataset == ds]; io <- o[root_id %chin% x$id]; xi <- x[id %chin% o$root_id]
  chk[[length(chk) + 1]] <- data.table(dataset = ds, check = c(
      "NP-DCV soma share, pooled, this rule (all roots)",
      "NP-DCV soma share, pooled, this rule (skeletonised roots)",
      "all-detection share NOT in a neuropil, outside-soma table (all its roots)",
      "all-detection share NOT in a neuropil, outside-soma table (roots shared with this table)",
      "NP-DCV soma share, this rule (roots shared with the outside-soma table)",
      "roots shared / this table / outside-soma table"),
    value = c(sum(x$c_soma) / sum(x$n_np), sum(x[skel == TRUE]$c_soma) / sum(x[skel == TRUE]$n_np),
              1 - sum(o$n_in_neuropil) / sum(o$n_total), 1 - sum(io$n_in_neuropil) / sum(io$n_total),
              sum(xi$c_soma) / sum(xi$n_np), NA),
    note = c("", "", "", "", "", sprintf("%d / %d / %d", nrow(xi), nrow(x), nrow(o))))
}
# (2) presyn_pools comp sums: n_all (non-soma-rule NP-DCVs by nearest kept piece) for axon / dendrite / pnl
pp <- fread("data/derived/presynapse/presyn_pools_per_neuron.csv.gz", colClasses = c(id = "character"),
            select = c("id", "dataset", "comp", "n_all", "status"))[status == "ok" & comp %in% c("axon", "dendrite", "pnl")]
mm <- melt(m[, .(dataset, id, axon = pools_axon, dendrite = pools_dendrite, pnl = pools_pnl)], id.vars = c("dataset", "id"),
           variable.name = "comp", value.name = "n_comp")
rep <- merge(pp, mm, by = c("dataset", "id", "comp"), all.x = TRUE)
for (ds in c("fafb", "banc")) {
  r <- rep[dataset == ds]
  chk[[length(chk) + 1]] <- data.table(dataset = ds, check = c(
      "presyn_pools neuron x comp rows (status ok; axon, dendrite, pnl)", "  of which found here",
      "  of which n_all identical", "  max |difference|", "  NP-DCVs in those rows, presyn_pools / here"),
    value = c(nrow(r), sum(!is.na(r$n_comp)), sum(r$n_all == r$n_comp, na.rm = TRUE),
              suppressWarnings(max(abs(r$n_all - r$n_comp), na.rm = TRUE)), NA),
    note = c("", "", "", "", sprintf("%s / %s", sum(r$n_all), sum(r$n_comp, na.rm = TRUE))))
}
chk[[length(chk) + 1]] <- data.table(dataset = "banc", check = "skeleton use rule: BANC neurons dropped",
                                     value = SKEL_USE_N, note = SKEL_USE_LINE)
chk <- rbindlist(chk)

dir.create(DIR, showWarnings = FALSE)
keep <- c("dataset", "id", "super_class", "cell_type", "flow", "neuron", "status", "split", "has_axon_label",
          "has_dendrite_label", "swc_root_lab", "label_set", "n_np", paste0("c_", CATS), "n_unsplit_node", "n_soma_rule",
          "n_soma_lab", "soma_in_volume")
out <- m[, ..keep]; setnames(out, paste0("c_", CATS), paste0("n_", CATS))
fwrite(out, file.path(DIR, "compartment_per_neuron.csv.gz"))
fwrite(pooled, file.path(DIR, "compartment_pooled.csv"))
fwrite(by_sc, file.path(DIR, "compartment_by_super_class.csv"))
fwrite(chk, file.path(DIR, "compartment_checks.csv"))

# console summary (for the report)
options(width = 200)
print(dcast(pooled, arm + category ~ dataset, value.var = "share")[order(arm, match(category, CATS))])
print(dcast(pooled[arm == "main"], category ~ dataset, value.var = c("median_share", "median_share_ge100"))[order(match(category, CATS))])
print(chk)
print(m[, .(roots = .N, neurons = sum(neuron), skel = sum(skel), np = sum(n_np), np_neuron = sum(n_np[neuron]),
            np_skel = sum(n_np[skel]), unsplit_neurons = sum(split == FALSE, na.rm = TRUE),
            one_sided = sum(skel & !(has_axon_label & has_dendrite_label)), no_soma_in_volume = sum(!soma_in_volume)), by = dataset])
print(m[, .N, by = .(dataset, status = sub(":.*", "", status))])
print(dcast(by_sc[category == "unsplit" & n_np > 0], super_class ~ dataset, value.var = "n_np")[order(-fafb)])
print(dcast(by_sc[category == "no_skeleton" & n_np > 0], super_class ~ dataset, value.var = "n_np")[order(-banc)])
