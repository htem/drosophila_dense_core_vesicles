#!/usr/bin/env Rscript
# =============================================================================
# connection_load_class_pair.R -- the antennal-lobe circuit analysis of the active-zone vs perisynaptic NP-DCV profile:
# for each AL-circuit class -> AL-circuit partner class connection, FAFB and BANC (S11, connection_load_al_circuit_panels.R).
#
# STAGES
#   alcohort  (local) -> data/derived/connection_load/connection_load_al_class_map_<ds>.csv.gz, connection_load_al_cohort.csv
#   (O2)      F3R_COHORT=<al cohort> presyn_pools_measure.R prep / cns_partner_load_measure.R prep, then
#             F3R_SITES=1 connection_load_measure.R measure <ds> k 16 + merge -> connection_load_al_sites_<ds>.csv.gz,
#             connection_load_al_incp_<ds>.csv.gz. These site tables are large and are not tracked: rebuild them before alanalyse.
#   alanalyse (local) -> connection_load_al_circuit_summary.csv, connection_load_al_circuit_stats.txt (what the panels read)
#   alrules   (local) -> connection_load_al_rules_summary.csv
#
# DEFINITIONS (alanalyse)
#   site      an axon or dendrite T-bar site (medoid presynaptic point) of a cohort neuron with >= 1 identified partner (a
#             post neuron with a lookup type key, as the connection_load connection tables). NP-DCVs only (cut033 core3 flags).
#   readouts  load_250 split by NP-DCV distance from the site medoid: b1 <= 0.2 um, b2 0.2-1 um, b3 > 1 um (they sum to
#             load_250); total load_250.
#   fold      per pre neuron x compartment x partner class C: mean readout at the neuron's sites that contact C / mean at its
#             other identified sites in that compartment (sites not contacting C). A polyadic site counts in every class it
#             contacts (as the AL analysis). Needs >= 5 sites onto C and >= 5 other sites.
#   summary   per (pre class, compartment, partner class): median fold over neurons, 95% CI from 2,000 neuron resamples
#             (seed 42); kept with >= 10 neurons (MIN_NEURONS) each with >= 5 sites onto C.
#   AZ profile log2(b1 fold) - log2(b2 fold) (median over neurons of the per-neuron difference, bootstrap CI).
#             active-zone excess: b1 fold > 1 with CI excluding 1 and AZ profile > 0 with CI excluding 0;
#             perisynaptic: b2 fold > 1 with CI excluding 1 and AZ profile < 0 with CI excluding 0; else neither.
#   Rscript R/analysis/connection_load_class_pair.R alcohort|alanalyse|alrules
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(arrow) })
args <- commandArgs(TRUE); stage <- if (length(args)) args[1] else ""
D <- "data/derived/connection_load"
META <- c(fafb = "data/fafb/fafb_783_meta.feather", banc = "data/banc/banc_888_meta.feather")
IDC <- c(fafb = "fafb_783_id", banc = "banc_888_id")

# ----------------------------------------------------------------------------------------------------------- alcohort
# AL circuit (main 3j): every neuron of the AL circuit classes, DCV-rich or not, is a presynaptic cohort
# member; the same classes are the partner set. Classes from cell_class / cell_sub_class of the meta feathers.
AL_LEVELS <- c("olfactory RNs", "thermo-/hygrosensory RNs", "uniglomerular PNs", "multiglomerular PNs", "local neurons", "centrifugal neurons")
al_class_of <- function(cc, sc) data.table::fcase(
  cc == "olfactory_receptor_neuron", "olfactory RNs",
  cc %in% c("thermosensory_receptor_neuron", "hygrosensory_receptor_neuron"), "thermo-/hygrosensory RNs",
  cc == "antennal_lobe_projection_neuron" & sc %in% "uniglomerular_projection_neuron", "uniglomerular PNs",
  cc == "antennal_lobe_projection_neuron" & sc %in% "multiglomerular_projection_neuron", "multiglomerular PNs",
  cc == "antennal_lobe_local_neuron", "local neurons",
  cc == "antennal_lobe_centrifugal_neuron", "centrifugal neurons", default = NA_character_)
if (stage == "alcohort") {
  out <- list()
  for (ds in c("fafb", "banc")) {
    m <- as.data.table(arrow::read_feather(META[[ds]], col_select = c(IDC[[ds]], "cell_class", "cell_sub_class")))
    setnames(m, IDC[[ds]], "id"); m[, id := as.character(bit64::as.integer64(id))]; m <- unique(m, by = "id")
    m[, al_class := al_class_of(cell_class, cell_sub_class)]
    fwrite(m[!is.na(al_class), .(id, cell_class, cell_sub_class, al_class)], file.path(D, sprintf("connection_load_al_class_map_%s.csv.gz", ds)))
    out[[ds]] <- m[!is.na(al_class), .(dataset = ds, id, dcv_rich_type = TRUE, cohort = "al_circuit")]
    message(sprintf("alcohort %s: %s", ds, paste(m[!is.na(al_class), .N, by = al_class][, sprintf("%s %d", al_class, N)], collapse = "; ")))
  }
  fwrite(rbindlist(out), file.path(D, "connection_load_al_cohort.csv"))
  quit(save = "no")
}

# ESTIMATOR. The pair-level fold is the PAIRED RATIO OF SUMS of figure 3k / the AL analysis (al_tbar_load_class_tables.R):
#   fold = sum_n O_n / sum_n E_n,  O_n = summed readout at neuron n's sites onto C,  E_n = n_C x mean readout at n's other
#   identified sites in the same compartment,
# not the median of per-neuron folds the coordinator suggested: at <= 0.2 um most sites carry no NP-DCV, so per-neuron
# b1 means are often 0 (fold 0 or 0/0) and their median is degenerate. The ratio of sums is the same within-neuron
# comparison weighted by sites, and it puts the AL PN -> receptor-neuron point on the 3k scale. The median per-neuron fold
# of total load_250 (never 0) is reported alongside. CI: 2,000 neuron resamples (seed 42).
MIN_SITES_C <- 5L; MIN_OTHER <- 5L; MIN_NEURONS <- 10L; NBOOT <- 2000L
# AL circuit (alanalyse, S12): no neuron floor. Pairs with < MIN_CI_AL neurons are
# DESCRIPTIVE: fold drawn, no CI (a 1-2 neuron resample is not a CI), never called
MIN_NEURONS_AL <- 1L; MIN_CI_AL <- 3L
RD <- c(b1 = "l250_b1", b2 = "l250_b2", b3 = "l250_b3", total = "l250", n200 = "n200")
boot_pair_al <- function(z) {
  k <- nrow(z); idx <- matrix(sample.int(k, k * NBOOT, replace = TRUE), k, NBOOT)
  out <- list(n_neurons = k, n_sites = sum(z$n_c)); fb <- list()
  for (r in names(RD)) {
    O <- z[[paste0("O_", r)]]; Ex <- z[[paste0("E_", r)]]
    fb[[r]] <- colSums(matrix(O[idx], k)) / colSums(matrix(Ex[idx], k))
    out[[paste0("fold_", r)]] <- sum(O) / sum(Ex)
    out[[paste0("lo_", r)]] <- unname(stats::quantile(fb[[r]], 0.025, na.rm = TRUE)); out[[paste0("hi_", r)]] <- unname(stats::quantile(fb[[r]], 0.975, na.rm = TRUE))
  }
  az <- fb$b1 / fb$b2
  out$az <- out$fold_b1 / out$fold_b2; out$az_lo <- unname(stats::quantile(az, 0.025, na.rm = TRUE)); out$az_hi <- unname(stats::quantile(az, 0.975, na.rm = TRUE))
  as.data.table(out)
}
# ---------------------------------------------------------------------------------------------------------- alanalyse
# AL circuit: sites of AL-circuit neurons whose majority neuropil label is the antennal lobe (AL_L / AL_R) and that contact
# >= 1 partner of an AL-circuit class. Fold per (pre class, compartment, partner class) and band = paired ratio of sums
# over presynaptic neurons, denominator = the neuron's other such AL sites in the same compartment (sites not contacting
# the partner class); thresholds as the CNS class-pair analysis (>= 5 sites onto the class, >= 5 other, >= 10 neurons).
if (stage == "alanalyse") {
  set.seed(42)
  NEU <- list(); SUM <- list(); LOG <- character()
  for (ds in c("fafb", "banc")) {
    mp <- fread(file.path(D, sprintf("connection_load_al_class_map_%s.csv.gz", ds)), colClasses = c(id = "character"))
    lk <- fread(sprintf("data/derived/cns_partner_load/cns_partner_load_lookup_%s.csv.gz", ds), colClasses = c(id = "character"))[, .(id, side)]
    si <- fread(file.path(D, sprintf("connection_load_al_sites_%s.csv.gz", ds)), colClasses = c(pre = "character", tbar_id = "character"))
    ip <- fread(file.path(D, sprintf("connection_load_al_incp_%s.csv.gz", ds)), colClasses = c(pre = "character", tbar_id = "character", post = "character"))
    npv <- si[, .N, by = neuropil][order(-N)]
    si[, in_al := neuropil %chin% c("AL", "AL_L", "AL_R")]   # labels here are "AL" (no side suffix)
    ip[, class := mp$al_class[match(post, mp$id)]]
    sc <- unique(ip[!is.na(class), .(pre, tbar_id, class)])
    s <- si[in_al == TRUE][unique(sc[, .(pre, tbar_id)]), on = .(pre, tbar_id), nomatch = 0L]
    LOG <- c(LOG, sprintf("%s: %s sites of %d AL-circuit neurons; %s (%.1f%%) in the AL; %s AL sites with >= 1 AL-circuit partner (used). Top neuropils: %s.",
                          toupper(ds), format(nrow(si), big.mark = ","), uniqueN(si$pre), format(si[in_al == TRUE, .N], big.mark = ","), 100 * si[, mean(in_al)],
                          format(nrow(s), big.mark = ","), paste(npv[1:min(6, .N), sprintf("%s %s", neuropil, format(N, big.mark = ","))], collapse = ", ")))
    tot <- s[, c(list(n_all = .N), lapply(.SD, sum)), by = .(pre, comp), .SDcols = unname(RD)]
    x <- s[sc, on = .(pre, tbar_id), nomatch = 0L]
    cl <- x[, c(list(n_c = .N), lapply(.SD, sum)), by = .(pre, comp, class), .SDcols = unname(RD)]
    cl <- tot[cl, on = .(pre, comp)]
    for (r in names(RD)) { v <- RD[[r]]
      cl[, (paste0("O_", r)) := get(paste0("i.", v))]
      cl[, (paste0("E_", r)) := n_c * (get(v) - get(paste0("i.", v))) / (n_all - n_c)] }
    cl <- cl[, c("pre", "comp", "class", "n_c", "n_all", grep("^[OE]_", names(cl), value = TRUE)), with = FALSE]
    cl[, `:=`(n_other = n_all - n_c, pre_class = mp$al_class[match(pre, mp$id)], side = lk$side[match(pre, lk$id)], dataset = ds)]
    NEU[[ds]] <- cl
  }
  N <- rbindlist(NEU)
  N[, elig := !is.na(pre_class) & n_c >= MIN_SITES_C & n_other >= MIN_OTHER]
  fwrite(N, file.path(D, "connection_load_al_circuit_neuron.csv.gz"))
  E <- N[elig == TRUE]; E[, k := .N, by = .(dataset, pre_class, comp, class)]; E <- E[k >= MIN_NEURONS_AL]
  S <- E[, boot_pair_al(.SD), by = .(dataset, pre_class, comp, class)]
  for (cc in grep("^(lo|hi|az_lo|az_hi)", names(S), value = TRUE)) S[n_neurons < MIN_CI_AL, (cc) := NA_real_]
  S[, descriptive := n_neurons < MIN_CI_AL]
  fwrite(S, file.path(D, "connection_load_al_circuit_summary.csv"))
  L <- c(LOG, sprintf("Thresholds: >= %d sites onto the partner class and >= %d other AL sites per neuron x compartment; no neuron floor per pair (was >= %d); pairs with < %d neurons descriptive (no CI).", MIN_SITES_C, MIN_OTHER, MIN_NEURONS, MIN_CI_AL),
         sprintf("Pairs: FAFB %d (%d with >= %d neurons, the old floor; %d descriptive), BANC %d (%d; %d).", S[dataset == "fafb", .N], S[dataset == "fafb" & n_neurons >= MIN_NEURONS, .N], MIN_NEURONS,
                 S[dataset == "fafb" & descriptive == TRUE, .N], S[dataset == "banc", .N], S[dataset == "banc" & n_neurons >= MIN_NEURONS, .N], S[dataset == "banc" & descriptive == TRUE, .N]))
  writeLines(L, file.path(D, "connection_load_al_circuit_stats.txt")); message(paste(L, collapse = "\n"))
  quit(save = "no")
}
# ------------------------------------------------------------------------------------------------------------ alrules
# Hypothesis: FAFB-BANC differences in the AL come from synapses onto fragments, whose target is unknown.
# identified neuron = a v783 (FAFB) / v888 (BANC) meta row with a cell_type or cell_class annotation (the same rule in both;
# not "has a lookup type key"). Presynaptic neurons are AL-circuit neurons (identified by construction).
#   LENIENT  AL site with >= 1 AL-circuit partner; any other partners (fragments included) ignored  (= alanalyse)
#   STRICT   as LENIENT, and EVERY partner at the site is an identified neuron; a site with any fragment partner is dropped
#            from both the class numerator and the 'other' baseline.
# Outputs connection_load_al_rules_summary.csv (pair x band folds with CIs per rule) and connection_load_al_rules_stats.txt.
if (stage == "alrules") {
  set.seed(42)
  out <- list(); L <- character()
  for (ds in c("fafb", "banc")) {
    m <- as.data.table(arrow::read_feather(META[[ds]], col_select = c(IDC[[ds]], "cell_type", "cell_class")))
    setnames(m, IDC[[ds]], "id"); m[, id := as.character(bit64::as.integer64(id))]
    ident <- unique(m[(!is.na(cell_type) & nzchar(cell_type)) | (!is.na(cell_class) & nzchar(cell_class))]$id)
    mp <- fread(file.path(D, sprintf("connection_load_al_class_map_%s.csv.gz", ds)), colClasses = c(id = "character"))
    si <- fread(file.path(D, sprintf("connection_load_al_sites_%s.csv.gz", ds)), colClasses = c(pre = "character", tbar_id = "character"))
    ip <- fread(file.path(D, sprintf("connection_load_al_incp_%s.csv.gz", ds)), colClasses = c(pre = "character", tbar_id = "character", post = "character"))
    si <- si[neuropil %chin% c("AL", "AL_L", "AL_R")]
    ip <- ip[si[, .(pre, tbar_id)], on = .(pre, tbar_id), nomatch = 0L]
    ip[, `:=`(class = mp$al_class[match(post, mp$id)], idf = post %chin% ident)]
    st <- ip[, .(n_post = .N, n_ident = sum(idf), n_al = sum(!is.na(class))), by = .(pre, tbar_id)]
    si <- st[si, on = .(pre, tbar_id)]
    si[is.na(n_post), `:=`(n_post = 0L, n_ident = 0L, n_al = 0L)]
    L <- c(L, sprintf("%s AL sites of AL-circuit neurons: %s; LENIENT (>= 1 AL-circuit partner) %s (%.1f%%); STRICT (and every partner identified) %s (%.1f%% of all, %.1f%% of LENIENT). Partner rows at AL sites: %s, identified %.1f%%.",
                      toupper(ds), format(nrow(si), big.mark = ","), format(si[n_al > 0, .N], big.mark = ","), 100 * si[, mean(n_al > 0)],
                      format(si[n_al > 0 & n_ident == n_post, .N], big.mark = ","), 100 * si[, mean(n_al > 0 & n_ident == n_post)],
                      100 * si[n_al > 0, mean(n_ident == n_post)], format(nrow(ip), big.mark = ","), 100 * ip[, mean(idf)]))
    for (rule in c("LENIENT", "STRICT")) {
      keep <- if (rule == "LENIENT") si[n_al > 0] else si[n_al > 0 & n_ident == n_post]
      sc <- unique(ip[!is.na(class), .(pre, tbar_id, class)])[keep[, .(pre, tbar_id)], on = .(pre, tbar_id), nomatch = 0L]
      tot <- keep[, c(list(n_all = .N), lapply(.SD, sum)), by = .(pre, comp), .SDcols = unname(RD)]
      x <- keep[sc, on = .(pre, tbar_id), nomatch = 0L]
      cl <- x[, c(list(n_c = .N), lapply(.SD, sum)), by = .(pre, comp, class), .SDcols = unname(RD)]
      cl <- tot[cl, on = .(pre, comp)]
      for (r in names(RD)) { v <- RD[[r]]
        cl[, (paste0("O_", r)) := get(paste0("i.", v))]
        cl[, (paste0("E_", r)) := n_c * (get(v) - get(paste0("i.", v))) / (n_all - n_c)] }
      cl[, `:=`(n_other = n_all - n_c, pre_class = mp$al_class[match(pre, mp$id)])]
      E <- cl[!is.na(pre_class) & n_c >= MIN_SITES_C & n_other >= MIN_OTHER]
      E[, k := .N, by = .(pre_class, comp, class)]; E <- E[k >= MIN_NEURONS]
      S <- E[, boot_pair_al(.SD), by = .(pre_class, comp, class)][, `:=`(dataset = ds, rule = rule)]
      out[[paste(ds, rule)]] <- S
    }
  }
  R <- rbindlist(out)
  fwrite(R, file.path(D, "connection_load_al_rules_summary.csv"))
  rn <- R[pre_class == "uniglomerular PNs" & comp == "dendrite" & class == "olfactory RNs"]
  for (i in seq_len(nrow(rn))) L <- c(L, with(rn[i], sprintf("%s %s uPN dendrite -> ORN (%d PNs, %d sites): load_250 %.2f [%.2f-%.2f]; <= 0.2 um %.2f [%.2f-%.2f]; 0.2-1 um %.2f [%.2f-%.2f]; > 1 um %.2f [%.2f-%.2f].",
    rule, toupper(dataset), n_neurons, n_sites, fold_total, lo_total, hi_total, fold_b1, lo_b1, hi_b1, fold_b2, lo_b2, hi_b2, fold_b3, lo_b3, hi_b3)))
  for (rule_ in c("LENIENT", "STRICT")) {
    w <- dcast(R[rule == rule_], pre_class + comp + class ~ dataset, value.var = c("fold_b1", "fold_b2", "fold_b3", "fold_total"))
    w <- w[complete.cases(w)]
    lg <- rbindlist(lapply(c("b1", "b2", "b3"), function(b) w[, .(band = b, f = log2(get(paste0("fold_", b, "_fafb"))), g = log2(get(paste0("fold_", b, "_banc"))))]))
    per <- lg[, .(rho = stats::cor(f, g, method = "spearman"), mad = mean(abs(f - g))), by = band]
    L <- c(L, sprintf("%s FAFB-BANC agreement over %d class pairs passing in both: Spearman of log2 fold over pairs x bands %.2f; per band %s; mean |log2 FAFB - log2 BANC| %.3f; load_250 Spearman %.2f.",
      rule_, nrow(w), stats::cor(lg$f, lg$g, method = "spearman"), paste(per[, sprintf("%s %.2f (|diff| %.3f)", band, rho, mad)], collapse = ", "),
      lg[, mean(abs(f - g))], stats::cor(log2(w$fold_total_fafb), log2(w$fold_total_banc), method = "spearman")))
  }
  # same pairs under both rules (the pairs passing in both datasets under STRICT), so the comparison is not a composition effect
  ws <- dcast(R, pre_class + comp + class ~ dataset + rule, value.var = c("fold_b1", "fold_b2", "fold_b3"))
  ws <- ws[complete.cases(ws)]
  for (rule_ in c("LENIENT", "STRICT")) {
    lg <- rbindlist(lapply(c("b1", "b2", "b3"), function(b) ws[, .(f = log2(get(sprintf("fold_%s_fafb_%s", b, rule_))), g = log2(get(sprintf("fold_%s_banc_%s", b, rule_))))]))
    L <- c(L, sprintf("Matched set (%d pairs passing in both datasets under both rules), %s: Spearman %.2f, mean |log2 diff| %.3f.", nrow(ws), rule_,
                      stats::cor(lg$f, lg$g, method = "spearman"), lg[, mean(abs(f - g))]))
  }
  writeLines(L, file.path(D, "connection_load_al_rules_stats.txt")); message(paste(L, collapse = "\n"))
  quit(save = "no")
}
stop("stage must be alcohort, alanalyse or alrules")
