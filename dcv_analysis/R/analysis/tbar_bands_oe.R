########################################################################
#### tbar_bands_oe.R -- observed / expected NP-DCV share per band:    ####
#### active zone, perisynaptic, extrasynaptic, on ONE volume baseline ####
#### (figure 3)                                                     ####
########################################################################
#
# For DCV-rich cell types: active-zone, perisynaptic and extrasynaptic enrichment of NP-DCVs, and their correlations.
#
# MEASURE (per neuron x compartment; R/process/tbar_bands_measure.R, O2). Each NP-DCV is binned by its distance d to the
# nearest own T-bar site (medoid): band 1 ACTIVE ZONE d <= 0.2 um, band 2 PERISYNAPTIC 0.2-1 um, band 3 EXTRASYNAPTIC
# > 1 um. The expected share of each band is that of points placed uniformly by VOLUME in the neuron's
# own SWC cable (truncated cones), same compartment, same soma exclusion, same sites.
#   O/E_b = (observed NP-DCVs in band b / observed in the compartment) / (expected share of band b).
#   1 = the band holds the NP-DCVs that uniform filling of the cytoplasm would put there. Because the shares sum to 1,
#   sum_b e_b O/E_b = 1: the three O/E values are not free, and a neuron enriched near its T-bars is depleted beyond 1 um
#   by construction. The AZ CONCENTRATION az_conc = O/E_az / O/E_peri asks the question the constraint does not answer:
#   within the <= 1 um pool, are NP-DCVs packed into the first 0.2 um beyond what its volume predicts?
# SENSITIVITIES (stats only): AZ cut 0.1 / 0.3 um (band 2 then starts there); nearest presynapse ROW instead of the T-bar
#   medoid; radius-free nulls len_disk (uniform per um of cable, spread over the local cross-section) and len_axis (per
#   um, on the skeleton axis).
# UNIT AND FILTERS. A scored neuron x compartment needs status ok, >= 20 NP-DCVs and >= 5 own T-bar sites in the
#   compartment, and >= 5 EXPECTED NP-DCVs in each band (n x expected share; otherwise the band is not estimable and
#   the extrasynaptic O/E is pinned near 1 by the constraint). Types: core group of presyn_pools_per_neuron.csv.gz (brain-intrinsic neurons of soma DCV-rich cell types,
#   >= 20 presynapse rows), >= 3 scored neurons; type value = median over neurons, 95% CI from 1,000 neuron bootstraps.
# REPRODUCIBILITY (as al_pn_load_ceiling.R): Spearman across types of type medians, left vs right (types with >= 2 scored
#   neurons per side) and FAFB vs BANC (BANC pooled by fafb_cell_type; >= 3 neurons each), against the IDENTITY null
#   (the reliability ceiling: side, or dataset, labels permuted among a type's neurons, so copies differ only by sampling;
#   BANC values rescaled by the ratio of dataset medians first) and the no-structure null (type labels permuted within a
#   copy). 1,000 permutations.
#
# Efferent neurons are excluded (R/startup/presyn_flow_rule.R): their own T-bars are incomplete.
# INPUTS  data/derived/tbar_bands/tbar_bands_{counts,meta,status}_{fafb,banc}.csv.gz (O2 jobs; R/process/tbar_bands_measure.R)
#         data/derived/presynapse/presyn_pools_per_neuron.csv.gz (R/analysis/presyn_two_pools.R): group, cell_type, fafb_cell_type, side
#         data/derived/presynapse/presyn_pools_er_by_type.csv (R/analysis/presyn_pools_enhancement.R): ER_near, for the ranking check
# OUTPUTS data/derived/tbar_bands/tbar_bands_per_neuron.csv.gz   neuron x comp (T-bar medoid, volume null): counts, shares,
#                                                              O/E, RSE of the expected share, every band and cut
#         data/derived/tbar_bands/tbar_bands_per_neuron_sens.csv.gz  the other site references / nulls, axon and arbour
#         data/derived/tbar_bands/tbar_bands_by_type.csv         dataset x comp x ref x null x band x type: median, CI, L/R
#         data/derived/tbar_bands/tbar_bands_correlations.csv    band pairs across types, Spearman + 95% type-bootstrap CI
#         data/derived/tbar_bands/tbar_bands_repro.csv           L-R and FAFB-BANC rho per band with both nulls
#         data/derived/tbar_bands/tbar_bands_stats.txt           every number of the report
#
#   Rscript R/analysis/tbar_bands_oe.R          (repo root; a few minutes)

suppressPackageStartupMessages({ library(data.table) })
source("R/startup/presyn_flow_rule.R")
set.seed(20261109)
DIR <- "data/derived/tbar_bands"
MIN_TYPE <- 1L; MIN_WITHIN <- 3L; MIN_TYPE_OLD <- 3L; MIN_OBS <- 20L; MIN_SITES <- 5L; MIN_EXP <- 5; B_BOOT <- 1000L; NPERM <- as.integer(Sys.getenv("F3R_NPERM", "1000"))
BANDS <- list(az = c("b0", "b1"), peri = c("b2", "b3"), extra = "b4", near = c("b0", "b1", "b2", "b3"),
              az100 = "b0", peri_az100 = c("b1", "b2", "b3"), az300 = c("b0", "b1", "b2"), peri_az300 = "b3")
MAIN <- c("az", "peri", "extra")
NAMED <- c("s-LNv", "l-LNv", "DN1a", "DN1pA", "EL", "EPG", "CB1508", "FB7J", "CB1215", "SMP540")
SIFA <- c("DNc01", "DNc02")
log_lines <- character(0)
say <- function(...) { s <- sprintf(...); log_lines <<- c(log_lines, s); message(s) }
q3 <- function(x) { x <- x[is.finite(x)]; sprintf("median %.2f [IQR %.2f-%.2f]", median(x), quantile(x, .25), quantile(x, .75)) }
sp <- function(x, y) { k <- is.finite(x) & is.finite(y); if (sum(k) < 5) return(NA_real_)
  suppressWarnings(stats::cor(x[k], y[k], method = "spearman")) }
say("tbar_bands_oe  Date: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

rd <- function(k) rbindlist(lapply(c("fafb", "banc"), function(ds) {
  f <- file.path(DIR, sprintf("tbar_bands_%s_%s.csv.gz", k, ds))
  if (!file.exists(f)) { warning("tbar_bands_oe: ", f, " ABSENT -- ", ds, " NOT ASSESSED", call. = FALSE); return(NULL) }
  x <- fread(f, colClasses = c(id = "character")); x[, dataset := ds]; x }), fill = TRUE)
cn <- rd("counts"); me <- rd("meta"); stt <- rd("status")
for (b in names(BANDS)) cn[, (b) := rowSums(.SD), .SDcols = BANDS[[b]]]
ob <- cn[src == "obs", c("dataset", "id", "comp", "ref", "n", names(BANDS)), with = FALSE]
ex <- cn[src != "obs", c("dataset", "id", "comp", "ref", "src", "n", names(BANDS)), with = FALSE]
m <- merge(ex, ob, by = c("dataset", "id", "comp", "ref"), suffixes = c("_e", "_o"))
setnames(m, "src", "null")
for (b in names(BANDS)) {
  pe <- m[[paste0(b, "_e")]] / m$n_e; po <- m[[paste0(b, "_o")]] / m$n_o
  m[, paste0("e_", b) := pe]; m[, paste0("o_", b) := po]
  m[, paste0("oe_", b) := ifelse(pe > 0, po / pe, NA_real_)]
  m[, paste0("rse_", b) := ifelse(pe > 0, sqrt((1 - pe) / (n_e * pe)), NA_real_)]
}
m[, oe_azconc := ifelse(oe_peri > 0, oe_az / oe_peri, NA_real_)]
m <- merge(m, me[, .(dataset, id, comp, cable_um, vol_um3, n_sites, r_med_nm, imp_frac)], by = c("dataset", "id", "comp"),
           all.x = TRUE)
pn <- fread(cmd = "gzip -dc data/derived/presynapse/presyn_pools_per_neuron.csv.gz", colClasses = c(id = "character"))
pn <- unique(pn[comp == "arbour", .(dataset, id, cell_type, fafb_cell_type, side, super_class, group, n_pre_rows)])
m <- merge(m, pn, by = c("dataset", "id"), all.x = TRUE)
# EFFERENT RULE (R/startup/presyn_flow_rule.R): T-bar bands are measured from the neuron's own T-bars, and an
# efferent neuron's axon leaves the dataset, so its own presynapses are incomplete -> efferents leave every table below.
.mx <- presyn_drop_efferent(as.data.frame(unique(m[, .(dataset, id, cell_type)])), what = "tbar_bands_oe")
say("%s", presyn_rule_line(.mx))
source("R/startup/skeleton_source.R")
for (.l in banc_volume_line("radius_tables")) say("%s", .l)
m <- m[!presyn_is_efferent(id, dataset)]
# skeleton use rule, per-cable scope: bands are volumes along the skeleton (BANC cell-body-only skeletons leave; counted after the efferent rule)
m <- skeleton_use_drop(m, "per_cable", what = "tbar_bands_oe"); say("%s", skeleton_use_line(m))
miss <- m[is.na(group), uniqueN(id)]
if (miss) warning(sprintf("tbar_bands_oe: %d measured neurons have no presyn_pools_per_neuron row (group NA) -- left out of type tables", miss),
                  call. = FALSE)
# EXPECTED-COUNT FLOOR (added after the first run): a neuron with very few T-bars has almost all of its volume beyond 1 um
# (FAFB neurosecretory cells: 5-10 brain sites, e_extra 0.99-0.999), so its extrasynaptic O/E is pinned near 1 by the
# sum-to-one constraint and its AZ / peri O/E rest on < 1 expected NP-DCV. A band is estimable only with >= MIN_EXP
# expected NP-DCVs (n x expected share), and a neuron x compartment is scored only when all three bands are.
m[, est_ok := n_o * e_az >= MIN_EXP & n_o * e_peri >= MIN_EXP & n_o * e_extra >= MIN_EXP]
m[, scored := n_o >= MIN_OBS & n_sites >= MIN_SITES & est_ok]
keepcols <- c("dataset", "id", "cell_type", "fafb_cell_type", "side", "super_class", "group", "comp", "ref", "null", "scored", "est_ok",
              "n_o", "n_e", "n_sites", "cable_um", "vol_um3", "r_med_nm", "imp_frac",
              unlist(lapply(names(BANDS), function(b) paste0(c("o_", "e_", "oe_", "rse_"), b))), "oe_azconc")
sig <- function(d) { d <- data.table::copy(d); for (v in names(d)) if (is.double(d[[v]])) data.table::set(d, j = v, value = signif(d[[v]], 4)); d }
fwrite(sig(m[ref == "site" & null == "vol", ..keepcols]), file.path(DIR, "tbar_bands_per_neuron.csv.gz"))
sens_cols <- c("dataset", "id", "cell_type", "group", "side", "comp", "ref", "null", "scored", "n_o", "n_e",
               paste0("e_", c(MAIN, "near")), paste0("oe_", c(MAIN, "near")), "oe_azconc")
fwrite(sig(m[!(ref == "site" & null == "vol") & comp %in% c("axon", "arbour"), ..sens_cols]),
       file.path(DIR, "tbar_bands_per_neuron_sens.csv.gz"))

# ----------------------------------------------------------------------------------------------------- cohort and QC
say("")
say("== COHORT (status table; cohort = presyn_pools_cohort.csv dcv_rich_type rows)")
for (ds in unique(stt$dataset)) {
  s <- stt[dataset == ds]
  say("  %s: %d cohort neurons; status %s", toupper(ds), nrow(s),
      paste(names(table(sub(":.*", "", s$status))), table(sub(":.*", "", s$status)), collapse = "; "))
  ok <- s[status == "ok"]
  say("     ok neurons: null draws per neuron %s; SWC nodes with imputed radius %s%%; run time per neuron %s s",
      q3(ok$n_draw), sprintf("%.1f [IQR %.1f-%.1f]", 100 * median(ok$imp_frac_nodes), 100 * quantile(ok$imp_frac_nodes, .25),
                            100 * quantile(ok$imp_frac_nodes, .75)), q3(ok$sec))
  for (cp in c("axon", "arbour")) {
    x <- m[dataset == ds & comp == cp & ref == "site" & null == "vol"]
    xs <- x[scored == TRUE]
    say("     %-6s scored (>= %d NP-DCVs, >= %d sites): %d of %d measured (core %d); expected per neuron %s (= %s x observed)",
        cp, MIN_OBS, MIN_SITES, nrow(xs), nrow(x), sum(xs$group == "core", na.rm = TRUE), q3(xs$n_e), q3(xs$n_e / xs$n_o))
    say("            relative SE of the expected share: AZ %s; peri %s; extra %s; share of scored with all three < 5%%: %.1f%%; AZ 0.1 um %s",
        q3(xs$rse_az), q3(xs$rse_peri), q3(xs$rse_extra),
        100 * mean(xs$rse_az < 0.05 & xs$rse_peri < 0.05 & xs$rse_extra < 0.05, na.rm = TRUE), q3(xs$rse_az100))
    say("            cable with imputed SWC radius %s%%", sprintf("%.1f", 100 * median(xs$imp_frac, na.rm = TRUE)))
    xe <- x[n_o >= MIN_OBS & n_sites >= MIN_SITES & est_ok == FALSE]
    say("            removed by the expected-count floor (< %g expected NP-DCVs in a band): %d (%s)", MIN_EXP, nrow(xe),
        paste(names(table(xe$group)), table(xe$group), collapse = ", "))
  }
}

# ------------------------------------------------------------------------------------------------------- per neuron
say("")
say("== PER NEURON, core, T-bar medoid, uniform-volume null: expected share (e) and O/E")
for (ds in unique(m$dataset)) for (cp in c("axon", "arbour")) {
  x <- m[dataset == ds & comp == cp & ref == "site" & null == "vol" & scored == TRUE & group == "core"]
  say("  %s %-6s n %d", toupper(ds), cp, nrow(x))
  for (b in c(MAIN, "near", "az100", "az300"))
    say("     %-6s e %s   O/E %s   > 1 in %.1f%%", b, q3(x[[paste0("e_", b)]]), q3(x[[paste0("oe_", b)]]),
        100 * mean(x[[paste0("oe_", b)]] > 1, na.rm = TRUE))
  say("     AZ concentration (O/E az / O/E peri) %s; > 1 in %.1f%%; AZ O/E = 0 (no NP-DCV within 0.2 um) in %d", q3(x$oe_azconc),
      100 * mean(x$oe_azconc > 1, na.rm = TRUE), sum(x$o_az == 0))
}

# ------------------------------------------------------------------------------------------------------------ types
by_type <- function(x, v, key = "cell_type", ci = FALSE) {
  x <- x[is.finite(get(v))]
  tt <- x[, .(n = .N, n_left = sum(side == "left"), n_right = sum(side == "right"),
             oe = stats::median(get(v)), frac_gt1 = mean(get(v) > 1),
             oe_left = if (sum(side == "left") >= 2) stats::median(get(v)[side == "left"]) else NA_real_,
             oe_right = if (sum(side == "right") >= 2) stats::median(get(v)[side == "right"]) else NA_real_),
         by = c(key, "group")]
  tt[, `:=`(oe_lo = NA_real_, oe_hi = NA_real_)]
  if (ci) {
    sp_ <- split(x[[v]], paste(x[[key]], x$group, sep = "\r"))
    k <- paste(tt[[key]], tt$group, sep = "\r")
    cc <- t(vapply(k, function(kk) { w <- sp_[[kk]]
      if (length(w) < 2L) return(c(NA_real_, NA_real_))      # CI needs >= 2 neurons; n = 1 types are drawn as a point
      r <- apply(matrix(w[sample.int(length(w), length(w) * B_BOOT, replace = TRUE)], nrow = B_BOOT), 1, stats::median)
      stats::quantile(r, c(0.025, 0.975), names = FALSE) }, numeric(2)))
    tt[, `:=`(oe_lo = cc[, 1], oe_hi = cc[, 2])]
  }
  tt
}
BT <- list()
for (ds in unique(m$dataset)) for (cp in c("axon", "arbour", "dendrite")) for (rf in c("site", "row"))
  for (nl in c("vol", "len_disk", "len_axis")) {
    prim <- rf == "site" && nl == "vol"
    if (!prim && cp == "dendrite") next
    x <- m[dataset == ds & comp == cp & ref == rf & null == nl & scored == TRUE & !is.na(group)]
    if (!nrow(x)) next
    bl <- if (prim) c(names(BANDS), "azconc") else c(MAIN, "near", "azconc")
    for (b in bl) {
      tb <- by_type(x, paste0("oe_", b), ci = prim && cp %in% c("axon", "arbour") && b %in% c(MAIN, "near", "azconc"))
      tb[, `:=`(dataset = ds, comp = cp, ref = rf, null = nl, band = b)]
      BT[[length(BT) + 1L]] <- tb
    }
  }
bt <- rbindlist(BT, use.names = TRUE)
bt[, core := group == "core" & n >= MIN_TYPE]          # no type-size floor; n is carried for the size key
bt[, core_ge3 := group == "core" & n >= MIN_TYPE_OLD]  # a >= 3 floor, for the sensitivity lines
bt[, pct_core := { v <- oe[core]; vapply(oe, function(e) 100 * mean(v <= e), 0) }, by = .(dataset, comp, ref, null, band)]
fwrite(sig(bt), file.path(DIR, "tbar_bands_by_type.csv"))
P <- function(ds, cp, b, rf = "site", nl = "vol") bt[dataset == ds & comp == cp & band == b & ref == rf & null == nl]

say("")
say("== TYPES (core, >= %d scored neurons), T-bar medoid, uniform-volume null: type-median O/E", MIN_TYPE)
for (ds in unique(bt$dataset)) for (cp in c("axon", "arbour")) {
  x <- P(ds, cp, "az")[core == TRUE]
  say("  %s %-6s %d core types", toupper(ds), cp, nrow(x))
  for (b in c(MAIN, "near", "azconc", "az100", "az300")) {
    y <- P(ds, cp, b)[core == TRUE]
    say("     %-7s type medians %s; %.1f%% of types > 1; CI above 1: %s; CI below 1: %s", b, q3(y$oe), 100 * mean(y$oe > 1),
        if (all(is.na(y$oe_lo))) "n/a" else sum(y$oe_lo > 1, na.rm = TRUE), if (all(is.na(y$oe_hi))) "n/a" else sum(y$oe_hi < 1, na.rm = TRUE))
  }
}
say("")
say("== SENSITIVITY: type-median O/E by null and site reference (core types)")
for (ds in unique(bt$dataset)) for (cp in c("axon", "arbour")) for (b in c(MAIN, "azconc")) {
  ref0 <- P(ds, cp, b)[core == TRUE, .(cell_type, oe0 = oe)]
  s <- vapply(list(c("site", "len_disk"), c("site", "len_axis"), c("row", "vol")), function(v) {
    y <- merge(ref0, P(ds, cp, b, v[1], v[2])[core == TRUE, .(cell_type, oe)], by = "cell_type")
    sprintf("%s/%s median %.2f, rho vs primary %+.2f", v[1], v[2], median(y$oe, na.rm = TRUE), sp(y$oe0, y$oe)) }, "")
  say("  %s %-6s %-7s primary median %.2f | %s", toupper(ds), cp, b, median(ref0$oe0), paste(s, collapse = " | "))
}
for (ds in unique(bt$dataset)) for (cp in c("axon", "arbour")) {
  a1 <- merge(P(ds, cp, "az")[core == TRUE, .(cell_type, a = oe)], P(ds, cp, "az100")[core == TRUE, .(cell_type, b = oe)], by = "cell_type")
  a3 <- merge(P(ds, cp, "az")[core == TRUE, .(cell_type, a = oe)], P(ds, cp, "az300")[core == TRUE, .(cell_type, b = oe)], by = "cell_type")
  say("  %s %-6s AZ cut: 0.2 um median %.2f; 0.1 um median %.2f (rho %+.2f); 0.3 um median %.2f (rho %+.2f)", toupper(ds), cp,
      median(a1$a), median(a1$b, na.rm = TRUE), sp(a1$a, a1$b), median(a3$b, na.rm = TRUE), sp(a3$a, a3$b))
}

# ----------------------------------------------------------------------------------------- named, neurosecretory, SIFa
say("")
say("== NAMED TYPES (FAFB and BANC; BANC by fafb_cell_type where it is the cell type), type median [95%% CI], core percentile")
for (ds in unique(bt$dataset)) for (cp in c("axon", "arbour")) {
  say("  %s %s", toupper(ds), cp)
  for (v in c(NAMED, SIFA)) {
    z <- lapply(c(MAIN, "azconc"), function(b) P(ds, cp, b)[cell_type == v])
    if (!nrow(z[[1]])) { say("     %-8s not scored on %s", v, cp); next }
    say("     %-8s %-15s n %3d  AZ %5.2f [%5.2f, %5.2f] p%3.0f | peri %5.2f [%5.2f, %5.2f] p%3.0f | extra %5.2f [%5.2f, %5.2f] p%3.0f | AZ conc %5.2f p%3.0f",
        v, z[[1]]$group[1], z[[1]]$n[1], z[[1]]$oe[1], z[[1]]$oe_lo[1], z[[1]]$oe_hi[1], z[[1]]$pct_core[1],
        z[[2]]$oe[1], z[[2]]$oe_lo[1], z[[2]]$oe_hi[1], z[[2]]$pct_core[1], z[[3]]$oe[1], z[[3]]$oe_lo[1], z[[3]]$oe_hi[1],
        z[[3]]$pct_core[1], z[[4]]$oe[1], z[[4]]$pct_core[1])
  }
  for (g in c("neurosecretory", "descending", "motor")) {
    z <- lapply(MAIN, function(b) P(ds, cp, b)[group == g])
    if (!nrow(z[[1]])) next
    say("     group %-15s %3d types: median type O/E AZ %.2f, peri %.2f, extra %.2f", g, nrow(z[[1]]), median(z[[1]]$oe),
        median(z[[2]]$oe), median(z[[3]]$oe))
    if (g == "neurosecretory") for (i in seq_len(nrow(z[[1]]))) say("        %-15s n %2d  AZ %5.2f  peri %5.2f  extra %5.2f",
      z[[1]]$cell_type[i], z[[1]]$n[i], z[[1]]$oe[i], z[[2]]$oe[match(z[[1]]$cell_type[i], z[[2]]$cell_type)],
      z[[3]]$oe[match(z[[1]]$cell_type[i], z[[3]]$cell_type)])
  }
}

# ---------------------------------------------------------------------------------------- correlations between bands
boot_rho <- function(x, y, B = 2000L) {
  k <- is.finite(x) & is.finite(y); x <- x[k]; y <- y[k]; n <- length(x)
  r <- vapply(seq_len(B), function(i) { s <- sample.int(n, n, replace = TRUE); suppressWarnings(stats::cor(x[s], y[s], method = "spearman")) }, 0)
  c(rho = stats::cor(x, y, method = "spearman"), lo = stats::quantile(r, .025, names = FALSE),
    hi = stats::quantile(r, .975, names = FALSE), n = n,
    p = suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = FALSE)$p.value))
}
PAIRS <- list(c("az", "peri"), c("peri", "extra"), c("az", "extra"), c("azconc", "peri"), c("azconc", "extra"))
CR <- list()
say("")
say("== CORRELATIONS ACROSS CORE TYPES (Spearman of type-median O/E, 95%% CI from 2,000 type bootstraps)")
say("   Constraint: e_az O/E_az + e_peri O/E_peri + e_extra O/E_extra = 1 per neuron, so near-synaptic enrichment forces")
say("   extrasynaptic depletion; az_conc = O/E_az / O/E_peri is the AZ axis free of that constraint.")
for (ds in unique(bt$dataset)) for (cp in c("axon", "arbour")) {
  w <- Reduce(function(a, b) merge(a, b, by = "cell_type"), lapply(c(MAIN, "azconc"), function(b)
    setnames(P(ds, cp, b)[core == TRUE, .(cell_type, oe)], "oe", b)))
  for (pr in PAIRS) {
    r <- boot_rho(w[[pr[1]]], w[[pr[2]]])
    CR[[length(CR) + 1L]] <- data.table(dataset = ds, comp = cp, x = pr[1], y = pr[2], rho = r[["rho"]], lo = r[["lo"]],
                                        hi = r[["hi"]], n_types = r[["n"]], p = r[["p"]])
    say("  %s %-6s %-6s vs %-6s rho %+.2f [%+.2f, %+.2f], P = %.2g, %d types", toupper(ds), cp, pr[1], pr[2], r[["rho"]],
        r[["lo"]], r[["hi"]], r[["p"]], r[["n"]])
  }
}
# neuron-level within-type correlation (does the type axis hold within types?): Spearman of per-neuron values
# centred on the type median, core types
for (ds in unique(m$dataset)) for (cp in c("axon", "arbour")) {
  x <- m[dataset == ds & comp == cp & ref == "site" & null == "vol" & scored == TRUE & group == "core"]
  x <- x[, if (.N >= MIN_WITHIN) .SD, by = cell_type]     # within-type centring needs >= 3 neurons (neuron-level estimator)
  lg <- function(v) log(pmax(v, 1e-3))
  for (pr in PAIRS[1:3]) {
    a <- x[, lg(get(paste0("oe_", pr[1]))) - stats::median(lg(get(paste0("oe_", pr[1])))), by = cell_type]$V1
    b <- x[, lg(get(paste0("oe_", pr[2]))) - stats::median(lg(get(paste0("oe_", pr[2])))), by = cell_type]$V1
    say("  %s %-6s within-type (neurons, type-centred log O/E) %-5s vs %-5s rho %+.2f over %d neurons", toupper(ds), cp,
        pr[1], pr[2], sp(a, b), length(a))
  }
}
fwrite(rbindlist(CR), file.path(DIR, "tbar_bands_correlations.csv"))

# ---------------------------------------------------------------------------- reproducibility with reliability ceiling
med_by <- function(v, ty, cp) { o <- tapply(v, list(ty, cp), stats::median); o }
rho_lr <- function(v, ty, sd) {   # data.table GForce medians (fast inside the permutation loops)
  d <- data.table(v = v, ty = ty, sd = sd)[, .(m = median(v)), keyby = .(sd, ty)]   # bare median(): data.table GForce (same values, ~15x faster)
  w <- merge(d[sd == "left", .(ty, L = m)], d[sd == "right", .(ty, R = m)], by = "ty"); sp(w$L, w$R)
}
perm_within <- function(lab, grp) {   # labels shuffled within each group (vectorised: random order inside sorted blocks)
  pos <- order(grp); o <- lab; o[pos] <- lab[pos[order(grp[pos], stats::runif(length(lab)))]]; o }
RP <- list()
say("")
say("== REPRODUCIBILITY of each band's type ranking (Spearman of type medians) vs the identity null (reliability ceiling)")
say("   and the no-structure null; %d permutations each. L-R: core types with >= 1 scored neuron per side (lr2_: >= 2, the old floor).", NPERM)
for (cp in c("axon", "arbour")) for (b in c(MAIN, "near", "azconc")) {
  v <- paste0("oe_", b)
  for (ds in unique(m$dataset)) {
    x <- m[dataset == ds & comp == cp & ref == "site" & null == "vol" & scored == TRUE & group == "core" &
             side %in% c("left", "right") & is.finite(get(v))]
    x0 <- x
    for (ms in c(1L, 2L)) {      # >= 1 neuron a side (definitional; main) and >= 2 a side (sensitivity, "lr2_")
    ok <- x0[, .(nl = sum(side == "left"), nr = sum(side == "right")), by = cell_type][nl >= ms & nr >= ms]$cell_type
    x <- x0[cell_type %in% ok]
    obs <- rho_lr(x[[v]], x$cell_type, x$side)
    idn <- vapply(seq_len(NPERM), function(i) rho_lr(x[[v]], x$cell_type, perm_within(x$side, x$cell_type)), 0)
    nos <- vapply(seq_len(NPERM), function(i) { ty <- perm_within(x$cell_type, x$side); rho_lr(x[[v]], ty, x$side) }, 0)
    RP[[length(RP) + 1L]] <- data.table(comparison = paste0(if (ms == 1L) "lr_" else "lr2_", ds), comp = cp, band = b, n_types = length(ok), rho = obs,
      ceil_med = median(idn), ceil_lo = quantile(idn, .025), ceil_hi = quantile(idn, .975), p_le_ceiling = mean(idn <= obs),
      null_med = median(nos), null_hi = quantile(nos, .975), p_ge_null = (1 + sum(nos >= obs)) / (1 + NPERM))
    }
  }
  # FAFB vs BANC: BANC neurons pooled by fafb_cell_type; types with >= 3 scored core neurons in each dataset
  f <- m[dataset == "fafb" & comp == cp & ref == "site" & null == "vol" & scored == TRUE & group == "core" & is.finite(get(v)),
         .(key = cell_type, ds = "fafb", val = get(v))]
  g <- m[dataset == "banc" & comp == cp & ref == "site" & null == "vol" & scored == TRUE & group == "core" & is.finite(get(v)) &
           !is.na(fafb_cell_type) & fafb_cell_type != "", .(key = fafb_cell_type, ds = "banc", val = get(v))]
  if (nrow(f) && nrow(g)) {
    sc <- median(f$val[f$val > 0]) / median(g$val[g$val > 0]); g[, val := val * sc]
    for (mb in c(1L, MIN_TYPE_OLD)) {   # present in both (main) and >= 3 in both (sensitivity, "fafb_banc3")
    ok <- intersect(f[, .N, by = key][N >= mb]$key, g[, .N, by = key][N >= mb]$key)
    y <- rbind(f, g)[key %in% ok]
    rfb <- function(dsl, ky) rho_lr(y$val, ky, ifelse(dsl == "fafb", "left", "right"))   # same two-copy median machinery
    obs <- rfb(y$ds, y$key)
    idn <- vapply(seq_len(NPERM), function(i) rfb(perm_within(y$ds, y$key), y$key), 0)
    nos <- vapply(seq_len(NPERM), function(i) rfb(y$ds, perm_within(y$key, y$ds)), 0)
    RP[[length(RP) + 1L]] <- data.table(comparison = if (mb == 1L) "fafb_banc" else "fafb_banc3", comp = cp, band = b, n_types = length(ok), rho = obs,
      ceil_med = median(idn), ceil_lo = quantile(idn, .025), ceil_hi = quantile(idn, .975), p_le_ceiling = mean(idn <= obs),
      null_med = median(nos), null_hi = quantile(nos, .975), p_ge_null = (1 + sum(nos >= obs)) / (1 + NPERM))
    }
  }
}
rp <- rbindlist(RP)
fwrite(rp, file.path(DIR, "tbar_bands_repro.csv"))
for (i in seq_len(nrow(rp))) with(rp[i], say("  %-9s %-6s %-6s %3d types: rho %+.2f | ceiling %+.2f [%+.2f, %+.2f], P(ceiling <= obs) %.3f | no-structure %+.2f (97.5%% %+.2f), P %.3g",
  comparison, comp, band, n_types, rho, ceil_med, ceil_lo, ceil_hi, p_le_ceiling, null_med, null_hi, p_ge_null))

# ------------------------------------------------------------------------- check: existing ER_near vs (peri + AZ) O/E
say("")
say("== CHECK: type ranking of the presyn_pools ER_near (per um of cable, calibre-matched) vs the <= 1 um O/E here (band 1 + 2)")
er <- fread("data/derived/presynapse/presyn_pools_er_by_type.csv")
for (ds in unique(bt$dataset)) for (cp in c("axon", "arbour")) {
  a <- er[dataset == ds & comp == cp & metric == "ER_near" & group == "core" & n >= MIN_TYPE, .(cell_type, ER)]
  for (b in c("near", "peri", "az", "extra")) {
    y <- merge(a, P(ds, cp, b)[core == TRUE, .(cell_type, oe)], by = "cell_type")
    r <- suppressWarnings(stats::cor.test(y$ER, y$oe, method = "spearman", exact = FALSE))
    say("  %s %-6s ER_near vs O/E %-5s Spearman %+.3f (P = %.2g) over %d types", toupper(ds), cp, b, r$estimate, r$p.value, nrow(y))
  }
}
writeLines(log_lines, file.path(DIR, "tbar_bands_stats.txt"))
message("wrote ", file.path(DIR, "tbar_bands_stats.txt"))
