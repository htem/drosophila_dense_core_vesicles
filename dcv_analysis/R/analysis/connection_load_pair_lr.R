########################################################################
#### connection_load_pair_lr.R -- is a cell type's NP-DCV enrichment at its  ####
#### synapses onto ONE partner cell type the same on the left and    ####
#### the right? (figure 3h, ASB 2026-11-10)                          ####
########################################################################
# ASB 2026-11-10: "this needs to be robust for the same cell type pairs, left and right ... It might be the case that only
# a few cell types have cell type specific targeting. Minimum connection strength to downstream cell type of 5 synapses."
#
# Unit: a PAIR = presynaptic cell type X, compartment (axon or dendrite), partner cell type Y.
# Connection: one neuron of X onto Y within that compartment, >= 5 T-bar sites onto Y (each site holds >= 1 synapse onto Y,
#   so >= 5 synapses; connection_load_measure.R keeps only such connections).
# Value y (as R/analysis/connection_load_partner_load.R, `within` arm): log2(connection load_250 / the neuron x compartment's mean
#   load_250 over its identified-partner sites), i.e. how much more or less NP-DCV load this neuron puts at its synapses
#   onto Y than at its synapses onto its other partners in the same compartment.
# Side means: mL = mean y over X's LEFT neurons with a connection to Y; mR the same on the right. A pair is TESTABLE when
#   both sides have >= MIN_SIDE (2) such neurons (a size filter, set before looking: one neuron per side cannot show that a
#   preference is the cell type's); BH runs over testable pairs. Pairs with >= 1 per side are scored too and summarised.
# Statistic: S = min(|mL|, |mR|) if mL and mR share a sign, else 0 (large only when both sides agree).
# Null: Y labels shuffled among each neuron x compartment's own connections (the neuron's loads and its partner count are
#   kept), recomputing S for every pair: 999 permutations, then 99,999 for pairs at that floor. BH within dataset.
# Cell types: FAFB cell_type; BANC cell_type (native). DCV-rich types of data/derived/presynapse/presyn_pools_cohort.csv.
# NO POSITIONAL NULL, NO NEUROPIL CONTROL (ASB: network-level question).
# Run: Rscript R/analysis/connection_load_pair_lr.R   (laptop, ~3 min); F3R_PAIR_ARM=whole for the whole-neuron arm (_whole outputs)
# Out: data/derived/connection_load/connection_load_pair_lr_{fafb,banc}.csv.gz, data/derived/connection_load/connection_load_pair_lr_stats.txt
suppressPackageStartupMessages({ library(data.table) })
IN <- "data/derived/connection_load"; OUT <- IN
ARM <- Sys.getenv("F3R_PAIR_ARM", "within")   # within = axon/dendrite apart (primary); whole = whole-neuron mean, so axon-dendrite splits count
stopifnot(ARM %in% c("within", "whole"))
UNIT <- Sys.getenv("F3R_PAIR_UNIT", "type")   # type = cell type -> cell type; hemilineage = hemilineage -> hemilineage;
#   type_hl = cell type -> partner hemilineage (ASB 2026-11-10)
stopifnot(UNIT %in% c("type", "hemilineage", "type_hl"))
COHORT <- Sys.getenv("F3R_PAIR_COHORT", "dcvrich")   # dcvrich = DCV-rich cell types; plus_al = + every antennal-lobe neuron
stopifnot(COHORT %in% c("dcvrich", "plus_al"), COHORT == "dcvrich" || UNIT == "type")
SUF <- paste0(c(type = "", hemilineage = "_hl", type_hl = "_typehl")[[UNIT]], if (COHORT == "plus_al") "_al" else "",
              if (ARM == "within") "" else "_whole")
NPERM <- 999L; NPERM2 <- 99999L; ALPHA <- 0.05; MIN_SITES <- 5L; MIN_SIDE <- 1L; MIN_SIDE_OLD <- 2L   # no neuron floor beyond the definitional 1 a side (ASB 2026-11-11)
# weighted BH (Genovese et al. 2006): weights = min(neurons left, right), renormalised to mean 1
wbh <- function(p, w) { w <- w / mean(w); p.adjust(pmin(p / w, 1), "BH") }
STATS <- file.path(OUT, sprintf("connection_load_pair_lr%s_stats.txt", SUF))
cat(sprintf("connection_load_pair_lr.R  %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), file = STATS)
say <- function(...) { s <- sprintf(...); cat(s, "\n", sep = "", file = STATS, append = TRUE); message(s) }
co <- fread("data/derived/presynapse/presyn_pools_cohort.csv", colClasses = c(id = "character"))[dcv_rich_type == TRUE]
# Hemilineage unit: the presynaptic neuron's own hemilineage; the partner TYPE's majority hemilineage over the dataset's
# meta (FAFB fafb_783_meta, BANC banc_888_meta). "putative_primary" (unassigned primary neurons) and blanks are dropped.
# A neuron's connections onto types of one partner hemilineage are merged: load = site-weighted mean, sites summed (>= 5).
hl_maps <- function(ds) {
  M <- if (ds == "fafb") as.data.table(arrow::read_feather("data/fafb/fafb_783_meta.feather", col_select = c("fafb_783_id", "hemilineage", "cell_type")))[, .(id = as.character(fafb_783_id), hemilineage, cell_type)]
       else as.data.table(arrow::read_feather("data/banc/banc_888_meta.feather", col_select = c("banc_888_id", "hemilineage", "cell_type")))[, .(id = as.character(banc_888_id), hemilineage, cell_type)]
  M[!nzchar(hemilineage) | hemilineage %in% "putative_primary", hemilineage := NA]
  tl <- M[!is.na(hemilineage) & !is.na(cell_type), .N, by = .(cell_type, hemilineage)][order(-N)][, .SD[1], by = cell_type]
  list(neuron = setNames(M$hemilineage, M$id), type = setNames(tl$hemilineage, tl$cell_type))
}

pair_stat <- function(y, g, side, npair) {
  # mean y per pair and side -> S per pair
  gi <- as.integer(g)   # rows of rowsum() then follow the factor levels 1..nlevels (every level occurs)
  sL <- rowsum(cbind(y * (side == "left"), side == "left"), gi, reorder = TRUE)
  sR <- rowsum(cbind(y * (side == "right"), side == "right"), gi, reorder = TRUE)
  mL <- sL[, 1] / sL[, 2]; mR <- sR[, 1] / sR[, 2]
  list(mL = mL, mR = mR, S = ifelse(sign(mL) == sign(mR), pmin(abs(mL), abs(mR)), 0))
}

say("ARM = %s, UNIT = %s. Pair = presynaptic cell type (or hemilineage) x compartment x partner cell type (or hemilineage); connections >= %d T-bar sites (>= %d synapses); y = log2(connection load_250 / neuron x compartment mean); S = min(|mean left|, |mean right|) when the signs agree, else 0; null = partner labels shuffled within each neuron x compartment (%d, then %d for pairs with <= 5 stage-1 exceedances); testable = >= %d neuron(s) per side; BH within dataset over testable pairs, weighted by min(nL, nR).",
    ARM, UNIT, MIN_SITES, MIN_SITES, NPERM, NPERM2, MIN_SIDE)
for (ds in c("fafb", "banc")) {
  set.seed(20261110)
  C <- fread(file.path(IN, sprintf("connection_load_connections_%s.csv.gz", ds)), colClasses = c(pre = "character"))
  N <- fread(file.path(IN, sprintf("connection_load_neuron_comp_%s.csv.gz", ds)), colClasses = c(pre = "character"))
  cods <- co[dataset == ds]
  CPS <- if (ARM == "within") c("axon", "dendrite") else "whole"
  x <- C[comp %in% CPS & n_sites >= MIN_SITES & pre %in% cods$id, .(pre, comp, key, n_sites, L = l250)]
  x <- N[, .(pre, comp, mu = mean_l250)][x, on = .(pre, comp)][is.finite(mu) & mu > 0]
  x[, y := log2(pmax(L, 1e-3 * mu) / mu)]
  x[, `:=`(ptype = cods$cell_type[match(pre, cods$id)], side = cods$side[match(pre, cods$id)])]
  x <- x[side %in% c("left", "right") & !is.na(ptype) & nzchar(ptype)]
  if (COHORT == "plus_al") {
    # ASB 2026-11-10: "3h can include non-DCV rich neurons ... so that PN->RN cases come out". Every antennal-lobe neuron
    # (RN, PN, LN, centrifugal) NOT already in the DCV-rich cohort, from the antennal-lobe track's per-site loads
    # (data/cache/al_tbar_load/al_tbar_load_load_{sites,partners}_<ds>.csv.gz, the same load_250 and site medoids: on the 13 FAFB /
    # 9 BANC neurons in both, all 286 / 168 connections give identical loads). Compartment as R/analysis/al_glom_lr.R
    # (unlabelled: antennal-lobe sites dendrite, the rest axon). Neuron x compartment mean over identified-partner sites.
    st <- fread(sprintf("data/cache/al_tbar_load/al_tbar_load_load_sites_%s.csv.gz", ds), select = c("pre", "tbar_id", "comp", "neuropil", "load_250"),
                colClasses = list(character = c("pre", "tbar_id")))
    nn <- fread(sprintf("data/derived/al_tbar_load/o2_inputs/al_tbar_load_load_neurons_%s.csv", ds), colClasses = list(character = "id"))
    st <- merge(st[!pre %in% cods$id], nn[, .(pre = id, labelled, side, ptype = cell_type)], by = "pre")
    st[, comp := fifelse(labelled %in% TRUE & comp %in% c("axon", "dendrite", "pnl"), comp, fifelse(neuropil %in% "AL", "dendrite", "axon"))]
    st <- if (ARM == "whole") st[, comp := "whole"] else st[comp %in% c("axon", "dendrite")]
    pt <- unique(fread(sprintf("data/cache/al_tbar_load/al_tbar_load_load_partners_%s.csv.gz", ds), select = c("pre", "tbar_id", "post_type"),
                       colClasses = list(character = c("pre", "tbar_id")))[!is.na(post_type) & nzchar(post_type)])
    mu <- st[unique(pt[, .(pre, tbar_id)]), on = .(pre, tbar_id), nomatch = 0][, .(mu = mean(load_250)), by = .(pre, comp)]
    xa <- merge(pt, st, by = c("pre", "tbar_id"))[, .(n_sites = .N, L = mean(load_250), side = side[1], ptype = ptype[1]),
                                                   by = .(pre, comp, key = post_type)][n_sites >= MIN_SITES]
    xa <- mu[xa, on = .(pre, comp)][is.finite(mu) & mu > 0 & side %in% c("left", "right") & !is.na(ptype) & nzchar(ptype)]
    xa[, y := log2(pmax(L, 1e-3 * mu) / mu)]
    say("%s cohort plus antennal-lobe neurons: %d neurons, %d connections added to %d DCV-rich neurons, %d connections.",
        toupper(ds), uniqueN(xa$pre), nrow(xa), uniqueN(x$pre), nrow(x))
    x <- rbind(x, xa[, names(x), with = FALSE])
  }
  if (UNIT != "type") {
    hm <- hl_maps(ds); n0 <- nrow(x)
    if (UNIT == "hemilineage") x[, ptype := unname(hm$neuron[pre])]
    x[, key := unname(hm$type[key])]
    x <- x[!is.na(ptype) & !is.na(key)]
    say("%s hemilineage unit: %d of %d connections keep both hemilineages (%d source, %d partner hemilineages).", toupper(ds), nrow(x), n0, uniqueN(x$ptype), uniqueN(x$key))
    x <- x[, .(L = sum(L * n_sites) / sum(n_sites), n_sites = sum(n_sites), mu = mu[1], side = side[1], ptype = ptype[1]), by = .(pre, comp, key)]
    x[, y := log2(pmax(L, 1e-3 * mu) / mu)]
  }
  # testable pairs: >= 1 neuron with the connection on each side
  x[, pair := paste(ptype, comp, key, sep = "|")]
  ok <- x[, .(nL = uniqueN(pre[side == "left"]), nR = uniqueN(pre[side == "right"])), by = pair][nL >= 1 & nR >= 1]
  ok[, testable := nL >= MIN_SIDE & nR >= MIN_SIDE]
  x[, testable := pair %in% ok$pair]
  # permute within neuron x compartment over ALL its connections (testable or not), then score testable pairs
  setorder(x, pre, comp)
  x[, grp := .GRP, by = .(pre, comp)]
  g <- factor(x$pair); keep <- levels(g) %in% ok$pair
  obs <- pair_stat(x$y, g, x$side)
  ge <- numeric(nlevels(g))
  # population-level null (review 2026-11-10): left-right Spearman and sign agreement over the TESTABLE pairs under the same
  # shuffle, so the observed values are judged against it, not against 0 and 50%
  it <- levels(g) %in% ok[testable == TRUE, pair]
  rho_null <- sgn_null <- numeric(NPERM)
  for (b in seq_len(NPERM)) {
    yp <- x$y[order(x$grp, runif(nrow(x)))]
    ps <- pair_stat(yp, g, x$side)
    ge <- ge + (ps$S >= obs$S - 1e-12)
    rho_null[b] <- suppressWarnings(cor(ps$mL[it], ps$mR[it], method = "spearman")); sgn_null[b] <- mean(sign(ps$mL[it]) == sign(ps$mR[it]))
  }
  R <- data.table(pair = levels(g), mL = obs$mL, mR = obs$mR, S = obs$S, ge = ge, p = (1 + ge) / (NPERM + 1))[keep]
  stopifnot(all(is.finite(R$mL)), all(is.finite(R$mR)))
  # Stage 2: pairs near the stage-1 floor (<= 5 null exceedances; review 2026-11-10: refining only ge = 0 let pairs at
  # p = 0.002 miss q < 0.05 on resolution alone) get NPERM2 draws. Each neuron holds ONE connection of a given
  # pair, so under the within-neuron shuffle its value is a uniform draw from that neuron x compartment's own y values;
  # neurons are independent. Simulating that directly is the same null at 100x the resolution.
  cand <- R[ge <= 5 & S > 0]$pair
  if (length(cand)) {
    gv <- split(x$y, x$grp)
    xs <- x[pair %in% cand, .(pair, grp, side)]
    p2 <- vapply(split(xs, xs$pair)[cand], function(d) {
      dl <- d[side == "left"]; dr <- d[side == "right"]
      draw <- function(gs) Reduce(`+`, lapply(gs, function(k) { v <- gv[[as.character(k)]]; v[sample.int(length(v), NPERM2, TRUE)] })) / length(gs)
      a <- draw(dl$grp); b <- draw(dr$grp)
      s <- ifelse(sign(a) == sign(b), pmin(abs(a), abs(b)), 0)
      (1 + sum(s >= R[pair == d$pair[1]]$S - 1e-12)) / (NPERM2 + 1)
    }, numeric(1))
    R[match(cand, pair), p := p2]
  }
  say("%s: stage 1 %d permutations; stage 2 %d draws for the %d pairs with <= 5 stage-1 exceedances.", toupper(ds), NPERM, NPERM2, length(cand))
  R <- ok[R, on = "pair"]
  R[, c("cell_type", "comp", "partner") := tstrsplit(pair, "|", fixed = TRUE)]
  R[S == 0, p := 1]
  q1 <- p.adjust(R$p, "BH"); n1 <- sum(q1 < ALPHA)
  R[, q := NA_real_][testable == TRUE, q := wbh(p, pmin(nL, nR))]
  R[, q_ge2 := NA_real_][nL >= MIN_SIDE_OLD & nR >= MIN_SIDE_OLD, q_ge2 := p.adjust(p, "BH")]   # the old family (sensitivity)
  say("%s: q < %.2f, BH weighted by min(nL, nR) over all %d pairs: %d; old family (>= 2 a side, plain BH): %d of %d.", toupper(ds), ALPHA,
      R[testable == TRUE, .N], R[q < ALPHA, .N], R[q_ge2 < ALPHA, .N], R[!is.na(q_ge2), .N])
  say("%s: >= 1 neuron per side: %d pairs, q < %.2f (BH over them) %d.", toupper(ds), nrow(R), ALPHA, n1)
  R[, call := fifelse(!is.na(q) & q < ALPHA, fifelse(mL > 0, "enriched", "depleted"), "ns")]
  R[, `:=`(dataset = ds, fold_left = 2^mL, fold_right = 2^mR)]
  fwrite(R[, .(dataset, testable, cell_type, comp, partner, n_left = nL, n_right = nR, log2_left = mL, log2_right = mR, fold_left,
               fold_right, S, p, q, q_ge2, call)][order(q, -S)], file.path(OUT, sprintf("connection_load_pair_lr%s_%s.csv.gz", SUF, ds)))
  # summary
  R <- R[testable == TRUE]
  nt <- uniqueN(R$cell_type); sig <- R[q < ALPHA]
  rho <- suppressWarnings(cor(R$mL, R$mR, method = "spearman"))
  say("%s: %d testable pairs (>= %d neuron(s) per side) from %d DCV-rich cell types; Spearman left vs right over pairs %.2f (shuffle null %.3f +- %.3f; z = %.1f).",
      toupper(ds), nrow(R), MIN_SIDE, nt, rho, mean(rho_null), sd(rho_null), (rho - mean(rho_null)) / sd(rho_null))
  for (k in c(2L, 3L, 5L)) { rk <- R[nL >= k & nR >= k]
    say("%s: pairs with >= %d neurons per side: %d; Spearman left vs right %.2f.", toupper(ds), k, nrow(rk), suppressWarnings(cor(rk$mL, rk$mR, method = "spearman"))) }
  say("%s: pairs with q < %.2f: %d (%.1f%%; enriched %d, depleted %d), in %d of %d cell types (%.1f%%). ",
      toupper(ds), ALPHA, nrow(sig), 100 * nrow(sig) / nrow(R), sum(sig$call == "enriched"), sum(sig$call == "depleted"),
      uniqueN(sig$cell_type), nt, 100 * uniqueN(sig$cell_type) / nt
      )
  say("%s: sign agreement left-right over all testable pairs %.1f%% (shuffle null %.1f%% +- %.1f); over pairs with both |log2| >= log2(1.5): %.1f%% of %d.",
      toupper(ds), 100 * mean(sign(R$mL) == sign(R$mR)), 100 * mean(sgn_null), 100 * sd(sgn_null), 100 * R[abs(mL) >= log2(1.5) & abs(mR) >= log2(1.5), mean(sign(mL) == sign(mR))],
      R[abs(mL) >= log2(1.5) & abs(mR) >= log2(1.5), .N])
  top <- sig[order(-S)][seq_len(min(.N, 15))]
  if (nrow(top)) say("%s top pairs (cell type, compartment -> partner: fold left / right, q):\n%s", toupper(ds),
      paste(sprintf("  %s, %s -> %s: %.2f / %.2f, q = %.2g (n %d / %d)", top$cell_type, top$comp, top$partner, 2^top$mL, 2^top$mR,
                    top$q, top$nL, top$nR), collapse = "\n"))
}

# FAFB-BANC: do the left-right reproducible pairs of one dataset show the same sign in the other? BANC presynaptic and
# partner types are put on FAFB names through fafb_cell_type (it agrees with per-neuron FAFB matches; BANC cell_type does not), majority per BANC type;
# nerve-cord types with no FAFB name keep their own and only match themselves. Pairs that collapse onto one FAFB name are
# averaged.
A <- rbindlist(lapply(c("fafb", "banc"), function(ds) fread(file.path(OUT, sprintf("connection_load_pair_lr%s_%s.csv.gz", SUF, ds)))[testable == TRUE]))
if (UNIT == "type") {
  bm <- as.data.table(arrow::read_feather("data/banc/banc_888_meta.feather", col_select = c("cell_type", "fafb_cell_type")))
  bm <- bm[!is.na(cell_type) & !is.na(fafb_cell_type) & nzchar(fafb_cell_type), .N, by = .(cell_type, fafb_cell_type)][order(-N)][, .SD[1], by = cell_type]
  fmap <- setNames(sub("_[a-z]$", "", bm$fafb_cell_type), bm$cell_type)
  tofafb <- function(v) ifelse(v %in% names(fmap), unname(fmap[v]), v)
  A[dataset == "banc", `:=`(cell_type = tofafb(cell_type), partner = tofafb(partner))]
  A <- A[, .(log2_left = mean(log2_left), log2_right = mean(log2_right), q = min(q)), by = .(dataset, cell_type, comp, partner)]
}
W <- dcast(A, cell_type + comp + partner ~ dataset, value.var = c("log2_left", "log2_right", "q"))
W <- W[is.finite(log2_left_fafb) & is.finite(log2_left_banc)]
for (ds in c("fafb", "banc")) {
  o <- setdiff(c("fafb", "banc"), ds); s <- W[get(paste0("q_", ds)) < ALPHA]
  m_o <- (s[[paste0("log2_left_", o)]] + s[[paste0("log2_right_", o)]]) / 2; m_d <- (s[[paste0("log2_left_", ds)]] + s[[paste0("log2_right_", ds)]]) / 2
  say("FAFB-BANC: %s pairs with q < %.2f that are also testable in %s: %d; same sign there %d; also q < %.2f there %d.",
      toupper(ds), ALPHA, toupper(o), nrow(s), sum(sign(m_o) == sign(m_d)), ALPHA, sum(s[[paste0("q_", o)]] < ALPHA, na.rm = TRUE))
}
say("FAFB-BANC: pairs testable in both: %d; Spearman of left-right mean log2 fold %.2f.", nrow(W),
    suppressWarnings(cor((W$log2_left_fafb + W$log2_right_fafb) / 2, (W$log2_left_banc + W$log2_right_banc) / 2, method = "spearman")))
