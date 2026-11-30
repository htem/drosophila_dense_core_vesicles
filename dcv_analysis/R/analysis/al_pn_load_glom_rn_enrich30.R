#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_glom_rn_enrich30.R -- figure 3p restricted to glomeruli ####
#### with >= 30 PN -> RN T-bars in BOTH datasets                    ####
########################################################################
# Only glomeruli with at least 30 synapses onto receptor neurons: >= 30 PN -> RN T-bar sites (sides
# pooled) in both FAFB and BANC (17 glomeruli). Reads R/analysis/al_pn_load_glom_rn_enrich.R's per-glomerulus table
# (folds and CIs unchanged); recomputes counts and agreement on the filtered set.
# OUTPUT data/derived/al_glom_lr/glom_enrich/al_pn_load_glom_rn_enrich30_{set,summary,rho}.csv
suppressMessages(library(data.table)); set.seed(31)
E <- "data/derived/al_glom_lr/glom_enrich"; MIN30 <- 30L
gl <- fread(file.path(E, "al_pn_load_glom_rn_enrich_glom.csv"))
nb <- dcast(gl[side == "both" & band == "az"], glom ~ dataset, value.var = "n_rn")
G30 <- nb[fafb >= MIN30 & banc >= MIN30, glom]; stopifnot(length(G30) >= 12)
fwrite(data.table(glom = sort(G30), n_rn_fafb = nb[match(sort(G30), glom), fafb], n_rn_banc = nb[match(sort(G30), glom), banc]), file.path(E, "al_pn_load_glom_rn_enrich30_set.csv"))
g <- gl[side == "both" & glom %in% G30]
SU <- g[band %in% c("az", "peri", "peri_vol"), .(n = .N, enriched = sum(call == "enriched"), depleted = sum(call == "depleted"), median_fold = median(fold)), by = .(dataset, band)]
w <- dcast(g, glom + band ~ dataset, value.var = "call")
SU <- rbind(SU, w[band %in% c("az", "peri", "peri_vol"), .(dataset = "both", n = .N, enriched = sum(fafb == "enriched" & banc == "enriched"), depleted = sum(fafb == "depleted" & banc == "depleted"), median_fold = NA_real_), by = band])
sp <- function(a, b) suppressWarnings(stats::cor(a, b, method = "spearman", use = "complete.obs"))
test <- function(a, b) { ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]; o <- sp(a, b)
  nl <- replicate(10000, sp(a, sample(b))); ci <- stats::quantile(replicate(2000, { k <- sample(length(a), replace = TRUE); sp(a[k], b[k]) }), c(.025, .975), na.rm = TRUE, names = FALSE)
  data.table(rho = o, lo = ci[1], hi = ci[2], p_perm = (1 + sum(nl >= o)) / 10001, n = length(a)) }
lf <- function(x) log2(pmax(x, 1e-3))            # O = 0 folds enter the rank statistics as the lowest value
RH <- rbindlist(lapply(c("az", "peri", "peri_vol"), function(b) { x <- dcast(g[band == b], glom ~ dataset, value.var = "fold")
  out <- cbind(band = b, comparison = "fb_pooled", test(lf(x$fafb), lf(x$banc)))
  s <- gl[side %in% c("left", "right") & band == b & glom %in% G30]
  if (nrow(s)) { ws <- dcast(s, dataset + glom ~ side, value.var = "fold")
    for (ds in c("fafb", "banc")) out <- rbind(out, cbind(band = b, comparison = paste0("lr_", ds), test(lf(ws[dataset == ds, left]), lf(ws[dataset == ds, right])))) }
  out }))
fwrite(SU, file.path(E, "al_pn_load_glom_rn_enrich30_summary.csv")); fwrite(RH, file.path(E, "al_pn_load_glom_rn_enrich30_rho.csv"))
print(sort(G30)); print(SU); print(RH[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 2) else z)])
print(g[band == "az", .(glom, dataset, fold = round(fold, 2), lo = round(lo, 2), hi = round(hi, 2), call, O)][order(glom)])
