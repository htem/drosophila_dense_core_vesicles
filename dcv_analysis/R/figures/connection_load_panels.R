# =============================================================================
# Figure 3 panels. Row 3 g and h (9/28 each) and three S12 panels, written to figures/figure_3/links/.
#   MAIN g (9/28)  cell_dcv_v3_partner_exemplar_combined   one presynaptic cell type chosen by the stated rule
#                  (data/derived/connection_load/connection_load_exemplar.csv): its connection loads (load_250, mean over a
#                  connection's T-bar sites) to each partner cell type, every neuron, left vs right, FAFB and BANC
#   (h, removed 2026-11-10) cell_dcv_v3_partner_distribution_combined: superseded by cell_dcv_v4_partner_lr_pairs_combined
#   (off page)     cell_dcv_v3_partner_summary_combined    share of testable DCV-rich cell types whose within-compartment
#                  partner profile is reproducible (within type, + left-right, + FAFB-BANC), and the share of large
#                  X->Y vs X->Z contrasts that are axon-dendrite splits
#   S11            cell_dcv_v3_partner_sensitivity_combined  how the answer moves with lambda (250/500/1000 nm), the 1 um count
#                  and the 0.2 um count
#                  cell_dcv_v3_partner_lr_combined         left-right agreement vs flat null and ceilings
#                  cell_dcv_v3_partner_band_split_combined where the load differences of reproducible preferences come
#                  from: <= 0.2 um, 0.2-1 um, > 1 um from the T-bar
# Saved at house_w(cols / 28 * PAGE_W); legend numbers in each panel's _stats.txt.
#   /usr/local/bin/Rscript R/figures/connection_load_panels.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
if (!exists("write_stat_sidecar")) source("R/startup/stats_sidecar.R")
# F3R_CONN_ONLY=<stem>: re-save only that stem (and its sidecar); the other panels are built but not written
if (nzchar(Sys.getenv("F3R_CONN_ONLY"))) local({
  only <- Sys.getenv("F3R_CONN_ONLY"); sp0 <- save_panel; ws0 <- write_stat_sidecar
  assign("save_panel", function(p, name, ...) if (name == only) sp0(p, name, ...) else invisible(NULL), envir = globalenv())
  assign("write_stat_sidecar", function(path, ...) if (basename(path) == only) ws0(path, ...) else invisible(NULL), envir = globalenv())
})
FIG <- "figure_3"; PAGE_W <- 6.85; S <- 0.625
slot_w <- function(cols) house_w(cols / 28 * PAGE_W)
ROW_H <- 2.05 / S
STUB <- function(name) file.path("figures", FIG, "links", name)
D <- "data/derived/connection_load"
CF <- paper_col("fafb"); CB <- paper_col("banc"); DSC <- c(FAFB = CF, BANC = CB)
CK <- paper_col("dark_grey"); CL <- paper_col("line_grey"); CM <- paper_col("mid_grey")
CAX <- paper_col("axon"); CDE <- paper_col("dendrite")
NOGRID <- theme(panel.grid = element_blank())
CMARK <- house_col("mark"); CMARKD <- house_col("mark_dark"); CINK <- house_col("ink"); CCTX <- house_col("context")
DSL <- c(fafb = "FAFB", banc = "BANC")
pool <- function(x) sub("_[a-z]$", "", x)
co <- fread("data/derived/presynapse/presyn_pools_cohort.csv", colClasses = c(id = "character"))[dcv_rich_type == TRUE]
co[, fafb_type := pool(fafb_cell_type)]
st <- readLines(file.path(D, "connection_load_stats.txt"))

# ---- g: exemplar -------------------------------------------------------------------------------------------------------
ex <- fread(file.path(D, "connection_load_exemplar.csv"))
# The coordinator's rule (eligible in connection_load_exemplar.csv) ranks by de-noised fold and picks LHPV6q1, one neuron per side
# in each dataset, so "left vs right copies" is one neuron against one. MIN_SIDE 1 (ASB: "i don't think we should use a threshold for
# inclusion"; MIN_SIDE_OLD 3 would pick EPG): the literal rule's pick (FMRFa-expressing LHPV6q1), its n stated in the sidecar.
MIN_SIDE <- 1L; MIN_SIDE_OLD <- 3L
ex[, eligible_panel := eligible %in% TRUE & f_left >= MIN_SIDE & f_right >= MIN_SIDE & b_left >= MIN_SIDE & b_right >= MIN_SIDE]
X_literal <- ex[eligible %in% TRUE][order(-f_fold)]$cell_type[1]
X <- Sys.getenv("F3R_CONN_EXEMPLAR", ex[eligible_panel == TRUE][order(-f_fold)]$cell_type[1])
exr <- ex[cell_type == X]
cn <- rbindlist(lapply(c("fafb", "banc"), function(ds) {
  C <- fread(file.path(D, sprintf("connection_load_connections_%s.csv.gz", ds)), colClasses = c(pre = "character"))
  N <- fread(file.path(D, sprintf("connection_load_neuron_comp_%s.csv.gz", ds)), colClasses = c(pre = "character"))[, .(pre, comp, mu = mean_l250)]
  cods <- co[dataset == ds]; tk <- if (ds == "fafb") cods$cell_type else cods$fafb_type
  ids <- cods$id[tk %in% X]
  x <- C[pre %in% ids & comp %in% c("axon", "dendrite"), .(pre, comp, key, n_sites, l250)]
  x <- N[x, on = .(pre, comp)][, `:=`(dataset = DSL[ds], side = cods$side[match(pre, cods$id)], level = paste(comp, key, sep = ":"))]
  x
}))
cn[, rel := l250 / mu]
# levels drawn: chosen BLIND TO LOAD -- the 8 partner levels with the most T-bar sites summed over both datasets among those
# reached by >= 2 neurons in each -- then ordered by the FAFB median. Selecting extremes by FAFB would make BANC look
# like a failed replication by regression to the mean (it did, for LHPV6q1 over 208 levels).
lv <- cn[, .(n = uniqueN(pre), med = median(rel), sites = sum(n_sites)), by = .(dataset, level)]
kw_ <- dcast(lv[n >= 2], level ~ dataset, value.var = c("med", "sites"))
keep <- kw_[complete.cases(kw_)][, tot := sites_FAFB + sites_BANC][order(-tot)][seq_len(min(.N, 8))]
setnames(keep, c("med_FAFB", "med_BANC"), c("FAFB", "BANC"))
keep <- keep[order(-FAFB)]
g <- cn[level %in% keep$level]
g[, compartment := factor(comp, levels = c("axon", "dendrite"))]
g[, partner := factor(key, levels = rev(unique(sub("^(axon|dendrite):", "", keep$level))))]
# merged-type names on one short line: "WED080,WED083,WED084,WED087" -> "WED080/083/084/087"
.short <- function(v) { v <- gsub(",", "/", v); while (any(grepl("\\b([A-Za-z]+)([0-9]+)((/[0-9]+)*)/\\1([0-9]+)\\b", v, perl = TRUE)))
  v <- gsub("\\b([A-Za-z]+)([0-9]+)((/[0-9]+)*)/\\1([0-9]+)\\b", "\\1\\2\\3/\\5", v, perl = TRUE); v }
levels(g$partner) <- .short(levels(g$partner))
g[, dataset := factor(dataset, levels = DSL)]; g[, side := factor(side, levels = c("left", "right"))]
gm <- g[, .(med = median(rel)), by = .(dataset, compartment, partner)]
XL <- c(1 / 3, 3); n_squish <- g[rel < XL[1] | rel > XL[2], .N]
# house log ticks on the bottom facet row only (the x axis is drawn there; ticks in the axon row would float)
# (the bottom row present: LHPV6q1 has axon levels only, and a tick layer in an empty dendrite row breaks the facet layout)
LT_G <- logticks_paper("b"); LT_G$data <- data.frame(compartment = factor(tail(levels(droplevels(g$compartment)), 1), levels = levels(g$compartment)))
pg <- ggplot(g, aes(rel, partner)) + theme_house(legend = "bottom") +
  geom_vline(xintercept = 1, colour = house_col("ref"), linewidth = 0.3) +
  geom_point(aes(shape = side, colour = dataset), size = 0.9, stroke = 0.35, position = position_jitter(height = 0.18, width = 0, seed = 3)) +
  geom_point(data = gm, aes(med, partner), shape = 124, size = 3, colour = CINK) +
  facet_grid(compartment ~ dataset, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = DSC, guide = "none") +
  scale_shape_manual(values = c(left = 16, right = 1), name = NULL, drop = FALSE) +
  scale_x_log10(limits = XL, breaks = c(0.5, 1, 2), labels = c("0.5", "1", "2"), oob = scales::squish) + LT_G +
  labs(title = sprintf("%s loads some partner types with DCVs more than others", X),
       subtitle = if (X == "EPG") "EPG (compass neurons)" else X,
       x = "DCV load / neuron mean", y = NULL) + NOGRID +
  theme(strip.text.y = element_text(size = pt_theme(HOUSE_PT$title), face = "plain", angle = 0, hjust = 0, vjust = 0.5),
        strip.text.x = element_text(size = pt_theme(HOUSE_PT$title), face = "plain"))   # plain strips (ASB 2026-11-12; final pass 2026-11-14)
# S12 fix (coordinator 2026-11-12): with one compartment drawn (LHPV6q1: axon only) the lone row strip floated at the right
# edge; drop it and name the compartment in the heading instead.
ONE_COMP <- nlevels(droplevels(g$compartment)) == 1L
if (ONE_COMP) pg <- pg + theme(strip.text.y = element_blank(), strip.background.y = element_blank())
# the page version keeps ONE heading line naming whose partners these are (coordinator, 2026-11-09); keep_plot_labels()
# stops save_panel() from stripping it. The method text lives in the legend and _stats.txt.
# S12 aesthetic review (ASB 2026-11-11): the heading in words, no arrow, set in from the panel letter; 11/28 (was 9/28) to fill
# the S12 cell that the empty quarter-column beside it used to waste.
GHEAD <- if (X == "EPG") "Partner cell types of EPG (compass neurons)" else sprintf("Partner cell types of %s", X)
if (ONE_COMP) GHEAD <- sprintf("%s, %s", GHEAD, levels(droplevels(g$compartment)))   # "Partner cell types of LHPV6q1, axon"
pg_main <- keep_plot_labels(pg + labs(title = GHEAD, subtitle = NULL) +
  theme(plot.title.position = "plot", plot.title = element_text(size = pt_theme(HOUSE_PT$text), face = "plain", hjust = 0, margin = margin(0, 0, 3, 10))))  # ASB 2026-11-09: no bold title
save_panel(pg, "cell_dcv_v3_partner_exemplar_combined", slot_w(11), 1.90 / S, fig = FIG, h_main = 1.90 / S,   # 1.90 in on S12 (was ROW_H, 2.05)
           p_main = pg_main, axis_one_line = TRUE)
write_stat_sidecar(STUB("cell_dcv_v3_partner_exemplar_combined"), sprintf("Figure S11: partner-loading exemplar %s", X), c(
  "Rule: FAFB within-compartment load_250 profile with KW q < 0.05 across copies, left-right q < 0.05, FAFB-BANC profile q < 0.05,",
  ">= 3 partner levels, left and right copies in both datasets; ranked by de-noised p10-p90 fold. Source: data/derived/connection_load/connection_load_exemplar.csv.",
  sprintf("%s: FAFB %d neurons (L %d, R %d), de-noised fold %.2f, KW q %s, L-R rho %.2f (q %s); BANC %s neurons, L-R rho %s; FAFB-BANC profile rho %.2f over %d levels (q %s).",
          X, exr$f_n, exr$f_left, exr$f_right, exr$f_fold, formatC(exr$f_kw_q, format = "g", digits = 2), exr$f_rho_lr, formatC(exr$f_lr_q, format = "g", digits = 2),
          exr$b_n, ifelse(is.finite(exr$b_rho_lr), sprintf("%.2f", exr$b_rho_lr), "NA"), exr$rho_fb, exr$n_shared, formatC(exr$q_fb, format = "g", digits = 2)),
  sprintf("No neuron floor (ASB 2026-11-11): the panel shows the literal rule's pick, %s (FAFB L %d / R %d, BANC L %d / R %d neurons). With the old >= %d neurons per side in both datasets the pick was %s.",
          X_literal, exr$f_left, exr$f_right, exr$b_left, exr$b_right, MIN_SIDE_OLD,
          ex[eligible %in% TRUE & f_left >= MIN_SIDE_OLD & f_right >= MIN_SIDE_OLD & b_left >= MIN_SIDE_OLD & b_right >= MIN_SIDE_OLD][order(-f_fold)]$cell_type[1]),
  sprintf("Levels drawn: %d, chosen blind to load (most T-bar sites summed over both datasets, reached by >= 2 neurons in each), ordered by FAFB median.", nrow(keep)),
  sprintf("Spearman of the drawn levels' FAFB vs BANC medians: %.2f. Points outside 1/3-3 drawn at the axis edge: %d.", suppressWarnings(cor(keep$FAFB, keep$BANC, method = "spearman")), n_squish)),
  table = as.data.frame(lv[level %in% keep$level]))

# ---- h: CNS summary ------------------------------------------------------------------------------------------------------
fu <- fread(file.path(D, "connection_load_sensitivity.csv"))[measure == "l250" & arm == "within"]
sp <- fread(file.path(D, "connection_load_split_by_type.csv.gz"))
h1 <- rbindlist(lapply(seq_len(nrow(fu)), function(i) { r <- fu[i]
  data.table(dataset = DSL[r$dataset], stage = c("within type", "+ left-right", "+ FAFB-BANC"),
             share = c(r$kw, r$kw_lr, r$kw_lr_fb) / r$testable, n = c(r$kw, r$kw_lr, r$kw_lr_fb), N = r$testable) }))
h1[, stage := factor(stage, levels = rev(c("within type", "+ left-right", "+ FAFB-BANC")))][, dataset := factor(dataset, levels = rev(DSL))]
ph1 <- ggplot(h1, aes(share, stage, fill = dataset)) + theme_house(legend = "none") +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, orientation = "y") +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), hjust = -0.25, size = pt_size(5), family = "Helvetica", colour = CK) +
  scale_fill_manual(values = DSC) + scale_x_continuous(labels = function(x) formatC(100 * x, format = "f", digits = 1), expand = expansion(mult = c(0, 0.18))) +
  # direct dataset labels inside the top pair of bars (coordinator 2026-11-09: h had no dataset key)
  geom_text(data = h1[stage == "within type"], aes(x = 0, label = dataset), position = position_dodge(width = 0.8),
            hjust = -0.12, size = pt_size(5), family = "Helvetica", fontface = "bold", colour = "white") +
  labs(y = NULL, x = "reproducible types (%)") + NOGRID   # 27-char "reproducible cell types (%)" exceeds save_panel's hard run for this slot (wraps); 22 fits
h2 <- sp[X_reproducible_whole == TRUE, .(n = .N), by = .(dataset, kind)][, share := n / sum(n), by = dataset]
h2[, dataset := factor(DSL[dataset], levels = rev(DSL))]   # FAFB on top, as in the funnel above
h2[, kind := factor(c(`within-compartment` = "within compartment", `axon-dendrite split` = "axon / dendrite")[kind], levels = c("within compartment", "axon / dendrite"))]
ph2 <- ggplot(h2, aes(share, dataset, fill = kind)) + theme_house(legend = "bottom") +
  geom_col(width = 0.6, orientation = "y") + scale_fill_manual(values = c(`within compartment` = CMARK, `axon / dendrite` = CMARKD), name = NULL) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * share)), position = position_stack(vjust = 0.5, reverse = FALSE), size = pt_size(5), family = "Helvetica", colour = "white") +
  scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = expansion(mult = c(0, 0.02))) +
  guides(fill = guide_legend(nrow = 2)) + labs(y = NULL, x = "contrasts \u2265 1.5-fold") + NOGRID + theme(legend.key.size = unit(6, "pt"))
ph <- (ph1 / ph2) + plot_layout(heights = c(1.6, 1)) +
  plot_annotation(title = "Reproducible partner preferences in a minority of DCV-rich cell types",
                  subtitle = paste("Top: share of testable DCV-rich cell types whose within-compartment partner profile of connection load",
                    "(load_250) differs across partners consistently over copies (Kruskal-Wallis BH q < 0.05), also between hemispheres",
                    "(BH q < 0.05 against a flat-profile null), and also between connectomes (FAFB-BANC profile q < 0.05). Bottom:",
                    "type-level contrasts in types with a reproducible whole-neuron profile, classed by whether the compartment",
                    "each partner is contacted from explains the difference."))
save_panel(ph, "cell_dcv_v3_partner_summary_combined", slot_w(9), ROW_H * 1.05, fig = FIG, h_main = ROW_H * 1.05, axis_one_line = TRUE)
write_stat_sidecar(STUB("cell_dcv_v3_partner_summary_combined"), "Figure 3(h): CNS partner-loading summary",
  c(grep("^\\(funnel\\) dataset=(fafb|banc) measure=l250 arm=within|^\\(4\\) (fafb|banc) type-level|^\\(4\\) (fafb|banc) l250 neuron-level", st, value = TRUE)),
  table = as.data.frame(rbind(h1[, .(dataset, stage = gsub("\n", " ", stage), n, N, share)], h2[, .(dataset, stage = kind, n, N = NA, share)], fill = TRUE)))

# ---- S11: sensitivity --------------------------------------------------------------------------------------------------
se <- fread(file.path(D, "connection_load_sensitivity.csv"))
nt <- fread(file.path(D, "connection_load_neuron_tests.csv.gz"))
nsh <- nt[comp %in% c("axon", "dendrite"), .(v = mean(q < 0.05)), by = .(dataset, measure)][, metric := "neurons with a partner\npreference (q < 0.05)"]
tsh <- se[arm == "within", .(dataset, measure, v = kw_lr / testable)][, metric := "cell types reproducible\nwithin type + left-right"]
lre <- se[arm == "within", .(dataset, measure, v = lr_excess)][, metric := "left-right rho,\nexcess over null"]
cr <- fread(file.path(D, "connection_load_cross_dataset.csv"))[arm == "within", .(v = median(rho_fb), dataset = "fafb"), by = measure][, metric := "FAFB-BANC profile rho,\nmedian over types"]
ss <- rbind(nsh, tsh, lre, cr, use.names = TRUE)
ML <- c(l250 = "load, decay 250 nm", l500 = "load, decay 500 nm", l1000 = "load, decay 1000 nm", n1um = "count \u2264 1 \u00b5m", n200 = "count \u2264 0.2 \u00b5m")
ss[, measure := factor(ML[measure], levels = rev(ML))][, dataset := factor(DSL[dataset], levels = DSL)]
ps <- ggplot(ss, aes(v, measure, colour = dataset)) + theme_house(legend = "bottom") +
  geom_point(size = 1.6) + facet_wrap(~metric, nrow = 1, scales = "free_x") + scale_colour_manual(values = DSC, name = NULL) +
  geom_vline(xintercept = 0, colour = CL, linewidth = 0.3) +
  labs(title = "The partner preference is a perisynaptic property: it holds for every lambda and vanishes at the active zone",
       subtitle = paste("Within-compartment analysis. Load = mean over a connection's T-bar sites of sum exp(-d / lambda) over own NP-DCVs",
         "(256 nearest); counts within 1 um and 0.2 um of the site medoid. Neuron: permutation of the neuron's own site values among its",
         "sites (999), BH. Type: Kruskal-Wallis over copies and left-right Spearman against a flat-profile null, BH. FAFB-BANC is one joint value per measure."),
       x = NULL, y = NULL) + NOGRID
save_panel(ps, "cell_dcv_v3_partner_sensitivity_combined", house_w(PAGE_W), 2.4 / S, fig = FIG, h_main = 2.1 / S, axis_one_line = TRUE)
# NOT ON A PAGE (coordinator, 2026-11-09): its numbers go to the legend as text. Legend-ready lines from the same tables.
.f <- function(ds, m, col) { r <- se[dataset == ds & measure == m & arm == "within"]; r[[col]] }
.ns <- function(ds, m) 100 * nt[comp %in% c("axon", "dendrite") & dataset == ds & measure == m, mean(q < 0.05)]
.cr <- function(m) fread(file.path(D, "connection_load_cross_dataset.csv"))[arm == "within" & measure == m, median(rho_fb)]
MS <- c("l500", "l1000", "n1um")
sens_lines <- c(
  "NOT ON A PAGE -- legend-ready text (within-compartment analysis; order: decay 500 nm / decay 1000 nm / count within 1 um; load_250 in brackets):",
  sprintf("Neuron x compartments with a partner preference (permutation BH q < 0.05): FAFB %s%% [%.1f%%]; BANC %s%% [%.1f%%].",
          paste(sprintf("%.1f", sapply(MS, function(m) .ns("fafb", m))), collapse = " / "), .ns("fafb", "l250"),
          paste(sprintf("%.1f", sapply(MS, function(m) .ns("banc", m))), collapse = " / "), .ns("banc", "l250")),
  sprintf("Cell types reproducible within type and left-right: FAFB %s of %d [%d]; BANC %s of %d [%d].",
          paste(sapply(MS, function(m) .f("fafb", m, "kw_lr")), collapse = " / "), .f("fafb", "l250", "testable"), .f("fafb", "l250", "kw_lr"),
          paste(sapply(MS, function(m) .f("banc", m, "kw_lr")), collapse = " / "), .f("banc", "l250", "testable"), .f("banc", "l250", "kw_lr")),
  sprintf("Left-right profile rho, excess over the flat null: FAFB %s [%.3f]; BANC %s [%.3f].",
          paste(sprintf("%.3f", sapply(MS, function(m) .f("fafb", m, "lr_excess"))), collapse = " / "), .f("fafb", "l250", "lr_excess"),
          paste(sprintf("%.3f", sapply(MS, function(m) .f("banc", m, "lr_excess"))), collapse = " / "), .f("banc", "l250", "lr_excess")),
  sprintf("FAFB-BANC partner-profile rho, median over shared types: %s [%.3f].", paste(sprintf("%.3f", sapply(MS, .cr)), collapse = " / "), .cr("l250")),
  sprintf("At the active zone (count within 0.2 um): %.1f%% (FAFB) and %.1f%% (BANC) of neuron x compartments; %d and %d reproducible types; FAFB-BANC rho %.3f.",
          .ns("fafb", "n200"), .ns("banc", "n200"), .f("fafb", "n200", "kw_lr"), .f("banc", "n200", "kw_lr"), .cr("n200")),
  local({
    sh <- c(sapply(MS, function(m) .ns("fafb", m)), sapply(MS, function(m) .ns("banc", m)))
    ty <- c(sapply(MS, function(m) .f("fafb", m, "kw_lr")), sapply(MS, function(m) .f("banc", m, "kw_lr")))
    sprintf(paste0("Proposed legend sentence: The answer does not depend on the decay length. With a 500 or 1000 nm decay, or the count within 1 um, ",
                   "%.0f-%.0f%% of neuron x compartments prefer some partners (%s%% at 250 nm) and %d-%d cell types per dataset are reproducible left-right; ",
                   "the preference disappears when only NP-DCVs within 0.2 um of the T-bar are counted."),
            min(sh), max(sh), paste(unique(sprintf("%.0f", range(.ns("fafb", "l250"), .ns("banc", "l250")))), collapse = "-"), min(ty), max(ty))
  }))
write_stat_sidecar(STUB("cell_dcv_v3_partner_sensitivity_combined"), "S11 (text only): partner preference vs load definition", sens_lines, table = as.data.frame(ss))
message(paste(sens_lines, collapse = "\n"))

# ---- S11: left-right vs null and ceilings ---------------------------------------------------------------------------------
tt <- fread(file.path(D, "connection_load_type_targeting.csv.gz"))[measure == "l250" & type_key == "native" & is.finite(rho_lr)]
lo <- melt(tt[, .(dataset, arm, observed = rho_lr, `flat-profile null` = null_mean, `empirical-Bayes ceiling` = ceiling_eb, `pooled-profile ceiling` = ceiling_up)],
           id.vars = c("dataset", "arm"), variable.name = "what", value.name = "rho")[is.finite(rho)]
lo[, dataset := factor(DSL[dataset], levels = DSL)][, arm := factor(c(within = "within", whole = "whole")[arm], c("within", "whole"))]
lo[, what := factor(what, c("flat-profile null", "observed", "empirical-Bayes ceiling", "pooled-profile ceiling"))]
# 2026-11-10 (S12 row 4 narrowed to 9/24): short tick labels; the legend spells them out (flat-profile null, empirical-Bayes
# ceiling, pooled-profile ceiling)
levels(lo$what) <- c("null", "observed", "EB ceiling", "pooled ceiling")
pl <- ggplot(lo, aes(what, rho, colour = what)) + theme_house(legend = "none") + geom_hline(yintercept = 0, colour = CL, linewidth = 0.3) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3) + facet_grid(arm ~ dataset) +
  scale_colour_manual(values = c(CMARK, CINK, CMARKD, CMARKD)) + coord_cartesian(ylim = c(-1, 1)) +
  labs(title = "Copies of a cell type agree on which partners carry more DCVs, as far as the effect size allows",
       subtitle = paste("Per DCV-rich cell type with >= 5 partner levels reached from both sides: Spearman rho of left vs right profiles of",
         "connection load (load_250, over the neuron's own mean). Null: the same site counts with a flat profile; ceilings: every copy",
         "given the type's pooled profile (upper) or its copy-reproducible part (empirical Bayes); 200 draws each. Rows: within compartment; whole neuron."),
       x = NULL, y = "left-right rho of DCV load") + NOGRID + theme(axis.text.x = element_text(angle = 25, hjust = 1))
S11_H <- 2.4 / S   # one row height for the two S11 panels that share a row (lr 15/28 | band split 13/28)
save_panel(pl, "cell_dcv_v3_partner_lr_combined", house_w(9 / 24 * PAGE_W),   # 2026-11-10: S11 row 4 now EPG exemplar | lr | band split (8/9/7 of 24)
           3.0 / S, fig = FIG, h_main = S11_H, axis_one_line = TRUE)
write_stat_sidecar(STUB("cell_dcv_v3_partner_lr_combined"), "S11: left-right agreement of partner profiles",
                   grep("^\\(2\\) (fafb|banc) l250 (within|whole):", st, value = TRUE))

# ---- S11: band split ------------------------------------------------------------------------------------------------------
bs <- fread(file.path(D, "connection_load_band_split.csv.gz"))
bl <- melt(bs[, .(dataset, X, s1, s2, s3)], id.vars = c("dataset", "X"), variable.name = "band", value.name = "share")
bl[, band := factor(c(s1 = "\u2264 0.2 \u00b5m", s2 = "0.2\u20131 \u00b5m", s3 = "> 1 \u00b5m")[as.character(band)], c("\u2264 0.2 \u00b5m", "0.2\u20131 \u00b5m", "> 1 \u00b5m"))]
bl[, dataset := factor(DSL[dataset], levels = DSL)]
nb <- bs[, .(n = .N, types = uniqueN(X)), by = dataset][, dataset := factor(DSL[dataset], levels = DSL)]
pb <- ggplot(bl, aes(band, share, colour = dataset)) + theme_house(legend = "bottom") + geom_hline(yintercept = c(0, 1), colour = CL, linewidth = 0.3) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3, position = position_dodge(width = 0.75)) +
  scale_colour_manual(values = DSC, name = NULL) + coord_cartesian(ylim = c(-0.5, 1.5)) +
  labs(title = "The load differences of reproducible partner preferences come from perisynaptic DCVs",
       subtitle = paste0("Reproducible within-compartment profiles (load_250; KW and left-right q < 0.05): every pair of partner levels ",
         "differing >= 1.5-fold (FAFB ", nb[dataset == "FAFB"]$n, " contrasts in ", nb[dataset == "FAFB"]$types, " types; BANC ",
         nb[dataset == "BANC"]$n, " in ", nb[dataset == "BANC"]$types, "). Share of the load difference contributed by own NP-DCVs at each distance from the T-bar ",
         "medoid; the three sum to 1."), x = "DCV distance from the T-bar", y = "share of the DCV load difference") + NOGRID
save_panel(pb, "cell_dcv_v3_partner_band_split_combined", house_w(7 / 24 * PAGE_W), 2.6 / S, fig = FIG, h_main = S11_H, axis_one_line = TRUE)
write_stat_sidecar(STUB("cell_dcv_v3_partner_band_split_combined"), "S11: band split of reproducible partner-load differences",
                   grep("^\\(5\\)", st, value = TRUE))
message("connection_load panels written to figures/", FIG, "/links; exemplar ", X)

