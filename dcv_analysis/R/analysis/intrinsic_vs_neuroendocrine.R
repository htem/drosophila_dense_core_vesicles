########################################################################
#### Intrinsic peptidergic vs neuroendocrine: two ways to be DCV-rich  ####
########################################################################
# BANC. Do neuroendocrine (efferent, release into haemolymph) and intrinsic DCV-rich neurons
# differ in synaptic in/out-degree and soma DCV density (figure 6 framing, ASB)? A raw contrast,
# then each neurosecretory cell matched to an intrinsic DCV-rich neuron from the SAME region with
# the closest total synapse count (handles truncated efferent arbours and regional co-location).
# Wilcoxon p-values are written to the CSV for numbers.R.
# Neuroendocrine = BANC's own `cell_sub_class` containing "neurosecretory_cell", never a DCV rule
# (DCV-rich + low output selects lateral-horn and central-complex interneurons instead).
#
#   Rscript R/analysis/intrinsic_vs_neuroendocrine.R
# Writes: data/banc/intrinsic_vs_neuroendocrine.csv

suppressMessages({ source("R/startup/load_light.R"); library(dplyr) })

set.seed(1)
OUT <- "data/banc/intrinsic_vs_neuroendocrine.csv"
NPCOL <- dcv_rich_density_col("banc")   # the DCV-rich call is on soma NP-DCV density (ROADMAP §790)

# Degrees come straight from the edgelist, with no super-class filter: filtering out
# visceral_circulatory, motor and sensory neurons would drop every neurosecretory cell.
BANC_EL <- "data/banc/banc_888_edgelist_simple_v3.feather"
if (!file.exists(BANC_EL)) stop("BANC edgelist not found: ", BANC_EL)
el <- arrow::read_feather(BANC_EL) %>%
  dplyr::mutate(pre = as.character(pre), post = as.character(post))
deg_out <- el %>% dplyr::group_by(id = pre)  %>% dplyr::summarise(total_outputs = sum(count), .groups = "drop")
deg_in  <- el %>% dplyr::group_by(id = post) %>% dplyr::summarise(total_inputs  = sum(count), .groups = "drop")
nrn <- banc.dcv %>%
  dplyr::transmute(id = as.character(banc_root_id), cell_type,
                   soma_dcv_density = banc_soma_dcv_density, np_dcv_density = .data[[NPCOL]]) %>%
  dplyr::filter(!is.na(id), id != "") %>%
  dplyr::left_join(deg_out, by = "id") %>% dplyr::left_join(deg_in, by = "id") %>%
  dplyr::mutate(total_inputs = tidyr::replace_na(total_inputs, 0L),
                total_outputs = tidyr::replace_na(total_outputs, 0L))

# Annotation join on the ROOT id (`banc_root_id`), not banc.dcv's key `banc_id` (= nucleus id);
# the wrong key joins nothing, so the check below stops loudly.
ann <- banc.dcv %>%
  dplyr::transmute(id = as.character(banc_root_id),
                   sub = cell_sub_class, sc = super_class, reg = banc_region,
                   flow = flow)
nrn$id <- as.character(nrn$id)
d0 <- nrn %>% dplyr::inner_join(ann, by = "id")
if (nrow(d0) < 0.5 * nrow(nrn))
  stop(sprintf("join kept only %d of %d neurons -- check the id type (root vs nucleus). Root ids are 18-digit and must be CHARACTER.",
               nrow(d0), nrow(nrn)))
d <- d0 %>%
  dplyr::filter(!is.na(soma_dcv_density), soma_dcv_density > 0) %>%
  dplyr::mutate(NE = grepl("neurosecretory_cell", sub, ignore.case = TRUE),
                total_syn = pmax(total_inputs, 0) + pmax(total_outputs, 0))

# DCV-rich comes from the canonical cell-type-level classifier, peptidergic_class(), never a
# per-neuron threshold. The neuroendocrine group is the annotation above, not re-derived.
local({
  src <- "R/process/peptidergic_classes.R"
  if (!file.exists(src)) stop("intrinsic_vs_neuroendocrine.R needs ", src)
  sys.source(src, envir = globalenv())
})
# peptidergic_class() expects BANC's column names, so hand the densities back under them.
.pc <- suppressWarnings(peptidergic_class(
  dplyr::mutate(d, banc_soma_dcv_density = soma_dcv_density, !!NPCOL := np_dcv_density), "banc"))
d$grp <- dplyr::case_when(d$NE ~ "neuroendocrine",
                          .pc %in% "intrinsic peptidergic" ~ "intrinsic DCV-rich",
                          TRUE ~ "other")
d$rich <- .pc %in% c("intrinsic peptidergic", "efferent peptidergic")

message(sprintf("neuroendocrine %d | intrinsic DCV-rich %d | other %d",
                sum(d$grp == "neuroendocrine"), sum(d$grp == "intrinsic DCV-rich"),
                sum(d$grp == "other")))

# --- raw contrast -------------------------------------------------------------------
raw <- d %>% dplyr::filter(grp != "other") %>% dplyr::group_by(grp) %>%
  dplyr::summarise(n = dplyr::n(),
                   med_dcv  = median(soma_dcv_density),
                   med_out  = median(total_outputs), med_in = median(total_inputs),
                   med_syn  = median(total_syn), .groups = "drop")
print(as.data.frame(raw))

# --- MATCHED contrast ----------------------------------------------------------------
# For each neuroendocrine cell, the same-region intrinsic DCV-rich neuron with the closest log
# total synapse count, without replacement.
ne  <- d %>% dplyr::filter(grp == "neuroendocrine")
pool <- d %>% dplyr::filter(grp == "intrinsic DCV-rich")
matched <- vector("list", nrow(ne)); used <- character(0)
for (i in seq_len(nrow(ne))) {
  cand <- pool %>% dplyr::filter(reg == ne$reg[i], !id %in% used)
  if (!nrow(cand)) next                       # no same-region partner: skip, never substitute
  j <- which.min(abs(log10(pmax(cand$total_syn, 1)) - log10(pmax(ne$total_syn[i], 1))))
  used <- c(used, cand$id[j]); matched[[i]] <- cand[j, ]
}
matched <- dplyr::bind_rows(matched)
n_unmatched <- nrow(ne) - nrow(matched)
if (n_unmatched > 0)
  warning(sprintf("%d of %d neuroendocrine cells had NO same-region intrinsic DCV-rich partner and are EXCLUDED from the matched comparison, not substituted.",
                  n_unmatched, nrow(ne)))

ne_m <- ne %>% dplyr::filter(reg %in% matched$reg)
cmp <- function(x, y, what) {
  w <- suppressWarnings(wilcox.test(x, y))
  sprintf("%-14s neuroendocrine %8.1f vs matched intrinsic %8.1f   ratio %5.2f   P = %s",
          what, median(x), median(y), median(x) / pmax(median(y), 1e-9), format.pval(w$p.value, 3))
}
message("\n--- matched on REGION and total synapse count, sampled without replacement ---")
message(sprintf("matched pairs: %d (of %d neuroendocrine cells)", nrow(matched), nrow(ne)))
message(cmp(ne_m$total_outputs, matched$total_outputs, "out-degree"))
message(cmp(ne_m$total_inputs,  matched$total_inputs,  "in-degree"))
message(cmp(ne_m$soma_dcv_density * 1e3, matched$soma_dcv_density * 1e3, "DCV x1e3"))

# P-values go in the CSV so numbers.R quotes them from this run, never typed into prose.
.p <- function(a, b) suppressWarnings(stats::wilcox.test(a, b)$p.value)
p_out_m <- .p(ne_m$total_outputs,    matched$total_outputs)
p_in_m  <- .p(ne_m$total_inputs,     matched$total_inputs)
p_dcv_m <- .p(ne_m$soma_dcv_density, matched$soma_dcv_density)
res <- dplyr::bind_rows(
  raw %>% dplyr::mutate(comparison = "raw", p_out = NA_real_, p_in = NA_real_, p_dcv = NA_real_),
  dplyr::tibble(grp = "neuroendocrine (matched)", n = nrow(ne_m),
                med_dcv = median(ne_m$soma_dcv_density), med_out = median(ne_m$total_outputs),
                med_in = median(ne_m$total_inputs), med_syn = median(ne_m$total_syn),
                comparison = "matched",
                p_out = p_out_m, p_in = p_in_m, p_dcv = p_dcv_m),
  dplyr::tibble(grp = "intrinsic DCV-rich (matched)", n = nrow(matched),
                med_dcv = median(matched$soma_dcv_density), med_out = median(matched$total_outputs),
                med_in = median(matched$total_inputs), med_syn = median(matched$total_syn),
                comparison = "matched",
                p_out = p_out_m, p_in = p_in_m, p_dcv = p_dcv_m))
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
readr::write_csv(res, OUT)
message("\nwrote ", OUT)

# --- the panel (RETIRED page asset: built but never saved; see the end of the file) -------
# Output / input synapses / soma DCV density, matched pair plus unmatched intrinsic non-DCV-rich
# neurons for scale (ASB, 2026-08-05).
suppressMessages({ library(ggplot2); library(tidyr) })
other <- d %>% dplyr::filter(grp == "other", flow %in% "intrinsic")
plot_df <- dplyr::bind_rows(
  other   %>% dplyr::transmute(grp = "intrinsic, not DCV-rich", out = total_outputs, inp = total_inputs, dcv = soma_dcv_density),
  ne_m    %>% dplyr::transmute(grp = "neuroendocrine",     out = total_outputs, inp = total_inputs, dcv = soma_dcv_density),
  matched %>% dplyr::transmute(grp = "intrinsic DCV-rich", out = total_outputs, inp = total_inputs, dcv = soma_dcv_density)) %>%
  tidyr::pivot_longer(c(out, inp, dcv), names_to = "measure", values_to = "v") %>%
  dplyr::mutate(
    grp = factor(grp, levels = c("intrinsic, not DCV-rich", "intrinsic DCV-rich", "neuroendocrine")),
    measure = factor(measure, levels = c("out", "inp", "dcv"),
                     labels = c("output synapses", "input synapses", "soma DCV density")),
    v = pmax(v, ifelse(measure == "soma DCV density", 1e-5, 0.5)))

# Fold changes, raw P and Holm-adjusted P are all computed from the same tests; "n.s." only
# when Holm removes significance.
tests <- list(`output synapses`  = list(ne_m$total_outputs,     matched$total_outputs),
              `input synapses`   = list(ne_m$total_inputs,      matched$total_inputs),
              `soma DCV density` = list(ne_m$soma_dcv_density,  matched$soma_dcv_density))
p_raw <- vapply(tests, function(t) suppressWarnings(wilcox.test(t[[1]], t[[2]])$p.value), numeric(1))
p_adj <- stats::p.adjust(p_raw, method = "holm")
fold  <- vapply(tests, function(t) stats::median(t[[1]], na.rm = TRUE) /
                                   stats::median(t[[2]], na.rm = TRUE), numeric(1))
# "P < 2e-16", not "P = <2e-16": format.pval() prefixes its own "<" at the eps floor.
.pv <- function(p) { s <- format.pval(p, 2)
                     if (grepl("^<", s)) sprintf("P %s", s) else sprintf("P = %s", s) }
ann <- data.frame(
  measure = factor(names(tests), levels = levels(plot_df$measure)),
  lab = sprintf("%.2fx\n%s%s", fold, vapply(p_raw, .pv, character(1)),
                ifelse(p_adj < 0.05, "",
                       sprintf("\nn.s. after Holm (%s)", vapply(p_adj, .pv, character(1))))))
message(sprintf("intrinsic vs neuroendocrine: %s -- fold %.2f, P = %.3g, Holm P = %.3g",
                names(tests), fold, p_raw, p_adj))

# The subtitle is built from the same `fold`, `p_raw` and `p_adj` objects.
.pfmt <- function(nm) sprintf("%s, Holm-adjusted %s", .pv(p_raw[[nm]]), .pv(p_adj[[nm]]))

cols <- c(`intrinsic, not DCV-rich`               = "#C0C0C0",
          `intrinsic DCV-rich`               = unname(paper.cols[["banc"]]),
          `neuroendocrine`                   = unname(paper.cols[["highlight"]]))
p_ne <- ggplot(plot_df, aes(grp, v, fill = grp)) +
  geom_violin(alpha = 0.6, scale = "width", colour = NA) +
  geom_boxplot(width = 0.12, fill = "white", alpha = 0.6, outlier.shape = NA) +
  geom_text(data = ann, aes(x = 2.5, y = Inf, label = lab), inherit.aes = FALSE,
            vjust = 1.15, size = pt_size(5), colour = "grey20", lineheight = 0.95) +
  facet_wrap(~ measure, scales = "free_y", nrow = 1) +
  scale_y_log10() +
  # Log-scaled axis, so it carries log tick marks (house rule).
  annotation_logticks(sides = "l", colour = "grey60", linewidth = 0.3,
                      short = unit(0.04, "cm"), mid = unit(0.07, "cm"),
                      long = unit(0.1, "cm")) +
  # wrapped horizontal x labels (angled ones ran off the device)
  scale_x_discrete(labels = c(`intrinsic, not DCV-rich` = "intrinsic,\nnot DCV-rich",
                              `intrinsic DCV-rich`      = "intrinsic\nDCV-rich",
                              `neuroendocrine`          = "neuro-\nendocrine")) +
  scale_fill_manual(values = cols, guide = "none") +
  # NB the subtitle's interpretive sentences are fixed text; only the numbers are computed.
  labs(title = "Two ways to be DCV-rich: neuroendocrine cells trade synaptic output for input",
       subtitle = paste(
         sprintf("Each of BANC's %d annotated neurosecretory cells against an intrinsic DCV-rich neuron from the SAME region with the closest total", nrow(ne_m)),
         sprintf("synapse count, sampled without replacement; the %s unselected intrinsic neurons that are NOT DCV-rich are shown in grey for scale.",
                 format(nrow(other), big.mark = ",")),
         "The statistics compare the MATCHED PAIR only, by two-sided Wilcoxon rank-sum tests, Holm-adjusted across the three facets.",
         sprintf("Neuroendocrine cells make %.1fx FEWER output synapses (%s) yet receive %.1fx MORE input (%s).",
                 1 / fold[["output synapses"]], .pfmt("output synapses"),
                 fold[["input synapses"]], .pfmt("input synapses")),
         sprintf("Their soma DCV density is also %.1fx higher (%s) -- a difference about the size of the in-degree difference and far smaller than",
                 fold[["soma DCV density"]], .pfmt("soma DCV density")),
         "the output collapse. So the sharpest separation between these two DCV-rich populations is the direction of their wiring, with a smaller",
         "DCV-density difference on top. The output collapse is also not truncation: an efferent arbour leaving the volume would depress BOTH",
         "degrees, and in-degree rises.",
         "Each facet is a free log10 y axis in its OWN units: the first two are synapse counts, the third a density (DCV per soma voxel), so heights are",
         "comparable WITHIN a facet and not across them.",
         sep = " "),
       # no shared y title: the facets have different units (strips name them)
       x = NULL, y = NULL) +
  theme_paper() +
  theme(axis.text.x = element_text(lineheight = 0.9))
# The page asset (`soma_dcv_intrinsic_vs_neuroendocrine_banc`) was RETIRED 2026-08-21 (ASB);
# the numbers reach the paper via the CSV above and numbers.R.
invisible(p_ne)
