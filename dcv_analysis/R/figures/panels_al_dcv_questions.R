#!/usr/bin/env Rscript
########################################################################
#### DCVs in the antennal lobe: Figure S13 panels                    ####
########################################################################
# The antennal-lobe supplement, Related to Figure 3 (ASB, 2026-10-24; review and re-cut 2026-10-25,
# data/derived/al_s15_review.md). Each panel's TITLE is its question and its SUBTITLE the answer, on the
# draft asset; the `_main` asset strips both into the legend, as every panel in this paper does.
# Numbers in the subtitles are computed here, never typed.
# ASB's style for this page (2026-10-24): names SPELLED OUT, not acronyms; the olfactory,
# hygrosensory and thermosensory receptor neurons POOLED as "receptor neurons"; strong or outlying
# cell types NAMED on the scatters; a glomerulus carries its odour scene in brackets.
# 2026-10-25 (ASB: "The AL page could start with a general diagram for olfactory system layout"):
#   (a) is a ggplot schematic of one hemisphere and the page's colour key. Projection neurons are split
#   into uniglomerular (the projection-neuron rust) and multiglomerular (brown) wherever classes are
#   compared, so (b), (c), (e), (j) share one five-class colouring; the schematic (now figure 3h) carries no key,
#   only direct labels (figure 3 review, 2026-11-04); the old uni/multi panel
#   and the old by-class coverage panel are merged into (b) and (j).
# Review fixes carried in the code (data/derived/al_s15_review.md): (b) draws the whole-cell density of
#   neurons whose somata were judged DCV-free (the detector puts >= 1 DCV in every neuron); (g), (h)
#   call enrichment at BH q < 0.05 over the testable PNs; (i) DCV-poor glomeruli at BH q < 0.05 over
#   every LN x glomerulus test; (j) box + points, zeros kept, no log axis.
# Inputs (R/analysis/al_dcv_questions.R, R/analysis/al_dcv_reference.R): data/derived/al/al_dcv_neuron_density.csv,
#   al_presyn_coverage.csv, al_pn_rn_dcv_synapse.csv, al_ln_glomerulus_dcv.csv, al_dcv_free_reference.csv;
#   odour scenes from fafb.meta.
# Outputs: figures/figure_3/links/cell_dcv_al_* .
#   source("R/startup/load_light.R"); source("R/figures/panels_al_dcv_questions.R"); build_al_dcv_question_panels()
if (!exists(".hx_w")) source("R/figures/house_track_fig1_helpers.R")
AL_DIR <- "data/derived/al"
AL_FIG <- "figure_3"
RN <- c("ORN", "HRN", "TRN")
# pooled classes with their palette keys
AL_GRP    <- c(RN = "olfactory_receptor_neuron", PN = "antennal_lobe_projection_neuron",
               LN = "alln", CN = "antennal_lobe_centrifugal_neuron")
AL_PN_SUB <- c(uPN = "antennal_lobe_projection_neuron", mPN = "multiglomerular_projection_neuron")
# the five-class key used on (a), (b), (c), (e), (j)
AL_G5     <- c("RN", "uPN", "mPN", "LN", "CN")
AL_G5_LAB <- c(RN = "receptor", uPN = "uniglomerular\nprojection", mPN = "multiglomerular\nprojection",
               LN = "local", CN = "centrifugal")
PN_SUB_LAB <- c(uPN = "uniglomerular", mPN = "multiglomerular")
AL_DS <- c("BANC", "FAFB")

.al_read <- function(f) readr::read_csv(file.path(AL_DIR, f), show_col_types = FALSE, col_types = readr::cols(id = "c"))
# Local neurons are named by CELL type: a connectivity type (`_` + one lower-case letter, e.g. lLN2P_b) is pooled into its
# cell type (a cell type is the unit of analysis). Pooling changes n in (c) and (f).
.ct_pool <- function(x) sub("_[a-z]$", "", x)
.grp <- function(cls) factor(ifelse(cls %in% RN, "RN", cls), names(AL_GRP))
.g5 <- function(cls, sub) factor(ifelse(cls %in% RN, "RN", ifelse(cls %in% "PN", sub, cls)), AL_G5)
.grp_cols <- function() stats::setNames(unname(vapply(AL_GRP, function(k) paper.cols[[k]], "")), names(AL_GRP))
.g5_cols <- function() c(RN = unname(paper.cols[[AL_GRP[["RN"]]]]), uPN = unname(paper.cols[[AL_PN_SUB[["uPN"]]]]),
                         mPN = unname(paper.cols[[AL_PN_SUB[["mPN"]]]]), LN = unname(paper.cols[[AL_GRP[["LN"]]]]),
                         CN = unname(paper.cols[[AL_GRP[["CN"]]]]))
.ds_cols <- function() c(BANC = unname(paper.cols[["banc"]]), FAFB = unname(paper.cols[["fafb"]]))
.mw <- function(a, b) stats::wilcox.test(a, b)$p.value
.fp <- function(p) house_p(p, sym = "p")
.al_theme <- function(legend = "bottom") theme_house(legend = legend)
.lab_size <- function() pt_size(HOUSE_PT$dense)
#' Named points, repelled from EVERY point of the panel: `all` carries the full point set with blank
#' labels, so ggrepel moves the names off the data and not just off each other.
.repel <- function(lab, all, x, y, colour = house_col("ink"), box.padding = 0.3, point.padding = 0.15, ...) {
  a <- all[, c(x, y)]; a$label <- ""; l <- lab[, c(x, y, "label")]
  ggrepel::geom_text_repel(data = rbind(l, a), mapping = aes(.data[[x]], .data[[y]], label = label),
    size = .lab_size(), family = "Helvetica", colour = colour, segment.size = 0.2, segment.colour = "grey45",
    min.segment.length = 0, box.padding = box.padding, point.padding = point.padding, max.overlaps = Inf, seed = 1, ...)
}
#' Log ticks for a log2 axis, drawn as logticks_paper() draws them (inside, black, 0.3): long at each power of 2, mid at
#' 1.5x, short at 1.25x and 1.75x -- the base-2 analogue of 2..9 within a decade. annotation_logticks() cannot do this:
#' its `base` must match the scale's, and base 2 has no ticks between powers.
.log2_ticks <- function(lo, hi) {
  k <- floor(log2(lo)):ceiling(log2(hi))
  tk <- data.frame(x = c(2^k, 1.5 * 2^k, 1.25 * 2^k, 1.75 * 2^k), len = rep(c(2.6, 1.8, 1, 1), each = length(k)))
  tk <- tk[tk$x >= lo * 0.999 & tk$x <= hi * 1.001, ]
  lapply(split(tk, tk$len), function(t) geom_rug(data = t, aes(x = x), sides = "b", length = grid::unit(t$len[1], "pt"),
                                                 linewidth = 0.3, colour = "black", inherit.aes = FALSE))
}
.fold_lab <- function(x) vapply(x, function(v) if (is.na(v)) NA_character_ else if (v >= 1) paste0(format(v, drop0trailing = TRUE), "\u00d7")
                                else paste0("1/", format(1 / v, drop0trailing = TRUE), "\u00d7"), "")

#' glomerulus -> its odour scene, tidied ("decaying_fruit_volatile" -> "decaying fruit",
#' "heating, Gr28a" -> "heating"): the modal cell_function_detailed of its FAFB receptor neurons
al_odour_scene <- function() {
  f <- fafb.meta[fafb.meta$cell_class %in% c("olfactory_receptor_neuron", "hygrosensory_receptor_neuron",
                                             "thermosensory_receptor_neuron") & grepl("^[A-Z]RN_", fafb.meta$cell_type), ]
  f <- f[!is.na(f$cell_function_detailed), ]
  g <- sub("^[A-Z]RN_", "", f$cell_type)
  m <- tapply(f$cell_function_detailed, g, function(x) names(sort(table(x), decreasing = TRUE))[1])
  m <- gsub("_", " ", sub(",.*$", "", sub("_volatile$", "", m)))
  m
}
.with_scene <- function(glom, scene = al_odour_scene()) {
  s <- unname(scene[glom]); ifelse(is.na(glom), NA_character_, ifelse(is.na(s), glom, paste0(glom, " (", s, ")")))
}
#' the DCV-free reference: median whole-cell density of neurons whose somata were judged DCV-free
al_dcv_free_ref <- function() {
  r <- .al_read("al_dcv_free_reference.csv")
  r %>% dplyr::group_by(dataset) %>% dplyr::summarise(ref = stats::median(density), n = dplyr::n(), .groups = "drop")
}
#' per-PN receptor-neuron enrichment, with BH over the testable PNs (q_hi from the analysis)
al_pn_tests <- function(r = .al_read("al_pn_rn_dcv_synapse.csv")) {
  r %>% dplyr::filter(!is.na(E)) %>% dplyr::mutate(sig = q_hi < 0.05, fold = (1 + E) / (1 + E_null))
}
#' spread of log10 density by class, with bootstrap 95% intervals
al_spread <- function(d = .al_read("al_dcv_neuron_density.csv"), B = 2000) {
  set.seed(1)
  d %>% dplyr::mutate(g5 = .g5(class, pn_sub)) %>% dplyr::filter(!is.na(g5), density > 0) %>%
    dplyr::group_by(dataset, g5) %>%
    dplyr::group_modify(~ { l <- log10(.x$density); bs <- replicate(B, stats::sd(sample(l, replace = TRUE)))
      data.frame(sd = stats::sd(l), mad = stats::mad(l), lo = stats::quantile(bs, 0.025), hi = stats::quantile(bs, 0.975), n = length(l)) }) %>%
    dplyr::ungroup()
}

# ---- figure 3g: the olfactory system, one hemisphere, and the page's colour key -----------------------------
# ASB 2026-11-01: use his own olfactory-system graphic (PhD thesis, olfactory_system.ai) in place of the ggplot
# drawing, without the neuron counts and simplified, in its thesis orientation, which suits the half-page slot. python/connectivity/al_olfactory_graphic.py
# strips its text, step numbers, stage backgrounds and the lateral-horn and mushroom-body output and local neurons,
# recolours receptor neurons and projection neurons to their class colours (mushroom-body Kenyon cells to grey), and
# writes data/derived/al/olfactory_system_simple.pdf (last argument 0, no rotation). Only receptor neurons and uniglomerular
# projection neurons are drawn (plus one local neuron); each class is named on the drawing, so there is no key.
AL_GRAPHIC <- file.path(AL_DIR, "olfactory_system_simple.pdf")
AL_SCH_XLIM <- c(0, 1.08)      # in drawing widths; the panel's aspect follows (build_al_dcv_question_panels)
AL_SCH_ASP  <- 0.7326          # height / width of the graphic (data/derived/al/olfactory_system_simple.pdf)
panel_al_schematic <- function() {
  if (!file.exists(AL_GRAPHIC))
    stop("panel_al_schematic: ", AL_GRAPHIC, " ABSENT -- build it with python3 python/connectivity/al_olfactory_graphic.py ",
         "<thesis olfactory_system.ai> ", AL_GRAPHIC, " 90")
  img <- magick::image_read_pdf(AL_GRAPHIC, density = 600)
  ii <- magick::image_info(img); w <- ii$width; h <- ii$height
  ras <- as.raster(img)
  # label anchors as fractions of the drawing (rotated frame, y up), read off the rendered graphic
  lab <- data.frame(x = c(0.005, 0.005, 0.27, 0.61, 0.82),
                    y = c(0.30, 0.055, 0.42, 0.93, 0.43),
                    t = c("antenna", "receptor neurons", "projection\nneurons", "lateral horn", "mushroom body"),  # two lines at 10/28
                    hj = c(0, 0, 1, 0, 0.5))
  lab$x <- lab$x * w; lab$y <- lab$y * h
  al <- data.frame(x = 0.72 * w, y = 0.25 * h, t = "antennal lobe")
  # + one antennal-lobe LOCAL neuron (ASB 2026-11-02: "Figure 3G can also support the AL parts of figure 7, so should
  # include an ALLN"), drawn into the graphic by al_olfactory_graphic.py's "alln" option.
  # NO KEY (figure 3 review, 2026-11-04): the three-entry key repeated the direct labels "receptor neurons" and
  # "projection neurons" and left a 1.5 x 1 in empty block below it; local neurons, the one class without a direct
  # label, are now named beside their soma (the green dot at 7% / 41% of the drawing), left of the antennal lobe.
  ln <- data.frame(x = 0.61 * w, y = 0.055 * h, t = "local neurons")
  ggplot() +
    annotation_raster(ras, xmin = 0, xmax = w, ymin = 0, ymax = h, interpolate = TRUE) +
    house_text(data = lab, aes(x, y, label = t, hjust = hj), vjust = 0.5, lineheight = 0.9, colour = house_col("ink")) +
    house_text(data = al, aes(x, y, label = t), hjust = 0.5, vjust = 1, colour = house_col("ink")) +
    house_text(data = ln, aes(x, y, label = t), hjust = 0, vjust = 0.5, lineheight = 0.9, colour = house_col("ink")) +
    # the freed key width goes to the drawing: 2.0 drawing-widths across (was 2.44), so the schematic draws 22% larger
    coord_fixed(xlim = AL_SCH_XLIM * w, ylim = c(0, h), expand = FALSE, clip = "off") +
    theme_void(base_family = "Helvetica")
}

# (b) density by class, both connectomes, against the DCV-free reference ------------------------------------
#' Dataset-wide 1st-99th percentiles of whole-cell DCV density (R/analysis/al_dcv_density_percentiles.R), drawn as
#' dotted reference lines (ASB 2026-11-03: "DCV density percentiles should be shown").
al_density_pct <- function() {
  f <- file.path(AL_DIR, "al_dcv_density_percentiles.csv")
  if (!file.exists(f)) stop("al_density_pct: ", f, " ABSENT -- Rscript R/analysis/al_dcv_density_percentiles.R")
  p <- readr::read_csv(f, show_col_types = FALSE)
  p$dataset <- factor(p$dataset, AL_DS)
  p
}
#' Labels alternate between two heights (1, 25, 75, 99 high; 5, 50, 95 low): on a log axis 25-50-75 sit ~0.2 decades
#' apart and overprint on one line. `lab_cols` adds columns to the LABELS only (e.g. the one facet to label).
.pct_layers <- function(pct, y_lab, xl = c(0, Inf), lab_cols = NULL) {
  pct <- pct[pct$density >= xl[1] & pct$density <= xl[2], ]
  lab <- pct; lab$y <- y_lab + ifelse(lab$pct %in% c(5, 50, 95), -0.32, 0)
  for (k in names(lab_cols)) lab[[k]] <- lab_cols[[k]]
  list(geom_vline(data = pct, aes(xintercept = density), colour = house_col("ref"), linetype = "dotted", linewidth = 0.3),
       # boxed in the page colour so the dotted line does not strike through its own number
       geom_label(data = lab, aes(x = density, y = y, label = pct), vjust = 0, size = pt_size(HOUSE_PT$dense), family = "Helvetica",
                  colour = house_col("ref"), fill = "white", border.colour = NA, label.padding = grid::unit(0.6, "pt"),
                  inherit.aes = FALSE))
}

panel_al_density <- function(d = .al_read("al_dcv_neuron_density.csv"), ref = al_dcv_free_ref(), pct = al_density_pct()) {
  d <- d %>% dplyr::mutate(g5 = .g5(class, pn_sub), dataset = factor(dataset, AL_DS)) %>% dplyr::filter(!is.na(g5))
  med <- d %>% dplyr::group_by(dataset, g5) %>% dplyr::summarise(m = stats::median(density), .groups = "drop")
  mm <- function(ds, g) med$m[med$dataset == ds & med$g5 == g]
  small <- d %>% dplyr::filter(g5 == "CN")
  wk <- d %>% dplyr::group_by(dataset, g5) %>% dplyr::summarise(lo = stats::quantile(density, .25) / (stats::quantile(density, .75) / stats::quantile(density, .25))^1.5,
                                                               hi = stats::quantile(density, .75) * (stats::quantile(density, .75) / stats::quantile(density, .25))^1.5, .groups = "drop")
  xl <- c(max(min(wk$lo, small$density), 0.03), max(wk$hi, small$density))
  ref$dataset <- factor(ref$dataset, AL_DS)
  ggplot(d, aes(density, g5)) +
    # dashed, DCV-free reference: drawn in INK (the dotted percentiles are reference grey) because in BANC it sits on
    # the 50th percentile (Doc review 2026-11-04: "hard to tell apart"); labelled in both facets, boxed below the rows.
    # Drawn BEFORE the percentile numbers so their white boxes interrupt it rather than it striking through "50".
    geom_vline(data = ref, aes(xintercept = ref), colour = house_col("ink"), linetype = "dashed", linewidth = 0.4) +
    # dotted: percentiles of every neuron in the dataset, numbered along the top
    .pct_layers(pct, length(AL_G5) + 0.62, xl) +
    .al_violin_layers(d, "density") +
    scale_fill_manual(values = .g5_cols(), guide = "none") +
    geom_label(data = ref, aes(x = ref, y = 0.3, label = "DCV-free"), hjust = 0.5, vjust = 0.5, size = pt_size(HOUSE_PT$dense),
               family = "Helvetica", colour = house_col("ink"), fill = "white", border.colour = NA,
               label.padding = grid::unit(0.8, "pt"), inherit.aes = FALSE) +
    scale_y_discrete(limits = rev(AL_G5), labels = AL_G5_LAB, expand = expansion(add = c(0.95, 1.0))) +
    scale_x_log10(labels = .hx_log_labels) + logticks_paper("b") +
    coord_cartesian(xlim = xl, clip = "off") +
    facet_wrap(~ dataset) +
    labs(title = "How DCV-rich is each antennal lobe class?",
         subtitle = sprintf("Every neuron has whole-cell detections, as do neurons whose somata were judged DCV-free (dashed; median %.2f BANC, %.2f FAFB per \u00b5m). Dotted, 1st-99th percentiles of all neurons in the dataset. Receptor %.2f / %.2f, uniglomerular %.2f / %.2f, multiglomerular %.2f / %.2f, local %.2f / %.2f, centrifugal %.2f / %.2f (BANC / FAFB).",
                            ref$ref[ref$dataset == "BANC"], ref$ref[ref$dataset == "FAFB"], mm("BANC", "RN"), mm("FAFB", "RN"), mm("BANC", "uPN"), mm("FAFB", "uPN"),
                            mm("BANC", "mPN"), mm("FAFB", "mPN"), mm("BANC", "LN"), mm("FAFB", "LN"), mm("BANC", "CN"), mm("FAFB", "CN")),
         x = "DCV density (per \u00b5m of cable)", y = NULL) +
    # Strips stay bold (S14 review 2026-11-04 asked plain): BOLD STAYS paper-wide per theme.R, ASB's call; per-strip dataset colour needs a vectorised strip colour ggplot2 does not support.
    .al_theme() + theme(strip.text = element_text(hjust = 0.5))
}

# Violin + narrow box + sampled points for one class per row (ASB 2026-11-03: violins with points shown, not boxes).
# Points are a seeded sample of at most `n_pts` neurons per row (and facet), so the vector PDF stays light.
.al_violin_layers <- function(d, xvar, n_pts = 300) {
  set.seed(1)
  pts <- d %>% dplyr::group_by(dplyr::across(dplyr::any_of(c("dataset", "g5")))) %>%
    dplyr::slice_sample(n = n_pts) %>% dplyr::ungroup()   # slice_sample(n =) keeps all rows of a smaller group
  list(
    geom_violin(aes(fill = g5), orientation = "y", alpha = 0.6, scale = "width", trim = TRUE, linewidth = 0.3, colour = "grey20"),
    geom_boxplot(width = 0.12, fill = "white", alpha = 0.5, outlier.shape = NA, linewidth = 0.25, colour = "grey20"),
    geom_point(data = pts, position = position_jitter(height = 0.18, width = 0, seed = 1), size = 0.3,
               colour = house_col("ink"), alpha = 0.35))
}

# (c) spread by class --------------------------------------------------------------------------------
panel_al_spread <- function(s = al_spread()) {
  s$dataset <- factor(s$dataset, AL_DS); s$strip <- " "
  v <- function(ds, g) s$sd[s$dataset == ds & s$g5 == g]
  ggplot(s, aes(sd, g5, colour = dataset)) +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.55), size = 0.18, linewidth = 0.35) +
    scale_colour_manual(values = .ds_cols(), name = NULL, guide = guide_house_keys()) +
    # same y expand and a blank strip as (a) (S14 review 2026-11-04): plot areas and class rows coincide across row 1
    scale_y_discrete(limits = rev(AL_G5), labels = AL_G5_LAB, expand = expansion(add = c(0.95, 1.0))) +
    facet_wrap(~ strip) +
    labs(title = "Which class varies most from neuron to neuron?",
         subtitle = sprintf("Local neurons, in both connectomes (SD of log10 density, BANC / FAFB: local %.2f / %.2f, receptor %.2f / %.2f, uniglomerular %.2f / %.2f). Bars, bootstrap 95%%.",
                            v("BANC", "LN"), v("FAFB", "LN"), v("BANC", "RN"), v("FAFB", "RN"), v("BANC", "uPN"), v("FAFB", "uPN")),
         x = "spread of DCV density (SD of log10)", y = NULL) +
    # key inside, bottom right (empty beside the centrifugal row), so (b) loses no height to a legend row that (a) lacks
    .al_theme() + theme(legend.position = "inside", legend.position.inside = c(1, 0), legend.justification = c(1, 0))
}

# (d) local neuron types reproduce across connectomes; the modelled MIP local neuron among the richest --
panel_al_ln_types <- function(d = .al_read("al_dcv_neuron_density.csv"), mip = "lLN2P", pct = al_density_pct()) {
  # MIP immunoreactivity is reported for the lLN2P_b connectivity type only (Sizemore et al. 2023); the pooled point is
  # labelled as CONTAINING it, not as a MIP type.
  t <- d %>% dplyr::mutate(cell_type = .ct_pool(cell_type)) %>%
    dplyr::filter(class == "LN", density > 0) %>% dplyr::group_by(dataset, cell_type) %>%
    dplyr::summarise(n = dplyr::n(), med = stats::median(density), .groups = "drop") %>% dplyr::filter(n >= 2) %>%
    dplyr::select(-n) %>% tidyr::pivot_wider(names_from = dataset, values_from = med) %>% dplyr::filter(!is.na(FAFB), !is.na(BANC))
  rho <- stats::cor(t$FAFB, t$BANC, method = "spearman")
  rk <- function(v, x) sum(v > x) + 1L
  r_f <- rk(t$FAFB, t$FAFB[t$cell_type == mip]); r_b <- rk(t$BANC, t$BANC[t$cell_type == mip])
  sc <- log(t$FAFB) + log(t$BANC)
  lab <- t[t$cell_type != mip & (rank(-sc) <= 2 | rank(sc) <= 2), ]; lab$label <- lab$cell_type   # top 2: a third label overprinted in the crowded corner after pooling
  ml <- t[t$cell_type == mip, ]; ml$label <- mip   # the legend says it includes MIP+ lLN2P_b ("_b" alone read as a code artefact, S14 review 2026-11-04)
  # trend line (Doc comment on S14c, 2026-11-02): least squares in log-log, the space the axes draw; R2 in-plot
  fit <- stats::lm(log10(BANC) ~ log10(FAFB), data = t); r2 <- summary(fit)$r.squared
  r2_lab <- data.frame(FAFB = min(t$FAFB), BANC = max(t$BANC), label = sprintf("R² = %.2f", r2))
  # dotted: dataset percentiles as in (a), FAFB on x and BANC on y (S14 review 2026-11-04). Named in the subtitle, not numbered
  # on the panel (second S14 review 2026-11-04): top and right edges carry R2, lLN1 and lLN2X03, and the BANC 75th sits on lLN2X03's label.
  xr <- range(t$FAFB); yr <- range(t$BANC) * c(1, 1.6)
  px <- pct[pct$dataset == "FAFB" & pct$density >= xr[1] & pct$density <= xr[2], ]
  py <- pct[pct$dataset == "BANC" & pct$density >= yr[1] & pct$density <= yr[2], ]
  lo2 <- lab[rank(-log(lab$FAFB) - log(lab$BANC)) > 2, ]
  ggplot(t, aes(FAFB, BANC)) +
    geom_vline(data = px, aes(xintercept = density), colour = house_col("ref"), linetype = "dotted", linewidth = 0.3) +
    geom_hline(data = py, aes(yintercept = density), colour = house_col("ref"), linetype = "dotted", linewidth = 0.3) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = house_col("ink"), linewidth = 0.4) +
    house_text(data = r2_lab, aes(FAFB, BANC, label = label), hjust = 0, vjust = 1, colour = house_col("ink")) +
    geom_point(colour = unname(paper.cols[[AL_GRP[["LN"]]]]), size = 0.8, alpha = 0.85) +
    geom_point(data = ml, colour = unname(paper.cols[["highlight"]]), size = 1.4) +
    # the two richest types steered to the empty lower right, off the dense corner and the fit line (S14 review 2026-11-04)
    .repel(lab[rank(-log(lab$FAFB) - log(lab$BANC)) <= 2, ], t, "FAFB", "BANC", box.padding = 0.45, point.padding = 0.3,
           nudge_x = 0.05, nudge_y = -0.45, direction = "y") +
    # of the two poorest, the upper one goes up into the empty space above the line's foot, the lower one stays below
    .repel(lo2[lo2$BANC == max(lo2$BANC), ], t, "FAFB", "BANC", box.padding = 0.45, point.padding = 0.3, nudge_y = 0.4) +
    .repel(lo2[lo2$BANC < max(lo2$BANC), ], t, "FAFB", "BANC", box.padding = 0.45, point.padding = 0.3) +
    .repel(ml, t, "FAFB", "BANC", colour = unname(paper.cols[["highlight"]]), nudge_x = -0.35, nudge_y = 0.12) +
    # top headroom above lLN1: the plot fills its height, so its top meets (d)'s and (e)'s
    scale_x_log10(labels = .hx_log_labels) + scale_y_log10(labels = .hx_log_labels) + logticks_paper("bl") +
    # fixed limits with top headroom: y spans enough decades that the plot fills its height, so its top meets (d)'s and (e)'s
    coord_equal(xlim = xr * c(0.8, 1.3), ylim = c(min(t$BANC) * 0.75, max(t$BANC) * 1.5), expand = FALSE) +
    labs(title = "Are the DCV-rich local neuron types the same in both connectomes?",
         subtitle = sprintf("Yes: type medians agree (Spearman %.2f, %d cell types; line, least squares in log-log, R² = %.2f, slope %.2f). %s, which includes the myoinhibitory-peptide-positive lLN2P_b, ranks %d of %d in FAFB, %d in BANC. Dotted, percentiles of all neurons in each dataset (FAFB vertical, BANC horizontal).",
                            rho, nrow(t), r2, unname(stats::coef(fit)[2]), mip, r_f, nrow(t), r_b),
         x = "FAFB DCV density (per \u00b5m)", y = "BANC DCV density (per \u00b5m)") +
    .al_theme()
}

# (e) projection neuron dendrites -----------------------------------------------------------------------
panel_al_pn_dendrite <- function(r = .al_read("al_pn_rn_dcv_synapse.csv"), scene = al_odour_scene()) {
  b <- r %>% dplyr::filter(!is.na(f_outside_al), !is.na(pn_sub)) %>% dplyr::mutate(pn_sub = factor(pn_sub, c("uPN", "mPN")))
  p <- stats::wilcox.test(b$f, b$f_outside_al, paired = TRUE)$p.value
  # NAMED: the four PN types whose dendrites are most DCV-loaded (>= 200 dendritic presynapses), one label per type
  lab <- b %>% dplyr::filter(n_syn_al >= 200) %>% dplyr::group_by(cell_type) %>% dplyr::slice_max(f, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>% dplyr::slice_max(f, n = 4) %>%
    dplyr::mutate(label = ifelse(is.na(glomerulus), cell_type, .with_scene(glomerulus, scene))) %>% dplyr::arrange(dplyr::desc(f))
  lab_n <- lab %>% dplyr::mutate(name = label, label = as.character(dplyr::row_number()))
  key <- data.frame(x = 0.07, y = 0.70 - 0.045 * (seq_len(nrow(lab_n)) - 1), label = paste0(lab_n$label, "  ", lab_n$name))
  ggplot(b, aes(f_outside_al, f)) +
    geom_abline(slope = 1, intercept = 0, colour = house_col("ref"), linetype = "dashed", linewidth = 0.3) +
    geom_point(aes(colour = pn_sub, shape = pn_sub), size = 0.65, alpha = 0.8, stroke = 0.35) +
    # Numbered beside the point, named in a key in the empty upper left (second S14 review 2026-11-04): three of the four
    # sit below the identity line, so any leader to a name in the upper left crossed it and the cloud, and the lower
    # right has no room for a name. The key starts at x 0.07, clear of the two edge points at x < 0.05.
    # an ink ring marks each numbered point, so a numeral beside two points still says which one it names
    geom_point(data = lab_n, shape = 1, size = 1.9, stroke = 0.4, colour = house_col("ink")) +
    .repel(as.data.frame(lab_n), as.data.frame(b), "f_outside_al", "f", box.padding = 0.12, point.padding = 0.25,
           ylim = c(NA, 0.53)) +
    house_text(data = key, aes(x, y, label = label), hjust = 0, pt = HOUSE_PT$dense, colour = house_col("ink")) +
    scale_colour_manual(values = c(uPN = unname(paper.cols[[AL_PN_SUB[["uPN"]]]]), mPN = unname(paper.cols[[AL_PN_SUB[["mPN"]]]])),
                        labels = PN_SUB_LAB, name = NULL, guide = guide_house_keys(override.aes = list(size = 1.2, alpha = 1))) +
    scale_shape_manual(values = c(uPN = 16, mPN = 1), labels = PN_SUB_LAB, name = NULL) +
    scale_x_continuous(labels = house_minus) + scale_y_continuous(labels = house_minus) +
    coord_equal() +
    labs(title = "Do projection neuron dendrites hold DCVs at their output synapses?",
         subtitle = sprintf("Yes: a median %.3f of a projection neuron's antennal lobe (dendritic) presynapses are DCV-loaded, against %.3f of its axonal ones (paired %s, %d neurons); %d of %d have DCV-loaded dendritic presynapses.",
                            stats::median(b$f), stats::median(b$f_outside_al), .fp(p), nrow(b), sum(r$n_dcvpos > 0), nrow(r)),
         x = "DCV-loaded fraction, axonal presynapses", y = "DCV-loaded fraction, dendritic presynapses") +
    .al_theme()
}

# (f) whom the dendrites' DCVs face ------------------------------------------------------------------------
#' Partner shares of PN dendritic presynapses, all and DCV-loaded (pooled), and the receptor-neuron
#' fold (DCV-loaded share / all share) with a 95% interval from resampling NEURONS (not synapses).
al_rn_fold <- function(r = .al_read("al_pn_rn_dcv_synapse.csv"), B = 2000) {
  K <- c(RN = "rn", PN = "pn", LN = "ln")
  cols <- c("n_syn_al", "n_to_rn", "n_to_pn", "n_to_ln", "n_dcvpos", "n_dcvpos_rn", "n_dcvpos_pn", "n_dcvpos_ln")
  sh <- function(x) { tab <- colSums(x[, cols]); a <- tab[paste0("n_to_", K)] / tab[["n_syn_al"]]; l <- tab[paste0("n_dcvpos_", K)] / tab[["n_dcvpos"]]
    c(stats::setNames(a, names(K)), other = 1 - sum(a), stats::setNames(l, paste0(names(K), "_l")), other_l = 1 - sum(l)) }
  s <- sh(r)
  set.seed(1)
  bs <- replicate(B, { x <- sh(r[sample(nrow(r), replace = TRUE), ]); x[["RN_l"]] / x[["RN"]] })
  list(share = s, rr = stats::setNames(s[c("LN_l", "PN_l", "RN_l", "other_l")] / s[c("LN", "PN", "RN", "other")], c("LN", "PN", "RN", "other")),
       lo = unname(stats::quantile(bs, 0.025)), hi = unname(stats::quantile(bs, 0.975)), n_syn = sum(r$n_syn_al), n_pn = nrow(r))
}
panel_al_pn_targets <- function(r = .al_read("al_pn_rn_dcv_synapse.csv"), B = 2000) {
  fz <- al_rn_fold(r, B); s <- fz$share; rr <- fz$rr
  d <- data.frame(partner = rep(c("RN", "PN", "LN", "other"), 2), set = rep(c("all", "DCV-loaded"), each = 4), share = unname(s))
  d$partner <- factor(d$partner, c("LN", "PN", "RN", "other")); d$set <- factor(d$set, c("all", "DCV-loaded"))
  pcol <- c(.grp_cols()[c("RN", "PN", "LN")], other = unname(paper.cols[["mid_grey"]]))
  # The per-bar "0.9x / 1.3x ..." value labels were removed (figure 3 review 2026-11-04: per-point values belong in the
  # legend); the four DCV-loaded / all ratios are now in the subtitle, which seeds the legend.
  rr_txt <- paste(sprintf("%s %.1f\u00d7", names(rr)[match(levels(d$partner), names(rr))], rr[levels(d$partner)]), collapse = ", ")
  ggplot(d, aes(partner, 100 * share)) +
    geom_col(aes(fill = partner, alpha = set), position = position_dodge(width = 0.8), width = 0.75, colour = NA) +
    scale_fill_manual(values = pcol, guide = "none") +
    scale_alpha_manual(values = c(all = 0.35, `DCV-loaded` = 1), name = NULL,
                       guide = guide_house_keys(override.aes = list(fill = unname(paper.cols[["mid_grey"]])))) +
    # Abbreviated since the panel moved to a quarter-page slot in figure 3 (full words collided); the legend spells them out.
    scale_x_discrete(labels = c(LN = "LN", PN = "PN", RN = "RN", other = "other")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
    labs(title = "Onto whom do projection neuron dendrites place their DCVs?",
         subtitle = sprintf("Mostly local neurons, which take most dendritic output; relative to that output, receptor neurons are favoured %.1f\u00d7 (neurons resampled, 95%% %.1f\u2013%.1f). Pooled over %s presynapses of %d neurons. DCV-loaded / all share: %s.",
                            rr[["RN"]], fz$lo, fz$hi, format(fz$n_syn, big.mark = ","), fz$n_pn, rr_txt),
         x = "partner", y = "PN dendritic presynapses (%)") +   # "postsynaptic partner" wrapped to two lines (review 2026-11-04)
    .al_theme()
}

# (g) the receptor-neuron preference, per projection neuron ---------------------------------------------------
panel_al_pn_rn <- function(t = al_pn_tests(), scene = al_odour_scene(), n_lab = 3) {
  p_pair <- stats::wilcox.test(t$f_rn, t$f_other, paired = TRUE)$p.value
  lab <- t %>% dplyr::filter(sig) %>% dplyr::mutate(key = dplyr::coalesce(glomerulus, cell_type)) %>%
    dplyr::group_by(key) %>% dplyr::slice_max(E - E_null, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
    dplyr::slice_max(E - E_null, n = n_lab) %>%  # 3 since the quarter-page slot (4 overprinted DM6 and VM1)
    dplyr::mutate(label = ifelse(is.na(glomerulus), cell_type, .with_scene(glomerulus, scene)))
  # NO coord_equal() (figure 3 review, 2026-11-04): it drew the plot as a square centred in its slot, 29 pt below the
  # top of (i)'s plot. Matched x and y limits keep y = x on the corner-to-corner diagonal instead.
  lim <- c(0, 1.04 * max(c(t$f_rn, t$f_other), na.rm = TRUE))
  ggplot(t, aes(f_other, f_rn)) +
    geom_abline(slope = 1, intercept = 0, colour = house_col("ref"), linetype = "dashed", linewidth = 0.3) +
    # the diagonal named at its upper end (it was unlabelled)
    house_text(data = data.frame(x = 0.99 * lim[2], y = 0.76 * lim[2]), aes(x, y), label = "equal\nshare", hjust = 1, vjust = 1,
               lineheight = 0.9, colour = house_col("ink"), inherit.aes = FALSE) +
    geom_point(aes(shape = sig), colour = unname(paper.cols[[AL_PN_SUB[["uPN"]]]]), size = 0.9, stroke = 0.35) +
    .repel(as.data.frame(lab), as.data.frame(t), "f_other", "f_rn", nudge_x = 0.12, point.padding = 0.35) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), breaks = c("TRUE", "FALSE"),
                       labels = c(`TRUE` = "enriched", `FALSE` = "not"), name = NULL, guide = guide_house_keys()) +
    scale_x_continuous(labels = house_minus, limits = lim, expand = expansion(mult = 0.02)) +
    scale_y_continuous(labels = house_minus, limits = lim, expand = expansion(mult = 0.02)) +
    labs(title = "Are DCV-loaded dendritic presynapses where a receptor neuron is the partner?",
         subtitle = sprintf("In some projection neurons: median share %.3f onto receptor neurons against %.3f onto others (paired %s, %d neurons); %d enriched beyond the windowed null at BH q < 0.05 (%d at p < 0.05), %d depleted.",
                            stats::median(t$f_rn), stats::median(t$f_other), .fp(p_pair), nrow(t), sum(t$sig), sum(t$p_hi < 0.05), sum(t$q_lo < 0.05)),
         # units in brackets, so a two-line title breaks at the unit (wrap_axis_titles)
         x = "onto other partners (fraction)", y = "onto receptor neurons (fraction)") +
    .al_theme()
}

# (h) which glomeruli ----------------------------------------------------------------------------------------
panel_al_pn_glom <- function(t = al_pn_tests(), scene = al_odour_scene(), floor = 1 / 4) {
  t <- t %>% dplyr::filter(!is.na(glomerulus))
  n_all <- nrow(t); n_sig <- sum(t$sig); dm6 <- t %>% dplyr::filter(glomerulus == "DM6")
  # DRAWN: the glomeruli with an enriched projection neuron, plus DM6
  t <- t %>% dplyr::filter(glomerulus %in% c(glomerulus[sig], "DM6")) %>%
    dplyr::mutate(row = .with_scene(glomerulus, scene), x = pmax(fold, floor))
  ord <- t %>% dplyr::group_by(row) %>% dplyr::summarise(m = max(x), .groups = "drop") %>% dplyr::arrange(m)
  t$row <- factor(t$row, ord$row)
  ggplot(t, aes(x, row)) +
    geom_vline(xintercept = 1, colour = house_col("ref"), linetype = "dashed", linewidth = 0.3) +
    # Doc review 2026-11-04: filled/open had no key on this panel, and DM6's highlight red was too close to the
    # projection-neuron rust to read. Others now mark grey; DM6 (points and row name) highlight red; shape keyed.
    geom_point(aes(shape = sig, colour = glomerulus == "DM6"), size = 0.9, stroke = 0.35) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), breaks = c("TRUE", "FALSE"),
                       labels = c(`TRUE` = "enriched (q < 0.05)", `FALSE` = "not"), name = NULL,
                       guide = guide_house_keys(override.aes = list(colour = house_col("mark_dark")))) +
    scale_colour_manual(values = c(`TRUE` = unname(paper.cols[["highlight"]]), `FALSE` = house_col("mark_dark")), guide = "none") +
    scale_x_continuous(trans = "log2", breaks = c(floor, 1, 2, 4, 8),
                       labels = c(paste0("\u2264", .fold_lab(floor)), .fold_lab(c(1, 2, 4, 8)))) +
    .log2_ticks(floor, max(t$x)) +   # log minor ticks as (a), (c), (h) (second S14 review 2026-11-04)
    labs(title = "Does the preference belong to particular glomeruli?",
         subtitle = sprintf("To particular neurons: %d of %d uniglomerular projection neurons are enriched (q < 0.05), across %d glomeruli; in DM6 (red), %d of %d. One point per neuron; rows ordered by the glomerulus's most enriched neuron.",
                            n_sig, n_all, length(unique(t$glomerulus[t$sig])), sum(dm6$sig), nrow(dm6)),
         x = "DCV-loaded onto receptor neurons (fold)", y = NULL) +
    .al_theme() + theme(axis.text.y = element_text(size = pt_theme(HOUSE_PT$dense),
                                                  colour = ifelse(levels(t$row) == .with_scene("DM6", scene),
                                                                  unname(paper.cols[["highlight"]]), house_col("ink"))))
}

# (e2) DCV density in the most and least enriched glomeruli --------------------------------------------------------
# Doc comment on S14e (2026-11-02): "Show the DCV density of the glomeruli with the highest vs lowest enrichment, to
# drive the point home." MOST enriched: the n glomeruli at the top of (e) -- glomeruli with an enriched projection
# neuron, ranked by their most enriched one, as (e) orders its rows. LEAST: the n tested glomeruli whose most
# enriched projection neuron is lowest (on 2026-11-04, five glomeruli whose projection neurons place no DCV-loaded
# presynapse on a receptor neuron). Density is S14(a)'s, whole-cell DCVs per um of cable, FAFB, one point per
# neuron, for the glomerulus's uniglomerular projection neurons and its receptor neurons.
al_glom_density_sets <- function(t = al_pn_tests(), n = 5) {
  g <- t %>% dplyr::filter(!is.na(glomerulus)) %>% dplyr::group_by(glomerulus) %>%
    dplyr::summarise(max_fold = max(fold), any_sig = any(sig), .groups = "drop")
  hi <- g %>% dplyr::filter(any_sig) %>% dplyr::arrange(dplyr::desc(max_fold), glomerulus) %>% utils::head(n)
  lo <- g %>% dplyr::arrange(max_fold, glomerulus) %>% utils::head(n)
  if (any(g$max_fold[!g$glomerulus %in% lo$glomerulus] == max(lo$max_fold)))
    warning("al_glom_density_sets: ties at the least enriched cut (fold ", max(lo$max_fold), "); kept the first ", n,
            " alphabetically", call. = FALSE)
  dplyr::bind_rows(hi %>% dplyr::mutate(set = "most enriched"), lo %>% dplyr::mutate(set = "least enriched"))
}
panel_al_glom_density <- function(d = .al_read("al_dcv_neuron_density.csv"), t = al_pn_tests(), pct = al_density_pct(), n = 5) {
  s <- al_glom_density_sets(t, n)
  x <- d %>% dplyr::filter(dataset == "FAFB", glomerulus %in% s$glomerulus, density > 0) %>%
    dplyr::mutate(k = ifelse(class %in% RN, "RN", ifelse(class %in% "PN" & pn_sub %in% "uPN", "uPN", NA))) %>%
    dplyr::filter(!is.na(k))
  x$set <- factor(s$set[match(x$glomerulus, s$glomerulus)], c("most enriched", "least enriched"))
  x$glomerulus <- factor(x$glomerulus, rev(s$glomerulus))
  x$k <- factor(x$k, c("uPN", "RN"))
  kl <- c(uPN = "uniglomerular projection neurons", RN = "receptor neurons")
  med <- x %>% dplyr::group_by(k, set, glomerulus) %>%
    dplyr::summarise(m = stats::median(density), lo = stats::quantile(density, .25), hi = stats::quantile(density, .75), .groups = "drop")
  # the GLOMERULUS is the unit of the test (5 against 5 medians): neurons of one glomerulus are not independent
  pk <- function(kk) .mw(med$m[med$k == kk & med$set == "most enriched"], med$m[med$k == kk & med$set == "least enriched"])
  fp <- function(p) sprintf("p = %s", format(signif(p, 2)))
  mk <- function(kk, ss) stats::median(x$density[x$k == kk & x$set == ss])
  nk <- function(kk, ss) sum(x$k == kk & x$set == ss)
  pf <- pct[pct$dataset == "FAFB", ]
  # x cropped a quarter below the 1st percentile, room for the "< n" marks (second S14 review 2026-11-04): a few receptor neurons sat far below it and
  # stretched both facets; they are drawn at the left edge as "<". Medians and quartiles use every neuron.
  xlo <- 0.75 * pf$density[pf$pct == 1]; x$dx <- pmax(x$density, xlo); n_clip <- sum(x$density < xlo)
  xl <- c(xlo, max(x$density))
  clip <- x %>% dplyr::filter(density < xlo) %>% dplyr::count(k, set, glomerulus) %>%
    dplyr::mutate(label = ifelse(n > 1, paste0("< ", n), "<"))
  ggplot(x, aes(dx, glomerulus)) +
    .pct_layers(pf, n + 0.5, xl, lab_cols = list(set = factor("most enriched", c("most enriched", "least enriched")))) +
    # receptor yellow vanished on white at alpha 0.7 (S14 review 2026-11-04): opaque, filled, a thin grey edge keeps the class colour
    geom_point(data = x[x$density >= xlo, ], aes(fill = k), shape = 21, colour = house_col("mark"), stroke = 0.12,
               position = position_jitter(height = 0.18, width = 0, seed = 1), size = 0.9) +
    # right-aligned into the axis padding, left of the edge, so it covers no drawn point
    house_text(data = clip, aes(xlo * 0.985, glomerulus, label = label), hjust = 1, pt = HOUSE_PT$dense, colour = house_col("ink")) +
    geom_segment(data = med, aes(x = lo, xend = hi, y = glomerulus, yend = glomerulus), linewidth = 0.4,
                 colour = house_col("ink"), inherit.aes = FALSE) +
    geom_point(data = med, aes(m, glomerulus), shape = 16, size = 1.1, colour = house_col("ink"), inherit.aes = FALSE) +
    scale_fill_manual(values = .g5_cols()[c("uPN", "RN")], guide = "none") +
    scale_x_log10(labels = .hx_log_labels) + logticks_paper("b") +
    scale_y_discrete(expand = expansion(add = c(0.6, 1.15))) +
    coord_cartesian(xlim = xl, clip = "off") +
    facet_grid(set ~ k, scales = "free_y", space = "free_y",
               labeller = labeller(k = kl, set = c(`most enriched` = "most enriched", `least enriched` = "least enriched"))) +
    labs(title = "Are the most enriched glomeruli the DCV-rich ones?",
         subtitle = sprintf("No: the %d glomeruli at the top of (e) are not DCV-richer than the %d least enriched (glomeruli ranked by their most enriched projection neuron, as (e) orders its rows; (e) draws only glomeruli with an enriched one, so the least enriched are not on it. Median per µm, most / least: projection neurons %.2f / %.2f, %d / %d neurons; receptor neurons %.2f / %.2f, %d / %d; glomerulus medians compared, Mann-Whitney %s and %s). Black, glomerulus median and quartiles; dotted, percentiles of all FAFB neurons; <, %d neurons below the 1st percentile, at the left edge (with their number when more than one).",
                            n, n, mk("uPN", "most enriched"), mk("uPN", "least enriched"), nk("uPN", "most enriched"), nk("uPN", "least enriched"),
                            mk("RN", "most enriched"), mk("RN", "least enriched"), nk("RN", "most enriched"), nk("RN", "least enriched"),
                            fp(pk("uPN")), fp(pk("RN")), n_clip),
         x = "DCV density (per µm of cable)", y = NULL) +
    # Strips stay bold at the house size (S14 reviews 2026-11-04 asked plain, twice): BOLD STAYS paper-wide per theme.R, ASB's call.
    .al_theme() + theme(strip.text.y = element_text(angle = 0, hjust = 0), axis.text.y = element_text(size = pt_theme(HOUSE_PT$dense)))
}

# (i) local neuron deposition by glomerulus ---------------------------------------------------------------------
panel_al_ln_glom <- function(g = .al_read("al_ln_glomerulus_dcv.csv"), floor = 1 / 32) {
  g <- g %>% dplyr::mutate(cell_type = .ct_pool(cell_type))
  lns <- unique(g$id[g$dcv_poor])
  d <- g %>% dplyr::filter(id %in% lns) %>% dplyr::mutate(rel = f_g / f_ln, x = pmax(rel, floor))
  # one row per neuron: its type, numbered when a type has several rows
  rows <- d %>% dplyr::distinct(id, cell_type, f_ln) %>% dplyr::arrange(cell_type, id) %>% dplyr::group_by(cell_type) %>%
    dplyr::mutate(k = dplyr::n(), lab = ifelse(k > 1, paste0(cell_type, " (", dplyr::row_number(), ")"), cell_type)) %>% dplyr::ungroup()
  d$lab <- rows$lab[match(d$id, rows$id)]
  ctx <- d %>% dplyr::filter(!dcv_poor) %>% dplyr::group_by(lab) %>%
    dplyr::summarise(lo = stats::quantile(x, 0.1), hi = stats::quantile(x, 0.9), .groups = "drop")
  poor <- d %>% dplyr::filter(dcv_poor)
  nm <- poor %>% dplyr::arrange(rel) %>% dplyr::group_by(lab) %>% dplyr::summarise(names = paste(glomerulus, collapse = ", "), m = min(rel), .groups = "drop")
  lev <- nm$lab[order(-nm$m)]; d$lab <- factor(d$lab, lev); ctx$lab <- factor(ctx$lab, lev); poor$lab <- factor(poor$lab, lev); nm$lab <- factor(nm$lab, lev)
  xr <- 3
  ggplot() +
    geom_vline(xintercept = 1 / 4, colour = house_col("ref"), linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = 1, colour = house_col("ref"), linetype = "dotted", linewidth = 0.3) +
    geom_segment(data = ctx, aes(x = lo, xend = hi, y = lab, yend = lab, colour = "other glomeruli (10th-90th percentile)"), linewidth = 1.6, lineend = "round") +
    geom_point(data = poor, aes(x, lab, colour = "DCV-poor glomerulus"), size = 1.0) +
    # key added 2026-11-03 (ASB: "unclear what the red dot means")
    scale_colour_manual(values = c("DCV-poor glomerulus" = unname(paper.cols[["highlight"]]),
                                   "other glomeruli (10th-90th percentile)" = paper_col("pale_grey")), name = NULL,
                        guide = guide_house_keys(override.aes = list(shape = c(16, NA), linetype = c(0, 1), linewidth = c(0, 1.6), size = c(1.2, 0)))) +
    house_text(data = nm, aes(x = xr, y = lab, label = names), hjust = 0, pt = HOUSE_PT$dense, colour = house_col("ink")) +
    scale_x_continuous(trans = "log2", breaks = c(floor, 1 / 8, 1 / 4, 1 / 2, 1, 2),
                       labels = c("0", "1/8", "1/4", "1/2", "1", "2"), expand = expansion(mult = c(0.03, 0))) +
    # log minor ticks as (a), (c), (h); none below 1/16, where the floor's "0" ends the log scale, nor under the names
    .log2_ticks(2 * floor, 2) +
    coord_cartesian(xlim = c(floor, 40), clip = "off") +
    labs(title = "Do local neurons put DCVs in only some of the glomeruli they innervate?",
         subtitle = sprintf("A few do: %d of %d local neurons have glomeruli (red, named at right) with under a quarter of their own DCV-loaded share (BH q < 0.05 over %s tests), %d glomeruli in all. Gray bar, the neuron's other glomeruli (10th-90th percentile).",
                            length(lns), length(unique(g$id)), format(nrow(g), big.mark = ","), sum(g$dcv_poor)),
         x = "DCV-loaded share, glomerulus relative to neuron", y = NULL) +
    .al_theme() + theme(axis.text.y = element_text(size = pt_theme(HOUSE_PT$dense)))
}

# (j) the DCV-loaded share of antennal lobe presynapses, by class ----------------------------------------------
panel_al_inputs <- function(cv = .al_read("al_presyn_coverage.csv"), d = .al_read("al_dcv_neuron_density.csv")) {
  x <- cv %>% dplyr::filter(!is.na(f_al)) %>% dplyr::mutate(g5 = .g5(class, pn_sub)) %>% dplyr::filter(!is.na(g5))
  med <- function(g) stats::median(x$f_al[x$g5 == g])
  p_cov <- .mw(x$f_al[x$g5 == "CN"], x$f_al[x$g5 == "RN"]); p_pn <- .mw(x$f_al[x$g5 == "mPN"], x$f_al[x$g5 == "uPN"])
  small <- x %>% dplyr::filter(g5 == "CN")
  ggplot(x, aes(f_al, g5)) +
    .al_violin_layers(x, "f_al") +
    scale_fill_manual(values = .g5_cols(), guide = "none") +
    scale_y_discrete(limits = rev(AL_G5), labels = AL_G5_LAB) +
    scale_x_continuous(labels = house_minus, limits = c(0, NA), expand = expansion(mult = c(0.01, 0.04))) +
    labs(title = "Which classes' antennal lobe presynapses are DCV-loaded?",
         subtitle = sprintf("Multiglomerular more than uniglomerular projection neurons (median %.3f against %.3f, %s); centrifugal as often as receptor neurons (%.3f against %.3f, %s). FAFB, %d neurons with >= 30 antennal lobe presynapses.",
                            med("mPN"), med("uPN"), .fp(p_pn), med("CN"), med("RN"), .fp(p_cov), nrow(x)),
         x = "DCV-loaded presynapses (fraction)", y = NULL) +
    .al_theme()
}

# What a bottom key row plus a second x-title line add below the plot at the saved scale (in): (d)/(e) and (f) carry
# both, (c) and (g) neither. Measured from the _main_geom.json sidecars (0.867 - 0.522 in, 2026-11-04).
HC_KEY_ROW <- 0.345
HC_LN_TYPES <- 2.9 - HC_KEY_ROW
build_al_dcv_question_panels <- function() {
  # Slots follow figure_3_supplement_al(): (a) 7/12 beside (b) 5/12; (c)(d)(e) and (f)(g)(h) a third each;
  # (i)(j) half each. Saved at the slot's house width (.hx_w: tag gutter removed, / 0.625).
  W <- function(frac) .hx_w(frac * PAGE_W)
  sc <- al_odour_scene(); tt <- al_pn_tests()
  wa <- W(1 / 2)   # figure 3i, half the page
  ha <- wa * AL_SCH_ASP / diff(AL_SCH_XLIM)   # the drawing's height/width over the x span the panel shows
  # figure 3 row 4 first panel (was 10/28, then 7/28 on 2026-11-09) (row 4 = schematic | AL class fold | class x band, ASB's AL questions): the drawing
  # shrinks, the house-size labels do not
  # 8/28 from 2026-11-11 (S12 aesthetic review, ASB: "e/f is a small schematic over a small exemplar"; S12 is its home now)
  ws <- W(8 / 28); hsch <- ws * AL_SCH_ASP / diff(AL_SCH_XLIM)  # 7/28 2026-11-09 to -11 (row 4: schematic | i | j | k)
  save_panel(panel_al_schematic(),             "cell_dcv_al_schematic",                   ws,     hsch + 0.6, fig = AL_FIG, h_main = hsch)
  # S14 row 1 (a)(b) at half the page each, the slots figure_3_supplement_al() gives them; one h_main, so with (b)'s blank
  # strip and inside key the two plot areas and class rows coincide (S14 aesthetic review 2026-11-04)
  h1 <- 3.4
  save_panel(panel_al_density(),               "cell_dcv_al_density_by_class_combined",   W(1/2), h1 + 1.0, fig = AL_FIG, h_main = h1)
  save_panel(panel_al_spread(),                "cell_dcv_al_spread_by_class_combined",    W(1/2), h1 + 0.6, fig = AL_FIG, h_main = h1)
  # (c) has no key row, so it is saved shorter by (d)/(e)'s key row and second title line: plot tops and x axes then meet across row 2
  save_panel(panel_al_ln_types(),              "cell_dcv_al_ln_types_combined",           W(1/3), 3.6, fig = AL_FIG, h_main = HC_LN_TYPES, axis_one_line = TRUE)
  save_panel(panel_al_pn_dendrite(scene = sc), "cell_dcv_al_pn_dendrite_fafb",            W(1/3), 3.6, fig = AL_FIG, h_main = 2.9, axis_one_line = TRUE)
  # (k) and (l) of MAIN figure 3: a quarter of the page each, beside figure 3's cluster-share panel,
  # so they are saved for figure 3's slot.
  # (i) and (j) at the schematic's height (figure 3 review, 2026-11-04): one row, one plot top and bottom
  save_panel(panel_al_pn_targets(),            "cell_dcv_al_pn_dendrite_targets_fafb",    W(1/4), ha + 0.5, fig = AL_FIG, h_main = ha)
  save_panel(panel_al_pn_rn(tt, scene = sc),   "cell_dcv_al_pn_receptor_fafb",            W(1/4), ha + 1.5, fig = AL_FIG, h_main = ha)
  save_panel(panel_al_pn_glom(tt, scene = sc), "cell_dcv_al_pn_receptor_glomerulus_fafb", W(1/3), 3.6, fig = AL_FIG, h_main = 2.9, axis_one_line = TRUE)
  save_panel(panel_al_glom_density(t = tt),    "cell_dcv_al_pn_glomerulus_density_fafb",  W(1),   4.45, fig = AL_FIG, h_main = 3.75)   # S14(h), full width
  # (f) carries a key row and a two-line x title that (g) lacks: (g) is saved shorter by their height, so the plot tops and x axes meet
  save_panel(panel_al_ln_glom(),               "cell_dcv_al_ln_glomerulus_fafb",          W(1/2), 4.15, fig = AL_FIG, h_main = 3.45)
  save_panel(panel_al_inputs(),                "cell_dcv_al_inputs_fafb",                 W(1/2), 4.15, fig = AL_FIG, h_main = 3.45 - HC_KEY_ROW)
  invisible(TRUE)
}
