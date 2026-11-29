########################################################################
#### Figure X -- neuropeptide / soma DCV in the central complex (CX) ####
########################################################################
#
# Where in the central complex (ellipsoid body EB, protocerebral bridge PB,
# fan-shaped body FB) do neurons carry dense-core vesicles / express
# neuropeptides, and how does this vary by CX sub-region (FB layer)?
#
# CX neuron set:
#   Central-complex cell types are taken from the connectome-agents
#   `neuroanatomy-cx-spatial` skill's per-neuron annotation table for FAFB
#   (fafb_783/cx_instance_annotations.csv, 2865 CX neurons). Its root_ids come
#   from a different materialisation and do NOT join onto fafb.meta$root_783, but
#   the `cell_type` labels match cleanly, so the CX set is defined by cell_type
#   membership. Primary CX structure (EB/PB/FB) and modal FB layer per cell type
#   are derived from that same table (argmax of EB/PB/FB synapse counts).
#
# House style (claude.md): KDE over log10 with dotted percentile reference
# lines; violins with white boxplots; log2 axes for the DCV metric; LaCroix
# palette; NT colour never the sole encoding (here structure is always carried
# by x-position or a direct label). No constants inside aes() (ggplot2 4.0).
#
# Usage:
#   source("R/startup/load_light.R")
#   source("R/figures/panels_central_complex_dcv.R")
#   build_central_complex_panels()

suppressMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2); library(scales)
})


# Central-complex instance annotations, from the connectome-agents checkout (key connectome_agents).
CX_ANN <- file.path(
  dcv_path("connectome_agents", default = "../connectome-agents"),
  "python/cx_spatial/data/fafb_783/cx_instance_annotations.csv"
)

# Structure colours: redundant with x-position / direct labels, so colour-blind
# safety of the pairing is not load-bearing here (claude.md hard rule satisfied).
STRUCT_COLS <- c(EB = unname(lacroix[["darkorange"]]),
                 PB = unname(lacroix[["darkgreen"]]),
                 FB = unname(lacroix[["blue"]]))
STRUCT_LEVELS <- c("EB", "PB", "FB")

# ---------------------------------------------------------------------------
# Build the CX cell-type -> (structure, FB layer) map from the cx-spatial table
# ---------------------------------------------------------------------------
cx_celltype_map <- function(ann_path = CX_ANN) {
  ann <- read_csv(ann_path, show_col_types = FALSE)
  ann <- ann %>% mutate(
    eb_n = coalesce(eb_pre_n, 0) + coalesce(eb_post_n, 0),
    pb_n = coalesce(pb_pre_n, 0) + coalesce(pb_post_n, 0),
    fb_n = coalesce(fb_pre_n, 0) + coalesce(fb_post_n, 0)
  )
  mat <- as.matrix(ann[, c("eb_n", "pb_n", "fb_n")])
  prim <- STRUCT_LEVELS[max.col(mat, ties.method = "first")]
  prim[rowSums(mat) == 0] <- NA_character_
  ann$primary <- prim

  ann %>%
    filter(!is.na(primary)) %>%
    group_by(cell_type) %>%
    summarise(
      structure = names(sort(table(primary), decreasing = TRUE))[1],
      fb_layer = {
        L <- c(fb_pre_layer, fb_post_layer); L <- L[!is.na(L)]
        if (length(L)) as.integer(round(median(L))) else NA_integer_
      },
      n_cx = dplyr::n(),
      .groups = "drop"
    )
}

# ---------------------------------------------------------------------------
# Assemble the CX neuron table: fafb.meta (FAFB soma DCV) x CX structure map
# ---------------------------------------------------------------------------
cx_neuron_table <- function() {
  if (!exists("fafb.meta")) stop("fafb.meta not loaded; source R/startup/load_light.R first")
  ctmap <- cx_celltype_map()

  # `soma_dcv_density` here holds SOMA NP-DCV DENSITY, the metric the DCV-rich cut is fitted on (ROADMAP §790), so the
  # threshold drawn on the panel sits on its own metric
  fafb.meta %>%
    mutate(soma_dcv_density = .data[[dcv_rich_density_col("fafb")]]) %>%
    filter(cell_type %in% ctmap$cell_type,
           !is.na(soma_dcv_density), soma_dcv_density > 0,
           !super_class %in% "sensory") %>%      # CX has no sensory somas anyway
    left_join(ctmap, by = "cell_type") %>%
    mutate(structure = factor(structure, levels = STRUCT_LEVELS))
}

# PCTS / percentile_layers() now live in R/startup/theme.R -- the house percentile
# policy applies to every figure, so it is defined once in the always-loaded theme.

# DELEGATE to theme.R's save_panel; do not reimplement it. A local definition SHADOWS the
# house function, and the cost is not cosmetic: panels written that way get no
# text-stripped `_main` asset and no `.labs.tsv`, so assemble_manuscript.R can neither lay
# them out nor collect their legends. Reimplementing it is what left figures 5, 6 and x as
# "panels exist, figure not assembled". See the note in panels_dcv_vs_neurotransmitter.R.
if (!exists("save_panel"))
  stop("panels_central_complex_dcv.R needs theme.R's save_panel: source('R/startup/load_light.R') first.")


# ---------------------------------------------------------------------------
# Panel C: soma DCV density by FB layer (which layers are most peptidergic)
# ---------------------------------------------------------------------------
panel_cx_fb_layer <- function(cx, thr) {
  # TANGENTIAL types only (FB1A, FB2B, ...): a tangential neuron lives in its layer, so the
  # layer axis is a property of the cell. The columnar families (PFN/FC/FS/vDelta) span
  # layers and were previously included via their modal layer, which made the panel claim a
  # layer identity most of its neurons do not have (ASB, 2026-08-10: "it is just tangential
  # neurons, right?" -- it was not, 588 of 1,647; now it is).
  # TANGENTIAL types keep the LAYER axis -- a tangential neuron lives in its layer, so the layer
  # is a property of the cell. The COLUMNAR families do not: they span layers, and grouping them
  # by a modal layer once made this panel claim a layer identity most of its neurons do not have.
  #
  # They are no longer thrown away for it (ASB, 2026-08-28: "let's also add, as a column, the cell
  # sub classes: PFN, hDelta, ER, vDelta, FC, PFL, FS, FR ..."). Each columnar family becomes its
  # OWN column beside the layers, which is the honest place for it: the axis then reads
  # "tangential neurons by layer, then columnar neurons by family", and no neuron is assigned a
  # layer it does not have.
  #
  # The family list is ASB's, and the trailing "..." is why every entry is CHECKED rather than
  # trusted: a family matching nothing warns by name. A hardcoded type name which stops matching
  # does not error, it just drops out and the figure fills the gap.
  CX_FAMILIES <- c("PFN", "hDelta", "ER", "vDelta", "FC", "PFL", "FS", "FR",
                   "EPG", "PEG", "PEN", "ExR", "EL")
  tang <- cx %>% filter(structure == "FB", !is.na(fb_layer), grepl("^FB[0-9]", cell_type)) %>%
    mutate(grp = paste0("FBl", fb_layer), kind = "tangential (by layer)")
  fam_of <- function(ct) {
    hit <- vapply(CX_FAMILIES, function(f) grepl(paste0("^", f), ct), logical(1))
    if (!any(hit)) NA_character_ else CX_FAMILIES[which(hit)][which.max(nchar(CX_FAMILIES[which(hit)]))]
  }
  rest <- cx %>% filter(!(structure == "FB" & !is.na(fb_layer) & grepl("^FB[0-9]", cell_type))) %>%
    mutate(grp = vapply(cell_type, fam_of, character(1)), kind = "columnar (by family)")
  absent <- setdiff(CX_FAMILIES, unique(rest$grp))
  if (length(absent))
    warning("panel_cx_fb_layer: CX families matching NO cell type, so drawn as empty columns or ",
            "not at all -- check the nomenclature has not moved: ", paste(absent, collapse = ", "))
  unassigned <- sum(is.na(rest$grp))
  rest <- rest %>% filter(!is.na(grp))
  message(sprintf("  fb-layer panel: %d tangential neurons in %d layers; %d columnar neurons in %d families; %d CX neurons matched no family",
                  nrow(tang), dplyr::n_distinct(tang$grp), nrow(rest),
                  dplyr::n_distinct(rest$grp), unassigned))
  lv <- c(paste0("FBl", sort(unique(cx$fb_layer[!is.na(cx$fb_layer)]))),
          intersect(CX_FAMILIES, unique(rest$grp)))
  d <- dplyr::bind_rows(tang, rest) %>%
    mutate(layer = factor(grp, levels = lv),
           kind  = factor(kind, levels = c("tangential (by layer)", "columnar (by family)"))) %>%
    filter(!is.na(layer))
  lab <- d %>% group_by(layer) %>%
    summarise(n = dplyr::n(), frac = mean(soma_dcv_density > thr), .groups = "drop")
  # AXIS FLOOR AT THE 1st PERCENTILE of all FAFB scored somata (aesthetic review 2026-11-04): one FBl5 neuron at
  # ~1e-4 stretched the axis a decade below every other point. It is squished onto the floor, and counted.
  .all <- if (exists("fafb.meta")) fafb.meta[[dcv_rich_density_col("fafb")]] else d$soma_dcv_density
  y_floor <- as.numeric(stats::quantile(.all[is.finite(.all) & .all > 0], 0.01))
  n_squish <- sum(d$soma_dcv_density < y_floor, na.rm = TRUE)
  if (n_squish) message(sprintf("  fb-layer panel: %d neuron(s) below the 1st-percentile floor %.2g drawn AT the floor",
                                n_squish, y_floor))

  # DOTTED 1st-99th PERCENTILE GUIDES of all FAFB scored somata (aesthetic review 2026-11-04: every DCV axis on S4
  # drew the threshold and none of the house percentile lines). Labelled on a RIGHT-HAND axis, thinned by the house
  # rule: in-plot labels had no free column among 22 violins.
  .pct_lab <- .pct_h_ref(.all[is.finite(.all) & .all > 0], PCTS)$lab
  ggplot(d, aes(x = layer, y = soma_dcv_density)) +
    percentile_layers_h(.all[is.finite(.all) & .all > 0], pcts = PCTS, label = FALSE) +
    threshold_hline(thr) +   # house threshold (2026-10-16): dashed gold-brown, was red
    geom_violin(aes(fill = layer), alpha = 0.6, scale = "width", colour = NA) +
    geom_boxplot(width = 0.1, fill = "white", alpha = 0.5, outlier.shape = NA) +
    # FB neurons with known peptide expression, coloured by peptide identity (ASB,
    # 2026-08-11). Any evidence level -- FB peptide knowledge is largely EASI-FISH --
    # and the first listed peptide names the colour; deterministic lacroix assignment.
    # SHAPE CARRIES EVIDENCE LEVEL: solid = protein, open = RNA. This explains why the threshold
    # line sits above most neurons with a known peptide: the threshold is fitted by cell-type ROC
    # on the PROTEIN/immuno types and puts 83.6% of those 55 types above the line, but 76% of all
    # known-peptide neurons are RNA-level gene_expression that it was never fitted to, and those
    # sit almost entirely below it. Drawn differently, the sub-threshold cloud is visibly the open
    # circles, and the panel does not look like a broken threshold.
    # Colour is also not the sole encoding: peptide identity keeps the colour, evidence strength
    # gets its own channel.
    { kp <- d %>% dplyr::filter(!is.na(known_peptides), known_peptides != "") %>%
        # FlyBase case (np_symbol()), not "asta", "snpf".
        dplyr::mutate(peptide = tolower(sub("[;,].*$", "", known_peptides)),
                      evidence = ifelse(known_peptides_evidence %in% "protein_expression",
                                        "protein", "RNA"))
      # PEPTIDE HUES ARE BACK, FROM settings/paper_colours.csv (ASB, 2026-10-16: "Restore peptide
      # hues"). The final cross-page pass (d2791fa21) had dropped them; they now come from the
      # paper's `peptide` keys (asta, astc, npf, ...) rather than the nine cycled lacroix hues they
      # used before that, so a peptide is one colour paper-wide. Keys stay the loader's lowercase
      # symbols; only the DRAWN label is FlyBase case, via np_symbol(). Evidence keeps the shape.
      # AT MOST SIX HUES + 'other' (review should-fix S3 a: nine hues collided -- Mip/Tk, AstA/AstC, Dh31/Proc).
      # The six peptides with the most neurons keep their palette colour; the rest are drawn as 'other' (grey).
      top6 <- names(sort(table(kp$peptide), decreasing = TRUE))[seq_len(min(6, dplyr::n_distinct(kp$peptide)))]
      kp$peptide <- ifelse(kp$peptide %in% top6, kp$peptide, "other")
      pep_lv <- c(sort(setdiff(unique(kp$peptide), "other")), if ("other" %in% kp$peptide) "other")
      miss <- setdiff(pep_lv, names(paper.cols))
      if (length(miss))
        warning("S4(a) FB layer panel: no paper_colours.csv row for peptide(s) ",
                paste(miss, collapse = ", "), " -- FELL BACK to mid gray. ADD a row for each.",
                call. = FALSE)
      pal <- stats::setNames(vapply(pep_lv, function(k)
        if (k %in% names(paper.cols) && k != "other") unname(paper.cols[[k]]) else unname(paper.cols[["mid_grey"]]),
        character(1)), pep_lv)
      kp$peptide <- factor(kp$peptide, levels = pep_lv)
      list(ggplot2::geom_point(data = kp, ggplot2::aes(layer, soma_dcv_density,
                                                       colour = peptide, shape = evidence),
                               position = ggplot2::position_jitter(width = 0.16, height = 0,
                                                                   seed = 42),
                               size = 1.2, alpha = 0.9, inherit.aes = FALSE),
           ggplot2::scale_colour_manual(values = pal, name = "peptide",  # one row of colours, then one row of evidence (ASB 2026-11-03)
                                        labels = function(k) ifelse(k == "other", "other", np_symbol(k))),
           # A DIFFERENT SHAPE PER EVIDENCE CLASS (ASB, 2026-10-09: "should choose a shape for points,
           # based on whether there is only RNA-evidence, or whether there is protein level
           # evidence"). Filled circle = protein, open triangle = RNA only. The old 16 / 1 pair
           # (filled vs open CIRCLE) was indistinguishable at drawn size; a shape change survives it.
           ggplot2::scale_shape_manual(values = c(protein = 16, RNA = 2), name = "evidence",
                                       labels = c(protein = "protein level", RNA = "RNA only"))) } +
    # % row CUT (ASB, 2026-11-03 todo S4a: not needed); per-column n stays in the legend text.
    # HEADROOM AND FOOTROOM: the count rows sit at the panel's edges, and with the default
    # 5% expansion they print over the highest and lowest points (FBl3's astc, PFN's floor).
    # x headroom (2026-11-01 review, S4a): the first and last % labels are centred on the edge columns and were
    # clipped at both sides ("69%", "100%"); 0.9 of a column either side holds a four-character label.
    scale_x_discrete(expand = expansion(add = 0.9)) +
    scale_y_log10(labels = log_labels_plain,   # house axis vocabulary (2026-10-16), was 10^x
                  limits = c(y_floor, NA), oob = scales::squish,
                  sec.axis = ggplot2::sec_axis(~ ., breaks = .pct_lab$q, labels = .pct_lab$lab),
                  expand = expansion(mult = c(0.06, 0.06))) +
    # LOG TICKS: every log-scaled axis gets annotation_logticks(), so the reader can see the
    # scale is log without parsing the labels, as on (a) and (c) beside it.
    logticks_paper("l") +
    # LIGHT GREY, not a nine-step blue ramp (ASB, 2026-08-11): the ramp encoded nothing --
    # layer is already on the x axis -- so it spent colour that the peptide points need.
    # Fill separates the two KINDS of column, because they are not the same statement: a layer
    # is where a tangential neuron lives, a family is what a columnar neuron is. Length comes
    # from the data -- the hardcoded 9 broke the moment the columnar families were added.
    scale_fill_manual(values = stats::setNames(
      ifelse(levels(d$layer) %in% paste0("FBl", 1:9), "grey85", "grey72"), levels(d$layer)),
      guide = "none") +
    # THE SUBTITLE SAID THE COLUMNAR FAMILIES WERE EXCLUDED long after they were added -- the
    # scale_fill_manual comment ten lines above even records them being added ("the hardcoded 9
    # broke the moment the columnar families were added"). Two halves are drawn and the text now
    # says so, matching the Doc legend, which had it right all along.
    labs(title = "Central complex: soma NP-DCV density by fan-shaped body layer and by cell-type family (FAFB)",
         subtitle = paste0("TWO halves of one axis. LEFT, fan-shaped body tangential types (FB1x-FB9x) by LAYER ",
                          "(ventral FBl1 -> dorsal FBl9): a tangential neuron lives in its layer, so the layer is a ",
                          "property of the cell. RIGHT, the columnar and ring families by FAMILY -- they span layers, ",
                          "so a layer axis would be a claim their neurons do not support. ",
                          "Violin + boxplot per column. ",
                          "Neurons per column: ", paste(sprintf("%s %d", lab$layer, lab$n), collapse = ", "), ". ",
                          "Axis floor at the 1st percentile of FAFB soma NP-DCV density (", signif(y_floor, 2), "); ",
                          n_squish, " neuron(s) below it drawn at the floor. ",
                          "Dashed gold-brown: NP-DCV threshold. Dotted: 1st-99th percentiles of all FAFB scored somata, labeled on the right. Colored points (six most frequent peptides; the rest gray, 'other'): ",
                          "FB neurons with a known peptide, colored by (first listed) peptide. ",
                          "Shape: filled circle = protein-level evidence, open triangle = RNA only. Most FB peptide ",
                          "assignments come from EASI-FISH, an RNA method; the protein-level points are hDeltaK (30 neurons). ",
                          "That is why the points sit largely below the line: the threshold was fitted by ",
                          "cell-type ROC on protein/immuno types. Points under the ",
                          "threshold here are a difference in evidence type, not a failure of the threshold."),
         # AN X LABEL (ASB: "No X-axis label for figure_S3" -- i.e. there was none and
         # one was wanted).
         # It has to cover BOTH halves of the axis: the left is fan-shaped body LAYER, the right is
         # cell-type FAMILY, and a label naming only one of them would mislabel half the panel.
         x = "layer or cell-type family",   # 41 chars: the 56-character form CLIPPED at 6/12 (2026-10-16)
         y = AXIS_SOMA_NP_DCV) +   # '(log)' dropped: the tick spacing says it (house migration 2026-10-21)   # the \n was inert and the long title clipped at the top (2026-10-07)
    # ONE LEGEND ROW (ASB, 2026-08-28: "the legend can be one row, not several"). Two guides --
    # peptide colour (11 keys) and evidence shape -- were each wrapping onto their own rows and
    # stacking. `legend.box = "horizontal"` puts them side by side and nrow = 1 stops the colour
    # guide wrapping internally.
          # 90-degree category labels (house style for categorical x), because at
          # half width the 22 horizontal labels overprint each other.
    # nrow = 2, not 1, at half width: eleven colour keys plus the shape key do not fit one 5.48 in
    # row (one row clips both ends, "opeptide", "evidence"); two rows is the minimum here.
           # THE SHAPE KEY IS BACK (2026-10-09). It was removed on 2026-10-07 on the claim that every
           # point is RNA-evidence; measured, 30 hDeltaK neurons (AstA/AstC/NPF) are protein-level,
           # so the key hid a real contrast. It gets its own row (order 2) so it cannot clip the
           # colour rows at half width.
    # theme_house: two legend lines (peptide colours, then evidence shapes), each one row
    theme_house(legend = "bottom") +
    theme(legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(.pu(1), "pt"), legend.key.spacing.x = unit(.pu(1), "pt"),
          legend.text = element_text(margin = margin(l = .pu(1), r = .pu(2))),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          # the right-hand percentile axis: grey dense labels, no line, as a key to the dotted guides
          axis.text.y.right = element_text(size = pt_theme(HOUSE_PT$dense), colour = unname(paper.cols[["dark_grey"]])),
          axis.line.y.right = element_blank(), axis.title.y.right = element_blank()) +
    # nrow = 2 (2026-11-01 review, S4a): the one-row colour key ran past the panel and cut "sNPF" to "sNF".
    guides(colour = guide_house_keys(nrow = 1, order = 1),
           shape  = guide_house_keys(nrow = 1, order = 2,
                                     override.aes = list(size = 1.8, colour = house_col("ink"))),
           fill = "none", size = "none")
}

# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
if (!exists(".hx_w")) source("R/figures/house_track_fig1_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
build_central_complex_panels <- function() {
  thr <- readRDS("data/peptidergic_threshold.rds")$threshold
  cx <- cx_neuron_table()

  message("CX neuron set: ", nrow(cx), " neurons with soma DCV across ",
          dplyr::n_distinct(cx$cell_type), " cell types")
  message("  by structure: ",
          paste(names(table(cx$structure)), table(cx$structure), sep = "=", collapse = ", "))

  # h_main 2.557 -> 3.5 (ASB: "c and d can lose some height to make room for more height on b").
  # The panel went from 9 columns to 22 when the columnar families landed, so it needed the room
  # more than its row-mates did.
  # 6/12 (2026-10-07): S3 took the metric heatmap (ASB) and four full-width rows already filled
  # the page, so this panel shares its row with the soma-volume pair. The first half-width save
  # overprinted every label; the panel function now rotates the categories and shrinks the
  # per-column text (see there). (The "fig 4" the old trailing comment named was stale -- the
  # assembler draws this on S3 only.)
  # DRAFT HEIGHT FROM THE SUBTITLE (2026-10-16): a fixed h = 5.4 left the long subtitle no room once
  # the peptide key went back to two rows, and the draft asset drew a zero-height plot. The _main
  # asset (h_main) is unaffected.
  p_fb <- panel_cx_fb_layer(cx, thr)
  w_fb <- .hx_w(6 / 12 * PAGE_W)
  save_panel(p_fb,
             "soma_dcv_by_fb_layer_fafb", w = w_fb,
             h = 3.5 + label_block_height(plot_label_text(p_fb), w_fb), h_main = 3.5,
             # EXPLICIT, because the default is not where S3 reads: S3 draws this panel from
             # figure_1/links (re-homed 2026-10-07), and the default wrote a stray copy into
             # figure_2/links that no page draws -- found 2026-10-09 when a rebuild changed nothing.
             fig = "figure_1")

  invisible(cx)
}

if (identical(environment(), globalenv()) && !interactive()) {
  # run when sourced non-interactively as a script
}
