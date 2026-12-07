########################################################################
# #### Neuropeptide / soma DCV in the central complex (CX)             ####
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
#   from a different materialisation and do not join onto fafb.meta$root_783, but
#   the `cell_type` labels match cleanly, so the CX set is defined by cell_type
#   membership. Primary CX structure (EB/PB/FB) and modal FB layer per cell type
#   are derived from that same table (argmax of EB/PB/FB synapse counts).
#
# House style: KDE over log10 with dotted percentile reference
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
# safety of the pairing is not load-bearing here.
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

  # `soma_dcv_density` here holds soma NP-DCV density, the metric the DCV-rich cut is fitted on, so the
  # threshold drawn on the panel sits on its own metric
  fafb.meta %>%
    mutate(soma_dcv_density = .data[[dcv_rich_density_col("fafb")]]) %>%
    filter(cell_type %in% ctmap$cell_type,
           !is.na(soma_dcv_density), soma_dcv_density > 0,
           !super_class %in% "sensory") %>%      # CX has no sensory somas anyway
    left_join(ctmap, by = "cell_type") %>%
    mutate(structure = factor(structure, levels = STRUCT_LEVELS))
}

# PCTS / percentile_layers() live in R/startup/theme.R: the house percentile
# policy applies to every figure, so it is defined once in the always-loaded theme.

# Delegate to theme.R's save_panel; do not reimplement it. A local definition shadows the
# house function, and panels written that way get no text-stripped `_main` asset and no `.labs.tsv`, so
# assemble_manuscript.R can neither lay them out nor collect their legends. See the note in
# panels_dcv_vs_neurotransmitter.R.
if (!exists("save_panel"))
  stop("panels_central_complex_dcv.R needs theme.R's save_panel: source('R/startup/load_light.R') first.")


# ---------------------------------------------------------------------------
# Panel C: soma DCV density by FB layer (which layers are most peptidergic)
# ---------------------------------------------------------------------------
panel_cx_fb_layer <- function(cx, thr) {
  # Tangential types keep the layer axis: a tangential neuron lives in its layer, so the layer is a property
  # of the cell. The columnar families span layers, so each becomes its own column beside the layers
  # (PFN, hDelta, ER, vDelta, FC, PFL, FS, FR, ...): the axis reads "tangential neurons by layer, then columnar
  # neurons by family", and no neuron is assigned a layer it does not have.
  #
  # Every family entry is checked rather than trusted: a family matching nothing warns by name, because a
  # hardcoded type name that stops matching does not error, it just drops out and the figure fills the gap.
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
  # Axis floor at the 1st percentile of all FAFB scored somata, so one FBl5 neuron at ~1e-4 does not stretch
  # the axis a decade below every other point. It is squished onto the floor, and counted.
  .all <- if (exists("fafb.meta")) fafb.meta[[dcv_rich_density_col("fafb")]] else d$soma_dcv_density
  y_floor <- as.numeric(stats::quantile(.all[is.finite(.all) & .all > 0], 0.01))
  n_squish <- sum(d$soma_dcv_density < y_floor, na.rm = TRUE)
  if (n_squish) message(sprintf("  fb-layer panel: %d neuron(s) below the 1st-percentile floor %.2g drawn AT the floor",
                                n_squish, y_floor))

  # Dotted 1st-99th percentile guides of all FAFB scored somata, labelled on a right-hand axis, thinned by the
  # house rule: in-plot labels have no free column among 22 violins.
  .pct_lab <- .pct_h_ref(.all[is.finite(.all) & .all > 0], PCTS)$lab
  ggplot(d, aes(x = layer, y = soma_dcv_density)) +
    percentile_layers_h(.all[is.finite(.all) & .all > 0], pcts = PCTS, label = FALSE) +
    threshold_hline(thr) +   # house threshold: dashed gold-brown
    geom_violin(aes(fill = layer), alpha = 0.6, scale = "width", colour = NA) +
    geom_boxplot(width = 0.1, fill = "white", alpha = 0.5, outlier.shape = NA) +
    # FB neurons with known peptide expression, coloured by peptide identity. Any evidence level (FB peptide
    # knowledge is largely EASI-FISH), and the first listed peptide names the colour.
    # Shape carries evidence level: solid = protein, open = RNA. This explains why the threshold
    # line sits above most neurons with a known peptide: the threshold is fitted by cell-type ROC
    # on the protein/immuno types and puts 83.6% of those 55 types above the line, but 76% of all
    # known-peptide neurons are RNA-level gene_expression that it was never fitted to, and those
    # sit almost entirely below it. Drawn differently, the sub-threshold cloud is visibly the open
    # symbols, and the panel does not look like a broken threshold.
    # Colour is also not the sole encoding: peptide identity keeps the colour, evidence strength
    # gets its own channel.
    { kp <- d %>% dplyr::filter(!is.na(known_peptides), known_peptides != "") %>%
        # FlyBase case (np_symbol()), not "asta", "snpf".
        dplyr::mutate(peptide = tolower(sub("[;,].*$", "", known_peptides)),
                      evidence = ifelse(known_peptides_evidence %in% "protein_expression",
                                        "protein", "RNA"))
      # Peptide hues from settings/paper_colours.csv: the paper's `peptide` keys (asta, astc, npf, ...), so a
      # peptide is one colour paper-wide. Keys stay the loader's lowercase symbols; only the drawn label is FlyBase case,
      # via np_symbol(). Evidence keeps the shape.
      # At most six hues + 'other' (nine hues collide: Mip/Tk, AstA/AstC, Dh31/Proc).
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
           ggplot2::scale_colour_manual(values = pal, name = "peptide",  # one row of colours, then one row of evidence
                                        labels = function(k) ifelse(k == "other", "other", np_symbol(k))),
           # A different shape per evidence class: filled circle = protein, open triangle = RNA only (filled vs open
           # circle cannot be told apart at drawn size).
           ggplot2::scale_shape_manual(values = c(protein = 16, RNA = 2), name = "evidence",
                                       labels = c(protein = "protein level", RNA = "RNA only"))) } +
    # No % row; per-column n stays in the legend text.
    # Headroom and footroom: the count rows sit at the panel's edges, and with the default
    # 5% expansion they print over the highest and lowest points (FBl3's astc, PFN's floor).
    # x headroom: the first and last % labels are centred on the edge columns, so 0.9 of a column either side holds a
    # four-character label.
    scale_x_discrete(expand = expansion(add = 0.9)) +
    scale_y_log10(labels = log_labels_plain,   # house axis vocabulary
                  limits = c(y_floor, NA), oob = scales::squish,
                  sec.axis = ggplot2::sec_axis(~ ., breaks = .pct_lab$q, labels = .pct_lab$lab),
                  expand = expansion(mult = c(0.06, 0.06))) +
    # Log ticks: every log-scaled axis gets annotation_logticks(), so the reader can see the
    # scale is log without parsing the labels, as on (a) and (c) beside it.
    logticks_paper("l") +
    # Light grey, not a ramp: layer is already on the x axis, so colour is left for the peptide points.
    # Fill separates the two kinds of column, because they are not the same statement: a layer
    # is where a tangential neuron lives, a family is what a columnar neuron is. Length comes
    # from the data.
    scale_fill_manual(values = stats::setNames(
      ifelse(levels(d$layer) %in% paste0("FBl", 1:9), "grey85", "grey72"), levels(d$layer)),
      guide = "none") +
    # The subtitle says both halves are drawn (layers and columnar families), matching the legend.
    labs(title = "Central complex: cell body NP-DCV density by fan-shaped body layer and by cell-type family (FAFB)",
         subtitle = paste0("TWO halves of one axis. LEFT, fan-shaped body tangential types (FB1x-FB9x) by LAYER ",
                          "(ventral FBl1 -> dorsal FBl9): a tangential neuron lives in its layer, so the layer is a ",
                          "property of the cell. RIGHT, the columnar and ring families by FAMILY -- they span layers, ",
                          "so a layer axis would be a claim their neurons do not support. ",
                          "Violin + boxplot per column. ",
                          "Neurons per column: ", paste(sprintf("%s %d", lab$layer, lab$n), collapse = ", "), ". ",
                          "Axis floor at the 1st percentile of FAFB cell body NP-DCV density (", signif(y_floor, 2), "); ",
                          n_squish, " neuron(s) below it drawn at the floor. ",
                          "Dashed gold-brown: NP-DCV threshold. Dotted: 1st-99th percentiles of all FAFB scored cell bodies, labeled on the right. Colored points (six most frequent peptides; the rest gray, 'other'): ",
                          "FB neurons with a known peptide, colored by (first listed) peptide. ",
                          "Shape: filled circle = protein-level evidence, open triangle = RNA only. Most FB peptide ",
                          "assignments come from EASI-FISH, an RNA method; the protein-level points are hDeltaK (30 neurons). ",
                          "That is why the points sit largely below the line: the threshold was fitted by ",
                          "cell-type ROC on protein/immuno types. Points under the ",
                          "threshold here are a difference in evidence type, not a failure of the threshold."),
         # The x label has to cover both halves of the axis: the left is fan-shaped body layer, the right is
         # cell-type family, and a label naming only one of them would mislabel half the panel.
         x = "layer or cell-type family",   # 41 chars: the 56-character form clips at 6/12
         y = AXIS_SOMA_NP_DCV) +   # '(log)' dropped: the tick spacing says it
    # One legend block: peptide colour and evidence shape side by side (`legend.box = "horizontal"`).
    # 90-degree category labels (house style for categorical x), because at
    # half width the 22 horizontal labels overprint each other.
    # nrow = 2, not 1, at half width: eleven colour keys plus the shape key do not fit one 5.48 in
    # row (one row clips both ends); two rows is the minimum here.
    # The shape key separates protein-level neurons (e.g. 30 hDeltaK neurons, AstA/AstC/NPF) from RNA-level ones; it
    # gets its own row (order 2) so it cannot clip the colour rows at half width.
    # theme_house: two legend lines (peptide colours, then evidence shapes), each one row
    theme_house(legend = "bottom") +
    theme(legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(.pu(1), "pt"), legend.key.spacing.x = unit(.pu(1), "pt"),
          legend.text = element_text(margin = margin(l = .pu(1), r = .pu(2))),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          # the right-hand percentile axis: grey dense labels, no line, as a key to the dotted guides
          axis.text.y.right = element_text(size = pt_theme(HOUSE_PT$dense), colour = unname(paper.cols[["dark_grey"]])),
          axis.line.y.right = element_blank(), axis.title.y.right = element_blank()) +
    # nrow = 2: one row would run past the panel
    guides(colour = guide_house_keys(nrow = 1, order = 1),
           shape  = guide_house_keys(nrow = 1, order = 2,
                                     override.aes = list(size = 1.8, colour = house_col("ink"))),
           fill = "none", size = "none")
}

# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # local house helpers (.hx_w: gutter-net saved width)
build_central_complex_panels <- function() {
  thr <- readRDS("data/thresholds/peptidergic_threshold.rds")$threshold
  cx <- cx_neuron_table()

  message("CX neuron set: ", nrow(cx), " neurons with soma DCV across ",
          dplyr::n_distinct(cx$cell_type), " cell types")
  message("  by structure: ",
          paste(names(table(cx$structure)), table(cx$structure), sep = "=", collapse = ", "))

  # h_main 3.5: 22 columns (layers plus columnar families) need the room.
  # 6/12: the panel shares its row on S3 with the soma-volume pair; the panel function rotates the categories and
  # shrinks the per-column text (see there).
  # Draft height from the subtitle: a fixed height leaves the long subtitle no room once the peptide key takes two
  # rows. The _main asset (h_main) is unaffected.
  p_fb <- panel_cx_fb_layer(cx, thr)
  w_fb <- .hx_w(6 / 12 * PAGE_W)
  save_panel(p_fb,
             "soma_dcv_by_fb_layer_fafb", w = w_fb,
             h = 3.5 + label_block_height(plot_label_text(p_fb), w_fb), h_main = 3.5,
             # Explicit, because the default is not where S3 reads: S3 draws this panel from
             # figure_1/links, and the default would write a stray copy into figure_2/links that no page draws.
             fig = "figure_1")

  invisible(cx)
}

if (identical(environment(), globalenv()) && !interactive()) {
  # run when sourced non-interactively as a script
}
