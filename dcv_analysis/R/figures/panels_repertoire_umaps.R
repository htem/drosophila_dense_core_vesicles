########################################################################
#### Figure 5(i)-(k) and figure S10: the DCV-repertoire UMAPs, drawn in R ####
########################################################################
# The drawing half of figure 5's embeddings. The layouts are
# computed and banked by python and never refitted here:
#   data/derived/dcv_appearance/neuron_embeddings{suffix}.parquet   (h)/(i): nucleus_id, cell_type, side,
#                                                    fx/fy (Euclidean), gx/gy (cosine)
#                                                    -- O2 script figure5_neuron_embeddings.py
#   data/derived/dcv_appearance/celltype_embedding{suffix}.csv      (j): cell_type, hx, hy, h_community
#                                                    -- O2 script figure5_celltype_embedding.py
# This file reads those coordinates and draws them with theme_paper():
#   * colour: soma DCV density percentile on the paper's one DCV ramp (h, i), or (j)'s
#     communities in the appearance_cluster_<i> keys of settings/paper_colours.csv
#   * motor neurons/types as closed dark dots (unlabelled) and
#     VISCERAL_CIRCULATORY as dark triangles, from BANC's own super_class
#   * the eleven canary cell types (ten intrinsic + OA-VUMa5, data/derived/dcv_appearance/canary_cell_types.csv)
#     as open circles at the type's modal position, labelled with ggrepel
# and, for figure S10, the same trio at the same coordinates coloured by any
# other per-neuron / per-type quantity (f5_umap_quad(): the (d) DCV map plus the g/h/i trio).
#
# Asset names carry a `_gg` stem (neuron_embedding_euclidean_gg{suffix}, ...): the python
# producers still write their own preview PNGs under the bare names, so the R assets cannot be
# overwritten by a python re-run, but they can fall out of date behind a re-banked layout, which is
# why figure5_assemble_v2.py checks the R asset's mtime against the layout it was drawn from.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_repertoire_umaps.R")
#   build_figure5_embeddings()            # production family
#   build_figure5_embeddings("_fused")    # the encoder-mirror family
#
# Authored at 1.6x the 1.94 in h/i/j slot (pages draw panels at 0.625 of saved size, so text lands at the house size).

suppressMessages({ library(dplyr); library(ggplot2); library(readr); library(arrow); library(ggrepel) })
if (!exists("save_panel")) {
  source("R/startup/get_colours.R"); source("R/startup/theme.R"); source("R/startup/stats_sidecar.R")
}

# House migration: Figure 2's third-width slot on the R page (pages_figure2_r.R) less the 8 pt tag gutter;
# authored wider than the slot would draw type at 3.6-4.9 pt, so these are authored at the slot's width.
SLOT_HIJ_IN <- PAGE_W / 3 - 8 / 72
S9_NEURON_EMB_IN <- 2.85   # saved; drawn 1.78 in on figure S9 at PANEL_SCALE
CANARY_CSV  <- "data/derived/dcv_appearance/canary_cell_types.csv"
# figure 6(i)-(k): number a canary ring only when its nearest other canary is this far away, as a
# fraction of the panel's range on each axis ("number only the separators"; see f5_umap_panel).
# Set from the measured nearest-neighbour spread.
CANARY_LABEL_SEP <- 0.06
# The `banc` family does not read this file's raw score directly -- it routes through banc.dcv.all
# (f5_files below) -- but the path stays named here so a grep for the export finds every producer
# that depends on it.
SOMA_DCV    <- "data/banc/banc_888_soma_dcv_density_scores_v2.parquet"
ANN_CACHE   <- "data/banc/banc_888_annotations_cache.feather"

# ---- each family reads its density on its own key ---------------------------------------------
# Read on the wrong key (e.g. the _fafbcell family's FAFB root ids joined against BANC nucleus_ids)
# the join matches nothing and the panel draws grey dots under a soma-DCV-percentile legend, with
# no error. Check the sidecar's `unscored (gray) neurons` count and look at the page.
#
# Keys mirror O2 script panel_utils.py's soma_dcv()/annotations_cache() rather than being
# re-derived: for `fafb_root` the density comes from the same FAFB file but read on `fafb_783_id`,
# because a nucleus-keyed density cannot reach a root-keyed neuron.
#
# `banc_root` is the BANC whole-cell family (`_banccell*`,
# e.g. `_banccelldark3`), whose neurons are v888 root ids in a column named nucleus_id -- the
# python side's annotations_cache/soma_dcv(dataset = "banc_root"). Routed to plain "banc" those
# root ids would be joined against BANC nucleus ids and match nothing.
f5_ds <- function(suffix = "") {
  if (grepl("fafbcell", suffix, fixed = TRUE)) "fafb_root"
  else if (grepl("fafb", suffix, fixed = TRUE)) "fafb"
  else if (grepl("banccell", suffix, fixed = TRUE)) "banc_root"
  else "banc"
}

#' What the colour channel measures, named on the panel and in its legend.
f5_dcv_name <- function(dataset = "banc")
  if (identical(f5_files(dataset)$dcv, "cell")) "whole-cell DCV density" else "cell body DCV density"

f5_files <- function(dataset = "banc") switch(dataset,
  # The production BANC family reads the PAPER'S density, not the export's raw `dcv_density_score` (all vesicle kinds,
  # no NP carve, no afferent NA-out): figure S10(a)/(d) mark the DCV-rich cut, and banc_threshold
  # (data/thresholds/peptidergic_threshold.rds) is fitted on banc.dcv's NP-carved `banc_soma_dcv_density` (compute_threshold.R).
  # Keyed `banc_id` (= the nucleus_id, cast to text inside arrow by the loader).
  banc      = list(ann = ANN_CACHE, dcv = "paper_banc", ann_id = "nucleus_id", dcv_id = "banc_id"),
  fafb      = list(ann = "data/fafb/fafb_783_meta.feather",
                   dcv = "data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet",
                   ann_id = "nucleus_id", dcv_id = "nucleus_id"),
  # The FAFB cell family is coloured by the cell model's density, not the soma model's, so the page built on
  # whole-cell detections describes its neurons with the same detector.
  fafb_root = list(ann = "data/fafb/fafb_783_rootid_annotations.feather",
                   dcv = "cell", ann_id = "nucleus_id", dcv_id = "root_783"),
  # The BANC cell family: the same annotation cache read on its v888 `root_id` (100% of the
  # whole-cell export's roots are v888 ids), and the soma score read on its
  # `banc_888_id`, i.e. the same root key -- exactly what panel_utils.soma_dcv(dataset =
  # "banc_root") does under DCV_SOMA_VINTAGE=v2, the vintage the family was built on.
  # Soma, not whole-cell, deliberately, and unlike fafb_root: BANC has no defined whole-cell
  # per-neuron density (banc_load_meta.R defines none; banc_888_cell_dcv_per_neuron.csv.gz
  # carries counts, not a density), and inventing one in a panel would be a second definition.
  # f5_dcv_name() therefore says "soma DCV density" on these panels, which is true.
  # The PAPER'S soma density, not the raw export: the export's `dcv_density_score` is the all-kinds score, max per
  # root, with no NP carve and no afferent NA-out, while the same page's DCV-rich cohort is cut on the NP-carved,
  # afferent-NA'd density; reading it would colour (i)/(j) by one quantity and (k)'s membership by another.
  # `dcv = "paper_banc"` routes f5_dcv_pct() to banc.dcv.all$banc_soma_dcv_density (banc_load_meta.R:
  # np_carveout + afferent NA-out), the quantity build_dcv_rich_cohort.py reproduces exactly.
  # `banc` (the production soma family: figure S10's neuron embeddings, S11's grid) reads the same density.
  banc_root = list(ann = ANN_CACHE, dcv = "paper_banc",
                   ann_id = "root_id", dcv_id = "banc_root_id"),
  stop("f5_files: unknown dataset ", dataset))
MARK_COL    <- function() unname(paper.cols[["dcv_family_motor"]])   # near-black, one key for both markers

# ---- data ---------------------------------------------------------------------------------
#' Read a table with its 18-digit id column exact, whatever integer type it is stored as.
#'
#' The defect this prevents: `neuron_embeddings_fafbcell.parquet` stores
#' nucleus_id as uint64; the BANC production file stores it as int64. R's arrow maps int64
#' to bit64::integer64 (exact) and uint64 to double (not exact), so `as.character()` would turn
#' 720575940603201452 into 720575940603201408 and the join would find 78 of 7,403 rows. Python reads
#' both exactly, so only an R panel is affected: the file is fine, the R type mapping is not.
#'
#' Casting inside arrow, before anything reaches R's numeric types, is exact for either storage
#' type and needs no knowledge of which one a file happens to use. That matters because the
#' asymmetry is invisible: nothing about `nucleus_id` says which integer type it was written as.
f5_read_exact <- function(fp, cols, id_col) {
  rd <- if (grepl("\\.feather$", fp)) arrow::read_feather else arrow::read_parquet
  tb <- rd(fp, col_select = dplyr::all_of(cols), as_data_frame = FALSE)
  i <- match(id_col, names(tb))
  if (is.na(i)) stop("f5_read_exact: ", fp, " has no column ", id_col)
  df <- as.data.frame(tb)
  df[[id_col]] <- trimws(as.vector(tb$column(i - 1L)$cast(arrow::string())))
  df
}

#' A join that misses everything must say so. A BANC-keyed density joined to FAFB root ids gives no
#' error and a finished-looking panel whose colour channel is empty. `gt_tables()` warns above 50%
#' missing; here anything over 20% missing is worth a look, because
#' these tables are meant to cover the cohort.
f5_warn_join <- function(x, what, src) {
  miss <- mean(is.na(x))
  if (miss > 0.999)
    warning(sprintf(paste0("%s: the join matched NOTHING (%d rows, all NA) for %s -- almost ",
                           "certainly a KEY mismatch, not missing data. FAFB and BANC id spaces ",
                           "share zero ids."),
                    what, length(x), src), call. = FALSE)
  else if (miss > 0.20)
    warning(sprintf("%s: %.1f%% of %d rows are NA after the join (%s)", what, 100 * miss,
                    length(x), src), call. = FALSE)
  invisible(miss)
}

f5_annotations <- function(dataset = "banc") {
  f <- f5_files(dataset)
  fp <- f$ann
  if (!file.exists(fp)) stop("f5_annotations: ", fp, " is ABSENT (dataset ", dataset, ")")
  # the id is read from f$ann_id (`root_id` for banc_root) and returned AS `nucleus_id`, the name
  # every caller joins on; cast to text inside arrow, so an 18-digit root never passes through double
  a <- f5_read_exact(fp, c(f$ann_id, "cell_type", "super_class", "side"), f$ann_id)
  if (f$ann_id != "nucleus_id") a <- dplyr::rename(a, nucleus_id = !!rlang::sym(f$ann_id))
  a %>%
    filter(grepl("^[0-9]+$", nucleus_id)) %>% distinct(nucleus_id, .keep_all = TRUE)
}

#' Whole-cell DCV density per FAFB root: v2 detections per um of cable, the definition
#' fafb_load_meta.R gives `dcv_density` (cell_dcv_n_v2 / cable_length), read from the same two files.
f5_cell_density <- function() {
  agg <- "data/fafb/fafb_783_cell_dcv_v2_agg.csv"; mor <- "data/fafb/fafb_783_meta_np.csv"
  for (fp in c(agg, mor)) if (!file.exists(fp)) stop("f5_cell_density: ", fp, " is ABSENT")
  v2 <- readr::read_csv(agg, col_types = readr::cols(root_783 = "c", .default = readr::col_double()))
  cl <- readr::read_csv(mor, col_select = c("root_783", "cable_length"),
                        col_types = readr::cols(root_783 = "c", .default = readr::col_double()))
  d <- v2 %>% dplyr::inner_join(cl, by = "root_783") %>%
    dplyr::transmute(nucleus_id = root_783,
                     dcv_density = dplyr::if_else(cable_length > 0, cell_dcv_n_v2 / cable_length, NA_real_))
  f5_warn_join(d$dcv_density, "cable_length for v2-scored roots", mor)
  d
}

#' The paper's BANC soma DCV density (NP-carved, afferent NA'd: banc_load_meta.R) per v888 root, with its
#' percentile taken over the whole DATASET (every scored neuron of banc.dcv.all, the house percentile domain) before
#' collapsing to roots, so the domain is not the family's sample. A root carrying >1 scored nucleus takes the
#' max (as panel_utils.paper_soma_density_by_id does), and the count is reported.
f5_paper_banc_pct <- function(id_col = "banc_root_id") {
  if (!exists("banc.dcv.all"))
    stop("f5_paper_banc_pct: banc.dcv.all is not loaded -- source R/startup/load_light.R first")
  for (v in c(id_col, "banc_soma_dcv_density"))
    if (!v %in% names(banc.dcv.all)) stop("f5_paper_banc_pct: banc.dcv.all has no column ", v)
  d <- tibble::tibble(nucleus_id = trimws(as.character(banc.dcv.all[[id_col]])),
                      dcv_density = suppressWarnings(as.numeric(banc.dcv.all$banc_soma_dcv_density)))
  d$dcv_pct <- dcv_pct(d$dcv_density)            # the dataset-wide domain; NA (afferent/unscored) stays NA
  d <- d %>% filter(!is.na(nucleus_id), grepl("^[0-9]+$", nucleus_id))
  n_multi <- sum(duplicated(d$nucleus_id))
  if (n_multi) message("  f5_paper_banc_pct: ", n_multi, " roots carry >1 scored nucleus; max kept")
  d %>% group_by(nucleus_id) %>%
    summarise(dcv_pct = if (all(is.na(dcv_pct))) NA_real_ else max(dcv_pct, na.rm = TRUE),
              dcv_density = if (all(is.na(dcv_density))) NA_real_ else max(dcv_density, na.rm = TRUE),
              .groups = "drop")
}

#' Per-neuron DCV density and its within-dataset percentile, keyed `nucleus_id`. Soma model for
#' BANC and FAFB-soma; whole-cell model for the FAFB cell family.
f5_dcv_pct <- function(dataset = "banc") {
  f <- f5_files(dataset)
  if (identical(f$dcv, "cell")) {
    s <- f5_cell_density()
    s$dcv_pct <- dcv_pct(s$dcv_density)
    return(s)
  }
  if (identical(f$dcv, "paper_banc")) return(f5_paper_banc_pct(f$dcv_id))
  if (!file.exists(f$dcv)) stop("f5_dcv_pct: ", f$dcv, " is ABSENT (dataset ", dataset, ")")
  s <- f5_read_exact(f$dcv, c(f$dcv_id, "dcv_density_score"), f$dcv_id) %>%
    rename(nucleus_id = !!rlang::sym(f$dcv_id)) %>%
    group_by(nucleus_id) %>%
    # max(na.rm) of an all-NA group is -Inf with a warning; an unscored neuron must stay NA
    summarise(dcv_density = if (all(is.na(dcv_density_score))) NA_real_ else max(dcv_density_score, na.rm = TRUE),
              .groups = "drop")
  s$dcv_pct <- dcv_pct(s$dcv_density)      # NA stays NA: unscored is not 0th-percentile
  s
}

#' The (h)/(i) neuron table with super_class and DCV percentile joined on nucleus_id (as character).
f5_neurons <- function(suffix = "") {
  fp <- sprintf("data/derived/dcv_appearance/neuron_embeddings%s.parquet", suffix)
  if (!file.exists(fp)) stop(fp, " is ABSENT -- run O2 script figure5_neuron_embeddings.py first.")
  d <- f5_read_exact(fp, names(arrow::read_parquet(fp, as_data_frame = FALSE)), "nucleus_id")
  ds  <- f5_ds(suffix)
  ann <- f5_annotations(ds) %>% select(nucleus_id, super_class)
  d <- d %>% left_join(ann, by = "nucleus_id") %>% left_join(f5_dcv_pct(ds), by = "nucleus_id")
  f5_warn_join(d$dcv_pct, sprintf("%s percentile (%s)", f5_dcv_name(ds), ds), fp)
  f5_warn_join(d$super_class, sprintf("super_class (%s)", ds), fp)
  attr(d, "source") <- fp
  d
}

#' The (j) cell-type table with the type's modal super_class and its median soma DCV percentile.
f5_types <- function(suffix = "") {
  fp <- sprintf("data/derived/dcv_appearance/celltype_embedding%s.csv", suffix)
  if (!file.exists(fp)) stop(fp, " is ABSENT -- run O2 script figure5_celltype_embedding.py first.")
  d <- readr::read_csv(fp, show_col_types = FALSE)
  ds  <- f5_ds(suffix)
  ann <- f5_annotations(ds) %>% left_join(f5_dcv_pct(ds), by = "nucleus_id")
  ts <- ann %>% filter(cell_type %in% d$cell_type) %>% group_by(cell_type) %>%
    summarise(super_class = { s <- super_class[!is.na(super_class)]
                              if (length(s)) names(sort(table(s), decreasing = TRUE))[1] else NA_character_ },
              dcv_pct = suppressWarnings(median(dcv_pct, na.rm = TRUE)), n_neurons = n(), .groups = "drop")
  d <- d %>% left_join(ts, by = "cell_type")
  attr(d, "source") <- fp
  d
}

#' The canary set's transmitter member, named from the csv (never typed, so subtitles follow the set).
f5_canary_phrase <- function() {
  can <- f5_canaries()
  tier <- if ("tier" %in% names(can)) can$tier else rep("peptide", nrow(can))
  n_pep <- sum(tier == "peptide"); tr <- can[tier == "transmitter", , drop = FALSE]; n_ref <- sum(tier == "reference")
  tr_tx <- if (nrow(tr)) sprintf(" and the %s type %s", tr$peptide[1], tr$cell_type[1]) else ""
  sprintf("the %d canary cell types (%d intrinsic known-peptide types%s) and, %d-%d, %d DCV-rich reference types with no known peptide",
          n_pep + nrow(tr), n_pep, tr_tx, n_pep + nrow(tr) + 1, nrow(can), n_ref)
}
f5_canaries <- function() {
  if (!file.exists(CANARY_CSV)) stop(CANARY_CSV, " is ABSENT -- run O2 script figure5_canary_types.py (removed in aeac5733bf).")
  readr::read_csv(CANARY_CSV, show_col_types = FALSE) %>% arrange(rank)
}

#' Modal centre of a point set: the mean of the points in the densest 2-D histogram bin (the same
#' statistic O2 script panel_utils.py:annotate_canaries uses -- a UMAP can be disconnected, so a
#' type's mean can land in empty space between lobes; its mode always lands on the data).
f5_modal_centre <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]   # One mask: subsetting x first
                                                              # desynchronised the second test
  if (!length(x)) return(c(NA_real_, NA_real_))
  if (length(x) < 4) return(c(mean(x), mean(y)))
  nb <- max(8, min(48, floor(sqrt(length(x)) / 2)))
  xb <- cut(x, breaks = seq(min(x), max(x), length.out = nb + 1), include.lowest = TRUE, labels = FALSE)
  yb <- cut(y, breaks = seq(min(y), max(y), length.out = nb + 1), include.lowest = TRUE, labels = FALSE)
  tb <- table(xb, yb); i <- which(tb == max(tb), arr.ind = TRUE)[1, ]
  sel <- xb == as.integer(rownames(tb)[i[1]]) & yb == as.integer(colnames(tb)[i[2]])
  c(mean(x[sel]), mean(y[sel]))
}

# ---- the one UMAP drawing function --------------------------------------------------------
#' @param d data frame with x/y columns, `cell_type`, `super_class`, and the colour column
#' @param colour_scale a ggplot2 colour scale for `colour`; NULL draws in one grey
#' @param markers draw the motor dots / visceral triangles
#' Marginal density strips for a UMAP panel: the x-density of each group above the map and the y-density at its right, so a
#' reader sees which groups each axis separates -- on (h) the right lobe is the optic-lobe,
#' vesicle-poor half, which the coloured map alone does not say.
#' Alignment: the map is drawn under coord_equal with NO expansion and the strips share its exact
#' limits with no expansion; the patchwork cell heights are set to the data aspect so the map fills
#' its cell and the strips line up with its panel. The legends are collected under the whole
#' composite, so the map cell holds only the panel.
#' @param p the map from f5_umap_panel() (legend at the bottom; its coord is replaced here)
#' @param d the drawn points; `group` a factor column of d; `cols` named colours for its levels
#' @param strip the strips' share of the map's width / height
#' @param strip_legend draw the strips' line key; FALSE when the map already keys the same groups
.f5_with_marginals <- function(p, d, x, y, group = NULL, cols = NULL, strip = 0.22, lwd = 0.45,
                               strip_legend = TRUE) {
  # Ungrouped is the default: the density strips are for all points, not split into coloured sets (eleven
  # community curves would draw over each other on (k)). Pass `group` to split them;
  # with group = NULL there is one density per axis over every drawn point, and no strip key.
  ungrouped <- is.null(group)
  xr <- range(d[[x]], na.rm = TRUE); yr <- range(d[[y]], na.rm = TRUE)
  dd <- if (ungrouped) d else d[!is.na(d[[group]]), ]
  if (ungrouped) strip_legend <- FALSE
  # Leaf elements: theme_paper() sets axis.text.x/.y and panel.grid.major explicitly, so blanking
  # the parents does nothing; blanking only those leaves "density", "fx" and tick numbers
  base <- theme_house(legend = "none") +
    theme(axis.title.x = element_blank(), axis.title.y = element_blank(),
          axis.text.x = element_blank(), axis.text.y = element_blank(),
          axis.ticks.x = element_blank(), axis.ticks.y = element_blank(),
          axis.line.x = element_blank(), axis.line.y = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          plot.margin = margin(0, 0, 0, 0), legend.position = "none")
  # one line, in the structural grey the points already use -- never a hex literal (colours come from settings/paper_colours.csv)
  .strip_col <- unname(paper.cols[["reference_grey"]])
  .dens <- function(mapping, bounds_) {
    g <- ggplot(dd, mapping)
    if (ungrouped) {
      g + geom_density(linewidth = lwd, adjust = 1.2, bounds = bounds_, colour = .strip_col)
    } else {
      g + geom_density(linewidth = lwd, adjust = 1.2, key_glyph = "path",
                       show.legend = strip_legend, bounds = bounds_) +   # bounds: reflect at the map's edges (round 2 #14)
        scale_colour_manual(values = cols, name = NULL)
    }
  }
  .aes_x <- if (ungrouped) aes(x = .data[[x]]) else aes(x = .data[[x]], colour = .data[[group]])
  .aes_y <- if (ungrouped) aes(y = .data[[y]]) else aes(y = .data[[y]], colour = .data[[group]])
  top <- .dens(.aes_x, xr) +
    scale_x_continuous(limits = xr, expand = c(0, 0)) + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    base
  right <- .dens(.aes_y, yr) +
    scale_y_continuous(limits = yr, expand = c(0, 0)) + scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    base
  # The white under the traces. `bounds` reflects each density at the map's edges, so a trace need
  # not return to zero, and the band under its minimum -- unmarked, since the strips carry no axis --
  # reads as a gap between the trace and the map it is the marginal of. Each strip's axis starts just
  # below its trace's own minimum, and the strip's share shrinks by the same fraction, so the curve
  # keeps exactly its drawn scale (inches per unit density) and only the empty band goes.
  .rng <- function(g, col) { v <- ggplot2::layer_data(g)[[col]]; range(v[is.finite(v)]) }
  .cut <- function(r) {    # c(new lower limit, new axis span / old): both spans carry the same 5% top expansion
    lo <- max(0, r[1] - 0.06 * diff(r)); c(lo, (r[2] - lo) / r[2])
  }
  ct <- .cut(.rng(top, "y")); cr <- .cut(.rng(right, "x"))
  top <- top + scale_y_continuous(limits = c(ct[1], NA), expand = expansion(mult = c(0, 0.05)), oob = scales::oob_keep)
  right <- right + scale_x_continuous(limits = c(cr[1], NA), expand = expansion(mult = c(0, 0.05)), oob = scales::oob_keep)
  strip_t <- strip * ct[2]; strip_r <- strip * cr[2]
  # the map: exact limits, no expansion, so its panel edges are the strips' edges
  p <- p + coord_equal(xlim = xr, ylim = yr, expand = FALSE, clip = "off") +
    # Zero margin on the map too, as on the strips: theme_paper()'s margin would leave a gap on every
    # side of the map that faces a strip, and the strips would read as detached curves, not as its
    # marginals. clip = "off" keeps the repelled canary numbers drawable past the panel edge.
    theme(plot.margin = margin(0, 0, 0, 0))
  # The key gets a fixed-height row of its own. patchwork's collected guide row is
  # `sum(0.5null, <key>, 0.5null)`, i.e. One NULL unit tall, so it competes with the map and strips for
  # every spare inch: the map (coord_equal) letterboxes inside its cell and the strips' panels float off
  # it. The key is measured once as collected, then placed in a guide_area() whose row is that
  # height in inches, so every null unit in the composite belongs to the map or a strip.
  .lt <- theme(legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0),
               legend.box.spacing = unit(0, "pt"),
               # Zero margin on every cell, the spacer and the key area included: plot_spacer() and
               # guide_area() carry theme_paper()'s 10 pt plot.margin, and patchwork sizes a row's
               # gutters by its widest member -- so the spacer would put 10 pt above and below the top
               # trace and the key area 10 pt either side of the map and trace.
               plot.margin = margin(0, 0, 0, 0),
               legend.spacing.y = unit(1, "pt"), legend.key.height = unit(0.35, "lines"),
               legend.key.width = unit(0.9, "lines"), legend.key.spacing.x = unit(4, "pt"),   # 1.4 lines clipped "other" at the right edge
               legend.text = element_text(size = pt_theme(HOUSE_PT$text)), legend.title = element_text(size = pt_theme(HOUSE_PT$text)))
  asp <- diff(yr) / diff(xr)
  probe <- (top + patchwork::plot_spacer() + p + right) +
    patchwork::plot_layout(ncol = 2, widths = c(1, strip_r), heights = c(strip_t * asp, asp), guides = "collect") & .lt
  grDevices::pdf(NULL); g0 <- patchwork::patchworkGrob(probe)
  hs <- as.character(g0$heights); kr <- which(grepl("null", hs) & grepl("cm|pt|in", hs))
  key_in <- if (length(kr)) sum(grid::convertHeight(g0$heights[kr], "in", valueOnly = TRUE)) else 0
  grDevices::dev.off()
  if (!length(kr)) warning(".f5_with_marginals: no collected key row found in the composite; the key row is 0 in", call. = FALSE)
  # row 3 is an empty 7 pt band between map and key: a canary number repelled below the map lands there
  lay <- c(patchwork::area(1, 1), patchwork::area(1, 2), patchwork::area(2, 1), patchwork::area(2, 2),
           patchwork::area(3, 1, 3, 2), patchwork::area(4, 1, 4, 2))
  out <- (top + patchwork::plot_spacer() + p + right + patchwork::plot_spacer() + patchwork::guide_area()) +
    patchwork::plot_layout(design = lay, widths = c(1, strip_r),
                           heights = unit(c(strip_t * asp, asp, 7 / 72, key_in), c("null", "null", "in", "in")),
                           guides = "collect") & .lt
  # the outer margin is the composite's own (its plot_annotation theme), set after `&`, which reaches it
  # too: room for the trace strokes at the top and right edges and for a canary number repelled past
  # the map's left edge
  out <- out + patchwork::plot_annotation(theme = theme(plot.margin = margin(4, 4, 2, 8)))
  attr(out, "f5_geom") <- c(asp = asp, strip_t = strip_t, strip_r = strip_r)   # for .f5_marginal_h()
  out
}

#' Height for a `.f5_with_marginals()` composite saved at width `w`: exactly the height its content
#' needs at that width, so the canvas leaves no slack. The map is coord_equal, so patchwork gives any
#' spare canvas to the strips' cells: a canvas too tall floats the top trace above the map, one too
#' wide floats the right trace off its side. Both show as white round the traces, and since
#' trim_white() keeps interior white, as a taller asset.
#' The fixed furniture (legend block, outer margins) is measured from the composite's gtable rather
#' than typed; the map then takes the remaining width split 1 : strip_r with the right strip, and the
#' height follows from the data aspect and the top strip's share.
#' @param pm the composite returned by .f5_with_marginals()
.f5_marginal_h <- function(pm, w) {
  geo <- attr(pm, "f5_geom")
  if (is.null(geo)) stop(".f5_marginal_h: composite carries no f5_geom attribute (not from .f5_with_marginals?)")
  g <- patchwork::patchworkGrob(pm)
  grDevices::pdf(NULL, width = w, height = w); on.exit(grDevices::dev.off())
  fh <- grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE)   # null units count 0: fixed part only
  fw <- grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE)
  map_w <- (w - fw) / (1 + geo[["strip_r"]])
  map_w * geo[["asp"]] * (1 + geo[["strip_t"]]) + fh
}

#' @param canaries label the canary types
#' @param pt_size, pt_alpha the base point size/alpha (all-neuron panels are small and translucent)
f5_umap_panel <- function(d, x, y, colour = NULL, colour_scale = NULL, title = NULL, subtitle = NULL,
                          markers = TRUE, canaries = TRUE, canary_labels = TRUE, canary_numbers = FALSE,
                          pt_size = 0.18, pt_alpha = 0.45,
                          label_size_pt = HOUSE_PT$text, legend = TRUE, canary_key = FALSE, label_point_pad = 0.8,
                          canary_label_sep = NULL) {
  d <- d %>% filter(is.finite(.data[[x]]), is.finite(.data[[y]]))
  base <- if (is.null(colour)) {
    ggplot(d, aes(x = .data[[x]], y = .data[[y]])) +
      geom_point(shape = 16, size = pt_size, alpha = pt_alpha, colour = unname(paper.cols[["reference_grey"]]))
  } else {
    ggplot(d, aes(x = .data[[x]], y = .data[[y]], colour = .data[[colour]])) +
      geom_point(shape = 16, size = pt_size, alpha = pt_alpha) + colour_scale
  }
  p <- base
  # Efferent markers. Closed dark dots for motor, dark triangles for
  # visceral_circulatory (BANC's ascending_visceral_circulatory is folded into it), drawn
  # on top of the cloud and UNLABELLED. One near-black key for both so the shape is the code.
  if (markers) {
    mk <- d %>% filter(super_class %in% c("motor", "visceral_circulatory", "ascending_visceral_circulatory")) %>%
      mutate(marker = ifelse(super_class == "motor", "motor", "visceral / circulatory"))
    if (nrow(mk)) {
      p <- p + geom_point(data = mk, aes(x = .data[[x]], y = .data[[y]], shape = marker),
                          colour = MARK_COL(), size = ifelse(mk$marker == "motor", 0.55, 0.9),
                          alpha = 0.9, inherit.aes = FALSE) +
        scale_shape_manual(values = c("motor" = 16, "visceral / circulatory" = 17), name = NULL,
                           guide = guide_legend(override.aes = list(size = 2)))
    }
  }
  got <- NULL
  if (canaries) {
    can <- f5_canaries()
    got <- bind_rows(lapply(can$cell_type, function(t) {
      s <- d[d$cell_type %in% t, ]        # %in%, not ==: == keeps every NA-typed row as an all-NA row
      ce <- f5_modal_centre(s[[x]], s[[y]])
      tibble(cell_type = t, n = nrow(s), cx = ce[1], cy = ce[2])
    }))
    have <- got %>% filter(is.finite(cx))
    miss <- setdiff(can$cell_type, have$cell_type)
    if (length(miss)) warning("f5_umap_panel: canary type(s) ABSENT from this layout, not drawn: ",
                              paste(miss, collapse = ", "), call. = FALSE)
    if (nrow(have)) {
      # The canary circles carry a white fill (drawn above the marker layer, so they read on black), and the labels
      # are pushed out of the data into the panel's empty margin: xlim/ylim widen the repel box past the data range,
      # force is doubled and the padding raised, so leaders run outwards instead of across the cloud.
      # pad 0.04 keeps labels inside the saved asset (larger values push them past the device edge) while still
      # preferring the margin over the cloud
      rx <- range(d[[x]]); ry <- range(d[[y]]); pad <- 0.08   # 0.04 -> 0.08 with a wider plot margin (round 2)
      p <- p + geom_point(data = have, aes(x = cx, y = cy), shape = 21, size = 2.2, stroke = 0.9,
                          colour = "black", fill = "white", alpha = 0.85, inherit.aes = FALSE)
      # canary_labels = FALSE draws the rings only: on figure S10's 1.5 in neuron maps eleven
      # labels cannot be placed legibly -- the names are
      # read off the DCV map and the cell-type map of the same row.
      # canary_numbers = TRUE labels each ring with its index in f5_canaries() (1-11) instead of
      # its name (figure S10 row (a), where eleven names collide on 1.5 in maps, but a one- or two-digit label fits
      # beside every ring); the key lists the names
      have$lab <- if (canary_numbers) as.character(match(have$cell_type, can$cell_type)) else have$cell_type
      # Number only the separators: on figure 6(i)-(k) the fifteen rings pile into one corner and
      # repel passes cannot place fifteen numbers there. Every
      # canary keeps its ring; numbers are thinned, greedily and most-isolated first: a ring is
      # numbered only if no ring already numbered lies within `canary_label_sep` of it, distances
      # taken with each axis scaled to its data range. So every isolated canary is numbered and each
      # pile keeps one number. Not a plain threshold on nearest-neighbour distance: that can leave a
      # panel with NO numbers at all.
      # NULL numbers every ring. Which rings were numbered goes to the sidecar table.
      have$numbered <- TRUE
      if (!is.null(canary_label_sep) && nrow(have) > 1) {
        u <- cbind((have$cx - min(d[[x]])) / diff(range(d[[x]])), (have$cy - min(d[[y]])) / diff(range(d[[y]])))
        dm <- as.matrix(dist(u)); diag(dm) <- Inf
        have$nn_sep <- round(apply(dm, 1, min), 4)
        have$numbered <- FALSE
        for (i in order(-have$nn_sep, as.integer(have$lab)))
          if (!any(have$numbered) || min(dm[i, have$numbered]) >= canary_label_sep) have$numbered[i] <- TRUE
        message(sprintf("  canary numbers at sep >= %.3f: %d of %d rings numbered (%s); ring only: %s",
                        canary_label_sep, sum(have$numbered), nrow(have),
                        paste(have$lab[have$numbered], collapse = " "),
                        paste(have$lab[!have$numbered], collapse = " ")))
        got <- got %>% left_join(have[, c("cell_type", "nn_sep", "numbered")], by = "cell_type")
      }
      if (canary_labels && canary_numbers) p <- p +
        ggrepel::geom_text_repel(data = have[have$numbered, ], aes(x = cx, y = cy, label = lab),
                                 size = pt_size(label_size_pt), colour = "black", inherit.aes = FALSE,
                                 min.segment.length = 0, segment.size = 0.3, segment.colour = "black",
                                 # 0.8 point padding: with less, digits sit on their neighbours' ring strokes
                                 box.padding = 0.4, point.padding = label_point_pad, max.overlaps = Inf, seed = 42,
                                 bg.colour = "white", bg.r = 0.12, force = 9, force_pull = 0.25,
                                 # the default iteration budget stops short on figure 6(i)/(j), where all fifteen rings sit in one corner,
                                 # leaving labels in a row with crossing leaders. Same budget as .f5_canary_layers.
                                 max.iter = 50000, max.time = 5,
                                 xlim = c(rx[1] - pad * diff(rx), rx[2] + pad * diff(rx)),
                                 ylim = c(ry[1] - pad * diff(ry), ry[2] + pad * diff(ry))) +
        NULL
      # Names are not drawn at the rings: ggrepel overprints name pairs and no seed/padding/force/pull
      # setting clears both families, and a gutter layout bundles all eleven leaders where the rings
      # pile up. The g/h/i trio numbers the rings as S10(a) does (canary_numbers = TRUE: a digit fits
      # beside every ring) and can carry a "k name" key at the bottom (canary_key = TRUE) -- off for
      # the paper's g/h/i: the three-row key takes a third of the clouds' height on the page's smallest
      # row, so the names go in the figure legend and S10(a)'s key instead. Identity sits AT
      # the ring; no gutter is reserved, so the cloud keeps its width.
      if (canary_labels && canary_numbers && canary_key) {
        have$key <- factor(sprintf("%s %s", have$lab, have$cell_type),
                           levels = sprintf("%s %s", have$lab, have$cell_type)[order(as.integer(have$lab))])
        # The key rides a dummy alpha scale (shape is taken by the motor / visceral markers): one
        # invisible point per canary, and the guide draws a small ring glyph in a narrow key box so
        # four columns fit the 3.1 in saved width (the theme's 1.4-line boxes clipped "4 SMP588" and
        # "8 CB0108" at the right edge on the test render).
        p <- p +
          geom_point(data = have, aes(x = cx, y = cy, alpha = key), shape = 21, colour = NA, fill = NA,
                     size = 0.1, inherit.aes = FALSE, show.legend = TRUE) +
          scale_alpha_manual(name = NULL, values = setNames(rep(1, nlevels(have$key)), levels(have$key)),
                             guide = guide_legend(override.aes = list(shape = 21, colour = "black", fill = "white",
                                                                      size = 1.4, stroke = 0.6, alpha = 1),
                                                  nrow = 2, byrow = TRUE, order = 3,   # house: two lines at most
                                                  # key.height 0.85 lines: at the theme's 0.35 the 7 pt
                                                  # labels overflowed their rows and (i)'s community
                                                  # legend rode into the key's last row (test render)
                                                  theme = theme(legend.key.width = unit(0.6, "lines"),
                                                                legend.key.height = unit(0.85, "lines"),
                                                                legend.key.spacing.x = unit(3, "pt"))))
      }
    }
  }
  # Unboxed: no axes, no ticks, no titles -- the
  # coordinates have no units. Leaf elements, because theme_paper() sets them explicitly.
  p <- p + coord_equal(clip = "off") + labs(title = title, subtitle = subtitle) +
    theme_house() +
    theme(axis.title.x = element_blank(), axis.title.y = element_blank(),
          axis.text.x = element_blank(), axis.text.y = element_blank(),
          axis.ticks.x = element_blank(), axis.ticks.y = element_blank(),
          axis.line.x = element_blank(), axis.line.y = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          plot.margin = margin(6, 18, 2, 18),       # room for a canary label that overhangs the panel
          legend.position = if (legend) "bottom" else "none", legend.box = "vertical",
          legend.key.height = unit(0.35, "lines"), legend.key.width = unit(1.4, "lines"),
          legend.text = element_text(size = pt_theme(HOUSE_PT$text)), legend.title = element_text(size = pt_theme(HOUSE_PT$text)),
          legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(1, "pt"))
  attr(p, "canaries") <- got
  p
}

# ---- the three main-page panels --------------------------------------------------------------
# w_neuron: saved width of the two neuron embeddings. On the production family they are figure S9's,
# beside cluster_identity_density_banc, and must keep S9 under 9.0 in, so they
# are saved below the third-page slot (k) keeps; the mirror families keep the figure-2 slot.
build_figure5_embeddings <- function(suffix = "", fig = "figure_2",
                                     w_neuron = if (suffix == "") S9_NEURON_EMB_IN else SLOT_HIJ_IN * 1.6) {
  # The dataset name is derived from the suffix rather than passed, so the texts on these panels ("BANC neurons" /
  # "DCV-rich BANC cell types") name the right connectome for every family.
  ds_label <- if (grepl("fafb", suffix, fixed = TRUE)) "FAFB" else "BANC"
  if (nzchar(suffix)) message("  dataset label for suffix '", suffix, "': ", ds_label)
  nd <- f5_neurons(suffix); td <- f5_types(suffix)
  dcv_name <- f5_dcv_name(f5_ds(suffix))
  w <- SLOT_HIJ_IN * 1.6
  # the three neuron classes of S10(d), for the marginal strips: DCV-rich type = member of a type
  # drawn on (i); bottom decile = the lowest tenth of the soma DCV percentile; other = neither
  nd$dcv_class <- factor(dplyr::case_when(nd$cell_type %in% td$cell_type ~ "DCV-rich type",
                                          is.finite(nd$dcv_pct) & nd$dcv_pct <= 10 ~ "bottom decile",
                                          TRUE ~ "other"),
                         levels = c("DCV-rich type", "bottom decile", "other"))
  DCV_CLASS_COLS <- c("DCV-rich type" = unname(paper.cols[["highlight"]]), "bottom decile" = unname(paper.cols[["gaba"]]),
                      "other" = unname(paper.cols[["reference_grey"]]))
  recipe <- unique(nd$recipe); drop <- unique(nd$drop_setting)
  fmt <- function(x) format(x, big.mark = ",")
  # Grey points are not afferents: of the 64 grey neurons on _banccelldark3 every one has flow == "intrinsic"
  # (50 central_brain_intrinsic, 12 VNC intrinsic, 1 ascending, 1 visual_projection): 62 have no scored soma under
  # their v888 root and 2 have a scored soma with zero DCVs, which dcv_pct() leaves NA (a log-scale percentile needs
  # > 0). None is NA for want of a carve-out kind row.
  is_paper_banc <- identical(f5_files(f5_ds(suffix))$dcv, "paper_banc")
  col_src <- if (is_paper_banc)
    " (NP vesicles only, as for the DCV-rich call; percentile over every scored BANC neuron)" else ""
  # the nucleus-keyed `banc` family greys a different set: every one of its 148,049
  # nuclei is in the v2 export, but banc.dcv.all keeps neurons only, so glia, non-neuronal and unannotated
  # somata (25,623) have no paper density, and afferents (40) are NA'd by the loader
  grey_why <- if (is_paper_banc && f5_ds(suffix) == "banc")
    sprintf("gray neurons (%s) have no percentile: glial, non-neuronal or unannotated cell bodies, which the paper's density leaves out, afferents, or a scored cell body with no DCVs",
            fmt(sum(is.na(nd$dcv_pct))))
  else if (is_paper_banc)
    sprintf("gray neurons (%s) have no percentile: no scored cell body under their root, or a scored cell body with no DCVs",
            fmt(sum(is.na(nd$dcv_pct)))) else "unscored neurons are gray"
  # What "primary neurite" means for an efferent, and how many are drawn. A family whose drop
  # setting carries "+only:primary_neurite" keeps primary-neurite detections only. BANC's published split
  # skeletons leave efferents unsplit (343/344 motor, 186/186 visceral/circulatory SWCs entirely label 3), so
  # O2 script efferent_exit_split.py labels an efferent's primary neurite as the root -> peripheral-nerve
  # exit path, and efferents are drawn. The note says which definition was used and how many
  # are on the panel (counts read from the table drawn, never typed) and warns if they are near
  # zero, which would mean the panel was built from a bank without that split.
  pn_only <- any(grepl("only:primary_neurite", drop, fixed = TRUE))
  eff_note <- function(sc, unit) .f5_eff_note(sc, unit, pn_only)
  col_note <- paste(sprintf("Color: %s percentile%s (magma, bright = high); %s.", dcv_name, col_src, grey_why),
                    "Strips above and at the right: the density of each axis coordinate over all neurons drawn.")
  mk_note <- paste(sprintf("Closed dark dots: motor neurons; dark triangles: visceral/circulatory neurons (%s super_class).", ds_label),
                   "Open circles: ", f5_canary_phrase(), " chosen for sitting on the right lobe of the cosine layout, each at its modal position; a ring is numbered (the numbering of Figure S24a; names in the legend) only where it stands apart from the other canaries.")
  mk_note <- trimws(paste(mk_note, eff_note(nd$super_class, "neurons")))
  # Count explained by position is read, never typed: a literal stays behind when the layout moves.
  # python/presynapse/umap_count_by_position.py banks it; without the json the clause is dropped, loudly.
  .cbp_f <- sprintf("data/derived/dcv_appearance/neuron_embedding_count_by_position%s.json", suffix)
  .cbp <- if (file.exists(.cbp_f)) jsonlite::fromJSON(.cbp_f) else NULL
  if (is.null(.cbp)) warning("build_figure5_embeddings: ", .cbp_f, " ABSENT -- the (i)/(j) 'count explained by ",
                             "position' clauses are OMITTED. Run python/presynapse/umap_count_by_position.py.", call. = FALSE)
  .pc <- function(v) sprintf("%.0f%%%%", 100 * v)   # doubled %: the result is spliced into a sprintf format below
  eu_cnt <- if (is.null(.cbp)) "" else sprintf("Position accounts for %s of the variance in log detection count (each neuron predicted from its %d nearest layout neighbors), against %s under cosine.",
                                               .pc(.cbp$euclidean$r2), .cbp$k, .pc(.cbp$cosine$r2))
  co_cnt <- if (is.null(.cbp)) "" else sprintf("Composition-dominated, not abundance-free: position alone accounts for %s of the variance in log detection count (neighborhood Spearman %.2f).",
                                               .pc(.cbp$cosine$r2), .cbp$cosine$spearman)
  # "The metric the representation was trained under" is true only of a learned map (the _fused encoder mirror,
  # whose midline map was trained by InfoNCE on cosine). A hand-metric family (_banccelldark3 and the other
  # recipe banks) trains nothing, and its page lead says so.
  cos_why <- if (grepl("fused", suffix, fixed = TRUE)) ", the metric the representation was trained under" else
    ", which ignores the vectors' length"
  specs <- list(
    list(name = "neuron_embedding_euclidean_gg", x = "fx", y = "fy",
         title = "Neuron embedding, Euclidean -- magnitude drives the layout",
         sub = sprintf(paste0("%s %s neurons (recipe %s, class drop %s), Euclidean distance on the per-neuron vectors WITH log detection count appended as one further dimension, at variance matched to the representation's own (--mag-weight). ", eu_cnt, " %s %s"),
                       fmt(nrow(nd)), ds_label, recipe, drop, col_note, mk_note)),
    list(name = "neuron_embedding_cosine_gg", x = "gx", y = "gy",
         title = "Neuron embedding, cosine -- composition only",
         sub = sprintf(paste0("The same %s neurons and vectors under cosine distance", cos_why, ". ", co_cnt, " %s %s"),
                       fmt(nrow(nd)), col_note, mk_note)))
  got_all <- list()
  # Cut at a genuine gap. range let one neuron set the frame: on the
  # adopted learned map the Euclidean layout ran x -5.9 to 13.7 with its 0.05th percentile at 3.2,
  # so two thirds of the panel drew empty. Same rule as panel_utils.clip_outlier_axes -- cut only
  # where the data is discontinuous (the widest gap beyond the 5th/95th percentile, and only if it
  # exceeds 15 % of the 5-95 spread) -- and say what fell outside. Applied to the data, not the
  # coord, so the map, the strips and the label repel all see one set.
  .gap_keep <- function(v, frac = 0.15) {
    v <- v[is.finite(v)]; q <- stats::quantile(v, c(0.05, 0.95), names = FALSE); spread <- diff(q)
    lo <- min(v); hi <- max(v)
    for (side in c("hi", "lo")) {
      tail_v <- sort(if (side == "hi") v[v >= q[2]] else v[v <= q[1]])
      if (length(tail_v) > 2) {
        g <- diff(tail_v); k <- which.max(g)
        if (g[k] > frac * spread) {
          if (side == "hi") hi <- tail_v[k] else lo <- tail_v[k + 1]
        }
      }
    }
    c(lo, hi)
  }
  for (s in specs) {
    .kx <- .gap_keep(nd[[s$x]]); .ky <- .gap_keep(nd[[s$y]])
    .keep <- nd[[s$x]] >= .kx[1] & nd[[s$x]] <= .kx[2] & nd[[s$y]] >= .ky[1] & nd[[s$y]] <= .ky[2]
    if (any(!.keep)) message(sprintf("  %s: %d of %d neurons fall beyond a gap in the layout and are not drawn (x kept [%.2f, %.2f], y [%.2f, %.2f])",
                                     s$name, sum(!.keep), length(.keep), .kx[1], .kx[2], .ky[1], .ky[2]))
    nd_s <- nd[.keep, ]
    p_map <- f5_umap_panel(nd_s, s$x, s$y, colour = "dcv_pct",
                           # the narrow S10 asset (w_neuron 2.85 in) takes a shorter bar: with a 0.8 in bar the one-line title runs
                           # off both sides of the asset under the house theme, and wrapping the title costs page height
                           colour_scale = dcv_pct_colour(name = paste(dcv_name, "percentile"),
                                                         guide = guide_house_bar(width_in = if (w_neuron < 3) 0.5 else 0.8)),
                           title = NULL, subtitle = NULL, canary_numbers = TRUE, canary_key = FALSE,
                           # Point size follows N: 0.18/0.45 suit the soma family's ~148k neurons; the whole-cell primary-neurite bank
                           # draws ~7k, and at that size the panel would read as an empty field.
                           pt_size = if (nrow(nd_s) < 20000) 0.45 else 0.18,
                           pt_alpha = if (nrow(nd_s) < 20000) 0.7 else 0.45,
                           canary_label_sep = CANARY_LABEL_SEP)
    got_all[[s$name]] <- attr(p_map, "canaries")
    # marginal densities by the classes S10(d) draws: members of a DCV-rich type, the bottom decile
    # of scored somata, or neither. The composite carries the title/subtitle as a
    # plot_annotation (the (e) pattern), so the draft wraps them over the whole asset and the _main
    # asset is the composite without them.
    # ungrouped strips; DCV_CLASS_COLS is still used by the S11(d) panel below
    p_main <- .f5_with_marginals(p_map, nd_s, s$x, s$y)
    p <- p_main + patchwork::plot_annotation(title = s$title, subtitle = s$sub)
    # The draft asset gets the height its ~60-word subtitle needs on top of the plot: at 3.1 in
    # wide the wrapped text alone is ~2 in, and a draft saved at w * 1.18 left the panel
    # viewport with zero height -- which surfaces as ggrepel's "Viewport has zero dimension(s)".
    # The _main asset is pinned, so the page never sees the text block.
    # h_main w * 0.95 keeps the h/i/j row within the page budget
    save_panel(p, paste0(s$name, suffix), w = w_neuron,
               h = w_neuron * 1.0 + label_block_height(plot_label_text(p), w_neuron),
               fig = fig, h_main = .f5_marginal_h(p_main, w_neuron), p_main = p_main)
    write_stat_sidecar(file.path("figures", fig, "links", paste0(s$name, suffix)),
                       title = s$title,
                       lines = c(sprintf("Date: %s", Sys.Date()), sprintf("layout: %s", attr(nd, "source")),
                                 sprintf("neurons drawn: %d", nrow(nd)), sprintf("recipe: %s; drop: %s", recipe, drop),
                                 sprintf("motor neurons marked: %d; visceral/circulatory marked: %d",
                                         sum(nd$super_class %in% "motor"),
                                         sum(nd$super_class %in% c("visceral_circulatory", "ascending_visceral_circulatory"))),
                                 sprintf("unscored (gray) neurons: %d", sum(is.na(nd$dcv_pct)))),
                       table = got_all[[s$name]])
  }
  # (j): communities in the appearance_cluster_<i> keys, canaries + markers at type level
  build_figure5_celltype_embedding(suffix, fig, td = td, w = w, ds_label = ds_label, pn_only = pn_only)
  invisible(list(neurons = nd, types = td, canaries = got_all))
}

# ---- figure S10: the same trio at the same coordinates, coloured by any quantity --------------
#' The efferent clause of the (i)-(k) legends: what an efferent's primary neurite is, and how many are drawn.
#' A top-level helper, not a closure inside build_figure5_embeddings(): the (k) builder
#' build_figure5_celltype_embedding() is a separate function and calls it too.
.f5_eff_note <- function(sc, unit, pn_only) {
  if (!isTRUE(pn_only)) return("")
  n_mo <- sum(sc %in% "motor"); n_vc <- sum(sc %in% c("visceral_circulatory", "ascending_visceral_circulatory"))
  if (n_mo + n_vc < 10) warning("build_figure5_embeddings: only ", n_mo, " motor and ", n_vc, " visceral/circulatory ",
                                unit, " drawn under +only:primary_neurite -- the bank predates the efferent exit split ",
                                "(6971d2b68)? Re-run figure5_neuron_recipes.py step 10 on the current compartment table.",
                                call. = FALSE)
  sprintf("An efferent's primary neurite is its skeleton path from the cell body to its peripheral-nerve exit; %d motor and %d visceral/circulatory %s drawn.",
          n_mo, n_vc, unit)
}

#' Was the (k) bank restricted to primary-neurite detections? Read from the python producer's own stats
#' sidecar (figure5_celltype_embedding.py --bank-tag np_pn names the bank there), never guessed from the suffix.
.f5_types_pn_only <- function(suffix, fig = "figure_2") {
  fp <- file.path("figures", fig, "links", sprintf("celltype_embedding%s_stats.txt", suffix))
  if (!file.exists(fp)) {
    warning(".f5_types_pn_only: ", fp, " ABSENT -- (k)'s efferent clause is OMITTED", call. = FALSE)
    return(FALSE)
  }
  any(grepl("np_pn|primary_neurite", readLines(fp, warn = FALSE)))
}

#' One row of figure S10: (h) Euclidean, (i) cosine and (j) type layouts side by
#' side, every point coloured by a `value` column the caller has joined onto `nd` and `td`, with
#' the colour key collected into a fourth column so the three maps stay bare (the main page's
#' bottom legends would cost a third of each cell at this size). The coordinates are the banked
#' layouts exactly as (g)-(i) draw them; nothing is refitted.
#'
#' @param nd,td f5_neurons()/f5_types() tables carrying a `value` column (NA = not coloured)
#' @param colour_scale one ggplot2 colour scale shared by all three panels, so patchwork collects
#'   it into a single key (guides merge only when title, breaks and limits are identical)
#' @param type_scale a different scale for the type panel where the type quantity is not the
#'   neuron quantity (the key column then holds two guides)
#' @param overlay TRUE draws the cloud in grey and only the non-NA `value` rows on top, larger --
#'   for sparse annotations (the known-peptide corpus is a few hundred of 148,755 neurons)
#' @param key_w the key column's width as a multiple of one UMAP cell
#' @param key_theme theme() additions for the key (bar height for a colourbar, key size for a
#'   categorical legend); applied to every sub-plot with `&`, which is how patchwork styles a
#'   collected guide
#' Figure 5(d)'s banked DCV layout: one row per sampled detection, nucleus_id as character.
#' Figure 2(k), the cell-type embedding, on its own: its inputs
#' (data/derived/dcv_appearance/celltype_embedding{suffix}.csv) are local where the neuron embeddings' parquet is not, so it can be
#' re-saved without them. build_figure5_embeddings() calls this for its (k) panel, unchanged in what it draws.
build_figure5_celltype_embedding <- function(suffix = "", fig = "figure_2", td = f5_types(suffix),
                                             w = SLOT_HIJ_IN * 1.6,
                                             ds_label = if (grepl("fafb", suffix, fixed = TRUE)) "FAFB" else "BANC",
                                             pn_only = .f5_types_pn_only(suffix, fig)) {
  fmt <- function(x) format(x, big.mark = ",")
  eff_note <- function(sc, unit) .f5_eff_note(sc, unit, pn_only)
  comm <- sort(unique(td$h_community))
  keys <- paste0("appearance_cluster_", comm)
  if (!all(keys %in% names(paper.cols))) stop("palette keys missing: ", paste(setdiff(keys, names(paper.cols)), collapse = ", "))
  cols <- setNames(unname(paper.cols[keys]), as.character(comm))
  td$community <- factor(td$h_community, levels = comm)
  pj <- f5_umap_panel(td, "hx", "hy", colour = "community",
                      colour_scale = scale_colour_manual(values = cols, name = "community",
                                                         # one legend row holds six keys at this width; the fused
                                                         # family has seven, and more per row clips "community"
                                                         # off the left edge
                                                         guide = guide_house_keys(nrow = 1, override.aes = list(size = 2, alpha = 1))),   # one line: the markers key is the second
                      title = "Cell-type embedding of DCV repertoires",
                      subtitle = trimws(sprintf(paste("%s DCV-rich %s cell types (type means of the banked neuron vectors), colored by the",
                                               "collapse-consistent Leiden communities of the neuron-embedding producer (Leiden on cosine nearest-neighbor graphs of the neuron vectors); colors are arbitrary community ids.",
                                               "Strips above and at the right: the density of each axis coordinate over all cell types drawn.",
                                               "Closed dark dots: motor cell types; dark triangles: visceral/circulatory cell types (modal super_class",
                                               "of the type's neurons). Open circles: ", f5_canary_phrase(), " from the right lobe of the cosine layout; a ring is numbered (the numbering of Figure S24a; names in the legend) only where it stands apart from the other canaries.",
                                               gsub("%", "%%", eff_note(td$super_class, "cell types"), fixed = TRUE)),
                                         fmt(nrow(td)), ds_label)),
                      pt_size = 0.7, pt_alpha = 0.8, canary_numbers = TRUE, canary_key = FALSE,
                      # 0.8 -> 1.3 on (k) only: the 11 label landed on its own ring beside 10
                      label_point_pad = 1.3, canary_label_sep = CANARY_LABEL_SEP)
  pj_got <- attr(pj, "canaries"); pj_title <- pj$labels$title; pj_sub <- pj$labels$subtitle
  pj$labels$title <- NULL; pj$labels$subtitle <- NULL
  pj_main <- .f5_with_marginals(pj, td, "hx", "hy")   # ungrouped
  pj <- pj_main + patchwork::plot_annotation(title = pj_title, subtitle = pj_sub)
  save_panel(pj, paste0("celltype_embedding_gg", suffix), w = w,
             h = w * 1.0 + label_block_height(plot_label_text(pj), w), fig = fig,
             h_main = .f5_marginal_h(pj_main, w), p_main = pj_main)
  write_stat_sidecar(file.path("figures", fig, "links", paste0("celltype_embedding_gg", suffix)),
                     title = "Cell-type embedding of DCV repertoires",
                     lines = c(sprintf("Date: %s", Sys.Date()), sprintf("layout: %s", attr(td, "source")),
                               sprintf("cell types drawn: %d; communities: %s", nrow(td), paste(comm, collapse = ",")),
                               sprintf("motor types marked: %d; visceral/circulatory types marked: %d",
                                       sum(td$super_class %in% "motor"),
                                       sum(td$super_class %in% c("visceral_circulatory", "ascending_visceral_circulatory")))),
                     table = pj_got)
  invisible(pj)
}

#' The canaries' banked centres on the (d) layout (figure5_d_map.py:place_canaries).
f5_canary_placement <- function(suffix = "") {
  fp <- sprintf("data/derived/dcv_appearance/canary_placement%s.csv", suffix)
  if (!file.exists(fp)) stop(fp, " is ABSENT -- run O2 script figure5_d_map.py first.")
  readr::read_csv(fp, show_col_types = FALSE) %>% rename(cx = cx, cy = cy)
}

#' The canary ring + repelled label layers of f5_umap_panel(), for a panel whose centres come
#' from a bank rather than from the drawn points (the DCV column: most canaries are placed, not
#' sampled, so a mode over the drawn points would miss them). Same glyphs and repel settings as
#' f5_umap_panel() so the two columns read as one code.
#' @param have data frame with cell_type, cx, cy (finite)
#' @param rx, ry the panel's data ranges, for the repel box
.f5_canary_layers <- function(have, rx, ry, label_size_pt = HOUSE_PT$text, labels = TRUE, numbers = FALSE) {
  have$lab <- if (numbers) as.character(match(have$cell_type, f5_canaries()$cell_type)) else have$cell_type
  # The DCV map is the narrowest column and its eleven landmarks sit in one lobe. Settings were
  # chosen on the banked centres at the drawn size: a loose repel (force 6, pull 0.3, box 0.6, a 4% overhang)
  # stacks labels at the left bound, because they are pushed to the box edge and clamped there. Keeping the labels
  # inside the data range (the column is exactly the map's width, so an overhang lands on the next map),
  # a tighter box and a stronger pull to the point, with a longer budget, places all eleven
  # without overlap; the map's points are sub-pixel, so a label over the cloud costs little.
  ring <- geom_point(data = have, aes(x = cx, y = cy), shape = 21, size = 2.2, stroke = 0.9,
                     colour = "black", fill = "white", alpha = 0.85, inherit.aes = FALSE)
  if (!labels) return(list(ring))
  list(ring,
       ggrepel::geom_text_repel(data = have, aes(x = cx, y = cy, label = lab),
                                size = pt_size(label_size_pt), colour = "black", inherit.aes = FALSE,
                                min.segment.length = 0, segment.size = 0.3, segment.colour = "black",
                                box.padding = 0.4, point.padding = 0.6, max.overlaps = Inf, seed = 42,   # round 2 #8: 8's leader ran behind the 5
                                bg.colour = "white", bg.r = 0.12, force = 6, force_pull = 0.5,
                                max.iter = 50000, max.time = 5, xlim = rx, ylim = ry))
}

f5_umap_quad <- function(nd, td, dd, colour_scale, type_scale = NULL, overlay = FALSE,
                         draw_order = c("value", "random"), canaries = FALSE, markers = FALSE,
                         row_w = 10.96, key_in = 1.9, label_size_pt = HOUSE_PT$text, title = NULL,
                         subtitle = NULL, key_theme = ggplot2::theme(), raster_dpi = 300,
                         suffix = "", label_maps = c("dcv", "type"), canary_numbers = FALSE) {
  draw_order <- match.arg(draw_order)
  # numbered canaries go on every map (the digits fit where names did not), with a ring + name
  # key added to the type map's guides below, so it lands in the row's key column
  if (canary_numbers) label_maps <- c("dcv", "euclid", "cosine", "type")
  for (nm in c("nd", "td", "dd")) if (!"value" %in% names(get(nm)))
    stop("f5_umap_quad: `", nm, "` needs a `value` column -- join the quantity first.")
  one <- function(d, x, y, kind) {
    is_type <- kind == "type"
    sc <- if (is_type && !is.null(type_scale)) type_scale else colour_scale
    ps <- if (is_type) 0.7 else 0.15; pa <- if (is_type) 0.8 else 0.4
    d <- d %>% filter(is.finite(.data[[x]]), is.finite(.data[[y]]))
    # the DCV map's canaries come from the bank, never from a mode over the sampled crops
    can_here <- canaries && kind != "dcv"
    if (overlay) {
      p <- f5_umap_panel(d, x, y, colour = NULL, markers = markers, canaries = can_here,
                         canary_labels = kind %in% label_maps, canary_numbers = canary_numbers,
                         pt_size = ps, pt_alpha = pa, label_size_pt = label_size_pt)
      top <- d %>% filter(!is.na(value))
      # the DCV map's overlay is thousands of crops (5,882 for the known-peptide row, from ~50
      # neurons), not a few hundred neurons: at the neuron overlay size (0.9) they would cover the whole
      # map. They get the cloud's own point size,
      # opaque, so the map shows where a corpus neuron's crops fall rather than a solid disc.
      p <- p + geom_point(data = top, aes(x = .data[[x]], y = .data[[y]], colour = value),
                          shape = 16, size = if (is_type) 1.4 else if (kind == "dcv") ps else 0.9,
                          alpha = if (kind == "dcv") 0.9 else 0.95, inherit.aes = FALSE) + sc
    } else {
      # The DCV map is always drawn in random order: 475,747 crops on a ~1.5 in map is 2-3 points
      # per pixel, so whatever is drawn last is all a reader sees.
      # Random order makes each pixel a draw from its local mix. The neuron and type maps keep
      # the caller's order (the trio's high-on-top / sparse-class-on-top convention).
      rnd <- draw_order == "random" || kind == "dcv"
      d <- if (!rnd) d %>% arrange(!is.na(value), value)
           else { set.seed(42); d[sample.int(nrow(d)), ] %>% arrange(!is.na(value)) }
      p <- f5_umap_panel(d, x, y, colour = "value", colour_scale = sc, markers = markers,
                         canaries = can_here, canary_labels = kind %in% label_maps, canary_numbers = canary_numbers,
                         pt_size = ps, pt_alpha = pa, label_size_pt = label_size_pt)
    }
    if (canaries && kind == "dcv") {
      have <- f5_canary_placement(suffix) %>% filter(is.finite(cx), is.finite(cy))
      miss <- setdiff(f5_canaries()$cell_type, have$cell_type)
      if (length(miss)) warning("f5_umap_quad: canary type(s) with no banked (d) centre, not drawn on the DCV map: ",
                                paste(miss, collapse = ", "), call. = FALSE)
      p <- p + .f5_canary_layers(have, range(d[[x]]), range(d[[y]]), label_size_pt, labels = "dcv" %in% label_maps,
                                 numbers = canary_numbers)
      attr(p, "canaries") <- have %>% select(cell_type, n_in_sample, n_placed, cx, cy, source)
    }
    # rasterised point layers: a 475,747-point DCV cloud per row as vectors
    # would put tens of MB of PDF per row in the repo
    ggrastr::rasterise(p, layers = "Point", dpi = raster_dpi)
  }
  ext <- function(d, x, y) diff(range(d[[x]], na.rm = TRUE)) / diff(range(d[[y]], na.rm = TRUE))
  asp <- c(dcv = ext(dd, "ux", "uy"), euclid = ext(nd, "fx", "fy"), cosine = ext(nd, "gx", "gy"),
           type = ext(td, "hx", "hy"))
  map_h <- (row_w - 0.25 - key_in) / sum(asp)      # one map height shared by the four columns
  pD <- one(dd, "ux", "uy", "dcv")
  pE <- one(nd, "fx", "fy", "euclid")
  pC <- one(nd, "gx", "gy", "cosine")
  pT <- one(td, "hx", "hy", "type")
  # One guide per scale (patchwork merges collected guides only when they hash identical): the
  # type map carries the key; the Euclidean map carries the neuron key only when the type map
  # is on a scale of its own; the cosine and DCV maps never do (the DCV map's scale IS the
  # neuron scale, so its guide would be a duplicate)
  pC <- pC + guides(colour = "none"); pD <- pD + guides(colour = "none")
  if (is.null(type_scale)) pE <- pE + guides(colour = "none")
  if (canaries && canary_numbers) {
    if (markers) stop("f5_umap_quad: canary_numbers needs the shape scale, which markers = TRUE already uses")
    # the ring + name key, as a shape legend: one fully transparent point per canary at its type-map
    # centre carrying "k  name" as its shape level, every level the ring glyph (21); the collected
    # guides put it under the colour key in the row's key column
    can <- f5_canaries()
    key <- td %>% filter(cell_type %in% can$cell_type) %>% group_by(cell_type) %>%
      summarise(x = median(hx, na.rm = TRUE), y = median(hy, na.rm = TRUE), .groups = "drop") %>%
      mutate(k = match(cell_type, can$cell_type), lab = sprintf("%d  %s", k, cell_type)) %>% arrange(k)
    pT <- pT + geom_point(data = key, aes(x = x, y = y, shape = lab), inherit.aes = FALSE, alpha = 0,
                          size = 2.2, stroke = 0.9, colour = "black", fill = "white") +
      scale_shape_manual(values = setNames(rep(21, nrow(key)), key$lab), breaks = key$lab,
                         name = "canary cell types",
                         # 0.4-line entry height: at ggplot's default 1.2 lines the fifteen entries plus the colour
                         # bar overflow the row at both ends.
                         # ncol 2: under the house theme a one-column key makes row (a) of S11 2.2 in drawn and puts
                         # the page over budget; the key column is 2.4 in
                         guide = guide_legend(override.aes = list(alpha = 0.85), ncol = 2,
                                              # 8, the size of every other key on the row: at 6.5 the fifteen
                                              # names print at ~3 pt on figure S16, the smallest text on the page
                                              theme = theme(legend.key.height = unit(0.55, "lines"),
                                                            legend.key.width = unit(0.7, "lines"),
                                                            legend.text = element_text(size = pt_theme(HOUSE_PT$text)),
                                                            legend.key.spacing.y = unit(0, "pt"))))
  }
  # the right-edge anchor: keeps the rows of a page aligned after panel()'s trim
  anchor <- patchwork::wrap_elements(full = grid::rectGrob(
    x = unit(1, "npc"), y = unit(0.5, "npc"), width = unit(1, "pt"), height = unit(2, "pt"),
    just = "right", gp = grid::gpar(fill = "white", col = NA)))
  # The map columns are absolute widths, the guide column takes the rest. patchwork does not
  # `respect` a fixed-aspect panel across a row: a null-unit column is simply its share of the
  # row's width, the map is centred inside it, and a collected legend's own width is added on top
  # of the guide area's share, so null-unit specs give the key or white margins the wrong width. With the map
  # columns at `asp * map_h` inches each map cell is
  # exactly its map, the maps sit at the same x in every row of the page whatever the row's legend
  # is, and the guide column is what is left (key_in less the margins), where the legend sits
  # left-justified.
  p <- (pD | pE | pC | pT | patchwork::guide_area() | anchor) +
    patchwork::plot_layout(widths = grid::unit.c(unit(unname(asp) * map_h, "in"), unit(1, "null"), unit(0.03, "in")),
                           guides = "collect") +
    patchwork::plot_annotation(title = title, subtitle = subtitle)
  # side margins 3 pt (f5_umap_panel's 10 pt is for a panel drawn alone): four maps in a row
  # would otherwise spend 0.8 in of the row on gaps; the canary labels overhang with clip off
  # legend.title.position "top": theme_house() puts it at the left (its keys sit under the panel), which in this
  # 2 in right-hand key column eats the width the entries need and clips row (c)'s second peptide column and
  # row (a)'s canary names off the asset
  p <- p & theme(legend.position = "right", legend.direction = "vertical", legend.box = "vertical",
                 legend.title.position = "top", legend.justification = c(0, 0.5), legend.margin = margin(0, 0, 0, 6),
                 legend.text = element_text(size = pt_theme(HOUSE_PT$text)), legend.title = element_text(size = pt_theme(HOUSE_PT$text)),
                 legend.key.spacing.y = unit(0, "pt"), plot.margin = margin(4, 3, 2, 3))
  p <- p & key_theme
  got <- attr(pE, "canaries")
  if (!is.null(got)) got$n <- vapply(got$cell_type, function(t) sum(nd$cell_type %in% t), integer(1))
  attr(p, "canaries") <- got
  attr(p, "canaries_dcv") <- attr(pD, "canaries")
  attr(p, "asp") <- asp
  attr(p, "map_h") <- map_h
  p
}
