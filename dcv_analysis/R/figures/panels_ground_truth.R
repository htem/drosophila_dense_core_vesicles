########################################################################
#### Ground truth for the somatic DCV detector (Figure 1 supplement)  ####
########################################################################
# Rebuilds the ground-truth panels from the v2 soma ground truth (ASB 2026-11-01: S1(a, b) at 46):
# data/ground_truth/ground_truth_fafb_cv_folds.csv and data/ground_truth/ground_truth_banc_cv_folds.csv, 46 cutouts each -- the union of
# KMD's five cross-validation test folds, i.e. the set the Methods count (O2 script REQUEST_s1_gt46_ids_2026-11-01.md).
# The v1 tables (data/ground_truth/ground_truth.csv, 410; data/ground_truth/ground_truth_banc.csv, 44 assigned / 42 annotated) were the
# pre-retraining pool. Read the count from the table, not from here; `.has_ann` below still warns if a row lacks
# an annotation.
#
# These panels previously existed only as PNGs written by a retired .Rmd in March. With no
# build script they could not be re-saved at a sensible size, so the supplement showed one
# panel as a postage stamp beside another with overlapping titles. Panels are assets with
# a source, not files -- hence this.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_ground_truth.R")
#   build_ground_truth_panels()

suppressMessages({ library(dplyr); library(ggplot2); library(readr) })

GT_FAFB <- "data/ground_truth/ground_truth_fafb_cv_folds.csv"
GT_BANC <- "data/ground_truth/ground_truth_banc_cv_folds.csv"

# ---- shared: ground truth joined to its dataset's annotations ------------------------
gt_tables <- function() {
  # Read the id columns AS CHARACTER. Root ids are 18-digit integers; let readr guess and
  # they come back as doubles, which silently lose precision and stringify to "7.85e+17",
  # so every join misses and most ground-truth somata would show as "unannotated" -- a join
  # failure wearing the costume of a biological result.
  # read_csv_robust (theme.R): readr on O2 dies on this file ("max_size()")
  f <- read_csv_robust(GT_FAFB, col_types = readr::cols(root_783 = "c", nucleus_id = "c",
                                                        .default = "?")) %>%
    # v2 carries its own class columns; the meta's are the ones every other panel uses, so take those
    dplyr::select(-dplyr::any_of(c("super_class", "cell_class", "cell_type", "side"))) %>%
    dplyr::left_join(fafb.meta %>% dplyr::mutate(root_783 = as.character(root_783)) %>%
                       # cell_class + cell_type ride along so the class-breakdown panel can SAY
                       # which sensory populations the ground truth holds (Meet: "are these
                       # optic?") instead of leaving 'sensory' as an unexaminable bar.
                       dplyr::select(root_783, super_class, cell_class, cell_type, soma_x, soma_y),
                     by = "root_783") %>%
    dplyr::mutate(dataset = "FAFB")
  # SUPER CLASS FROM THE RAW ANNOTATION CACHE, for the same reason as the positions below:
  # banc.dcv.all is filtered on annotation, so joining ground truth to it turned 14 of 44 somata
  # into an "unannotated" bar. That bar was a join artefact drawn as a biological category -- it
  # made BANC's largest ground-truth class look like "we don't know what these are".
  raw_p <- "data/banc/banc_888_annotations_cache.feather"
  b_ann <- if (file.exists(raw_p)) {
    arrow::read_feather(raw_p, col_select = c("root_id", "super_class")) %>%
      dplyr::mutate(root_id = as.character(root_id))
  } else {
    warning("panels_ground_truth: ", raw_p, " ABSENT -- BANC ground-truth classes fall back to ",
            "banc.dcv.all, which is annotation-filtered and inflates the 'unannotated' bar.",
            call. = FALSE)
    banc.dcv.all %>% dplyr::mutate(root_id = as.character(banc_root_id)) %>%
      dplyr::select(root_id, super_class)
  }
  b <- read_csv_robust(GT_BANC, col_types = readr::cols(root_id = "c", supervoxel_id = "c",
                                                        .default = "?"))
  # The table records who each soma was ASSIGNED to (`first_pass`, filled for every row) and,
  # separately, the annotation itself. Two somata were assigned and never annotated -- Meet
  # Zandawala, who did the work: "I dont think the other 2 were annotated. Diego left it
  # because there were some issues." Drawing them would put unlabelled cells in a
  # ground-truth panel, so keep only rows with an annotation, and say when any are dropped.
  .has_ann <- nzchar(trimws(ifelse(is.na(b$webknossos_link), "", b$webknossos_link)))
  if (any(!.has_ann)) {
    warning("panels_ground_truth: ", sum(!.has_ann), " of ", nrow(b), " BANC ground-truth ",
            "somata were ASSIGNED but never annotated (",
            paste(trimws(b$neuron[!.has_ann]), collapse = ", "),
            ") and are dropped from every BANC ground-truth panel.", call. = FALSE)
    b <- b[.has_ann, , drop = FALSE]
  }
  b <- b %>%
    dplyr::left_join(b_ann %>% dplyr::distinct(root_id, .keep_all = TRUE), by = "root_id") %>%
    dplyr::mutate(dataset = "BANC")
  for (nm in c("fafb", "banc")) {
    d <- get(substr(nm, 1, 1)); miss <- mean(is.na(d$super_class))
    if (miss > 0.5) warning(sprintf("%s ground truth: %.0f%% of %d rows failed to join to the meta -- check id types",
                                    toupper(nm), 100 * miss, nrow(d)))
  }
  list(fafb = f, banc = b)
}

# Unlabelled ground truth is a real category, not a gap to drop: annotation and ground
# truth were produced independently, so some GT somata carry no super_class.
.tidy_class <- function(x) {
  x <- ifelse(is.na(x) | x == "", "unannotated", x)
  sub("^ascending_visceral_circulatory$", "visceral_circulatory", x)
}

# A SHARED PHYSICAL WINDOW for the two soma-location panels (ASB: "FAFB/BANC neuropil to
# scale"). They were not comparable: FAFB plotted raw soma_x/soma_y, which are 4 nm VOXELS,
# while BANC plotted nanometres, and each panel then auto-scaled to its own data -- so the
# two brains were drawn at whatever size filled their panels and their apparent relative size
# meant nothing. Both are now in MICROMETRES, centred on their own centroid, and clamped to
# the same half-span, which is what makes "to scale" true rather than approximate.
# Measured, not guessed: the FAFB soma cloud spans 815 um in x, the BANC brain 848 um, so a
# half-span of 320 CLIPPED both -- which is why (a) looked small and cut off. 500 covers each
# with margin. Both panels are centred on their own centroid, so this is a size window, not a
# position one.
# SEPARATE x and y half-spans. A square window keeps the scale honest but wastes most of the
# panel: these volumes are wide and flat (the FAFB soma cloud spans 815 um in x and 362 in
# y), so a square window left ~60% of each panel empty and drew both brains far smaller than
# the page allows (ASB: "sizing ... often far too small"). Equal scale needs the same
# MICROMETRES-PER-INCH in both panels, which coord_equal plus identical limits gives; it does
# not require the window to be square. Anything outside is counted, never silently dropped.
# x 420 um (style review, S1 a, b: a wider window draws the meshes small; 420 still holds the 815 um
# FAFB soma cloud, and .gt_clip_warn reports anything the BANC brain loses at its edges).
GT_HALF_X_UM <- 420
# y 220 um (ASB: "closing the white space of other panels, and maybe a small amount of size
# reduction for the other neuroanatomy images"). CHOSEN BY MEASUREMENT, not by eye: the window
# is what sets these panels' aspect, and at 300 the vertical half of it holds no data, so both
# soma maps draw a band of ink inside a canvas half again as tall. 220 widens the aspect, which shortens the row on the page -- and the panels report their own
# clipping (.gt_clip_warn), so the cost is stated on every build rather than assumed. Do not
# tighten further without reading that warning.
GT_HALF_Y_UM <- 220

#' Warn, with counts, when a fixed window clips data -- a silently cropped point is a lost
#' datum and must never look like an empty region.
.gt_clip_warn <- function(x, y, what) {
  out <- sum(abs(x) > GT_HALF_X_UM | abs(y) > GT_HALF_Y_UM, na.rm = TRUE)
  if (out)
    warning(sprintf("%s: %d of %d points (%.2f%%) fall outside the shared %.0f x %.0f um window and are CLIPPED.",
                    what, out, length(x), 100 * out / length(x),
                    2 * GT_HALF_X_UM, 2 * GT_HALF_Y_UM), call. = FALSE)
  invisible(out)
}
FAFB_SOMA_XY_NM <- 4  # soma_x / soma_y are 4 nm voxels; soma_z is 40 nm sections


# A neuropil surface as a flat polygon data.frame (x, y, tri), for a LIGHT-GREY silhouette
# under a soma map (ASB, 2026-08-31: "plot the brain/vnc meshes in light grey"). Solid
# "grey92" rather than literal alpha: thousands of overlapping alpha triangles multiply into
# a dark blob, while a solid near-white silhouette reads as the intended light-grey ghost.
.surf_poly <- function(surf, xy_fun) {
  v <- nat::xyzmatrix(surf)
  tri <- tryCatch(do.call(rbind, lapply(surf$Regions, function(r) as.matrix(r))),
                  error = function(e) NULL)
  if (is.null(tri)) tri <- matrix(seq_len(nrow(v)), ncol = 3, byrow = TRUE)
  xy <- xy_fun(v)
  data.frame(x = xy[as.vector(t(tri)), 1], y = xy[as.vector(t(tri)), 2],
             tri = rep(seq_len(nrow(tri)), each = 3))
}

# ---- Panel: where the FAFB ground-truth somata sit -----------------------------------
#' 200 um scale bar, bottom right of the shared GT window: near-black 1 pt bar, 6 pt upright label centred above.
#' `region`: the facet to draw it in (BANC), or NULL for an unfaceted panel (FAFB).
.gt_scale_bar <- function(region = NULL, um = 200) {
  x1 <- GT_HALF_X_UM * 0.95; y0 <- -GT_HALF_Y_UM * 0.92
  sb <- data.frame(x = x1 - um, xend = x1, y = y0, lx = x1 - um / 2)
  if (!is.null(region)) sb$region <- region
  list(geom_segment(data = sb, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.75,   # ~1 pt drawn
                    colour = house_col("ink"), inherit.aes = FALSE),
       geom_text(data = sb, aes(x = lx, y = y), label = sprintf("%d\u00a0\u00b5m", um), vjust = -0.5,
                 size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink"), inherit.aes = FALSE))
}

panel_gt_soma_locations <- function(gt = gt_tables()) {
  .um <- function(v) as.numeric(v) * FAFB_SOMA_XY_NM / 1000
  d <- gt$fafb %>%
    dplyr::mutate(sx = .um(soma_x), sy = .um(soma_y)) %>%
    dplyr::filter(is.finite(sx), is.finite(sy))
  # every FAFB soma as grey context, so the reader can see the ground truth is spread
  # across the brain rather than clustered in whichever region was easy to annotate
  bg <- fafb.meta %>%
    dplyr::mutate(sx = .um(soma_x), sy = .um(soma_y)) %>%
    dplyr::filter(is.finite(sx), is.finite(sy))
  # centre on the background centroid, so the shared window below is about SIZE, not position
  cx <- mean(bg$sx); cy <- mean(bg$sy)
  d  <- dplyr::mutate(d,  sx = sx - cx, sy = sy - cy)
  bg <- dplyr::mutate(bg, sx = sx - cx, sy = sy - cy)
  .gt_clip_warn(bg$sx, -bg$sy, "FAFB soma map")
  # brain silhouette under the dots (ASB, 2026-08-31); same transform as the somata:
  # nm -> um, centre on the soma centroid, y negated
  brain_poly <- tryCatch(.surf_poly(elmr::FAFB14.surf, function(v)
    cbind(v[, 1] / 1000 - cx, -(v[, 2] / 1000 - cy))), error = function(e) {
      warning("gt soma map: FAFB14.surf unavailable (", conditionMessage(e),
              ") -- drawn WITHOUT the brain silhouette.", call. = FALSE); NULL })
  ggplot() +
    # THE BRAIN AS A PALE-GREY MESH, no soma point cloud (style review 2026-11-09: the cloud of every FAFB soma read as
    # a vertex point cloud and buried the ground truth); the ground-truth somata larger, in the dataset colour.
    { if (!is.null(brain_poly)) geom_polygon(data = brain_poly, aes(x, y, group = tri),
                                             fill = house_col("context"), colour = NA) } +
    geom_point(data = d, aes(sx, -sy), fill = unname(paper.cols[["fafb"]]), colour = "white",
               shape = 21, stroke = 0.2, size = 1.6, alpha = 0.95) +
    .gt_scale_bar() +
    coord_equal(xlim = c(-GT_HALF_X_UM, GT_HALF_X_UM), ylim = c(-GT_HALF_Y_UM, GT_HALF_Y_UM)) +
    labs(title = "Ground-truth somata span the FAFB brain",
         # REPORT THE SET SIZE, AND SEPARATELY HOW MUCH OF IT CAN BE DRAWN. The panel used to
         # print nrow(d), the drawable subset, which read as though the ground truth were 406
         # somata when the table holds 410 -- four carry no soma coordinate in the meta. That is
         # the same conflation that made the BANC panel say 30 when the set is 44.
         subtitle = paste0("Red: the ", nrow(gt$fafb), " cell bodies whose DCVs were manually annotated to train ",
                           "and evaluate the somatic detector",
                           if (nrow(d) < nrow(gt$fafb)) paste0(" (", nrow(d), " drawn; ",
                             nrow(gt$fafb) - nrow(d), " have no soma coordinate in the meta)") else "",
                           ". Gray: the brain neuropil mesh. Frontal view."),
         x = NULL, y = NULL) +
    theme_house(legend = "none") +
    .theme_map_blank()
}

# A map has no axes to label. `labs(x = NULL, y = NULL)` does NOT remove an axis title --
# it only clears the override, so ggplot falls back to the mapped expression and the panel
# drew "sx" and "-sy" as its axis titles (BANC's drew "X" and "Y"). Those strings were the
# outermost ink in both panels, so `image_trim()` in assemble_manuscript.R kept them in the
# bounding box: they set the panel's aspect and its drawn scale, which is a large part of
# why (a) and (b) sat in so much white space on supplement-3. Blank the LEAF elements --
# theme_paper() sets axis.text.x/.y explicitly, so blanking the axis.text parent is silent.
.theme_map_blank <- function() {
  theme(axis.title.x = element_blank(), axis.title.y = element_blank(),
        axis.text.x = element_blank(), axis.text.y = element_blank(),
        axis.ticks = element_blank(), axis.line = element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())
}

# ---- Panel: what cell classes the ground truth covers --------------------------------
# POPULATION PYRAMID: super-class names centred in a middle band, FAFB bars extending LEFT
# and BANC bars extending RIGHT, in the dataset colours. The pyramid puts the shared axis
# literally between the datasets, so "same class, both datasets" is one
# horizontal read instead of a saccade across two facets.
panel_gt_class_breakdown <- function(gt = gt_tables()) {
  d <- dplyr::bind_rows(
    gt$fafb %>% dplyr::transmute(dataset = "FAFB", super_class = .tidy_class(super_class)),
    gt$banc %>% dplyr::transmute(dataset = "BANC", super_class = .tidy_class(super_class))) %>%
    dplyr::count(dataset, super_class) %>%
    # EXPLICIT ZEROS (design review, 2026-08-31). `count()` emits no row for a class a dataset
    # has none of, so a true zero drew as no bar and no label -- indistinguishable from "this
    # class does not apply here". Five classes are affected and one of them is informative:
    # FAFB has NO motor ground truth because it is a brain volume, while BANC has 8. That is a
    # fact about the two volumes and the panel was swallowing it.
    tidyr::complete(dataset, super_class, fill = list(n = 0L))
  # one shared, count-ordered class axis for both datasets, so the two sides can be read
  # against each other; separate per-facet orderings made that impossible before
  ord <- d %>% dplyr::group_by(super_class) %>% dplyr::summarise(n = sum(n), .groups = "drop") %>%
    dplyr::arrange(n) %>% dplyr::pull(super_class)
  d$super_class <- factor(d$super_class, levels = ord)
  d$dataset <- factor(d$dataset, levels = c("FAFB", "BANC"))
  tot <- d %>% dplyr::group_by(dataset) %>% dplyr::summarise(n = sum(n), .groups = "drop")
  # SHARE THE QUANTITATIVE AXIS, by plotting SHARE OF EACH DATASET'S GROUND TRUTH.
  # Raw counts under `scales = "free_x"` put FAFB's axis at 0-400 and BANC's at 0-15 under
  # one shared "cell bodies annotated" title, so BANC's visceral_circulatory (n = 13) draws
  # very nearly as long as FAFB's central_brain_intrinsic (n = 351). That defeats the shared class ordering three lines up, whose stated purpose is that "the two
  # panels can be read against each other". A shared COUNT axis is not the fix -- the totals
  # differ ~10-fold (410 vs 44), so every BANC bar would collapse to a sliver. The panel's
  # actual question is compositional ("does the ground truth cover the same classes in both?"),
  # and composition is a proportion, so percentage is both the readable and the correct axis.
  # The raw count stays as the bar label, so nothing is lost. In the pyramid the two sides
  # are MIRRORED halves of one axis: FAFB drawn towards negative x, BANC towards positive,
  # both labelled with the absolute percentage.
  d <- d %>% dplyr::left_join(tot %>% dplyr::rename(tot = n), by = "dataset") %>%
    dplyr::mutate(pct = 100 * n / tot)

  # Central band holding the class names. GAP is in the same units as pct (percentage
  # points): each side's bars start GAP away from zero and the names sit at x = 0. Sized
  # for the longest label ("central brain intrinsic") at the drawn text size -- measured
  # from the render, not guessed: 16 clipped nothing but left the names touching the bars.
  GAP <- 34   # any narrower and, on the assembled S1, "central brain intrinsic", "visceral circulatory" and
              # "optic lobe intrinsic" overrun the band into the FAFB bars and the counts
  bar_h <- 0.38
  d <- d %>% dplyr::mutate(
    y     = as.integer(super_class),
    xmin  = ifelse(dataset == "FAFB", -GAP - pct, GAP),
    xmax  = ifelse(dataset == "FAFB", -GAP,       GAP + pct),
    # a zero-length bar still gets its "0" printed, just inside the gap rather than beyond a
    # bar that is not there
    x_lab = ifelse(dataset == "FAFB", -GAP - pct - 1.2, GAP + pct + 1.2),
    hj    = ifelse(dataset == "FAFB", 1, 0))
  # UNDERSCORES OUT (ASB criterion 13). These are super-class DESCRIPTIONS -- "central brain
  # intrinsic" -- not identifiers, so they read as words. axis_label() is theme.R's single
  # implementation of the rule; the panel does not roll its own gsub. The names are now
  # geom_text in the central band, so axis_label is applied to the label data directly.
  nm <- d %>% dplyr::distinct(super_class, y) %>%
    dplyr::mutate(x = 0, label = axis_label(as.character(super_class)),
                  # the paper's word for this class is "visceral / circulatory" (aesthetic review 2026-11-04)
                  label = ifelse(super_class == "visceral_circulatory", "visceral / circulatory", label))
  max_pct <- max(d$pct)
  # dataset headers over each half, in the dataset colour -- the fill has no legend
  hdr <- data.frame(x = c(-GAP - max_pct / 2, GAP + max_pct / 2),
                    # 'n =' in the header so the bar-end numbers read as counts (review polish S1 c)
                    # dataset name only (ASB 2026-11-09: no n on panels; it is in the subtitle and the legend)
                    y = max(d$y) + 1, label = c("FAFB", "BANC"),
                    dataset = c("FAFB", "BANC"))
  # mirrored percentage breaks, labelled with the absolute value on both sides
  ks <- c(0, 25, 50, 75); ks <- ks[ks <= max_pct * 1.05]
  brks <- c(-GAP - rev(ks), GAP + ks)
  brk_labs <- c(rev(ks), ks)

  # WHICH SENSORY NEURONS (Meet: "Which sensory neurons were included in FAFB -- are these
  # optic?"). Computed from the joined table, never hardcoded: as of 2026-08-30 the answer
  # is n = 2, neither optic -- one olfactory (ORN_VA7m) and one thermosensory (TRN_VP2)
  # receptor neuron. The line lands in the subtitle, which reaches the legend via labs.tsv.
  sens <- gt$fafb %>% dplyr::filter(!is.na(super_class), super_class == "sensory")
  sens_line <- if (nrow(sens)) {
    what <- sens %>% dplyr::count(cell_class, cell_type) %>%
      dplyr::mutate(txt = paste0(n, " ", gsub("_", " ", ifelse(is.na(cell_class), "unknown class",
                                                               cell_class)),
                                 " (", ifelse(is.na(cell_type), "untyped", cell_type), ")")) %>%
      dplyr::pull(txt)
    # The "optic" claim is COMPUTED, not asserted (a fixed string "are not optic" could list a
    # photoreceptor while denying it existed). A sensory
    # row counts as optic when its class or type names a visual modality.
    is_optic <- grepl("photorecept|visual|ocellar|retin|^R[1-8]\\b",
                      paste(sens$cell_class, sens$cell_type), ignore.case = TRUE)
    optic_txt <- if (!any(is_optic)) "none optic" else
      paste0(sum(is_optic), " of them optic")
    paste0(" The ", nrow(sens), " FAFB sensory ground-truth somata -- ", optic_txt, ": ",
           paste(what, collapse = " and "), ".")
  } else ""

  ggplot() +
    geom_rect(data = d, aes(xmin = xmin, xmax = xmax, ymin = y - bar_h, ymax = y + bar_h,
                            fill = dataset)) +
    # pt_size(5), NOT bare millimetres. ggplot's `size =` is in MILLIMETRES, so a bare 2.5 reads
    # as 2.5 pt and draws at 4.4 pt, under the 5 pt floor. pt_size() takes the drawn size and
    # does the 0.625 and mm conversions, so the number in the source is the number on the page.
    # The header below stays 3.1 mm = 5.5 pt so the hierarchy survives.
    # No per-bar counts (one encoding; the axis is already the share); the totals are in the
    # subtitle / legend.
    house_text(data = nm, aes(x = x, y = y, label = label), colour = "black") +
    # plain, not bold (aesthetic review 2026-11-04): the dataset colour already says which half is which
    house_text(data = hdr, aes(x = x, y = y, label = label, colour = dataset), pt = HOUSE_PT$title) +
    scale_fill_manual(values = c(FAFB = unname(paper.cols[["fafb"]]),
                                 BANC = unname(paper.cols[["banc"]])), guide = "none") +
    scale_colour_manual(values = c(FAFB = unname(paper.cols[["fafb"]]),
                                   BANC = unname(paper.cols[["banc"]])), guide = "none") +
    scale_x_continuous(breaks = brks, labels = brk_labs,
                       limits = c(-GAP - max_pct * 1.14, GAP + max_pct * 1.14),
                       expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(limits = c(1 - bar_h - 0.2, max(d$y) + 1.5),
                       expand = expansion(mult = c(0, 0))) +
    labs(title = "Ground truth covers the major cell classes in both connectomes",
         subtitle = paste0("Annotated cell bodies per super class, as a population pyramid: FAFB ",
                           "extends left, BANC right, class names shared in the center. FAFB n = ",
                           tot$n[tot$dataset == "FAFB"], ", BANC n = ", tot$n[tot$dataset == "BANC"],
                           "; in each dataset, the cutouts of the five cross-validation test folds. ",
                           "'unannotated' are ground-truth somata with no super class in the meta. ",
                           "Bars are the PERCENTAGE of that dataset's ground truth, mirrored about ",
                           "zero so the two sides are directly comparable.", sens_line),
         # The denominator is the GROUND-TRUTH set, not the dataset. "% of that dataset's
         # annotated cell bodies" asserted that 86% of FAFB is central-brain-intrinsic
         # (351/410 ground-truth somata, not 351 of ~10^5 annotated ones). The subtitle
         # said "ground truth" while the axis said "annotated cell bodies"; the axis is
         # what a reader takes the number to mean, so the axis is the half that was wrong.
         x = "% of that dataset's ground truth", y = NULL) +   # shortened: 44 characters clipped at 6/12
    # the class names live in the central band, so the y axis carries no information; grids
    # would draw through the name band, so both go
    theme_house(legend = "none") +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank())
}

#' Positions and region for the BANC ground truth, from the RAW annotation cache.
#'
#' The raw cache is the only source that covers the whole ground-truth table: `banc.dcv.all` is
#' filtered on annotation and silently loses a third of it, disproportionately the nerve cord.
#' `position` is in voxels at 4/4/45 nm, the same convention banc_load_meta.R parses.
.gt_banc_positions <- function(g) {
  raw_p <- "data/banc/banc_888_annotations_cache.feather"
  if (!file.exists(raw_p)) {
    warning("panels_ground_truth: ", raw_p, " ABSENT -- falling back to banc.dcv.all, which is ",
            "annotation-filtered and WILL drop nerve-cord ground truth. The panel understates ",
            "the ground-truth set when this happens.", call. = FALSE)
    return(g %>%
      dplyr::left_join(banc.dcv.all %>%
                         dplyr::mutate(root_id = as.character(banc_root_id)) %>%
                         dplyr::select(root_id, pos_x_nm, pos_y_nm, pos_z_nm, banc_region),
                       by = "root_id") %>%
      dplyr::filter(!is.na(pos_x_nm)))
  }
  raw <- arrow::read_feather(raw_p, col_select = c("root_id", "region", "position"))
  raw <- raw %>% dplyr::mutate(root_id = as.character(root_id)) %>%
    dplyr::filter(!is.na(position), position != "")
  pos <- do.call(rbind, lapply(strsplit(gsub("[\\[\\]()]", "", raw$position), "[, ]+"), function(z) {
    z <- suppressWarnings(as.numeric(z[nzchar(z)]))
    if (length(z) < 3) c(NA, NA, NA) else z[1:3]
  }))
  raw$pos_x_nm <- pos[, 1] * 4; raw$pos_y_nm <- pos[, 2] * 4; raw$pos_z_nm <- pos[, 3] * 45
  raw$banc_region <- raw$region
  g %>%
    dplyr::left_join(raw %>% dplyr::select(root_id, pos_x_nm, pos_y_nm, pos_z_nm, banc_region),
                     by = "root_id") %>%
    dplyr::filter(!is.na(pos_x_nm))
}

# ---- Panel: where the BANC ground-truth somata sit -----------------------------------
# Same idea as the FAFB panel, rotated into the standard BANC frontal view. Built from
# source for the same reason: gt_soma_locations_banc.pdf was another orphan PNG/PDF pair
# from the retired Rmd with no script behind it.
panel_gt_soma_locations_banc <- function(gt = gt_tables()) {
  rot <- bancr:::banc_rotation_matrices[["front"]]
  proj <- function(d) {
    xyz <- as.matrix(d[, c("pos_x_nm", "pos_y_nm", "pos_z_nm")])
    r <- as.data.frame(t(rot[1:3, 1:3] %*% t(xyz)))
    colnames(r) <- c("X", "Y", "Z"); r
  }

  # ASB, repeatedly: the VNC ground truth is missing and must be included. It was filtered out
  # here (`banc_region != "ventral_nerve_cord"`), which silently made a CNS-wide ground-truth
  # panel a brain-only one -- and BANC's whole point is that it has a nerve cord.
  # `numbers.csv` already counts 16 VNC ground-truth somata, so they existed and were simply
  # not drawn. Brain and nerve cord now appear as two facets, each in its own rotation, because
  # a single frontal projection stacks the nerve cord behind the brain.
  bg <- banc.dcv.all %>% dplyr::filter(!is.na(pos_x_nm))
  # POSITION AND REGION COME FROM THE RAW ANNOTATION CACHE, not banc.dcv.all. Joining ground
  # truth to banc.dcv.all is circular -- that table is already filtered on annotation, so a
  # ground-truth soma that happens to be unannotated vanishes -- and it dropped 14 of the 44,
  # including 6 of the 16 nerve-cord somata. numbers.R has used the raw cache for exactly this
  # reason since the count was computed; this panel had not caught up, which is why the figure
  # drew 30/10 while numbers.csv said 44/16. ASB: trust the repo.
  d <- .gt_banc_positions(gt$banc)
  n_gt_banc <- nrow(gt$banc)
  n_placed <- nrow(d)
  if (n_placed < n_gt_banc) {
    warning(sprintf("BANC ground truth: %d of %d somata have no position even in the raw ",
                    n_gt_banc - n_placed, n_gt_banc),
            "annotation cache and cannot be drawn. The panel reports both counts rather than ",
            "presenting the drawable subset as the ground-truth set.", call. = FALSE)
  }
  # GEOMETRY, NOT THE ANNOTATION COLUMN: assigning each soma by `banc_region == "ventral_nerve_cord"`
  # would draw a soma whose region LABEL disagrees with where it physically sits in the wrong image
  # with nothing to flag it. `bancr::banc_decapitate` has a data.frame method that cuts on y through
  # `nat::xyzmatrix`, so the split is the same one the meshes use. NB its sense: `invert = TRUE` keeps y < y.cut,
  # the BRAIN; the default keeps the nerve cord, which is what "decapitate" means.
  # THE FUNCTION IS CALLED, not its `y.cut` default read out of `formals()` -- a constant read
  # that way silently survives a change to the function.
  .vnc_by_geometry <- function(dd) {
    if (!nrow(dd)) return(logical(0))
    pts <- data.frame(X = dd$pos_x_nm, Y = dd$pos_y_nm, Z = dd$pos_z_nm, .i = seq_len(nrow(dd)))
    keep <- tryCatch(bancr::banc_decapitate(pts)$.i, error = function(e) NULL)
    if (is.null(keep)) {
      warning("gt soma map: banc_decapitate() failed on the soma table, so the brain/cord split ",
              "FALLS BACK to the `banc_region` annotation -- which is the very thing this ",
              "replaced. The panel is drawn, but its split is the old one.", call. = FALSE)
      return(!is.na(dd$banc_region) & dd$banc_region == "ventral_nerve_cord")
    }
    seq_len(nrow(dd)) %in% keep
  }
  is_vnc <- .vnc_by_geometry
  rot_vnc <- bancr:::banc_rotation_matrices[["vnc"]]
  proj2 <- function(dd, vnc) {
    if (!nrow(dd)) return(cbind(dd[, 0], X = numeric(0), Y = numeric(0)))
    R <- if (vnc) rot_vnc else rot
    xyz <- as.matrix(dd[, c("pos_x_nm", "pos_y_nm", "pos_z_nm")])
    r <- as.data.frame(t(R[1:3, 1:3] %*% t(xyz)))
    colnames(r) <- c("X", "Y", "Z")
    r$region <- if (vnc) "nerve cord (ventral view)" else "brain (frontal view)"
    r
  }
  .bg_vnc <- is_vnc(bg)
  .d_vnc  <- is_vnc(d)
  # HOW OFTEN DOES THE ANNOTATION DISAGREE WITH THE GEOMETRY? Reported rather than assumed
  # away: it is the size of the defect this change fixes, and if it is ever zero the change was
  # cosmetic and should be said to be.
  .ann_vnc <- !is.na(d$banc_region) & d$banc_region == "ventral_nerve_cord"
  .disagree <- sum(.ann_vnc != .d_vnc)
  message(sprintf("  gt soma map: banc_decapitate places %d of %d ground-truth somata in the ",
                  sum(.d_vnc), length(.d_vnc)),
          sprintf("nerve cord; the `banc_region` annotation says %d. They disagree on %d.",
                  sum(.ann_vnc), .disagree))
  bg2 <- dplyr::bind_rows(proj2(bg[!.bg_vnc, ], FALSE),
                          proj2(bg[ .bg_vnc, ], TRUE))
  d2  <- dplyr::bind_rows(proj2(d[!.d_vnc, ], FALSE),
                          proj2(d[ .d_vnc, ], TRUE))
  # Centre each region on its OWN centroid. Fixed scales keep both drawn at the same physical
  # size, which is what we want, but they also keep BANC's absolute coordinates -- so brain and
  # nerve cord sat in opposite corners with the page between them. Centring removes the offset
  # and not the scale: the two are still directly comparable in size.
  cen <- bg2 %>% dplyr::group_by(region) %>%
    dplyr::summarise(cx = mean(X), cy = mean(Y), .groups = "drop")
  shift <- function(z) z %>% dplyr::left_join(cen, by = "region") %>%
    dplyr::mutate(X = X - cx, Y = Y - cy)
  bg2 <- shift(bg2); d2 <- shift(d2)
  # nm -> um, matching the FAFB panel's units so the shared window means the same thing
  bg2 <- dplyr::mutate(bg2, X = X / 1000, Y = Y / 1000)
  d2  <- dplyr::mutate(d2,  X = X / 1000, Y = Y / 1000)
  .gt_clip_warn(bg2$X, bg2$Y, "BANC soma map")
  # brain and nerve-cord silhouettes, one per facet, through the SAME per-region rotation,
  # centring and nm->um as the dots (a geom_neuron surf would draw in BOTH facets)
  .banc_surf_poly <- function(surf, vnc) {
    region_lab <- if (vnc) "nerve cord (ventral view)" else "brain (frontal view)"
    ctr <- cen[cen$region == region_lab, ]
    R <- if (vnc) rot_vnc else rot
    out <- tryCatch(.surf_poly(surf, function(v) {
      r <- t(R[1:3, 1:3] %*% t(v))
      cbind((r[, 1] - ctr$cx) / 1000, (r[, 2] - ctr$cy) / 1000)
    }), error = function(e) { warning("gt soma map: BANC surf unavailable -- facet '",
      region_lab, "' drawn WITHOUT its silhouette.", call. = FALSE); NULL })
    if (!is.null(out)) out$region <- region_lab
    out
  }
  surf_poly2 <- dplyr::bind_rows(
    .banc_surf_poly(bancr::banc_brain_neuropil.surf, FALSE),
    .banc_surf_poly(bancr::banc_vnc_neuropil.surf,  TRUE))
  n_vnc <- sum(.d_vnc)
  if (!n_vnc) warning("no VNC ground-truth somata found after the join -- the nerve-cord facet ",
                      "will be empty, which is the defect this change exists to fix.")
  ggplot() +
    # pale-grey meshes and larger ground-truth somata, as (a) (style review 2026-11-09; the grey soma cloud is gone)
    { if (nrow(surf_poly2)) geom_polygon(data = surf_poly2, aes(x, y, group = tri),
                                         fill = house_col("context"), colour = NA) } +
    geom_point(data = d2, aes(X, Y), fill = unname(paper.cols[["banc"]]), colour = "white",
               shape = 21, stroke = 0.2, size = 1.6, alpha = 0.95) +
    # one scale bar (a data frame, not annotate(), so it lands in one facet), bottom right of the BRAIN facet under the
    # optic lobe: with the 420 um window a ground-truth soma below the nerve cord sat beside the bar's label and read as a
    # key dot (style review 2026-11-09)
    .gt_scale_bar(region = "brain (frontal view)") +
    # FIXED scales, not free: coord_equal cannot combine with free scales, and a shared scale is
    # the more honest choice anyway -- brain and nerve cord are then drawn at the same physical
    # size rather than each stretched to fill its own panel.
    facet_wrap(~ region, nrow = 1) +
    coord_equal(xlim = c(-GT_HALF_X_UM, GT_HALF_X_UM), ylim = c(-GT_HALF_Y_UM, GT_HALF_Y_UM)) +
    labs(title = "Ground-truth somata across the BANC brain AND nerve cord",
         subtitle = paste0("Drawn on the SAME physical window as (a) -- both panels span 1,000 um with coord_equal, and this panel gets twice the page width because it carries two facets, so one facet is the same size as (a). Any remaining size difference is projection, not scale: BANC is shown in its own rotation. Blue: the ", n_gt_banc, " BANC cell bodies annotated to train and evaluate the detector",
                           if (n_placed < n_gt_banc) paste0(" (", n_placed, " drawn; ", n_gt_banc - n_placed,
                                                             " has no position in the annotation)") else "",
                           ", of which ", n_vnc, " are in the nerve cord. Gray: the brain and ",
                           "nerve-cord neuropil meshes. Brain (frontal view) left, nerve cord (ventral ",
                           "view) right, each in its own rotation; a single frontal projection stacks ",
                           "the nerve cord behind the brain."),
         x = NULL, y = NULL) +
    theme_house(legend = "none") +
    .theme_map_blank() +
    # No strip titles on the page — which half is brain and which nerve cord is
    # visually obvious, and the views are named in the subtitle, which reaches the legend.
    ggplot2::theme(strip.text = ggplot2::element_blank())
}

if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
build_ground_truth_panels <- function() {
  gt <- gt_tables()
  message("Building ground-truth panels ...")
  # Saved at slot_in / PANEL_SCALE (0.625), i.e. 1.6x the width each will occupy, so
  # theme_paper's 11pt base lands near 7pt on the page. See panel(slot_in=) in
  # assemble_manuscript.R -- both ends have to agree or the text scale drifts again.
  # saved at slot / PANEL_SCALE: 2.5 / 0.625 = 4.0 for (a), 5.0 / 0.625 = 8.0 for (b)
  # ASB 2026-08-12: (a) and (b) SHARE ONE ROW on supplement-3, split 4/8 of twelve columns.
  # So (a) is a 2.5 in slot -> save at 2.5 / 0.625 = 4.0, and (b) a 5.0 in slot -> 8.0.
  # The 4/8 split is what keeps "to scale" true: (b) packs TWO facets, so at 8 columns each
  # of its brains is 2.5 in -- the same physical size as (a) -- where an even 6/6 split would
  # have drawn each BANC brain at half the FAFB one on a shared micrometre window.
  #
  # GT_ANAT stays 1. It multiplies the CANVAS AND ITS CONTENTS together, and `panel()` then
  # normalises the asset to its slot width regardless, so a larger value draws the anatomy at
  # the same physical size and only shrinks the text below the 0.625 contract. Both panels share
  # the one multiplier, so the relative sizing ASB approved ("the right size relative to one
  # another") is untouched. TO RECLAIM WHITE SPACE the panels need a TIGHTER ASPECT -- less
  # canvas height for the same width -- not a bigger canvas.
  GT_ANAT <- 1.0
  # h_main FOLLOWS THE WINDOW. Tightening GT_HALF_Y_UM alone shrank the data region but not the
  # canvas, so the panels kept the same aspect and the white simply moved inside them -- the
  # page gained 0.2 in and the panels still looked half empty. The saved height now carries the
  # same 220/300 factor, so the canvas tracks the window it draws and the white space actually
  # leaves. If GT_HALF_Y_UM changes again, change this with it: the two are one setting.
  GT_Y_SHRINK <- 220 / 300
  GT_ENLARGE <- 1.6   # with the 420 um window (style review: draw the meshes larger)
  save_panel(panel_gt_soma_locations(gt),  "gt_soma_locations_fafb",
             w = .hx_w(4 / 12 * PAGE_W) * GT_ANAT, h = 3.562 * GT_Y_SHRINK, fig = "figure_1",
             # h_main = (b)'s (house migration 2026-10-21): at 1.653 the coord_equal map was HEIGHT-limited and drew
             # at ~0.65x (b)'s scale with an empty band under it; at (b)'s height both span 1,000 um at one scale
             # x GT_ENLARGE (style review 2026-11-09): the coord_equal maps were height-limited at 0.74 in drawn, with
             # 0.5-0.7 in of their cells empty; S1 had ~1.1 in to spare
             h_main = 2.265 * GT_ANAT * GT_Y_SHRINK * GT_ENLARGE)
  save_panel(panel_gt_soma_locations_banc(gt), "gt_soma_locations_banc",
             w = .hx_w(8 / 12 * PAGE_W) * GT_ANAT, h = 4.293 * GT_Y_SHRINK * GT_ENLARGE, fig = "figure_1",
             h_main = 2.265 * GT_ANAT * GT_Y_SHRINK * GT_ENLARGE)
  # 6/12: the bar chart shares its S1 row with the manual-review panel, and 6/12 is the narrowest width
  # at which "central brain intrinsic" clears the bars.
  # h_main 2.54: S1 row 2 is x-axis aligned, and at 2.54 this panel's axis meets (d)'s within 3 pt.
  save_panel(panel_gt_class_breakdown(gt), "gt_class_breakdown", .hx_w(6 / 12 * PAGE_W), 3.6,
             "figure_1", h_main = 2.54)
  message("Ground-truth panels done.")
}
