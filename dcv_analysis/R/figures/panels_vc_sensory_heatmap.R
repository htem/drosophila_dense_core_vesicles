###########################################################################
####  What every sense drives, on every VC cell type                   ####
###########################################################################
# ASB, 2026-09-28: "Why is figure_4 influence heatmap so subset?" and "We want an influence
# heatmap more in the style of figure_4e (but no 'to effector' influence, ofc), in which the rows
# (i.e. targets) are VC cell types".
#
# WHY THE OLD ONE WAS SUBSET, measured rather than guessed. Two separate caps, and they compound:
#   1. `panels_sensory_endocrine_influence.R` draws SEI_ROWS = 12 sensory rows (plus the two
#      interoceptive ones kept regardless) out of 131 available sensory functions. A hard cap.
#   2. Rebuilding it on figure 4(e)'s machinery made it WORSE, not better: that path reads
#      `banc_sensory_to_dcv_influence.rds`, whose targets are the DCV-RICH neurons only, so it
#      returned 8 VC cell types. Most VC types are simply not in that cache.
#
# SO THE SOURCE CHANGES. `efferent_sensory_influence_cell_sub_class_calculator.csv` is every
# efferent neuron (985) against every sensory sub-class (107), on the full-graph influencer
# calculator. Nothing is pre-filtered to DCV-rich, so every VC cell type with a scored neuron gets
# a row and no sensory sub-class is dropped before the reader sees it.
#
# THE STYLE IS FIGURE 4(e)'s, deliberately, so the two read as one family: Ward.D2 clustering on
# both axes drawn as dendrograms, magma with light = high (the paper's BRIGHT = HIGH rule is
# the DCV-DENSITY convention and does not apply to influence), and a colour strip carrying each
# sensory column's modality.
#
# NO 'TO EFFECTOR' BLOCK, and not merely because ASB said so: on this panel the ROWS are the
# effectors, so a to-effector block would be the targets' influence on themselves.
#
# log1p: the calculator table is not written log1p'd where the hop table is (values to 63.2
# against 0.24), and ASB ruled the paper onto log1p for every calculator reader.
#
#   source("R/startup/startup.R"); source("R/startup/load_meta.R")
#   source("R/figures/panels_vc_sensory_heatmap.R"); build_vc_sensory_heatmap()
# dplyr VERBS ARE QUALIFIED THROUGHOUT. startup.R attaches MASS and plyr after dplyr and warns
# at load: "select() <- MASS; count() <- plyr. Bare calls to them will fail with unused
# arguments ... library(dplyr) will NOT fix it." This file hit count() first time out.
suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })

VCH_FIG  <- "figure_4"
VCH_NAME <- "soma_dcv_vc_sensory_influence_heatmap_banc"
VCH_SRC  <- "data/derived/influence/sensory_function_influence_to_efferent_silenced.parquet"
# the efferent row metadata (klass / cell_type / region); the producer copies its row set
VCH_META <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_silenced.csv"
VCH_W    <- 10.78          # full width LESS the 8 pt letter gutter: (PAGE_W - 8/72) / 0.625. At 10.96 the page draws it at 0.615

# ROW LABEL SIZE, set from the pitch the matrix actually gets rather than typed. With the column
# names dropped the matrix band is ~3.7 in for 56 rows = 4.8 pt of pitch, and a label needs ~0.85
# of its pitch to clear its neighbour. 4.0 pt authored is 2.5 pt drawn -- below the 5 pt print
# floor, and stated as such: these are 56 short cell-type names read at zoom, and the honest lever
# for print legibility is FEWER ROWS, not a smaller font.
VCH_ROW_PT <- 5.5   # 5.5: the height column names would use goes to the rows

# COLUMN LABEL SIZE. Only the sources clearing the full matrix's 75th percentile are named, so the
# height this costs is set by the LONGEST NAMED label rather than by the column count. 4.0 pt
# authored is 2.5 pt drawn -- under the 5 pt print floor, stated as such, and the same compromise
# figure 4(e) makes for its own column names.
VCH_COL_PT <- 4.0
VCH_MIN_N <- 1L            # a VC cell type needs this many scored neurons to get a row

.vch_short <- function(v) {
  v <- sub(" neurons?$", "", v)
  v <- gsub("campaniform sensillum", "CS", v, fixed = TRUE)
  v <- gsub("chordotonal organ", "ChO", v, fixed = TRUE)
  v <- gsub("multidendritic", "md", v, fixed = TRUE)
  v <- gsub("gustatory", "gust.", v, fixed = TRUE)
  v
}


#' Rows = VC cell types, columns = sensory FUNCTION groups. THE CONNECTOME_INFLUENCE_MAPS RECIPE,
#' step for step (ASB, 2026-09-30: "run from cell function detailed in the same way that
#' connectome_influence_maps does, calculations done the same way. We can take the
#' influence_norm_log_minmax approach though").
#'
#' Its `python/01_function_bodypart_influence.py (not in this repo)` and `R/02_create_heatmaps.R (not in this repo)`, and where each
#' step happens here:
#'   1. seed one (cell_type x body_part_sensory) COMBO      -- R/process/sensory_function_influence.R
#'   2. influence_per_neuron = unsigned / n_source  (:266)  -- same producer
#'   3. function_label = cell_function_detailed else cell_function (:301)  -- same producer
#'   4. source_group = "function_label [body_part]"  (:304) -- same producer
#'   5. MEDIAN per (source_group, target_type), THEN log + 24  (:309-317)  -- HERE
#'   6. min-max per TARGET, then drop weak sources  (02_create_heatmaps.R:91, :66)  -- HERE
#'
#' THE ORIENTATION IS TRANSPOSED FROM THE REFERENCE AND THE NORMALISATION FOLLOWS THE MEANING, NOT
#' THE AXIS. There, sources are ROWS and targets are COLUMNS, so `minmax_normalize_columns` is
#' per TARGET -- its own comment says so: "For each DAN/MBON, which sensory sources are most
#' influential?". ASB asked for VC cell types as the rows here, so targets are ROWS and the same
#' normalisation is per ROW. Getting this backwards is the error he caught on 2026-09-29, when the
#' panel rescaled per SENSE -- "we do not want to normalise over the whole target vector for a
#' sense, that's relatively meaningless". Likewise `filter_weak_rows` drops weak SOURCES, which
#' are columns here.
#' `klass` (added 2026-10-16) picks the efferent class: "endocrine" is the visceral / circulatory
#' set every existing caller wants and stays the default; "motor" is the same recipe, step for
#' step, on the motor efferents, for figure 5's motor facet. The globals below describe the LAST
#' call, so the heatmap (which calls with the default) is unaffected.
.vch_matrix <- function(klass = "endocrine") {
  if (!file.exists(VCH_SRC))
    stop("panels_vc_sensory_heatmap: ", VCH_SRC, " ABSENT -- build it with ",
         "R/process/sensory_function_influence.R (about an hour; Neumann series, no LU).")
  d <- arrow::read_parquet(VCH_SRC)
  meta <- readr::read_csv(VCH_META, show_col_types = FALSE, progress = FALSE,
                          col_types = readr::cols(root_id = readr::col_character(),
                                                  .default = readr::col_guess())) %>%
    dplyr::select(-dplyr::starts_with("inf_")) %>%
    dplyr::select("root_id", "klass", "cell_type", "region")
  d <- d %>% dplyr::inner_join(meta, by = "root_id") %>%
    dplyr::filter(.data$klass == !!klass, !is.na(.data$cell_type), .data$cell_type != "")
  if (!nrow(d)) stop("panels_vc_sensory_heatmap: no ", klass, " rows in ", VCH_SRC)
  n_by <- d %>% dplyr::distinct(.data$cell_type, .data$root_id) %>%
    dplyr::count(.data$cell_type, name = "n") %>% dplyr::filter(.data$n >= VCH_MIN_N)
  d <- d %>% dplyr::semi_join(n_by, by = "cell_type")

  # STEP 5. The median runs over BOTH the source cell types inside the function group and the
  # target type's neurons, which is exactly the reference's groupby. It is taken on the RAW
  # per-neuron scale and logged afterwards -- the reference's order, and safe in either order
  # only because it is a MEDIAN: a median commutes with a monotone transform, a mean does not.
  agg <- d %>% dplyr::group_by(.data$cell_type, .data$source_group) %>%
    dplyr::summarise(med = stats::median(.data$influence_per_neuron, na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::mutate(adj = log(.data$med) + 24)
  # A SOURCE GROUP WITH NO INFLUENCE ON ANY TARGET IS DROPPED HERE, BEFORE THE MIN-MAX, AND SAID SO.
  # The reference's inf/nan -> 0 on the next line is harmless while every group reaches somebody:
  # the smallest real value is about 10.5 on this scale. But a group whose median is exactly zero
  # for EVERY target becomes a column of zeros, that zero becomes every row's minimum, and the
  # per-row min-max is then spent on the gap between 0 and 10.5 -- the whole matrix is squeezed
  # into its top third and 27 more columns clear the retention quantile. A two-neuron group such as
  # `stretch [abdomen]` (SNpp54) is enough to cut the variance explained by sense from 73% to 60%
  # with no change in the biology.
  .dead <- agg %>% dplyr::group_by(.data$source_group) %>%
    dplyr::summarise(all0 = all(!is.finite(.data$adj) | .data$med <= 0), .groups = "drop") %>%
    dplyr::filter(.data$all0) %>% dplyr::pull(.data$source_group)
  if (length(.dead)) {
    warning("panels_vc_sensory_heatmap: ", length(.dead), " source group(s) have ZERO influence on ",
            "every ", klass, " type and are dropped before the min-max: ",
            paste(.dead, collapse = "; "), call. = FALSE)
    agg <- agg[!agg$source_group %in% .dead, , drop = FALSE]
  }
  agg$adj[!is.finite(agg$adj)] <- 0     # the reference replaces inf/nan with 0.0

  # `id_cols` NAMED EXPLICITLY. Without it `pivot_wider` treats every column it is not told about
  # as an identifier, so the leftover raw `med` made the key (cell_type, med) and the matrix came
  # out 7,896 x 141 -- 56 x 141 rows, one per cell -- instead of 56 x 141. It did not error there;
  # it errored two steps later on a duplicated factor level, which points at the strip rather than
  # at the pivot.
  M <- agg %>% tidyr::pivot_wider(id_cols = "cell_type", names_from = "source_group",
                                  values_from = "adj") %>%
    as.data.frame()
  rn <- M$cell_type; M <- as.matrix(M[, setdiff(names(M), "cell_type"), drop = FALSE])
  rownames(M) <- rn
  A_raw <- M      # adjusted influence BEFORE the per-row min-max (the UMAP panel ranks channels on it)

  # STEP 6a. MIN-MAX PER TARGET (per ROW here). This is `influence_norm_log_minmax`: after it a
  # row reads as "which senses matter MOST to this VC cell type", which is the question the panel
  # exists to answer, and it removes the per-target offset that made the un-minmaxed version
  # 91.4% a picture of which sense is globally strongest.
  M <- t(apply(M, 1, function(v) {
    r <- range(v, na.rm = TRUE)
    if (!is.finite(r[1]) || diff(r) < 1e-10) return(v * 0)
    (v - r[1]) / diff(r)
  }))
  # STEP 6b. DROP WEAK SOURCES, the reference's `filter_weak_rows` (:66) on the transposed axis:
  # keep a source whose MAX over targets clears the 75th percentile of the whole matrix.
  #
  # ONE GATE FOR RETENTION AND NAMING (ASB: "let's label all columns, but maybe reduce their
  # number to be more legible, by increasingly the threshold we are applying on the percentile of
  # the highest value. E.g. from >50% to >75%"; and "e only needs column names for sensory streams
  # with at least one value above the 75th percentile of the full matrix"). Retention at the 75th
  # makes the kept set EXACTLY `max(col) >= q75`, the naming criterion character for character, so
  # every retained column is named by construction and no second naming gate is needed.
  #
  # The quantile is still taken on the FULL matrix, BEFORE anything is dropped. Taking it after
  # would compute it on an already-truncated distribution, and the same number does both jobs.
  VCH_KEEP_Q <- 0.75
  q75 <- stats::quantile(as.vector(M), VCH_KEEP_Q, na.rm = TRUE)
  VCH_Q75   <<- unname(q75)
  keep <- apply(M, 2, max, na.rm = TRUE) >= q75
  VCH_NAMED <<- colnames(M)[keep]
  message(sprintf("  weak-source filter: threshold %.3f (matrix %.0fth percentile), removed %d, kept %d",
                  q75, 100 * VCH_KEEP_Q, sum(!keep), sum(keep)))
  VCH_N_DROPPED <<- sum(!keep)   # the subtitle states the count rather than asserting one
  M <- M[, keep, drop = FALSE]
  # ASSERT THE COLLAPSE rather than assume it. If anyone re-separates the thresholds later, the
  # panel must not silently go back to drawing unlabelled columns: every column that survives is
  # named, and this is the one line that says so.
  stopifnot(identical(sort(VCH_NAMED), sort(colnames(M))))
  message(sprintf("  column names: ALL %d retained sources are named (the gates now coincide)",
                  ncol(M)))

  reg <- d %>% dplyr::group_by(.data$cell_type) %>%
    dplyr::summarise(region = names(sort(table(.data$region), decreasing = TRUE))[1],
                     .groups = "drop")
  # COLUMNS ARE COLOURED BY MODALITY, NOT BODY PART (ASB, 2026-09-30: "Colour by modality rather
  # than by body part"). `cell_function` IS the modality vocabulary -- tactile, olfactory,
  # proprioception, visual_chromatic, gustatory, auditory, nociception, hygrosensory and nine
  # more -- and the producer carries it per combo as `modality`. The body part is still in every
  # column NAME, in the "[...]" the reference's source_group format puts there, so nothing is lost.
  mod <- d %>% dplyr::distinct(.data$source_group, .data$modality) %>%
    dplyr::group_by(.data$source_group) %>% dplyr::slice(1) %>% dplyr::ungroup()
  cm <- stats::setNames(mod$modality, mod$source_group)[colnames(M)]
  cm[is.na(cm)] <- "unassigned"
  names(cm) <- colnames(M)

  # THE BODY PART IS STILL RECOVERABLE FROM THE COLUMN NAME, which is the reference's
  # "function_label [body_part]" format, so the panel can carry BOTH strips without a second join
  # (ASB, 2026-09-30: "let's have two column colour bars, body part and modality"). Same regex as
  # connectome_influence_maps' `extract_body_part` (02_create_heatmaps.R:83).
  cbp <- sub(".*\\[(.*)\\]$", "\\1", colnames(M))
  cbp[cbp == colnames(M) | cbp == "NA"] <- "unassigned"
  # SOME BODY-PART ANNOTATIONS ARE COMPOUND -- `labral_or_ventral_cibarial_sense_organ, pharynx`,
  # `coxa,front_leg`, `front_leg,trochanter`. 5 of 33 keys on the 2026-09-30 build. They are real
  # annotation, not a parsing artefact, and none of them has a palette row, so they all fell back
  # to the same grey as "other" and three strip levels were indistinguishable. Resolve to the
  # first component that HAS a row, which is the coarser body part in every case (pharynx,
  # front_leg, front_leg), and SAY what was collapsed -- a quiet resolution here would be the
  # graceful-fallback failure this file already carries one warning about.
  comp <- grepl(",", cbp)
  if (any(comp)) {
    res <- vapply(cbp[comp], function(x) {
      parts <- trimws(strsplit(x, ",")[[1]])
      hit <- parts[parts %in% names(paper.cols)]
      if (length(hit)) hit[1] else x
    }, character(1))
    shown <- unique(paste0(cbp[comp], " -> ", res))
    message("  compound body-part label(s) resolved to their first palette-backed component: ",
            paste(shown, collapse = "; "))
    cbp[comp] <- res
  }
  names(cbp) <- colnames(M)

  nn <- d %>% dplyr::distinct(.data$cell_type, .data$root_id) %>% dplyr::count(.data$cell_type)
  list(M = M, A = A_raw[, colnames(M), drop = FALSE], n = stats::setNames(nn$n, nn$cell_type),
       region = stats::setNames(reg$region, reg$cell_type),
       col_bp = cbp, col_mod = cm)
}

#' Ward.D2 order on a matrix margin, guarding the degenerate cases hclust cannot take.
.vch_order <- function(M, margin) {
  X <- if (margin == 1) M else t(M)
  if (nrow(X) < 3) return(seq_len(nrow(X)))
  X[!is.finite(X)] <- 0
  stats::hclust(stats::dist(X, method = "euclidean"), method = "ward.D2")$order
}

build_vc_sensory_heatmap <- function() {
  r <- .vch_matrix(); M <- r$M

  # GROUP FIRST, WARD WITHIN (ASB, 2026-09-28: "On the rows, group by region, then allow ward's
  # within those region. Group columns by body_part_effector, then allow clustering within using
  # Wards."). A global Ward scatters a region or a body part across the axis, which reads fine as
  # a colour strip and is unreadable once the axis carries names. Ordering inside the group keeps
  # every brain type adjacent and every antennal column adjacent, while the similarity structure
  # still decides the order within each block.
  .within <- function(M, margin, key) {
    idx <- seq_len(if (margin == 1) nrow(M) else ncol(M))
    grp <- key[if (margin == 1) rownames(M) else colnames(M)]
    grp[is.na(grp)] <- "unassigned"
    # groups ordered by size, largest first, so the biggest block anchors the axis
    go <- names(sort(table(grp), decreasing = TRUE))
    unlist(lapply(go, function(g) {
      k <- idx[grp == g]
      if (length(k) < 3) return(k)
      sub <- if (margin == 1) M[k, , drop = FALSE] else t(M[, k, drop = FALSE])
      sub[!is.finite(sub)] <- 0
      k[stats::hclust(stats::dist(sub, method = "euclidean"), method = "ward.D2")$order]
    }), use.names = FALSE)
  }
  reg_key <- ifelse(r$region == "central_brain", "brain", "nerve cord")
  names(reg_key) <- names(r$region)
  ro <- .within(M, 1, reg_key)
  # COLUMNS CLUSTER FREELY (ASB, 2026-09-30: "let the columns freely cluster"). They were grouped
  # by body part first and Ward-ordered inside each group, which made the axis readable as bands
  # but forced together sources that the DATA does not put together. With two colour strips above
  # the matrix the grouping is still visible -- it is carried by colour rather than by position --
  # so the ordering can be given back to the similarity structure. The ROWS keep their
  # group-then-Ward order, because ganglion is the contrast the panel is making.
  co <- .vch_order(M, 2)
  M <- M[ro, co, drop = FALSE]

  # THE NORMALISATION IS DONE IN `.vch_matrix` (steps 5 and 6 of the reference recipe), so the
  # values arriving here are already `influence_norm_log_minmax`: seed-normalised per-neuron
  # influence, median-aggregated to (function group x VC cell type), logged, then min-max rescaled
  # WITHIN EACH ROW. A row therefore runs 0 to 1 and reads as "which senses matter most to this
  # cell type" -- the reading ASB asked for, and the one the reference's own comment gives for its
  # column-wise version ("For each DAN/MBON, which sensory sources are most influential?").
  Mn <- M

  long <- as.data.frame.table(Mn, stringsAsFactors = FALSE)
  names(long) <- c("row", "col", "v")
  message(sprintf("  S17(c) heatmap: %d of %d cells not measured (drawn heatmap_not_measured)",
                  sum(is.na(long$v)), nrow(long)))
  long$row <- factor(long$row, levels = rownames(M))
  long$col <- factor(long$col, levels = colnames(M))

  reg <- r$region[rownames(M)]
  rowstrip <- data.frame(row = factor(rownames(M), levels = rownames(M)),
                         region = ifelse(reg == "central_brain", "brain", "nerve cord"))

  heat <- ggplot(long, aes(.data$col, .data$row, fill = .data$v)) +
    geom_raster() +
    # THE SAME RAMP AS FIGURE 4's HEATMAP (ASB), read from the palette rather than re-specified:
    # `influence_ramp_1..6` is what panels_influence_function_heatmap.R passes to
    # scale_fill_gradientn, so the two influence matrices in this paper share one colour language.
    # VIRIDIS, BECAUSE THIS PANEL IS SENSORY INFLUENCE (ASB, 2026-09-30: "between figure 4 and 5
    # let's just consistently use viridis for sensory influence and magma for influence onto
    # effectors"). Figure 4(e)'s sensory block reads from the same `sensory_ramp_1..6`, so the two
    # figures speak one colour language and a reader who learns it on one page keeps it on the
    # other. This panel has no effector block, so magma does not appear here at all.
    # HOUSE GREYS, NOT VIRIDIS (ASB, 2026-10-16: "House greys"; magma and viridis are no longer
    # spent on influence -- magma is reserved for the DCV percentile). Figure 4(e) takes the same
    # grey ramp, so the 2026-09-30 "one ramp for sensory influence across figures 4 and 5" still
    # holds. The meaning moves into the COLOURED side bars ("if the heatmap is grey the side bars
    # need to be in color").
    scale_fill_paper_seq(name = "influence (min-max per type)", guide = guide_house_bar(),
                         # THREE BREAKS, NOT FIVE. At the default the bar read
                         # "0.20.40.60.81.0" -- the labels touched and became one
                         # unreadable string. Seen in the PNG, invisible in source.
                         breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"),
                         # LIMITS PINNED to the 0-1 the min-max produces: trained from the data, the
                         # 0 break fell a hair outside the range and its label was dropped.
                         limits = c(0, 1), oob = scales::squish,
                         # not measured: a pale blue tint, which the white-to-black ramp never makes
                         na.value = paper_col("heatmap_not_measured")) +
    # COLUMN LABELS ARE SHORTENED, AND THE REASON IS VERTICAL, NOT HORIZONTAL. They are rotated
    # 90 degrees, so their LENGTH is spent out of the panel's HEIGHT -- and the height is what the
    # 56 row names are starved of. Measured on the 2026-09-29 build: the matrix band was 1.86 in
    # for 56 rows = 2.4 pt of row pitch against 3.8 pt of row text, so the row names could not do
    # anything but overprint. `.vch_short()` drops the trailing " neuron" (every label carries it,
    # so it distinguishes nothing) and contracts the four phrases that recur, which is the only
    # height available without changing what the panel shows.
    scale_x_discrete(expand = c(0, 0),
                     labels = function(v) ifelse(v %in% VCH_NAMED, .vch_short(v), "")) +
    # ROW NAMES ON THE RIGHT, which is what actually makes the strips flush with the matrix, and
    # is what figure 4(e) does. With the names on the LEFT the heatmap's panel is inset by their
    # width while the strips above it are not, so the strips overhung the matrix by exactly the
    # label column -- touching each other and still not aligned with the thing they annotate.
    # Moving the names out of the left edge removes the inset rather than reproducing it on
    # three other plots.
    # HOUSE STYLE (2026-10-21): the 57 row names at the dense 5 pt printed size (were 3.4 pt). At the matrix's ~4 pt
    # row pitch one column of names cannot clear 5 pt type, so the names are STAGGERED into two columns
    # (guide_axis(n.dodge = 2)): each column then has an 8 pt pitch, every row keeps its name, nothing shrinks.
    scale_y_discrete(expand = c(0, 0), position = "right", guide = ggplot2::guide_axis(n.dodge = 2)) +
    labs(x = NULL, y = NULL) +
    theme_house(dense = TRUE) +
    theme(legend.position = "bottom",
          # THE COLUMN NAMES ARE NOT DRAWN, AND THE TRADE IS MEASURED, NOT ASSUMED. Rotated
          # labels spend the panel's HEIGHT, and this panel has 56 row names competing for it.
          # At 107 columns the names were 3.6 pt authored = 2.25 pt DRAWN at PANEL_SCALE -- less
          # than half the 5 pt print floor, i.e. already unreadable on paper -- and they consumed
          # 1.6 in of the 5.2 in panel, which left the matrix 1.86 in for 56 rows = 2.4 pt of
          # pitch against 3.8 pt of row text. So the row names, which are what ASB asked this
          # panel to be about ("the rows (i.e. targets) are VC cell types"), could only overprint.
          # The columns keep their body-part strip and its legend, which is the grouping a reader
          # can actually use at this size; the full 107 names are in the stats sidecar.
          # COLUMN NAMES ARE BACK, FOR A SUBSET (ASB, 2026-09-30). Only the sources clearing the
          # FULL matrix's 75th percentile for at least one cell type are named; the rest draw an
          # empty string, so they keep their column but spend no height. That is what makes the
          # names affordable at all -- naming all 104 was what cost the row labels their pitch on
          # the 09-29 build.
          # NO COLUMN NAMES (design review 2026-10-07): at 2.5 pt printed they were illegible
          # and cost 1 in of height the 56 rows needed; the two strips above and the stats
          # sidecar carry the columns.
          axis.text.x = element_blank(),
          # LEFT-JUSTIFIED ON THE RIGHT AXIS: theme_paper()'s hjust = 1 is for a left axis; on
          # this right one it pushes the longer names ("SEZ_NSC_Hugin") past the canvas edge.
          axis.text.y.right = element_text(hjust = 0, margin = margin(l = 2)),
          axis.ticks = element_blank(), axis.ticks.length = unit(0, "pt"),
          plot.margin = margin(0, 0, 0, 0),
          panel.grid.major.x = element_blank(), panel.grid.major.y = element_blank())

  strip <- ggplot(rowstrip, aes(x = 1, y = .data$row, fill = .data$region)) +
    geom_raster() +
    # REGION HUES FROM THE PALETTE (ASB, 2026-10-16: a grey heatmap carries its meaning in coloured
    # side bars). The morning's two-grey version of this strip was reverted the same day.
    scale_fill_manual(values = c(brain = unname(paper.cols[["central_brain"]]),
                                 `nerve cord` = unname(paper.cols[["ventral_nerve_cord"]])),
                      name = NULL, guide = guide_house_keys(nrow = 2)) +
    scale_y_discrete(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + theme_house() +
    # THE LEAVES, NOT THE PARENT. `axis.text = element_blank()` is a SILENT NO-OP here:
    # theme_paper() sets axis.text.x and axis.text.y explicitly, so the parent is overridden and
    # the strip draws all 56 row names on top of each other as an unreadable blob (visible in the
    # rendered panel, invisible in the source).
    theme(legend.position = "bottom",
          axis.text.x = element_blank(), axis.text.y = element_blank(),
          axis.ticks = element_blank(),
          panel.grid.major.x = element_blank(), panel.grid.major.y = element_blank())

  # TWO COLUMN STRIPS (ASB, 2026-09-30: "let's have two column colour bars, body part and
  # modality"). Both are built by ONE function called twice rather than copy-pasted, which is the
  # repo's standing rule; the only differences are the key, the legend title and the palette
  # fallback. With the columns now freely clustered these strips are the ONLY thing carrying the
  # grouping, so a level that silently falls back to grey costs more than it used to -- hence the
  # loud warning below rather than a quiet substitution.
  .vch_cstrip <- function(key, name, key_pos = "bottom") {
    k <- key[colnames(M)]
    k[is.na(k)] <- "unassigned"
    keep <- names(which(table(k) >= 3))
    pool <- ifelse(k %in% keep, k, "other")
    lv <- c(sort(unique(setdiff(pool, "other"))), if ("other" %in% pool) "other")
    df <- data.frame(col = factor(colnames(M), levels = colnames(M)),
                     g = factor(pool, levels = lv))
    miss <- setdiff(setdiff(lv, "other"), names(paper.cols))
    if (length(miss))
      warning("panels_vc_sensory_heatmap: no settings/paper_colours.csv row for ",
              paste(miss, collapse = ", "), " on the ", name, " strip -- FELL BACK to the `soft` ",
              "gray, which is also what 'other' uses, so those levels are NOT distinguishable. ",
              "ADD a row for each.", call. = FALSE)
    cols <- vapply(lv, function(l) {
      if (identical(l, "other")) return(unname(paper.cols[["soft"]]))
      h <- tryCatch(unname(paper.cols[[l]]), error = function(e) NA_character_)
      if (is.null(h) || is.na(h)) unname(paper.cols[["soft"]]) else h
    }, character(1))
    ggplot(df, aes(x = .data$col, y = 1, fill = .data$g)) +
      geom_raster() +
      # `_` -> space in the drawn labels only (aesthetic criterion 13); the KEYS keep their
      # underscores because they are palette lookups.
      scale_fill_manual(values = cols, name = name,
                        labels = function(v) gsub("_", " ", v),
                        # TWO ROWS, so a strip key is a band rather than a column. At the default
                        # one row these ran off the panel; at the default wrap they stacked six
                        # deep and took the matrix's height.
                        guide = guide_house_keys(nrow = 2, position = key_pos)) +
      scale_x_discrete(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
      labs(x = NULL, y = NULL) + theme_house() +
      theme(legend.position = "bottom",
            axis.text.x = element_blank(), axis.text.y = element_blank(),
            axis.ticks = element_blank(),
            # ZERO TICK LENGTH, not just blank ticks. `element_blank()` stops the tick being DRAWN;
            # the space it reserves is `axis.ticks.length`, which theme_paper() sets positive, and
            # that reserved band is the white line that survived zeroing the margins.
            axis.ticks.length = unit(0, "pt"),
            # FLUSH (ASB, 2026-09-30: "can the figure 5e colour bars be flush with the heatmap?
            # And one another when stacked"). The gap was never patchwork's -- it is each plot's
            # own `plot.margin`, which theme_paper() sets and which patchwork then honours. Zeroed
            # here and on the heatmap, the two strips sit on each other and on the matrix.
            plot.margin = margin(0, 0, 0, 0),
            panel.grid.major.x = element_blank(), panel.grid.major.y = element_blank())
  }
  # the body-part key sits ABOVE the strips it keys (aesthetic review 2026-10-21), two lines; the modality key, the
  # ganglion key and the colour bar share the two-line band below the matrix -- 23 swatches do not fit one band.
  cstrip_bp  <- .vch_cstrip(r$col_bp,  "sensory body part", key_pos = "top")
  cstrip_mod <- .vch_cstrip(r$col_mod, "sensory modality")

  # wrap_plots, NOT nested `|` and `/`. `((blank | cstrip) / (strip | heat))` builds a patchwork
  # of two patchworks, and plot_layout(widths=) then applies to the OUTER object, which has one
  # column -- so the 1:60 ratio never reached the strips and the row strip rendered as a block
  # half the width of the figure (seen in the assembled panel, invisible in the source).
  # wrap_plots with ncol = 2 puts all four in ONE grid, where widths and heights mean what they say.
  # A GAP BETWEEN THE COLOUR BARS AND THE MATRIX, as figure 4 has (ASB, 2026-10-05: "It also needs
  # space between the colur bars and the heatmap like in figure 4").
  #
  # THIS PARTLY REVERSES ASB's 2026-09-30 "can the figure 5e colour bars be flush with the heatmap?
  # And one another when stacked" -- so do not "restore" flush. Only the half of it that touched the
  # MATRIX is reversed: the two strips stay flush with EACH OTHER (rows 1 and 2 are still adjacent),
  # and only the strip block is separated from the heatmap.
  #
  # IT HAS TO BE A GRID ROW, NOT A MARGIN, and that is the whole reason this is three lines rather
  # than one. `plot.margin` cannot do it: the `&` operator below sets plot.margin to zero on EVERY
  # plot in the assembly, which is what the note at that `&` records -- setting a margin inside
  # .vch_cstrip "looked right and did nothing measurable". A spacer row is outside that override.
  # MEASURED AGAINST FIGURE 4, not guessed. Both panels render to the same 3288x2100 canvas, so
  # the gap can be compared in pixels directly: figure 4's interior band between its annotation
  # tracks and its matrix is 41 px (0.137 in at 300 dpi). 0.9 gave 27 px here, so this is scaled
  # by 41/27. Re-measure with a white-row scan over the top quarter if either panel is re-cut.
  VCH_BAR_GAP <- 1.37         # in units of a strip row; strips are 1, the matrix 40
  # THE BODY-PART KEY IS ITS OWN ROW ABOVE THE STRIPS (house style 2026-10-21). patchwork's collect ignores a guide's
  # `position`, so the key is lifted out of the strip plot as a grob (.hx_legend_grob) and placed in a fixed-height
  # top row of the same grid; the strip itself then draws no key.
  .hx_legend_grob <- function(pl) {
    g <- ggplot2::ggplotGrob(pl); i <- grep("^guide-box", g$layout$name)
    i <- i[!vapply(g$grobs[i], inherits, logical(1), "zeroGrob")]
    g$grobs[[i[1]]]
  }
  bp_key <- .hx_legend_grob(cstrip_bp + house_legend("bottom") + theme(legend.justification = "left"))
  p <- patchwork::wrap_plots(patchwork::plot_spacer(), patchwork::wrap_elements(full = bp_key),
                             patchwork::plot_spacer(), cstrip_bp + guides(fill = "none"),
                             patchwork::plot_spacer(), cstrip_mod,
                             patchwork::plot_spacer(), patchwork::plot_spacer(),
                             strip, heat,
                             ncol = 2, widths = c(1, 46),
                             heights = grid::unit(c(0.42, 1, 1, VCH_BAR_GAP, 40), c("in", rep("null", 4)))) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title = "What every sense drives, on every visceral / circulatory cell type",
      subtitle = sprintf(paste(
        "%d visceral / circulatory (neuroendocrine) cell types down the rows against %d sensory",
        "FUNCTION groups across, each group a `cell_function_detailed [body part]`. Built by the",
        "connectome_influence_maps recipe: one seed set per sensory cell type x body part, influence",
        "divided by the number of source neurons, the MEDIAN taken per (function group, VC cell",
        "type), then log + 24, then MIN-MAX WITHIN EACH ROW -- so a row runs 0 to 1 and reads as",
        "which senses matter most to THAT cell type, not as how strong a sense is overall. A",
        "function group is kept only if it reaches the 75th percentile of the whole matrix for at",
        "least one cell type (%d of %d dropped). Columns are clustered freely (euclidean, ward.D2);",
        "rows are grouped by ganglion -- the strip at the left -- and clustered within it. The two",
        "strips above the columns give the sensory body part and the sensory modality."),
        nrow(M), ncol(M), VCH_N_DROPPED, VCH_N_DROPPED + ncol(M))) &
    # LEGENDS STACK, THEY DO NOT SIT SIDE BY SIDE. There are now three (body part, modality, the
    # colour bar) and collected in one row they overran the panel -- the fill bar's title was
    # clipped mid-word off the right edge, and the body-part key lost its title to the wrap. Seen
    # in the rendered PNG and invisible to every textual check. `legend.box = "vertical"` gives
    # each its own band; `byrow` keeps each band reading left-to-right.
    # STACKED BUT TIGHT. Side by side the three legends overran the panel and the fill bar's title
    # was clipped mid-word; stacked with default spacing they took 45% of the panel height and the
    # 56 row names went back to overprinting. Both were seen in the rendered PNG and neither is
    # visible to any textual check. The margins and the inter-box spacing are what was actually
    # wasting the height -- not the keys -- so they are zeroed and the boxes keep their own rows.
    # THE LEGEND BLOCK IS TWO ROWS (ASB, 2026-09-30: "its legend should be 1-2 rows"). Stacked
    # vertically the three keys were five rows deep and took the matrix's height; side by side with
    # each key wrapped to two rows, the whole block is two rows tall. That only fits because the
    # keys and text are small -- which is acceptable for a key a reader consults once, and is not
    # acceptable for the row names, which is why the height goes to them.
    # `plot.margin` HAS TO COME THROUGH THE `&`, not from each sub-plot's own theme. Setting it
    # inside .vch_cstrip and on the heatmap looked right and did nothing measurable: the bands
    # between strip 1, strip 2 and the matrix stayed at 0.267-0.277 in each, about 0.8 in of the
    # panel. patchwork composes each plot with its own margin, and the `&` operator is what
    # reaches every plot in the assembly -- which is exactly the "an edit that applies is not an
    # edit that took effect" case: the edit was clean, the output was measured, and the number had
    # not moved.
    # HOUSE LEGENDS (2026-10-21): every key two lines at most, titles on the keys' line, 6 pt (house_legend()).
    house_legend("bottom") +
    theme(plot.margin = margin(0, 0, 0, 0),
          legend.box = "horizontal", legend.box.just = "top",
          legend.spacing.x = unit(.pu(8), "pt"))

  # The full matrix is on S17, where it shares the page with four other panels; the compact
  # summary on figure 5 (build_vc_sensory_summary) is what the reader reads, and this page is
  # where the detail is checked. h_main 5.9 fits the page budget at the fixed 0.625 scale; the 56 rows keep a ~5.8 pt saved
  # pitch for their 5.5 pt names.
  # the staggered second column of row names is not counted in patchwork's right gutter: reserve it on the whole
  p <- p + patchwork::plot_annotation(theme = theme(plot.margin = margin(0, .pu(34), 0, 0)))
  save_panel(p, VCH_NAME, VCH_W, 7.3, fig = VCH_FIG, h_main = 5.9)
  write_stat_sidecar(file.path("figures", VCH_FIG, "links", VCH_NAME),
    "What every sense drives, on every visceral / circulatory cell type", c(
    sprintf("VC cell types (rows): %d | sensory FUNCTION groups (columns): %d", nrow(M), ncol(M)),
    sprintf("Neurons behind the rows: %d (median %d per type, min %d)",
            sum(r$n), stats::median(r$n), min(r$n)),
    sprintf("By ganglion: brain %d, nerve cord %d",
            sum(rowstrip$region == "brain"), sum(rowstrip$region == "nerve cord")),
    "",
    # WHAT THE PANEL CAN AND CANNOT CARRY, computed here rather than asserted, because the
    # answer moves whenever the matrix does. A two-way decomposition of the drawn values:
    # the COLUMN term is "some senses drive these cells more than others", the ROW term is
    # "some VC types are driven more than others", and only the INTERACTION can say a
    # particular sense drives a particular VC type. The interaction is the small one, so the
    # page should not claim fine-grained sense-to-type targeting from this panel.
    local({
      gm <- mean(Mn, na.rm = TRUE); nr <- nrow(Mn); nc <- ncol(Mn)
      SSr <- nc * sum((rowMeans(Mn) - gm)^2); SSc <- nr * sum((colMeans(Mn) - gm)^2)
      SSt <- sum((Mn - gm)^2)
      sprintf(paste("Variance decomposition of the drawn matrix: SENSE (column) %.1f%%,",
                    "VC TYPE (row) %.1f%%, INTERACTION %.1f%%. Only the interaction says a",
                    "given sense drives a given VC type more than expected, so read the panel",
                    "for which senses dominate, not for fine sense-to-type targeting."),
              100 * SSc / SSt, 100 * SSr / SSt, 100 * (SSt - SSr - SSc) / SSt)
    }),
    "Estimator: influencer CALCULATOR (full-graph). NOT the K = 3 truncated series, and NOT",
    "log1p -- that line was left over and contradicted the one below it.",
    "Normalisation: influence_norm_log_minmax, the connectome_influence_maps recipe.",
    "  (1) seeds are one (sensory cell_type x body_part) COMBO at a time;",
    "  (2) influence_per_neuron = unsigned influence / n source neurons (the seed normalisation);",
    "  (3) function_label = cell_function_detailed, falling back to cell_function;",
    "  (4) source_group = 'function_label [body_part]';",
    "  (5) MEDIAN per (source_group, VC cell type), then log + 24, inf/nan -> 0;",
    "  (6) MIN-MAX WITHIN EACH ROW (each VC cell type), then sources whose max falls below the",
    "      matrix 75th percentile are dropped.",
    "Step 6 is per TARGET. The reference min-maxes per column because ITS targets are columns;",
    "ours are rows, so the same normalization is per row. Rescaling per SENSE instead is the",
    "error ASB caught on 2026-09-29 and is not what this does.",
    paste0("Source: ", VCH_SRC),
    "",
    "WHY THIS REPLACED THE OLD HEATMAP: panels_sensory_endocrine_influence.R capped the rows at",
    "SEI_ROWS = 12 of 131 sensory functions, and figure 6(e)'s machinery reads a cache whose",
    "targets are DCV-rich only, which returned just 8 VC cell types.",
    "",
    "THE COLUMN NAMES ARE NOT DRAWN, so they are listed here instead -- in the order the panel",
    "draws them, left to right, grouped by body part. At 107 columns a rotated name is 2.25 pt",
    "when drawn, which is under half the 5 pt print floor, and it cost the 56 row names the",
    "height they needed to stop overprinting.",
    paste(sprintf("%3d. %s", seq_len(ncol(M)), colnames(M)), collapse = "\n")))
  cat("wrote", VCH_NAME, sprintf("(%d x %d)", nrow(M), ncol(M)), "-- OPEN THE PNG\n")
  invisible(r)
}

# ---- the COMPACT summary for figure 5 (added 2026-10-07) ---------------------------------------
#
# ASB, 2026-10-07: "figure 5e could be changed in nature, leaving the full heatmap for figure_S21".
# The full 56 x 74 matrix moves to the supplement; this is what figure 5 shows in its place. The
# heatmap's own sidecar attributes ~77% of the drawn variance to the SENSE (column) axis, so a
# sense-level summary carries most of what the matrix says, and the contrast the main figure is
# making -- do brain and nerve-cord VC cells hear the same senses? -- is a two-ganglion comparison,
# which a dumbbell shows and a matrix buries.
#
# WHAT IS PLOTTED. The SAME values as the heatmap (`.vch_matrix()`: seed-normalised per-neuron
# influence, median per source group x VC cell type, logged, min-max rescaled within each cell
# type, weak sources dropped), averaged two ways: over the retained source groups belonging to
# each sensory MODALITY, then over the VC cell types of each GANGLION. One point per modality per
# ganglion; the segment joins the two ganglia. Modalities ordered by their overall mean.
VCS_NAME <- "soma_dcv_vc_sensory_influence_summary_banc"

# MOTOR AND VC FACETS (ASB: "figure 5i, should include a facet for motor neurons, as well as the
# data it already has on VCs"). The MOTOR facet is the same recipe run on the motor
# efferents (`.vch_matrix("motor")`: their own per-type min-max and their own 75th-percentile
# source filter), so the two facets answer the same question -- which senses matter most to a cell
# type of this class, brain against cord -- and differ only in the class. The asset keeps its stem
# because numbers.R reads its sidecar; the sidecar's VC lines come first and the motor lines
# after them.
# 14/96, h_main 2.85 (ASB: "a and d can reduce width to make space" for the microscopy in b, c), in figure 4's first row:
# the y title shortens to one line and the P label overhangs with clip off. At 12/96 and 13/96 the classes and the P label collided.
VCS_BOOT_N <- 2000L; VCS_BOOT_SEED <- 1L
build_vc_sensory_summary <- function(slot_in = 14 / 96 * PAGE_W, h_main = 2.85) {
  .one <- function(klass, lab) {
    r <- .vch_matrix(klass); M <- r$M
    # THE STREAM IS THE SOURCE GROUP, i.e. "<cell_function_detailed> [<body_part_sensory>]" (ASB, Doc
    # 2026-11-03: points should be body_part_sensory + cell_function_detailed, not the coarse modality).
    mods <- stats::setNames(colnames(M), colnames(M))
    gang <- ifelse(r$region[rownames(M)] == "central_brain", "brain", "nerve cord")
    long <- as.data.frame.table(M, stringsAsFactors = FALSE)
    names(long) <- c("row", "col", "v")
    long$modality <- unname(mods[long$col])
    long$ganglion <- unname(gang[long$row])
    # mean over source groups within a modality FIRST (per cell type), then over cell types within
    # a ganglion -- so a modality with many source groups does not outvote one with few at the
    # ganglion step, and every cell type counts once.
    per_type <- long %>% dplyr::group_by(.data$ganglion, .data$row, .data$modality) %>%
      dplyr::summarise(v = mean(.data$v, na.rm = TRUE), .groups = "drop")
    d <- per_type %>% dplyr::group_by(.data$ganglion, .data$modality) %>%
      dplyr::summarise(v = mean(.data$v, na.rm = TRUE), n_types = dplyr::n(), .groups = "drop")
    d$class <- lab
    list(d = d, M = M, gang = gang, n_src = table(unname(mods)))
  }
  vc <- .one("endocrine", "visceral / circulatory")
  mo <- .one("motor", "motor")
  d <- dplyr::bind_rows(vc$d, mo$d)
  d$class <- factor(d$class, levels = c("visceral / circulatory", "motor"))
  # ROWS ORDERED BY THE VC MEAN, as before, so the VC facet reads exactly as the old panel did; a
  # modality retained only for motor goes below them, ordered by its motor mean.
  ov <- vc$d %>% dplyr::group_by(.data$modality) %>% dplyr::summarise(m = mean(.data$v), .groups = "drop")
  om <- mo$d %>% dplyr::filter(!.data$modality %in% ov$modality) %>%
    dplyr::group_by(.data$modality) %>% dplyr::summarise(m = mean(.data$v), .groups = "drop")
  lev <- c(om$modality[order(om$m)], ov$modality[order(ov$m)])
  if (nrow(om))
    message("  modalities retained for MOTOR only (drawn below the VC-ordered rows): ",
            paste(om$modality, collapse = ", "))
  d$modality <- factor(d$modality, levels = lev)
  seg <- d %>% dplyr::select("class", "ganglion", "modality", "v") %>%
    tidyr::pivot_wider(names_from = "ganglion", values_from = "v")
  # SIMPLIFIED TO THE CLAIM (ASB 2026-11-09: "Consider re-formatting f to a simpler analysis that makes the same
  # point"; the panel now shares figure 4's first row with the proctolin enrichment and the two microscopy images).
  # The claim is that the ORDER of sensory influence agrees between brain and nerve cord more for visceral /
  # circulatory cells than for motor neurons. The number behind it was already each class's Spearman rho over
  # sensory streams, printed on the 2026-11-02 scatter. The panel now draws just those two rho values, each with a
  # 95% bootstrap interval over sensory streams. Streams are resampled with replacement, one draw shared by both
  # classes, so the difference gets an interval too. The stream-level scatter is in git history, and its values are
  # the sidecar table. The aorta and hemolymph streams the Results name are read from that table.
  rho <- seg %>% dplyr::group_by(.data$class) %>%
    dplyr::summarise(rho = stats::cor(.data$brain, .data$`nerve cord`, method = "spearman", use = "complete.obs"),
                     n = sum(stats::complete.cases(.data$brain, .data$`nerve cord`)), .groups = "drop")
  .rr <- stats::setNames(rho$rho, as.character(rho$class))
  keys <- unique(as.character(seg$modality))
  # rho of one class on a resampled key vector; a key drawn twice contributes its row twice, a key the class lacks none
  .rho_on <- function(k, cl) {
    s <- seg[seg$class == cl, , drop = FALSE]
    s <- s[match(k, as.character(s$modality), nomatch = 0L), , drop = FALSE]
    stats::cor(s$brain, s$`nerve cord`, method = "spearman", use = "complete.obs")
  }
  set.seed(VCS_BOOT_SEED)
  bt <- t(replicate(VCS_BOOT_N, {
    k <- sample(keys, length(keys), replace = TRUE)
    c(vc = .rho_on(k, "visceral / circulatory"), motor = .rho_on(k, "motor"))
  }))
  if (any(!is.finite(bt))) warning("sensory summary: ", sum(!is.finite(bt)), " bootstrap rho values are not finite and are ",
                                   "dropped from the intervals", call. = FALSE)
  ci   <- apply(bt, 2, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  dif  <- bt[, "vc"] - bt[, "motor"]
  ci_d <- stats::quantile(dif, c(0.025, 0.975), na.rm = TRUE)
  p_le <- mean(dif <= 0, na.rm = TRUE)   # share of draws in which motor agrees at least as well as VC
  message(sprintf("  brain-cord rho: VC %.3f [%.3f, %.3f], motor %.3f [%.3f, %.3f]; VC - motor %.3f [%.3f, %.3f]",
                  .rr[["visceral / circulatory"]], ci[1, "vc"], ci[2, "vc"], .rr[["motor"]], ci[1, "motor"], ci[2, "motor"],
                  .rr[["visceral / circulatory"]] - .rr[["motor"]], ci_d[1], ci_d[2]))
  fills <- c(`visceral / circulatory` = paper_col("visceral_circulatory"), motor = paper_col("motor"))
  pd <- data.frame(class = factor(c("visceral / circulatory", "motor"), levels = c("visceral / circulatory", "motor")),
                   rho = c(.rr[["visceral / circulatory"]], .rr[["motor"]]),
                   lo = c(ci[1, "vc"], ci[1, "motor"]), hi = c(ci[2, "vc"], ci[2, "motor"]))
  p <- ggplot(pd, aes(x = .data$class, y = .data$rho)) +
    geom_errorbar(aes(ymin = .data$lo, ymax = .data$hi), width = 0, colour = house_col("ink"), linewidth = 0.4) +
    # ink outline: motor's pale pink does not read alone
    geom_point(aes(fill = .data$class), shape = 21, colour = house_col("ink"), size = 2.8, stroke = 0.5) +
    scale_fill_manual(values = fills, guide = "none") +
    # two lines in the CATEGORY label (not a title, so rewrap() does not touch it); the class names stay unabbreviated
    scale_x_discrete(labels = c(`visceral / circulatory` = "visceral /\ncirculatory", motor = "motor")) +
    # The test on the panel (ASB 2026-11-09: "Include stats test on plot in Figure 4d"): bracket over the two classes with the
    # bootstrap P for VC > motor (share of draws with motor >= VC; reported as < 1/draws when no draw does).
    annotate("segment", x = 1, xend = 2, y = 1.04, yend = 1.04, linewidth = 0.3, colour = house_col("ink")) +
    annotate("segment", x = c(1, 2), xend = c(1, 2), y = 1.04, yend = 1.01, linewidth = 0.3, colour = house_col("ink")) +
    # house_p() form (italic P; style spec 2026-11-09); "< 1/draws" when no draw has motor >= VC
    # x 1.8, not the bracket's centre 1.5: at 14/96 a centred label's "P" sat on the y axis line
    annotate("text", x = 1.8, y = 1.06, vjust = 0, size = pt_size(HOUSE_PT$text), colour = house_col("ink"),
             family = "Helvetica", parse = TRUE,
             label = if (p_le == 0) sprintf('italic(P)~"<"~"%s"', format(signif(1 / VCS_BOOT_N, 1), scientific = FALSE))
                     else house_p(p_le)) +
    scale_y_continuous(limits = c(0, 1.16), breaks = c(0, 0.5, 1), expand = expansion(mult = c(0, 0))) +
    # "brain-cord \u03c1" (was "brain-cord agreement (\u03c1)") since figure 4 row 1 was re-cut (ASB 2026-11-09, "a and d can
    # reduce width"): the longer title wrapped to two lines and took half of a 13/96 panel; the legend names the statistic
    labs(x = NULL, y = "brain-cord \u03c1") +
    # clip off: at 14/96 the P label is wider than the two-class plot area and overhangs into the canvas margin
    coord_cartesian(clip = "off") +
    theme_house(legend = "none") +
    # categorical x text at 90 degrees (house style). HORIZONTAL REJECTED (2026-11-09 style pass, tried): at the 17/96
    # slot "visceral /" overprinted "motor"
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, lineheight = 0.9)) +
    patchwork::plot_annotation(
      title = "Sensory influence agrees between brain and nerve cord more for visceral / circulatory cells than for motor neurons",
      subtitle = sprintf(paste(
        "The influence matrices of the supplement, averaged to one value per sensory stream (body part + detailed",
        "function) and ganglion: the mean over each cell type, then over the cell types (visceral / circulatory:",
        "%d brain and %d nerve-cord types; motor: %d and %d). Values are min-max within each cell type. Point:",
        "Spearman rho between the brain and nerve-cord values over sensory streams (visceral / circulatory %.2f, n = %d;",
        "motor %.2f, n = %d). Bar: 95%% bootstrap interval, %d draws of the streams with replacement."),
        sum(vc$gang == "brain"), sum(vc$gang == "nerve cord"), sum(mo$gang == "brain"), sum(mo$gang == "nerve cord"),
        .rr[["visceral / circulatory"]], rho$n[rho$class == "visceral / circulatory"],
        .rr[["motor"]], rho$n[rho$class == "motor"], VCS_BOOT_N))
  M <- vc$M; gang <- vc$gang; n_src <- vc$n_src
  # SAVE WIDTH (lead, 2026-10-21): (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
  w <- (slot_in - 8 / 72) / 0.625
  # ONE-LINE y title since figure 4 row 1 was re-cut (ASB 2026-11-09, "a and d can reduce width"): at 13/96 a two-line
  # title took half the panel's width and squeezed the two classes onto one another; the panel is tall enough for one line.
  # (Was two lines allowed, ASB 2026-11-01, when the panel was short.)
  save_panel(p, VCS_NAME, w, h_main + label_block_height(plot_label_text(p), w),
             fig = VCH_FIG, h_main = h_main, axis_one_line = TRUE)
  write_stat_sidecar(file.path("figures", VCH_FIG, "links", VCS_NAME),
    "Which senses drive the visceral / circulatory cells, by ganglion", c(
    sprintf("Source matrix: %d VC cell types x %d retained source groups (the S24 heatmap).",
            nrow(M), ncol(M)),
    sprintf("Cell types by ganglion: brain %d, nerve cord %d.",
            sum(gang == "brain"), sum(gang == "nerve cord")),
    sprintf("Modalities drawn: %d. Source groups per modality: %s.", nlevels(d$modality),
            paste(sprintf("%s %d", names(n_src), as.integer(n_src)), collapse = "; ")),
    "Value: min-max-per-cell-type influence, mean over the modality's source groups per cell type,",
    "then mean over the ganglion's cell types.",
    "",
    "MOTOR FACET (added 2026-10-16), the same recipe on klass == motor:",
    sprintf("Motor source matrix: %d motor cell types x %d retained source groups.",
            nrow(mo$M), ncol(mo$M)),
    sprintf("Motor cell types by ganglion: brain %d, nerve cord %d.",
            sum(mo$gang == "brain"), sum(mo$gang == "nerve cord")),
    sprintf("Motor source groups per modality: %s.",
            paste(sprintf("%s %d", names(mo$n_src), as.integer(mo$n_src)), collapse = "; ")),
    "",
    sprintf("Brain vs nerve-cord Spearman rho over modalities: visceral / circulatory %.3f (n = %d), motor %.3f (n = %d).",
            rho$rho[rho$class == "visceral / circulatory"], rho$n[rho$class == "visceral / circulatory"],
            rho$rho[rho$class == "motor"], rho$n[rho$class == "motor"]),
    sprintf("95%% bootstrap intervals (%d draws of the sensory streams with replacement, seed %d, one draw shared by both classes): visceral / circulatory %.3f to %.3f, motor %.3f to %.3f.",
            VCS_BOOT_N, VCS_BOOT_SEED, ci[1, "vc"], ci[2, "vc"], ci[1, "motor"], ci[2, "motor"]),
    sprintf("Difference (visceral / circulatory - motor): %.3f, 95%% bootstrap interval %.3f to %.3f; share of draws with motor >= visceral / circulatory: %.4f.",
            .rr[["visceral / circulatory"]] - .rr[["motor"]], ci_d[1], ci_d[2], p_le),
    ""),
    table = as.data.frame(seg %>% dplyr::arrange(.data$class, dplyr::desc(.data$brain))))
  invisible(p)
}


# ---- S18(c) in UMAP form (ASB todo 2026-11-03) ---------------------------------------------------
# "Show c in UMAP form, instead of heatmap form. Show a UMAP of cosine similarity in sensory (by
# sensory cell type) adjusted influence onto VC neurons. Facet it and colour by 1. DCV density,
# 2. the top 4 most influential sensory channels by cell_function_detailed."
#
# POINTS ARE THE VC CELL TYPES of the heatmap's rows (56), embedded on the heatmap's own matrix: the
# retained sensory source groups ("cell_function_detailed [body_part_sensory]"), adjusted influence,
# min-max within each type. The embedding is ONE fit; the five facets recolour the same points.
# COSINE ON THE RAW MATRIX SATURATES (every entry is positive), the failure the sibling co-control
# UMAP (panels_neuroendocrine_cocontrol.R) measured and fixed, so each type's profile is RANKED
# within the type and centred first -- cosine of that is Spearman rho. Raw quartiles are printed in
# the sidecar beside the ranked ones.
VCU_NAME <- "soma_dcv_vc_sensory_influence_umap_banc"
VCU_SEED <- 42L; VCU_NN <- 10L; VCU_MIN_DIST <- 0.25; VCU_TOP_N <- 4L

.vcu_fun <- function(g) sub(" \\[.*$", "", g)            # cell_function_detailed of a source group

# h_main 2.9 -> 3.8 (S18 aesthetic review 2026-11-04): the page was 6.53 in of 9.0 and the five tiles were ~1.3 in
# with the DCV tile's labels crowded on its points; the headroom goes to the tiles.
build_vc_sensory_umap <- function(slot_in = PAGE_W, h_main = 3.8) {
  r <- .vch_matrix(); M <- r$M; A <- r$A
  if (!"banc_root_id" %in% names(banc.dcv.all) || !"banc_soma_dcv_density" %in% names(banc.dcv.all))
    stop("build_vc_sensory_umap: banc.dcv.all lacks banc_root_id / banc_soma_dcv_density")
  # --- embedding -------------------------------------------------------------------------------
  cos_q <- function(X) { Xn <- X / sqrt(rowSums(X^2)); S <- Xn %*% t(Xn); stats::quantile(S[upper.tri(S)], c(.25, .5, .75)) }
  q_raw <- cos_q(M)
  R <- t(apply(M, 1, function(v) { k <- rank(v, ties.method = "average"); k - mean(k) }))
  q_rank <- cos_q(R)
  message(sprintf("  cosine quartiles over type pairs: raw %.3f / %.3f / %.3f; ranked-centred %.3f / %.3f / %.3f",
                  q_raw[1], q_raw[2], q_raw[3], q_rank[1], q_rank[2], q_rank[3]))
  set.seed(VCU_SEED)
  u <- uwot::umap(R, n_neighbors = min(VCU_NN, nrow(R) - 1L), metric = "cosine",
                  min_dist = VCU_MIN_DIST, verbose = FALSE)
  emb <- data.frame(cell_type = rownames(M), u1 = u[, 1], u2 = u[, 2], stringsAsFactors = FALSE)

  # --- DCV: type median soma density, placed on the neuron-level BANC percentile domain ----------
  meta <- readr::read_csv(VCH_META, show_col_types = FALSE, progress = FALSE,
                          col_types = readr::cols(root_id = readr::col_character(), .default = readr::col_guess())) %>%
    dplyr::filter(.data$klass == "endocrine") %>% dplyr::select("root_id", "cell_type")
  dd <- banc.dcv.all %>% dplyr::transmute(root_id = as.character(.data$banc_root_id),
                                           dens = suppressWarnings(as.numeric(.data$banc_soma_dcv_density)))
  pool <- dd$dens[is.finite(dd$dens) & dd$dens > 0]
  tdens <- meta %>% dplyr::inner_join(dd, by = "root_id") %>% dplyr::filter(is.finite(.data$dens), .data$dens > 0) %>%
    dplyr::group_by(.data$cell_type) %>%
    dplyr::summarise(med_dens = stats::median(.data$dens), n_scored = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(pct = 100 * stats::ecdf(pool)(.data$med_dens))
  emb <- dplyr::left_join(emb, tdens, by = "cell_type")
  message(sprintf("  DCV percentile available for %d of %d VC types", sum(is.finite(emb$pct)), nrow(emb)))
  emb$ganglion <- ifelse(r$region[emb$cell_type] == "central_brain", "brain", "nerve cord")

  # --- the top channels, by cell_function_detailed ------------------------------------------------
  fn <- .vcu_fun(colnames(A))
  per_fn <- vapply(unique(fn), function(f) mean(apply(A[, fn == f, drop = FALSE], 1, max)), numeric(1))
  top <- names(sort(per_fn, decreasing = TRUE))[seq_len(VCU_TOP_N)]
  message("  top channels (mean over VC types of the strongest source group, adjusted influence): ",
          paste(sprintf("%s %.2f", top, per_fn[top]), collapse = "; "))
  chan <- sapply(top, function(f) apply(A[, fn == f, drop = FALSE], 1, max))   # adjusted influence of the type's strongest source group in the channel
  mods <- vapply(top, function(f) { m <- r$col_mod[colnames(M)[fn == f]]; names(sort(table(m), decreasing = TRUE))[1] }, "")

  message("  channel modalities: ", paste(top, mods, sep = "=", collapse = ", "))
  # --- drawing ------------------------------------------------------------------------------------
  lim <- function(v) range(v) + c(-1, 1) * 0.1 * diff(range(v))
  xl <- lim(emb$u1); yl <- lim(emb$u2)
  base <- function(d, lab) ggplot(d, aes(.data$u1, .data$u2)) + facet_wrap(~ .data$lab) +
    coord_cartesian(xlim = xl, ylim = yl) + labs(x = NULL, y = NULL) +
    theme_house(legend = "bottom") +
    theme(axis.text.x = element_blank(), axis.text.y = element_blank(), axis.ticks = element_blank(),
          panel.grid.major = element_blank(), axis.title = element_blank(),
          # key text at the theme_house() ladder size: the old size = 7 overrides were SAVE-scale points and printed
          # at ~4.4 pt (S18 aesthetic review 2026-11-04)
          legend.title.position = "top",
          # plain facet titles: bold is for panel letters and DCV-rich names (local override, as S7b, S15d and S22 do;
          # theme_house stays bold paper-wide until ASB decides)
          strip.text = element_text(face = "plain"))
  d0 <- emb; d0$lab <- "soma DCV density"
  lab_d <- d0 %>% dplyr::filter(is.finite(.data$pct)) %>% dplyr::slice_max(.data$pct, n = 6, with_ties = FALSE)
  # FIXED PLACES FOR THE SIX NAMES (S18 aesthetic review 2026-11-04, second pass), replacing the repel layer: with every
  # point in the layer, house padding and nudges off the trend, l_NSC_CRZ still printed on the yellow points, leaders ran
  # through the cloud, and m_NSC_DH44 sits directly under m_NSC_DILP, so no leader can go straight down from it. Each name
  # has a place in the tile's empty corners: fx, fy are fractions of xl, yl; hj = 1 means the text's RIGHT edge is at fx,
  # hj = 0 its LEFT edge. Leaders are straight and drawn under the points. Checked on the 300 dpi panel.
  # If the top six change, a name with no row here is not drawn and the guard below stops the build.
  fix_pos <- data.frame(cell_type = c("l_NSC_CRZ", "m_NSC_DILP", "m_NSC_DMS", "CB2748", "EN27X010", "SEZ_NSC_Hugin"),
                        fx = c(0.97, 0.735, 0.97, 0.305, -0.033, 0.383),
                        fy = c(0.97, 0.355, 0.25, 0.247, 0.003, 0.10),
                        hj = c(1, 1, 1, 0, 0, 0), stringsAsFactors = FALSE)
  if (!setequal(fix_pos$cell_type, lab_d$cell_type))
    stop("build_vc_sensory_umap: the six highest-DCV types are now ", paste(lab_d$cell_type, collapse = ", "),
         "; their label places in fix_pos are hand-set, so re-place them and check the 300 dpi panel", call. = FALSE)
  fix_pos <- dplyr::inner_join(fix_pos, d0[, c("cell_type", "u1", "u2")], by = "cell_type")
  fix_pos$lx <- xl[1] + fix_pos$fx * diff(xl); fix_pos$ly <- yl[1] + fix_pos$fy * diff(yl)
  # leader end: over or under the text for the two vertical leaders, at the text's near end for the side ones,
  # and the top of the text for EN27X010, whose leader passes left of the two markers under its point
  .vert <- fix_pos$cell_type %in% c("l_NSC_CRZ", "m_NSC_DMS")
  fix_pos$sx <- ifelse(.vert, fix_pos$u1, fix_pos$lx + ifelse(fix_pos$hj == 1, 0.01, -0.01) * diff(xl))
  fix_pos$sy <- ifelse(.vert, fix_pos$ly - sign(fix_pos$ly - fix_pos$u2) * 0.03 * diff(yl), fix_pos$ly)
  .en <- fix_pos$cell_type == "EN27X010"
  fix_pos$sx[.en] <- fix_pos$lx[.en] + 0.02 * diff(xl); fix_pos$sy[.en] <- fix_pos$ly[.en] + 0.03 * diff(yl)
  # DCV-rich names in bold, as a fixed per-label parameter (see the note at the summary panel's labels)
  fix_pos$face <- ifelse(cell_type_from_connectivity(fix_pos$cell_type) %in% dcv_rich_types("banc"), "bold", "plain")
  p_dcv <- base(d0) +
    geom_segment(data = fix_pos, aes(x = .data$u1, y = .data$u2, xend = .data$sx, yend = .data$sy),
                 inherit.aes = FALSE, colour = "grey45", linewidth = 0.25) +
    geom_point(aes(fill = .data$pct), shape = 21, colour = house_col("ink"), size = 1.8, stroke = 0.3, na.rm = TRUE) +
    geom_text(data = fix_pos, aes(x = .data$lx, y = .data$ly, label = .data$cell_type), inherit.aes = FALSE,
              hjust = fix_pos$hj, vjust = 0.5, size = pt_size(HOUSE_PT$dense), family = "Helvetica", colour = "black",
              fontface = fix_pos$face) +
    dcv_pct_fill(name = "DCV percentile", na.value = house_col("ref"), guide = guide_house_bar())
  ps <- lapply(seq_along(top), function(i) {
    # ONE-LINE FACET TITLES (S18 aesthetic review 2026-11-04): the fifth wrapped and the other four carried a blank
    # second line to match, costing a text line across the row. Long channel names take a short form that fits a tile.
    short <- c(reproductive_tract_mechanosensation = "repro. mechanosensory")
    d <- emb; d$v <- chan[emb$cell_type, i]
    d$lab <- if (top[i] %in% names(short)) short[[top[i]]] else gsub("_", " ", top[i])
    if (nchar(d$lab[1]) > 22) warning("build_vc_sensory_umap: facet title '", d$lab[1], "' is ", nchar(d$lab[1]),
                                      " characters and may not fit its tile on one line -- add a short form", call. = FALSE)
    base(d) +
      geom_point(aes(fill = .data$v), shape = 21, colour = house_col("ink"), size = 1.8, stroke = 0.3) +
      scale_fill_gradient(low = house_col("seq_low"), high = house_col("seq_high"), breaks = scales::breaks_pretty(3),
                          name = "adjusted influence", guide = guide_house_bar())
  })
  p <- patchwork::wrap_plots(c(list(p_dcv), ps), nrow = 1) +
    patchwork::plot_annotation(
      title = "Visceral / circulatory cell types embed by which senses drive them, not by their DCV density",
      subtitle = sprintf(paste("UMAP of the cosine similarity of VC cell types' sensory-influence profiles (%d types x %d sensory",
        "source groups, adjusted influence, min-max within each type, then ranked within type). One embedding, five colorings:",
        "median soma DCV density of the type as a BANC percentile, and the four most influential channels by cell_function_detailed",
        "(adjusted influence of the type's strongest source group in the channel). UMAP seed %d, %d neighbors, min_dist %.2f."),
        nrow(M), ncol(M), VCU_SEED, VCU_NN, VCU_MIN_DIST))
  w <- (slot_in - 8 / 72) / 0.625
  save_panel(p, VCU_NAME, w, h_main + label_block_height(plot_label_text(p), w), fig = VCH_FIG, h_main = h_main,
             axis_one_line = TRUE)
  write_stat_sidecar(file.path("figures", VCH_FIG, "links", VCU_NAME),
    "Visceral / circulatory cell types embedded on their sensory-influence profiles", c(
    sprintf("Points: %d VC cell types (the heatmap's rows); features: %d retained sensory source groups.", nrow(M), ncol(M)),
    sprintf("UMAP: uwot, metric cosine, n_neighbors %d, min_dist %.2f, seed %d; profiles ranked within type and centred.",
            min(VCU_NN, nrow(R) - 1L), VCU_MIN_DIST, VCU_SEED),
    sprintf("Cosine quartiles over type pairs: raw %.3f / %.3f / %.3f; ranked %.3f / %.3f / %.3f.",
            q_raw[1], q_raw[2], q_raw[3], q_rank[1], q_rank[2], q_rank[3]),
    sprintf("DCV: median BANC soma density of the type's scored neurons, as a percentile of all %d scored BANC neurons; %d of %d types scored.",
            length(pool), sum(is.finite(emb$pct)), nrow(emb)),
    sprintf("Top %d channels by cell_function_detailed (mean over types of the strongest source group): %s.", VCU_TOP_N,
            paste(sprintf("%s (%.2f)", top, per_fn[top]), collapse = "; ")),
    ""), table = emb)
  invisible(p)
}
