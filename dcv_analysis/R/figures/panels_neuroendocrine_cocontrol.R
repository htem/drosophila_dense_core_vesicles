########################################################################
####  Which neuroendocrine cell types are co-controlled?             ####
########################################################################
# The aim: "We can also show a UMAP embedding of
# neuroendocrine cells by their cell-type level direct cosine similarity, and by their influence.
# This might make a good plot in figure 5, to see which neuroendocrine neurons are co-controlled.
# Exclude outputs from neuroendocrine neurons (i.e. visceral/circulatory super class) from these
# plots."
#
# THE EXCLUSION IS THE SCIENCE. Without it two neuroendocrine types embed together when they
# simply synapse onto each other, or onto the same neuroendocrine partners -- the plot would then
# be measuring the endocrine network's internal wiring and calling it shared upstream control.
# Every edge whose SOURCE is visceral_circulatory / ascending_visceral_circulatory is dropped, so
# each type's profile is what NON-endocrine input drives it. That is what "co-controlled" has to
# mean for the panel to say anything.
#
# ANNOTATION IS banc.meta.all, NOT banc.dcv: the soma-DCV tables hold 39
# sensory neurons against 16,563, and sensory drive is precisely the upstream this panel is about.
# Building it on banc.dcv would silently discard the input that matters most.
#
# TWO EMBEDDINGS, AND THEY ARE LABELLED APART. Two embeddings that differ only in their input
# look alike on the page, so the metric is named on each panel's own axis title, not only in a
# subtitle that `_main` strips.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_neuroendocrine_cocontrol.R")
#   build_neuroendocrine_cocontrol()
# `select()` IS QUALIFIED THROUGHOUT THIS FILE, and it has to be. startup.R attaches MASS after
# dplyr and warns at load: "these dplyr verbs are MASKED by a package attached later -- select()
# <- MASS ... Bare calls to them will fail with 'unused arguments'. Qualify the call site
# (dplyr::select); note that `library(dplyr)` will NOT fix it, because re-attaching an
# already-attached package is a no-op." Four bare calls meant build_neuroendocrine_cocontrol()
# died in .nec_ann before reaching any of the drawing code, so this panel could not be rebuilt
# from the entry point its own header documents -- the same defect as S14(d)'s missing save_panel()
# call, and equally invisible until someone tried to regenerate the asset.
suppressMessages({ library(dplyr); library(ggplot2); library(arrow) })

NEC_FIG   <- "figure_4"
NEC_EDGES <- "data/banc/banc_888_edgelist_simple_v3.feather"
# THE INFLUENCE ARM IS THE SILENCED FULL-GRAPH CALCULATOR, ON RANKS.
#
# Raw-profile cosine SATURATES on the full-graph solve -- every endocrine type's sensory profile
# is dominated by the same global reachability term:
#
#                              cosine quartiles over the endocrine types
#   K = 3 truncated series       0.016 / 0.064 / 0.244      types are far apart, labels readable
#   full-graph calculator        0.784 / 0.882 / 0.933      types collapse into two clumps
#
# So the fix is in the statistic, not the table: the table is the SILENCED calculator (every
# other sensory channel silenced while one is seeded), its values are ADJUSTED influence used
# ONCE (no log1p: log1p of an already-logged value is a log of a log), seed-normalised
# (adjusted - log n seeds, R/startup/influence_norm.R), and -- because the raw cosine collapses
# (measured in the sidecar) -- each type's sensory sub-classes are RANKED WITHIN THE TYPE and
# centred before the cosine UMAP, the transform panels_efferent_agreement_test.R uses. Cosine of
# centred ranks is the Spearman correlation of two types' profiles, so the embedding places types
# by which senses drive them MOST, relative to each other, rather than by the shared global term.
NEC_INF   <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_silenced.csv"
NEC_NE    <- c("visceral_circulatory", "ascending_visceral_circulatory")
NEC_MIN_SYN  <- 5
NEC_MIN_CELLS <- 2      # a type needs >= 2 scored neurons to have a mean profile worth embedding
# SAVED HEIGHT. The ~60 type labels need the height to clear each other (repel settings alone are
# inert), and the page has the headroom. (a) cannot be COMPUTED on the laptop (its table gives 57
# types, the O2 pin 58), so an O2 job computes the embedding and the laptop draws it with
# .nec_save_direct().
NEC_H <- 6.4   # (a) is drawn on the laptop from the O2 pin embedding, so both
# both heights rise together and the extra height clears the (a) labels; (b) matches (a).
NEC_H_B <- NEC_H

.nec_ann <- function() {
  banc.meta.all %>%
    dplyr::select(root_id, cell_type, super_class, region) %>%
    filter(!is.na(cell_type), cell_type != "") %>%
    mutate(root_id = as.character(root_id)) %>% distinct(root_id, .keep_all = TRUE)
}

#' Cell-type x partner-type input matrix, with neuroendocrine SOURCES removed.
.nec_direct <- function(ann) {
  ne_ids <- ann$root_id[ann$super_class %in% NEC_NE]
  tg <- ann %>% filter(.data$super_class %in% NEC_NE)
  e <- arrow::open_dataset(NEC_EDGES, format = "arrow") %>%
    dplyr::select(pre, post, count) %>% filter(count >= NEC_MIN_SYN) %>% collect() %>%
    mutate(pre = as.character(pre), post = as.character(post)) %>%
    filter(.data$post %in% tg$root_id)
  n_before <- nrow(e)
  e <- e %>% filter(!.data$pre %in% ne_ids)           # THE EXCLUSION
  message("  direct: dropped ", format(n_before - nrow(e), big.mark = ","), " of ",
          format(n_before, big.mark = ","), " edges whose source is neuroendocrine")
  # STASHED FOR THE SUBTITLE, not left in a message. `check_legend_numbers.py` flagged 3,972 as an
  # orphan -- a number the legend quotes whose provenance is nowhere machine-checked -- and it was
  # right: the count existed only in console output, so nothing recorded it. Anything a legend
  # quotes has to reach the panel's `.labs.tsv`, which means the subtitle.
  # ATTRIBUTES GO ON THE RETURNED OBJECT, NOT ON `e`. The first version set them on `e` and then
  # piped `e` through joins and a summarise -- every one of which returns a NEW data frame, so the
  # attributes were dropped and the sidecar came back without them. Nothing errored; the subtitle
  # simply printed its fallback. Caught by grepping the rebuilt `.labs.tsv` rather than the source,
  # which is the only place this shows.
  out <- e %>% left_join(ann %>% dplyr::select(pre = root_id, src = cell_type), by = "pre") %>%
    left_join(tg  %>% dplyr::select(post = root_id, tgt = cell_type), by = "post") %>%
    filter(!is.na(.data$src), !is.na(.data$tgt)) %>%
    group_by(.data$tgt, .data$src) %>% summarise(w = sum(.data$count), .groups = "drop")
  attr(out, "n_edges_before") <- n_before
  attr(out, "n_edges_dropped") <- n_before - nrow(e)
  out
}

.nec_matrix <- function(long, rk, ck, vk) {
  w <- long %>% tidyr::pivot_wider(names_from = all_of(ck), values_from = all_of(vk),
                                   values_fill = 0)
  M <- as.matrix(w[, -1, drop = FALSE]); rownames(M) <- w[[rk]]
  M[rowSums(M) > 0, colSums(M) > 0, drop = FALSE]
}

.nec_umap <- function(M, seed = 42, row_normalise = TRUE) {
  if (nrow(M) < 6) return(NULL)
  # ROW-NORMALISED THEN COSINE: a type's profile is its SHAPE, not its size -- otherwise the
  # embedding sorts types by how many synapses they receive, which is not co-control.
  # `row_normalise = FALSE` for the influence arm, whose rows are already centred ranks (row sums
  # are zero by construction, so dividing by them would be undefined).
  Mn <- if (row_normalise) M / pmax(rowSums(M), 1e-9) else M
  set.seed(seed)
  u <- uwot::umap(Mn, n_neighbors = min(15L, nrow(Mn) - 1L), metric = "cosine",
                  min_dist = 0.25, verbose = FALSE)
  tibble::tibble(cell_type = rownames(M), x = u[, 1], y = u[, 2])
}

#' Cosine of row-normalised rows -- the matrix both panels embed.
.nec_cos <- function(M, row_normalise = TRUE) {
  Mn <- if (row_normalise) M / pmax(rowSums(M), 1e-9) else M
  C <- Mn %*% t(Mn); n <- sqrt(diag(C)); C / outer(n, n)
}
#' Rank each row's entries within the row, then centre: cosine of the result is Spearman rho.
.nec_rank_rows <- function(M) {
  R <- t(apply(M, 1, rank)); R <- R - rowMeans(R); dimnames(R) <- dimnames(M); R
}
#' Share of off-diagonal pairs whose cosine is exactly 0 (they share no partner).
.nec_zero_frac <- function(M) { C <- .nec_cos(M); mean(C[upper.tri(C)] == 0) }
#' Quartiles of the off-diagonal cosine.
.nec_cos_q <- function(M, row_normalise = TRUE) {
  C <- .nec_cos(M, row_normalise); unname(stats::quantile(C[upper.tri(C)], c(.25, .5, .75)))
}
#' Mean cosine within a ganglion against across it.
.nec_gang_cos <- function(M, ann, row_normalise = TRUE) {
  reg <- ann %>% dplyr::filter(!is.na(.data$cell_type)) %>% dplyr::group_by(.data$cell_type) %>%
    dplyr::summarise(r = names(sort(table(.data$region), decreasing = TRUE))[1], .groups = "drop")
  g <- ifelse(reg$r[match(rownames(M), reg$cell_type)] %in% "ventral_nerve_cord", "cord", "brain")
  C <- .nec_cos(M, row_normalise); up <- upper.tri(C); same <- outer(g, g, "==")
  list(same = mean(C[up & same]), across = mean(C[up & !same]))
}

# HOW SPARSE IS THE MATRIX THIS EMBEDS? Measured 2026-09-23, and it changed what the panel may
# claim. The DIRECT matrix is 55 x 531 at 3.6% density, median 16 partner types per endocrine
# type, and **59.1% of type PAIRS share no partner at all** -- their cosine is exactly 0, so UMAP
# places them at whatever distance the optimisation happens to reach. What survives that is the
# ganglion split (same-ganglion mean cosine 0.088 against 0.011 across, Mann-Whitney P = 1.1e-20),
# which is where the cells are, not a second finding. The INFLUENCE matrix is 37 x 107 at 58%
# density with cosine quartiles 0.016 / 0.064 / 0.244 -- dense, well conditioned, and the arm whose
# layout can be read. The subtitle says so on each panel rather than leaving a reader to measure
# distances that are not there.
.nec_panel <- function(d, ann, ttl, axis_lab, note = NULL, legend = "bottom", nudge = NULL, force = 4, box_pad = 0.4, seed = 42, max_iter = 100000) {
  reg <- ann %>% filter(!is.na(.data$cell_type)) %>%
    group_by(.data$cell_type) %>%
    summarise(region = names(sort(table(.data$region), decreasing = TRUE))[1], .groups = "drop")
  d <- d %>% left_join(reg, by = "cell_type") %>%
    mutate(gang = ifelse(.data$region %in% "ventral_nerve_cord", "nerve cord", "brain"))
  # DCV-RICH NAMES IN BOLD (house convention; S18 aesthetic review 2026-11-04), from the type-level call
  # (median BANC soma density above data/thresholds/peptidergic_threshold.rds). A FIXED per-label parameter, not an aesthetic:
  # mapping `fontface` blanked every other text element of a saved panel (panels_vc_sensory_heatmap.R).
  rich_face <- ifelse(cell_type_from_connectivity(d$cell_type) %in% dcv_rich_types("banc"), "bold", "plain")
  # PER-TYPE NUDGES, fractions of the data range ((b) only; repel padding alone left two markers under text there).
  nudge_frac <- function(i) vapply(d$cell_type, function(k) if (k %in% names(nudge)) nudge[[k]][i] else 0, 0, USE.NAMES = FALSE)
  ggplot(d, aes(.data$x, .data$y, fill = .data$gang)) +
    geom_point(size = 1.9, shape = 21, colour = "grey25", stroke = 0.25, alpha = 0.9) +
    # LABELLED, BECAUSE THE ASK WAS "WHICH". ASB asked to see *which* neuroendocrine neurons are
    # co-controlled; an unlabelled embedding answers "how many groups", which is a different
    # question. Every type is labelled -- there are only tens of them, and ggrepel drops any it
    # cannot place rather than overprinting.
    # pt_size(4) -> pt_size(5.5) (SS636bt, 2026-09-25). 4 pt DRAWN is under Neuron's 5 pt floor
    # and these labels are ON THE PAGE -- S13(c) and (d) -- not behind a draft-only flag. `pt_size()`
    # WARNS below 5 and the warning had been firing unheeded on every build, which is the cheapest
    # kind of defect to have missed.
    #
    # THE TRADE IS REAL AND IS THE REASON THIS WAS NOT JUST RAISED: the comment above says ggrepel
    # "drops any it cannot place rather than overprinting", so larger text means FEWER types
    # labelled. Checked by rebuilding and counting what the panel draws rather than assuming.
    # HOUSE STYLE (2026-10-21): house_labels(dense = TRUE) -- > 20 names, so the 5 pt dense size -- with the
    # house padding, which is wider than the 0.12 / 0.08 used before (the aesthetic review found labels colliding
    # with each other and struck by markers).
    house_labels(aes(label = .data$cell_type), dense = TRUE,
                 # black, not grey20 (S18 aesthetic review 2026-11-04): the grey encoded nothing; (c) is black too
                 colour = "black", fontface = rich_face,
                 nudge_x = nudge_frac(1) * diff(range(d$x)), nudge_y = nudge_frac(2) * diff(range(d$y)),
                 segment.colour = "grey65", min.segment.length = 0.05, force = force,
                             # `max.overlaps = Inf` STAYS, and the comment above it is wrong about
                             # what that does -- recorded rather than "fixed", because the fix was
                             # tried and is INERT. It says ggrepel "drops any it cannot place rather
                             # than overprinting"; `Inf` means it never drops. Setting 24 and
                             # rebuilding produced a PIXEL-IDENTICAL panel: `max.overlaps` counts a
                             # label's overlaps with DATA POINTS, not with other labels, so it does
                             # not govern the label-on-label stacking in the bottom-left corner.
                             # Reverted rather than kept, because an inert edit dressed as a fix is
                             # worse than the comment it was meant to correct.
                 # 2026-11-01 review: labels still overprinted at drawn size (SEZ_NSC_Hugin over EN00B0..,
                 # the EN00B008_T1 cluster). More padding and a longer, stronger repel run, so ggrepel
                 # resolves label-on-label overlaps instead of stopping at its default iteration budget.
                 # point.padding 0.25 -> 0.4, max.time 10 -> 30 (S18 aesthetic review 2026-11-04, second pass): at 0.25
                 # the m_NSC_DH44 marker sat on the m_NSC_DILP label and CB2748's own marker touched its "C" in (b).
                 # point.size = the drawn marker: ggrepel assumes size 1 unless told, so it left a 1.9 marker's rim under the text.
                 max.overlaps = Inf, box.padding = box_pad, point.padding = 0.4, point.size = 2.2, force_pull = 0.5,
                 max.iter = max_iter, max.time = 30,
                 seed = seed, show.legend = FALSE) +
    # REGION HUES FROM THE PALETTE (ASB, 2026-10-16: restore category colours; the morning's
    # dark/pale greys were reverted the same day), as figure 5(i) and (k) draw the two ganglia.
    scale_fill_manual(values = c(brain = paper_col("brain"), `nerve cord` = paper_col("ventral_nerve_cord")),
                      name = NULL, guide = guide_house_keys()) +
    # POINTS OFF THE FRAME EDGE. A labelled point at the panel boundary has its label clipped,
    # and ggrepel cannot push it inwards far enough on its own; 12% headroom (was 8%) keeps the
    # top labels off the page edge.
    scale_x_continuous(expand = expansion(mult = 0.10)) +
    scale_y_continuous(expand = expansion(mult = 0.12)) +
    labs(title = ttl, subtitle = note, x = axis_lab, y = NULL) +
    # BOTH panels carry the ganglion key (one key on (a) alone left the pair's x axes 8 pt apart)
    theme_house(legend = legend) +
    theme(
          # LEAF ELEMENTS, NOT THE PARENT: theme_paper() sets axis.text.x/.y explicitly, so blanking
          # the axis.text parent silently does nothing, and the panel would print UMAP coordinates, which
          # are arbitrary and invite a reader to measure distances the embedding does not preserve.
          axis.text.x = element_blank(), axis.text.y = element_blank(),
          axis.ticks = element_blank(),
          panel.grid.major = element_blank())
}

# (a), split out (layout fix 2026-11-11) so it can be drawn from an embedding computed on the O2 pin: an O2 job saves
# ud, ann and Md to an rds and the laptop draws it (the laptop's own table gives 57 types, the pin 58). The repel run is
# capped at 20,000 iterations so it ends before max.time and the layout is reproducible (at 100,000 it was cut by the
# 30 s clock and every run differed). The nudges pull labels ggrepel left on a marker or touching a neighbour (S16a,
# 2026-11-11: EFFabg36 under MNad07 before; EFFabg42/45/50 on markers and EFFabg46 against MNad07 after the re-draw).
NEC_NUDGE_A <- list(EFFabg42 = c(0.12, 0), EFFabg43 = c(0.02, -0.04), EFFabg50 = c(-0.02, -0.08), EFFabg37 = c(-0.02, 0),
                    EFFabg45 = c(0, -0.035), MNad07 = c(0.02, -0.01))
NEC_REPEL_A <- list(force = 6, box_pad = 0.3, seed = 7, max_iter = 20000)
.nec_save_direct <- function(ud, ann, Md, n_before, n_dropped, w, nudge = NEC_NUDGE_A, repel = NEC_REPEL_A) {
  save_panel(.nec_panel(ud, ann, "Co-control by direct input",
                          # one line at the 7 pt axis-title size (house ladder): the type count is in the subtitle
                          "cosine on partner-type input shares",
                          note = sprintf(paste(
                            "%d endocrine cell types by %d partner types, %.1f%% of cells filled,",
                            "median %d partner types each. %s THE MATRIX IS SPARSE: %.0f%% of type",
                            "pairs share no partner, so their cosine is exactly 0 and the",
                            "embedding has nothing to place them by. What the layout does carry is",
                            "the ganglion: same-ganglion pairs mean cosine %.3f against %.3f",
                            "across. Read the split, not the fine structure; the influence panel is the",
                            "densely populated arm."),
                            nrow(Md), ncol(Md), 100 * mean(Md > 0),
                            stats::median(rowSums(Md > 0)),
                            if (is.na(n_before)) "" else sprintf(
                              "%s of %s edges were dropped first, those whose SOURCE is neuroendocrine.",
                              format(n_dropped, big.mark = ","), format(n_before, big.mark = ",")),
                            100 * .nec_zero_frac(Md),
                            .nec_gang_cos(Md, ann)[["same"]], .nec_gang_cos(Md, ann)[["across"]]),
                          nudge = nudge, force = repel$force, box_pad = repel$box_pad, seed = repel$seed, max_iter = repel$max_iter),
               "soma_dcv_nsc_cocontrol_direct_banc", w,
               NEC_H + label_block_height(plot_label_text(.nec_panel(ud, ann, "x", "y")), w),
               fig = NEC_FIG, h_main = NEC_H)
}

build_neuroendocrine_cocontrol <- function(slot_in = PAGE_W / 2) {
  ann <- .nec_ann()
  dir_e <- .nec_direct(ann)
  .n_before  <- attr(dir_e, "n_edges_before")  %||% NA_integer_
  .n_dropped <- attr(dir_e, "n_edges_dropped") %||% NA_integer_
  dir_long <- dir_e
  Md <- .nec_matrix(dir_long, "tgt", "src", "w")
  message("  direct matrix: ", nrow(Md), " neuroendocrine types x ", ncol(Md), " partner types")
  ud <- .nec_umap(Md)

  # INFLUENCE: the same types, embedded on their sensory-influence profiles. Sensory sources are
  # not neuroendocrine, so the exclusion above is already satisfied for this arm.
  inf <- readr::read_csv(NEC_INF, show_col_types = FALSE, progress = FALSE,
                         col_types = readr::cols(root_id = "c", .default = readr::col_guess()))
  icols <- grep("^inf_", names(inf), value = TRUE)
  # ADJUSTED INFLUENCE, USED ONCE -- guarded on the scale, keyed on nothing about the filename.
  if (max(as.matrix(inf[icols]), na.rm = TRUE) < 5)
    stop("panels_neuroendocrine_cocontrol: ", NEC_INF, " does not look like ADJUSTED influence ",
         "(max < 5; adjusted runs to ~25). Refusing -- do not log1p a raw table to imitate it.")
  sn <- sensory_seed_counts(); nm <- sub("^inf_", "", icols)
  if (any(is.na(sn[nm]))) stop("panels_neuroendocrine_cocontrol: no seed count for ",
                               paste(utils::head(nm[is.na(sn[nm])], 5), collapse = ", "))
  for (i in seq_along(icols)) inf[[icols[i]]] <- inf[[icols[i]]] - log(as.numeric(sn[nm[i]]))
  ilong <- inf %>% filter(.data$klass %in% "endocrine") %>%
    group_by(.data$cell_type) %>%
    summarise(across(all_of(icols), ~ mean(.x, na.rm = TRUE)), n = dplyr::n(), .groups = "drop") %>%
    filter(.data$n >= NEC_MIN_CELLS) %>% dplyr::select(-n) %>%
    tidyr::pivot_longer(all_of(icols), names_to = "sens", values_to = "w")
  Mi <- .nec_matrix(ilong, "cell_type", "sens", "w")
  message("  influence matrix: ", nrow(Mi), " types x ", ncol(Mi), " sensory classes")
  # THE RAW COSINE IS MEASURED AND REPORTED, then the ranks are embedded (header: ASB D2).
  raw_q <- .nec_cos_q(Mi)
  Ri <- .nec_rank_rows(Mi)
  rank_q <- .nec_cos_q(Ri, row_normalise = FALSE)
  rank_g <- .nec_gang_cos(Ri, ann, row_normalise = FALSE)
  message(sprintf(paste("  influence cosine quartiles: raw adjusted %.3f / %.3f / %.3f (saturated if",
                        "near 1); rank-within-type %.3f / %.3f / %.3f"),
                  raw_q[1], raw_q[2], raw_q[3], rank_q[1], rank_q[2], rank_q[3]))
  ui <- .nec_umap(Ri, row_normalise = FALSE)

  # SAVE WIDTH (lead, 2026-10-21): (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
  w <- (slot_in - 8 / 72) / 0.625
  # REJECTED, S18 aesthetic review 2026-11-04 second pass: "rebuild (a) on the laptop" (Helvetica, black labels, bold DCV-rich
  # names, a _geom.json). It is not presentation only: measured that day, the laptop's table has 57 types x 566 partners
  # from 4,104 edges against the O2 pin's 58 x 567 from 4,107 (bare name ENXXX is the type lost), which moves the Doc's
  # cocontrol_direct_types and redraws the UMAP. It waits for ASB's call or a rebuild on the pin.
  if (!is.null(ud)) .nec_save_direct(ud, ann, Md, .n_before, .n_dropped, w)
  if (!is.null(ui))
    save_panel(.nec_panel(ui, ann, "Co-control by sensory influence",
                          "Spearman \u03c1 of sensory-influence profiles",
                          note = sprintf(paste(
                            "%d endocrine cell types by %d sensory sub-classes, %.0f%% of cells",
                            "filled. Silenced full-graph influence (every other sensory channel",
                            "silenced while one is seeded), adjusted and seed-normalized. The raw",
                            "cosine of these profiles SATURATES (quartiles %.3f / %.3f / %.3f), so",
                            "each type's sub-classes are ranked within the type and centered before",
                            "the cosine UMAP -- i.e. Spearman rho, quartiles %.3f / %.3f / %.3f;",
                            "same-ganglion pairs mean %.3f against %.3f across."),
                            nrow(Mi), ncol(Mi), 100 * mean(Mi > 0),
                            raw_q[1], raw_q[2], raw_q[3], rank_q[1], rank_q[2], rank_q[3],
                            rank_g[["same"]], rank_g[["across"]]),
                          # label on a marker (second pass, 2026-11-04): m_NSC_DILP on m_NSC_DH44, CB2748 on its own, l_NSC_CRZ on EFFabg37,
                          # EN00B015 on EN27X010. Each is pulled into the empty space beside it.
                          nudge = list(m_NSC_DILP = c(0.07, 0.04), CB2748 = c(0.064, 0), l_NSC_CRZ = c(-0.03, 0), EN00B015 = c(0.03, 0))),
               # KEY DRAWN ON (b) TOO (S18 aesthetic review 2026-11-04): with (a) alone carrying it, the two plot
               # areas ended 8 pt apart; the same two-entry key under both puts their x axes on one line.
               "soma_dcv_nsc_cocontrol_influence_banc", w,
               NEC_H_B + label_block_height(plot_label_text(.nec_panel(ui, ann, "x", "y")), w),
               fig = NEC_FIG, h_main = NEC_H_B)
  invisible(list(direct = ud, influence = ui))
}
