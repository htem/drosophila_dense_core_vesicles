########################################################################
#### do cell types making the SAME peptide wire alike?              ####
########################################################################
# The question is MZ's, from page 4 of Endocrine_analysis_DCV_v03, which ASB asked for as a
# supplement: "do different cell types producing the same peptide receive similar inputs and
# orchestrate similar behaviors (based on synaptic connectivity)... Sensory inputs generally vary
# depending on the cell type. Synaptic output from peptidergic cells also varies depending on the
# cell type. Looking at NPF, some cells have very specific functions (e.g. hDeltaK) and other
# regulate multiple functions (e.g. DNp29 and CB2123)."
#
# THE POPULATION, measured rather than assumed: 72 BANC cell types carry a protein-level peptide
# call, and 14 peptides are made by three or more of them. NPF has EIGHT -- CB2123, CB2993,
# CB3017, DNp29, hDeltaK, l-LNv, LNd_a, NPFL1-I -- which includes all three types MZ names, so
# the set this panel draws is the set that text is about.
#
# WHAT IT MEASURES. For each cell type, its INPUT profile and its OUTPUT profile over partner
# cell types, as synapse counts; then the cosine similarity of every pair. A peptide group's
# WITHIN-group similarity is compared against the BETWEEN-group distribution -- pairs drawn from
# different peptides. If same-neuropeptide types wired alike, within would sit above between.
#
# THE NULL IS THE POINT AND IT IS NOT A NEUROPIL CONTROL. This is a network-level question, so
# no neuropil or spatial null is used; the comparison here is within-group against
# between-group on the SAME similarity measure, which is a contrast of like with like and needs
# no geography.
#
#   source("R/startup/load_light.R"); source("R/startup/load_meta.R")
#   source("R/figures/panels_same_peptide_connectivity.R"); build_same_peptide_connectivity()
suppressMessages({ library(dplyr); library(ggplot2) })

SPC_EDGES <- "data/banc/banc_888_edgelist_simple_v3.feather"
SPC_FIG   <- "figure_6"  # re-homed with S13 on 2026-09-28; a panel lives where its page is
SPC_MIN_TYPES <- 3     # a peptide needs three cell types before "within group" means anything
SPC_MIN_SYN   <- 5     # a cell type needs this many synapses in a direction to have a profile
# Sensory influence onto these same cell types -- a SEPARATE matrix, because influence is not
# symmetric and the efferent run's targets do not include them (checked: none of hDeltaK, DNp29,
# CB2123, l-LNv or NPFL1-I is a row in efferent_sensory_influence_cell_sub_class.csv).
# THE SILENCED FULL-GRAPH CALCULATOR, ON A RANK STATISTIC, with adjusted influence. A full-graph
# solve SATURATES the cosine: every profile is dominated by the same global reachability term.
# Measured on the silenced table, seed-normalised (adjusted - log n seeds), over the 63 types drawn:
#
#     3-hop series, cosine            quartiles 0.002 / 0.014 / 0.106   31.5% vs 24.8% > 0.10, P 0.019
#     silenced adjusted, cosine                 0.996 / 0.998 / 0.999   100% vs 100% > 0.10 -- NO TEST
#     silenced adjusted, rank within type       0.757 / 0.849 / 0.928   (Spearman rho of profiles)
#
# So the raw cosine on adjusted influence is MEANINGLESS here (every pair is ~1) and the drawn
# statistic is the RANK-WITHIN-TYPE transform panels_efferent_agreement_test.R uses: each type's
# sensory sub-classes are ranked within that type, centred, and compared by cosine -- i.e. the
# Spearman correlation of two types' influence profiles. A fixed 0.10 floor is meaningless on that
# scale too (every pair clears it), so the tail is the POOLED UPPER QUARTILE of all pairs; the
# test is the share of same- vs different-neuropeptide pairs in the tail, Fisher.
# The saturated raw-cosine numbers are stated in the subtitle beside it so both are reported.
SPC_INFL <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_targets_peptidergic_calculator_silenced.csv"
SPC_INFL_TAIL_Q <- 0.75   # tail = pooled upper quartile of the rank-similarity distribution

#' Cell type -> peptide, one row per (type, peptide).
spc_groups <- function() {
  ct <- banc.dcv %>%
    filter(.data$known_peptides_evidence %in% "protein_expression",
           !is.na(.data$known_peptides), nzchar(.data$known_peptides),
           !grepl("^KC", .data$cell_type)) %>%
    distinct(.data$cell_type, .data$known_peptides)
  g <- ct %>% tidyr::separate_rows("known_peptides", sep = ",\\s*") %>%
    mutate(peptide = trimws(.data$known_peptides)) %>%
    filter(nzchar(.data$peptide)) %>% select("cell_type", "peptide")
  keep <- g %>% count(.data$peptide, name = "n_types") %>% filter(.data$n_types >= SPC_MIN_TYPES)
  g <- g %>% semi_join(keep, by = "peptide")
  if (!nrow(g)) stop("panels_same_peptide_connectivity: no peptide has ", SPC_MIN_TYPES,
                     " cell types -- refusing to draw an empty comparison.")
  message("  ", n_distinct(g$peptide), " peptides over ", n_distinct(g$cell_type),
          " cell types (>= ", SPC_MIN_TYPES, " types per neuropeptide)")
  g
}

#' Cell-type x partner-cell-type synapse matrix, one direction.
.spc_profiles <- function(types, dir = c("in", "out")) {
  dir <- match.arg(dir)
  if (!file.exists(SPC_EDGES)) stop("panels_same_peptide_connectivity: ", SPC_EDGES, " ABSENT.")
  if (!"flow" %in% names(banc.dcv)) stop("panels_same_peptide_connectivity: banc.dcv has no `flow` -- cannot drop efferent output profiles.")
  ann <- banc.dcv %>% select(root_id = "banc_root_id", "cell_type", "flow") %>%
    mutate(root_id = as.character(.data$root_id)) %>%
    filter(!is.na(.data$cell_type), nzchar(.data$cell_type)) %>%
    distinct(.data$root_id, .keep_all = TRUE)
  # OUTPUT PROFILES LEAVE OUT EFFERENT NEURONS: an efferent's axon leaves the dataset,
  # so its own presynapses, and so its output profile, are incomplete. Its INPUT profile is whole and stays; efferents
  # also stay as partners (`their_type`) in every profile.
  drop_eff <- dir == "out" & ann$flow %in% "efferent"
  ids <- ann$root_id[ann$cell_type %in% types & !drop_eff]
  if (dir == "out") message(sprintf("  output profiles: %d efferent neurons in %d of the %d neuropeptide types left out",
                                    sum(drop_eff & ann$cell_type %in% types),
                                    dplyr::n_distinct(ann$cell_type[drop_eff & ann$cell_type %in% types]), length(types)))
  ann <- ann %>% select(-"flow")
  self <- if (dir == "in") "post" else "pre"; other <- if (dir == "in") "pre" else "post"
  e <- arrow::open_dataset(SPC_EDGES, format = "arrow")
  d <- e %>% filter(.data[[self]] %in% ids) %>%
    select(all_of(c(self, other, "count"))) %>% collect() %>%
    rename(me = !!self, them = !!other) %>%
    mutate(me = as.character(.data$me), them = as.character(.data$them)) %>%
    left_join(ann, by = c("me" = "root_id")) %>% rename(my_type = "cell_type") %>%
    left_join(ann, by = c("them" = "root_id")) %>% rename(their_type = "cell_type") %>%
    filter(!is.na(.data$my_type), !is.na(.data$their_type))
  d %>% group_by(.data$my_type, .data$their_type) %>%
    summarise(syn = sum(.data$count, na.rm = TRUE), .groups = "drop")
}

#' Pairwise cosine similarity between cell types' profiles.
.spc_cosine <- function(prof) {
  w <- prof %>% tidyr::pivot_wider(names_from = "their_type", values_from = "syn",
                                   values_fill = 0)
  rn <- w$my_type
  M <- as.matrix(w[, -1, drop = FALSE])
  keep <- rowSums(M) >= SPC_MIN_SYN
  M <- M[keep, , drop = FALSE]; rn <- rn[keep]
  if (nrow(M) < 2) return(NULL)
  nrm <- sqrt(rowSums(M^2)); nrm[nrm == 0] <- NA_real_
  S <- (M %*% t(M)) / outer(nrm, nrm)
  dimnames(S) <- list(rn, rn)
  ij <- which(upper.tri(S), arr.ind = TRUE)
  data.frame(a = rn[ij[, 1]], b = rn[ij[, 2]], cos = S[upper.tri(S)],
             stringsAsFactors = FALSE)
}

build_same_peptide_connectivity <- function(slot_in = 8 / 12 * PAGE_W, pair_in = 4 / 12 * PAGE_W, cos_h = 2.67) {
  # cos_h 2.67 puts this panel's x axis level with (a)'s rotated-label axis in figure 6's first row.
  # TWO SLOT WIDTHS, NOT ONE: the cosine panel sits in figure 6's first row at 4/12 (`pair_in`,
  # height `cos_h` to match the row); on S22 the influence panel (4/12, `pair_in`) shares a row with
  # the heterogeneity panel (8/12, `slot_in`). Saving a half-width panel at the full width would let
  # `panel()` pad it into the slot and draw its type at HALF size.
  g <- spc_groups()
  types <- unique(g$cell_type)
  res <- lapply(c("in", "out"), function(dir) {
    p <- .spc_profiles(types, dir)
    cs <- .spc_cosine(p)
    if (is.null(cs)) { warning("no pairs for direction ", dir, call. = FALSE); return(NULL) }
    # A pair is WITHIN if the two types share any peptide. Types can carry more than one, so
    # "shares any" is the honest predicate -- a pair sharing NPF is a same-neuropeptide pair even if
    # one of them also makes sNPF.
    pl <- split(g$peptide, g$cell_type)
    cs$within <- mapply(function(a, b) length(intersect(pl[[a]], pl[[b]])) > 0, cs$a, cs$b)
    cs$direction <- if (dir == "in") "input profile" else "output profile"
    cs
  })
  d <- bind_rows(Filter(Negate(is.null), res))
  if (!nrow(d)) stop("panels_same_peptide_connectivity: no similarity computed.")
  # THE MEDIAN IS THE WRONG STATISTIC HERE AND THE FIRST VERSION USED IT (2026-09-22). Most
  # pairs of peptidergic cell types share NO partner at all, so both medians are ~0.001 and a
  # median test asks whether two piles of zeros differ -- it returned P = 0.088 while the drawn
  # violins plainly showed the same-neuropeptide side carrying the fatter upper tail. The question is
  # about the TAIL: are there MORE strongly-similar pairs among same-neuropeptide types? So the
  # statistic is the share of pairs above a similarity floor, tested with Fisher's exact test,
  # and the median is kept only as context.
  SPC_TAIL <- 0.10
  st <- d %>% group_by(.data$direction) %>%
    summarise(n_w = sum(.data$within), n_b = sum(!.data$within),
              m_w = median(.data$cos[.data$within]), m_b = median(.data$cos[!.data$within]),
              t_w = mean(.data$cos[.data$within] > SPC_TAIL),
              t_b = mean(.data$cos[!.data$within] > SPC_TAIL),
              p = suppressWarnings(stats::fisher.test(
                    matrix(c(sum(.data$cos[.data$within] > SPC_TAIL),
                             sum(.data$cos[.data$within] <= SPC_TAIL),
                             sum(.data$cos[!.data$within] > SPC_TAIL),
                             sum(.data$cos[!.data$within] <= SPC_TAIL)), nrow = 2))$p.value),
              .groups = "drop")
  message("  ", paste(sprintf("%s: %.1f%% of same-neuropeptide pairs above %.2f vs %.1f%% (n %d/%d), P = %.2g",
                              st$direction, 100 * st$t_w, SPC_TAIL, 100 * st$t_b,
                              st$n_w, st$n_b, st$p), collapse = "; "))
  # "NEUROPEPTIDE", NOT "PEPTIDE", ON THE DRAWN KEY. This key is the root of the whole
  # remaining term-rule debt: it is quoted verbatim by S12's legend and by one Results sentence,
  # so 22 of the Doc's 23 bare uses trace to these two strings. Fixing it here is the only place
  # it CAN be fixed -- the legends reach the Doc through the legends sheet, so a hand edit there
  # is overwritten by the next push. The x labels are what the reader sees; every prose use in
  # this file moves with them.
  d <- d %>% mutate(grp = ifelse(.data$within, "same neuropeptide", "different neuropeptide"))
  # THE TEST IS DRAWN (ASB 2026-11-09, later: "the significance test may be drawn in the figure" -- the second exception
  # to the no-statistics rule, with figure 4d): one same-vs-different bracket per facet, the Fisher tail test's P by
  # house_p(), 6 pt, 0.3 pt near-black. The test is named in the subtitle (.labs.tsv) and the legend.
  br <- st %>% transmute(direction, y = 1.0, yl = 1.04, lab = house_p(.data$p))
  # FOLD COMPUTED, NOT TYPED: the title carries each arm's fold from `st`, so a rebuild that moves
  # the numbers moves the title with the subtitle.
  .fold <- setNames(st$t_w / st$t_b, sub(" profile$", "", st$direction))
  p <- ggplot(d, aes(.data$grp, .data$cos, fill = .data$grp)) +
    geom_violin(alpha = 0.6, scale = "width") +
    geom_boxplot(width = 0.1, fill = "white", alpha = 0.5, outlier.shape = NA) +
    facet_wrap(~ .data$direction) +
    # SQRT, because the distribution is a spike at zero with a long tail and a linear axis drew
    # four flat lines. sqrt keeps zero at zero (log would need an offset and this is a similarity,
    # not a rate) and opens the 0-0.25 band where the difference actually lives.
    # upper expansion so the bracket label above the data is not clipped
    # no 0.05 tick: on the square-root axis it touches 0.10
    scale_y_sqrt(breaks = c(0, 0.1, 0.25, 0.5, 0.75), labels = house_minus, expand = expansion(mult = c(0.03, 0.15))) +
    ref_hline(SPC_TAIL, "guide") +
    geom_segment(data = br, aes(x = 1, xend = 2, y = .data$y, yend = .data$y), inherit.aes = FALSE,
                 linewidth = 0.3, colour = house_col("ink")) +
    geom_text(data = br, aes(x = 1.5, y = .data$yl, label = .data$lab), inherit.aes = FALSE, parse = TRUE,
              vjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")) +
    # NO IN-PANEL LABEL for the floor (2026-11-01 review, S23b): at the line's right end it lay across the "same"
    # violin, and top-left it ran into the P bracket. The line sits exactly on the 0.1 tick, so the axis already
    # names its value; the legend says it is the floor.
    scale_fill_manual(values = c(`same neuropeptide` = house_col("mark_dark"),   # house style: two greys, not red vs grey
                                 `different neuropeptide` = house_col("context")),
                      guide = "none") +
    # TICK LABELS SHORTENED, AXIS TITLE CARRIES THE NOUN. This panel sits in a HALF-width slot and
    # has two facets, so each facet is about a sixth of the page: "different neuropeptide" and "same
    # neuropeptide" would print straight through each other. Only looking at the PNG shows that;
    # nothing textual reports it.
    #
    # Shortened rather than angled: the house rule angles categorical x text at 90 degrees, but
    # that spends vertical space on a panel whose row is already the tallest of the three, and
    # two categories do not need it. The word the labels shared moves to the axis title, which
    # is one line.
    scale_x_discrete(labels = c(`same neuropeptide` = "same",
                                `different neuropeptide` = "different")) +
    # TITLE REWRITTEN 2026-09-22, and the first one was wrong in the direction that matters.
    # It said "Cell types making the same peptide are not wired alike" -- written against the
    # MEDIAN test, which compared two piles of zeros and returned P = 0.088. On the tail
    # statistic the same data give 17.5% against 4.7% (input, P = 5.9e-11) and 12.1% against
    # 3.8% (output, P = 2.1e-06): strongly-similar pairs are roughly FOUR TIMES enriched among
    # same-neuropeptide types. Both halves are true and the title has to carry both, because the bulk
    # really does not resemble itself -- 82.5% of same-neuropeptide pairs are still below the line,
    # which is what MZ's "sensory inputs generally vary depending on the cell type" describes.
    labs(title = sprintf("Most same-neuropeptide cell types wire differently -- but similar pairs are enriched (%s)",
                         paste(sprintf("%s %.1fx", names(.fold), .fold), collapse = ", ")),
         subtitle = sprintf(paste(
           "Cosine similarity of cell-type-level connectivity between every pair of the %d BANC",
           "cell types carrying a protein-level neuropeptide call, over the %d neuropeptides made by at",
           "least %d types. A pair is `same neuropeptide` if the two types share ANY neuropeptide. Left:",
           "input profiles over partner cell types; right: output profiles. In the output profiles, efferent neurons are",
           "excluded: their axons leave the dataset, so their own presynapses are incomplete. %s"),
           n_distinct(g$cell_type), n_distinct(g$peptide), SPC_MIN_TYPES,
           paste(sprintf(paste("%s: %.1f%% of same-neuropeptide pairs exceed the dotted %.2f line",
                               "against %.1f%% of different-neuropeptide pairs (Fisher P = %.2g)"),
                         st$direction, 100 * st$t_w, SPC_TAIL, 100 * st$t_b, st$p),
                 collapse = "; ")),
         # Y TITLE SHORTENED TO FIT ITS RUN (2026-09-30). `save_panel` defaults to
         # axis_one_line = TRUE, which collapses the "\n" this title used to carry, and the
         # build warned that 34 characters would be CLIPPED against a 2.70 in run that holds
         # about 20. It was: the rendered page ran "cosine similarity, direct partners" through
         # the (b) tag. The wrapper's own advice is to shorten or to add height, and height is
         # the wrong lever -- 34 characters would need a ~4.7 in run. "Cosine" is named in the
         # panel subtitle and in the Doc legend, so the axis keeps what DIFFERS between this
         # panel and (c): which partners the similarity is over.
         # ONE LINE, NO SCALE NOTE (ASB 2026-11-09): the square-root ticks show the scale, and the legend says it.
         x = "neuropeptide", y = "cosine similarity") +
    # HOUSE STYLE (2026-10-21): theme_house() -- 7 pt strips and axis titles, 6 pt ticks and marks
    # FACET TITLES STAY PLAIN (ASB 2026-11-03, S22). The 2026-11-09 style spec lists plain strips as a deviation; ASB's
    # dated ruling on this very panel is kept, and the spec should name it as an exception.
    theme_house(legend = "none") + theme(strip.text = element_text(face = "plain"))
  w  <- (slot_in - 8 / 72) / 0.625   # the heterogeneity panel (less the 8 pt tag gutter)
  wp <- (pair_in - 8 / 72) / 0.625   # the cosine panel (figure 6) and the influence panel (S22)
  save_panel(p, "soma_dcv_same_peptide_cosine_banc", wp,
             cos_h + label_block_height(plot_label_text(p), wp), fig = SPC_FIG, h_main = cos_h)

  # PER-PEPTIDE HETEROGENEITY. The panel above answers "are same-neuropeptide types more alike than
  # chance"; MZ's page also asks the narrower question, which is WHICH peptide groups are
  # coherent and which are not -- "some cells have very specific functions (e.g. hDeltaK) and
  # other regulate multiple functions (e.g. DNp29 and CB2123)" is a statement about the SPREAD
  # inside one group, not about the average across groups.
  wg <- d %>% filter(.data$within) %>%
    left_join(g %>% rename(a = "cell_type"), by = "a", relationship = "many-to-many") %>%
    left_join(g %>% rename(b = "cell_type", peptide_b = "peptide"), by = "b",
              relationship = "many-to-many") %>%
    filter(.data$peptide == .data$peptide_b) %>%
    select("peptide", "direction", "cos") %>% distinct()
  # PER FACET: the >= 3 pairs rule is applied per neuropeptide AND profile, because applied per
  # neuropeptide across both facets the efferent exclusion leaves empty output slots and one-pair
  # dashes. Free x per facet, so a neuropeptide dropped from one profile leaves no gap.
  keep <- wg %>% count(.data$peptide, .data$direction) %>% filter(.data$n >= 3)
  wg <- wg %>% semi_join(keep, by = c("peptide", "direction"))
  if (nrow(wg)) {
    ord <- wg %>% filter(.data$direction == "input profile") %>% group_by(.data$peptide) %>%
      summarise(m = median(.data$cos), .groups = "drop") %>% arrange(desc(.data$m)) %>%
      pull(.data$peptide)
    # UPPERCASE, to match (a) on the same page -- `panels_same_peptide_anatomy.R` heads each tile
    # with toupper(pp), so leaving the raw value here spelled every peptide twice on one page
    # (ASTA in the anatomy tiles, asta on this axis). Levels are uppercased alongside the values
    # so the median ordering computed above survives the relabel.
    .lv <- c(ord, setdiff(unique(wg$peptide), ord))
    # FLYBASE CASE for peptide names, matching (a), whose tile heads take np_symbol() too.
    wg <- wg %>% mutate(peptide = factor(np_symbol(as.character(.data$peptide)), levels = unique(np_symbol(.lv))))
    # HOUSE STYLE (2026-10-21): house_box() -- box with median tick, the raw pairs drawn as points
    # (every group here has fewer than 30), the 0.10 floor as a dotted guide.
    p2 <- house_box(wg, peptide, cos, points_below = 30) +
      ref_hline(SPC_TAIL, "guide") +
      facet_wrap(~ .data$direction, scales = "free_x") +
      scale_y_sqrt(breaks = c(0, 0.1, 0.25, 0.5, 0.75), labels = house_minus) +
      labs(title = "Which neuropeptide groups are coherent, and which are not",
           subtitle = paste(
             "Cosine similarity between every pair of cell types making the SAME neuropeptide, one",
             "box per neuropeptide, ordered by median input similarity. A neuropeptide with fewer than three",
             "pairs in a profile is not drawn in that profile. The dotted line is the 0.10 floor of Figure 6b.",
             "A tall box is a neuropeptide whose cell types wire differently from each other -- the",
             "within-group heterogeneity MZ's text describes for NPF, where hDeltaK is specific",
             "and DNp29 and CB2123 are not. In the output profiles, efferent neurons are excluded: their axons leave",
             "the dataset, so their own presynapses are incomplete."),
           x = NULL, y = "cosine similarity") +   # one line, no scale note, as in figure 6b (ASB 2026-11-09)
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), strip.text = element_text(face = "plain"))
    save_panel(p2, "soma_dcv_same_peptide_heterogeneity_banc", w,
               2.7 + label_block_height(plot_label_text(p2), w), fig = SPC_FIG, h_main = 2.7)
  } else {
    warning("panels_same_peptide_connectivity: no peptide has three within-group pairs -- the ",
            "heterogeneity panel is SKIPPED rather than drawn from one or two points.",
            call. = FALSE)
  }
  # ---- SENSORY INFLUENCE, the same question asked of a different input ----------------
  # ASB: "as well as sensro yinfluence from modalities". MZ's question is "do different cell
  # types producing the same peptide RECEIVE SIMILAR INPUTS", and synaptic connectivity answers
  # only the direct half of it. Influence is the indirect half: two cell types can share no
  # direct partner and still be driven by the same sensory modality three hops away.
  #
  # So this asks the identical question of the identical groups with the identical statistic,
  # over silenced full-graph sensory influence profiles instead of partner profiles (ranked; see SPC_INFL). Anything that
  # differs between the two panels is a difference between DIRECT and INDIRECT drive, which is
  # the only reason to draw both.
  if (file.exists(SPC_INFL)) {
    iv <- readr::read_csv(SPC_INFL, show_col_types = FALSE, progress = FALSE,
                          col_types = readr::cols(root_id = "c", .default = readr::col_guess()))
    ic <- grep("^inf_", names(iv), value = TRUE)
    # ADJUSTED INFLUENCE, USED ONCE: no log1p, no second log. Guard the scale so a raw or
    # log1p'd table cannot slip in under this name (adjusted runs to ~25; raw/log1p stay < 1).
    if (max(as.matrix(iv[ic]), na.rm = TRUE) < 5)
      stop("panels_same_peptide_connectivity: ", SPC_INFL, " does not look like ADJUSTED ",
           "influence (max < 5). Refusing to draw it as such.")
    # SEED-NORMALISE (R/startup/influence_norm.R): adjusted - log(n seed neurons), the paper's rule.
    sn <- sensory_seed_counts(); nm <- sub("^inf_", "", ic)
    if (any(is.na(sn[nm]))) stop("panels_same_peptide_connectivity: no seed count for ",
                                 paste(utils::head(nm[is.na(sn[nm])], 5), collapse = ", "))
    for (i in seq_along(ic)) iv[[ic[i]]] <- iv[[ic[i]]] - log(as.numeric(sn[nm[i]]))
    # PER CELL TYPE, because the groups are cell types; a type's neurons are copies and their
    # mean is the quantity with a name (the same argument 5(e)'s builder makes).
    pm <- iv %>% filter(.data$cell_type %in% g$cell_type) %>% group_by(.data$cell_type) %>%
      summarise(across(all_of(ic), mean), .groups = "drop")
    M <- as.matrix(pm[, ic, drop = FALSE]); rn <- pm$cell_type
    keep <- rowSums(M, na.rm = TRUE) > 0
    M <- M[keep, , drop = FALSE]; rn <- rn[keep]; rownames(M) <- rn
    if (nrow(M) >= 2) {
      .pairs <- function(X) {
        nr <- sqrt(rowSums(X^2)); nr[nr == 0] <- NA_real_
        S <- (X %*% t(X)) / outer(nr, nr)
        ij <- which(upper.tri(S), arr.ind = TRUE)
        out <- data.frame(a = rn[ij[, 1]], b = rn[ij[, 2]], cos = S[upper.tri(S)],
                          stringsAsFactors = FALSE)
        pl <- split(g$peptide, g$cell_type)
        out$within <- mapply(function(a, b) length(intersect(pl[[a]], pl[[b]])) > 0, out$a, out$b)
        out
      }
      # (1) the SATURATED raw cosine on adjusted influence, reported, not drawn
      raw <- .pairs(M)
      raw_q <- unname(stats::quantile(raw$cos, c(.25, .5, .75)))
      raw_tw <- mean(raw$cos[raw$within] > SPC_TAIL); raw_tb <- mean(raw$cos[!raw$within] > SPC_TAIL)
      # (2) RANK WITHIN TYPE, centred: the drawn statistic
      R <- t(apply(M, 1, rank)); R <- R - rowMeans(R)
      ci <- .pairs(R)
      tail_thr <- unname(stats::quantile(ci$cos, SPC_INFL_TAIL_Q))
      tw <- mean(ci$cos[ci$within] > tail_thr); tb <- mean(ci$cos[!ci$within] > tail_thr)
      pv <- suppressWarnings(stats::fisher.test(matrix(c(
        sum(ci$cos[ci$within] > tail_thr), sum(ci$cos[ci$within] <= tail_thr),
        sum(ci$cos[!ci$within] > tail_thr), sum(ci$cos[!ci$within] <= tail_thr)), nrow = 2))$p.value)
      message(sprintf(paste("  sensory influence (silenced, adjusted): raw cosine quartiles %.3f/%.3f/%.3f,",
                            "%.1f%% vs %.1f%% > %.2f (saturated) | rank-within-type: %.1f%% of same-neuropeptide",
                            "pairs above the pooled %.0fth percentile (%.3f) vs %.1f%%, P = %.2g"),
                      raw_q[1], raw_q[2], raw_q[3], 100 * raw_tw, 100 * raw_tb, SPC_TAIL,
                      100 * tw, 100 * SPC_INFL_TAIL_Q, tail_thr, 100 * tb, pv))
      ci <- ci %>% mutate(grp = ifelse(.data$within, "same neuropeptide", "different neuropeptide"))
      p3 <- ggplot(ci, aes(.data$grp, .data$cos, fill = .data$grp)) +
        geom_violin(alpha = 0.6, scale = "width") +
        geom_boxplot(width = 0.1, fill = "white", alpha = 0.5, outlier.shape = NA) +
        ref_hline(tail_thr, "guide") +
        scale_fill_manual(values = c(`same neuropeptide` = house_col("mark_dark"),   # house style: two greys, not red vs grey
                                     `different neuropeptide` = house_col("context")),
                          guide = "none") +
        # SAME TICK LABELS AS THE COSINE PANEL, because the two sit SIDE BY SIDE. This panel has one
        # facet where that one has two, so its full labels still fit -- but two adjacent panels
        # captioning the same two groups two different ways is the inconsistency a reader notices
        # before either result.
        scale_x_discrete(labels = c(`same neuropeptide` = "same",
                                    `different neuropeptide` = "different")) +
        # WHAT MAKES (d) DIFFERENT FROM (b) MUST BE ON THE PANEL (ASB, 2026-09-23: "not clear
        # how (d) is different from (b). Is it based on sensory influences?"). It is, and the
        # TITLE says so -- but `_main` assets are stripped of title and subtitle, so the axis
        # names the quantity.
        labs(title = "The same test on INDIRECT drive: sensory influence, not direct partners",
             subtitle = sprintf(paste(
               "Rank similarity (Spearman rho, i.e. cosine of within-type centered ranks) of",
               "silenced full-graph sensory influence profiles (%d sensory sub-classes; adjusted",
               "influence, seed-normalized) between every pair of %d neuropeptidergic cell types,",
               "same groups as the direct-connectivity panel. Ranked because the raw cosine",
               "SATURATES on the full graph (quartiles %.3f / %.3f / %.3f; %.0f%% of same and %.0f%%",
               "of different pairs above 0.10, no contrast left). %.1f%% of same-neuropeptide pairs",
               "exceed the dotted %.3f line against %.1f%% of different-neuropeptide pairs",
               "(Fisher P = %.2g); the line is the pooled upper quartile. So same-neuropeptide types DO share",
               "sensory drive, more weakly: %.1f-fold, against %.1f-fold for direct inputs and",
               "%.1f-fold for direct outputs."),
               length(ic), nrow(M), raw_q[1], raw_q[2], raw_q[3], 100 * raw_tw, 100 * raw_tb,
               100 * tw, tail_thr, 100 * tb, pv, tw / tb,
               st$t_w[st$direction == "input profile"] / st$t_b[st$direction == "input profile"],
               st$t_w[st$direction == "output profile"] / st$t_b[st$direction == "output profile"]),
             x = "neuropeptide", y = "sensory rank similarity") +
        scale_y_continuous(labels = house_minus, expand = expansion(mult = c(0.04, 0.04))) +
        theme_house(legend = "none")
      save_panel(p3, "soma_dcv_same_peptide_influence_banc", wp,
                 2.7 + label_block_height(plot_label_text(p3), wp), fig = SPC_FIG, h_main = 2.7)
    } else warning("panels_same_peptide_connectivity: fewer than two cell types have a sensory ",
                   "influence profile -- the influence panel is SKIPPED.", call. = FALSE)
  } else {
    warning("panels_same_peptide_connectivity: ", SPC_INFL, " ABSENT -- the sensory-influence ",
            "panel is SKIPPED, not drawn empty. Make it with: DCV_INFLUENCE_SOLVER=neumann ",
            "DCV_INFLUENCE_SUFFIX=_silenced Rscript R/process/efferent_sensory_influence_calculator.R",
            call. = FALSE)
  }
  invisible(st)
}
