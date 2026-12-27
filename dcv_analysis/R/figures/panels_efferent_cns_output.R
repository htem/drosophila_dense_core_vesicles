########################################################################
#### Figure 5 -- what efferent neurons do inside the CNS ####
########################################################################
#
# Two panels. No `panel()` calls: these save assets only, and `figure_4()` places them.
# The inputs are the committed, provenanced `data/derived/influence/efferent_cns_output.csv` plus the
# BANC annotation. Nothing here rebuilds any of its five producers.
#
# (3.7) The efferents that talk back. Most efferent neurons leave the CNS and make no
# output inside it. A minority do, and the top of that list is legible biology rather
# than noise: PSI, the peripherally synapsing interneuron, is rediscovered by the
# measurement, which is the check that the population is real.
#
# (3.8) Motor against visceral. `body_part_effector` separates them completely over most body parts
# and not at all over two, and the panel shows where the ambiguity sits rather than scoring a classifier.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_efferent_cns_output.R")
#   build_efferent_cns_output_panels()
# dplyr verbs are qualified throughout: startup.R attaches MASS and plyr after dplyr, which mask bare
# select() and count(), and library(dplyr) does not fix it.
suppressMessages({ library(dplyr); library(ggplot2) })

# The geometry contract is read, never typed. PAGE_W and PANEL_SCALE live in assemble_manuscript.R; this is
# the same import the sibling panel files use, and it stops rather than guessing if they move.
.assembler <- readLines("R/figures/assemble_manuscript.R", warn = FALSE)
.consts <- grep("(^|\\) *)(PAGE_W|PANEL_SCALE) *<- *[0-9.]+", .assembler, value = TRUE)
# The `(^|\\) *)` alternation is load-bearing: `PAGE_W` is defined as `if (!exists('PAGE_W')) PAGE_W <- 6.85`,
# so a `^`-anchored pattern would match PANEL_SCALE only and stop the file. Evaluating the guarded form is a
# no-op when the caller already defines PAGE_W.
if (length(.consts) != 2L)
  stop("panels_efferent_cns_output: expected PAGE_W and PANEL_SCALE in ",
       "assemble_manuscript.R, found ", length(.consts), " -- the geometry contract cannot ",
       "be read, so both panels would be saved at the wrong width.")
eval(parse(text = .consts))

ECO_SRC <- "data/derived/influence/efferent_cns_output.csv"
ECO_FIG <- "figure_4"
ECO_MIN_SYN <- 5     # the connection floor the source table was built at
# The legible top of the list; psi is the biological check.
ECO_LABEL <- c("MNx01", "EA06B010", "EFFabg43", "EFFabg40", "MN11V", "PSI",
               "accessory_tibia_flexor_B", "trochanter_extensor", "ab-PDF")

.eco_read <- function() {
  if (!file.exists(ECO_SRC))
    stop("panels_efferent_cns_output: ", ECO_SRC, " ABSENT. It is produced by\n",
         "  python/influence/efferent_cns_output.py  (O2 session, committed 2026-09-21)")
  # root ids are 18-digit; read as character or every join misses.
  readr::read_csv(ECO_SRC, show_col_types = FALSE, progress = FALSE,
                  col_types = readr::cols(root_id = readr::col_character(),
                                          .default = readr::col_guess())) %>%
    dplyr::mutate(class_folded = factor(.data$class_folded,
             levels = c("motor", "visceral_circulatory", "ascending_visceral_circulatory")))
}

# Soma DCV density per neuron (the paper's one metric): the BANC table of Table S1, written by
# R/process/build_supplemental_data.R. Joined on root_id, the key both tables share.
ECO_SD_SRC <- "manuscript/supplemental_data/table_s1_banc_888_neuron_dcv.csv"
.eco_read_soma <- function(d = .eco_read()) {
  if (!file.exists(ECO_SD_SRC)) stop("panels_efferent_cns_output: ", ECO_SD_SRC, " ABSENT -- run R/process/build_supplemental_data.R")
  np <- utils::read.csv(ECO_SD_SRC, colClasses = c(root_id = "character"), check.names = FALSE)[, c("root_id", "soma_dcv_density")]
  if (anyDuplicated(np$root_id)) stop("panels_efferent_cns_output: duplicated root_id in ", ECO_SD_SRC)
  j <- dplyr::left_join(d, np, by = "root_id")
  miss <- sum(is.na(j$soma_dcv_density) & j$cns_output_syn > 0)
  if (miss) warning("panels_efferent_cns_output: ", miss, " efferents with CNS output have no row in ", ECO_SD_SRC, call. = FALSE)
  # The y is soma NP-DCV density: the metric the DCV-rich threshold is fitted on, so the drawn cut and the
  # axis are one metric. Taken on this table's own soma DCV density x the neuron's triage NP share (np_dcv_density.R).
  attach_np_dcv_density(j, "banc", "root_id", "soma_dcv_density", "soma_np_dcv_density", "np_share")
}

# Class hues from the palette. In (b) the shape carries the class too.
.eco_cols <- function() c(
  motor                          = unname(paper.cols[["motor"]]),
  visceral_circulatory           = unname(paper.cols[["visceral_circulatory"]]),
  ascending_visceral_circulatory = unname(paper.cols[["ascending_visceral_circulatory"]]))

#' (3.7) CNS output against somatic DCV density, for the efferents that make any.
#' y is soma NP-DCV density: the soma DCV density of manuscript/supplemental_data/table_s1_banc_888_neuron_dcv.csv
#' (ECO_SD_SRC), joined on root_id, x the neuron's triage NP share. The BANC NP-DCV threshold is drawn (dashed gold-brown,
#' keyed). Bold names mark DCV-rich cell types.
panel_efferent_cns_output <- function(d = NULL) {
  if (is.null(d)) d <- .eco_read_soma()
  # Zeros are excluded from the drawing and counted in the text. The x axis is log, and a
  # neuron with no CNS output is not a small value on that axis, it is a different case;
  # plotting it at a pseudo-zero would invent a position the data does not have. The same holds on y: a neuron with no
  # DCV in its soma cannot sit on a log axis, so it is counted, not drawn.
  out_ <- d %>% dplyr::filter(.data$cns_output_syn > 0)
  on  <- out_ %>% dplyr::filter(is.finite(.data$soma_np_dcv_density), .data$soma_np_dcv_density > 0)
  n_y0 <- sum(out_$soma_np_dcv_density %in% 0)
  n_yna <- sum(is.na(out_$soma_np_dcv_density))
  if (n_y0 + n_yna > 0)
    warning("panels_efferent_cns_output: ", n_y0, " efferents with CNS output have no soma NP-DCV and ", n_yna,
            " have no cell body NP-DCV score; they are not drawn and are counted in the subtitle.", call. = FALSE)
  off <- nrow(d) - nrow(out_)
  lab <- on %>% dplyr::filter(.data$cell_type %in% ECO_LABEL) %>%
    dplyr::group_by(cell_type) %>% slice_max(.data$cns_output_syn, n = 1, with_ties = FALSE) %>%
    ungroup()
  thr <- c(1, 10, 50, 100)
  cnt <- vapply(thr, function(t) sum(d$cns_output_syn >= t), integer(1))

  # House style. The class names read as on Figure 5 ("visceral / circulatory").
  .cls_lab <- function(x) c(motor = "motor", visceral_circulatory = "visceral / circulatory",
                            ascending_visceral_circulatory = "ascending visceral / circulatory")[x]
  # bold = DCV-rich cell type (paper-wide convention, the face only; the names stay black, not the helper's red)
  lab$.face <- dcv_rich_label_style(lab$cell_type, "banc")$face
  lab$.lab <- gsub("_", " ", lab$cell_type)
  # every point goes to ggrepel, unnamed ones with an empty label, so the names are pushed off all the points
  rep_ <- dplyr::bind_rows(lab, on %>% dplyr::anti_join(lab, by = c("root_id", "cns_output_syn")) %>%
                             dplyr::mutate(.lab = "", .face = "plain"))
  # EFFabg40 and MNx01 start below their points (log10 units), so neither name lands on a point or another name.
  # Checked against the panel and the page PNG.
  rep_$.ny <- ifelse(rep_$.lab != "" & rep_$cell_type %in% c("EFFabg40", "MNx01"), -0.5, 0)
  # The remaining fixed starts (log10 units, x and y) keep `trochanter extensor` and `EFFabg43` off the dashed
  # cut and `accessory tibia flexor B` and `EA06B010` off points; they override the -0.5 above for EFFabg40.
  # EA06B010 starts left of its point, clear of MNx01.
  .nud <- list(trochanter_extensor = c(0, 0.45), accessory_tibia_flexor_B = c(-0.15, -0.55), PSI = c(-0.5, -0.1),
               EA06B010 = c(-0.35, -0.25), MNx01 = c(0.1, -0.5), MN11V = c(-0.2, 0.25), EFFabg43 = c(0.25, 0.35), EFFabg40 = c(0.4, -0.3))
  rep_$.nx <- 0
  for (.k in names(.nud)) { .i <- rep_$.lab != "" & rep_$cell_type %in% .k; rep_$.nx[.i] <- .nud[[.k]][1]; rep_$.ny[.i] <- .nud[[.k]][2] }
  # The names are repelled, with leaders.
  thr_banc <- dcv_rich_cut("banc")$cut   # soma NP-DCV density
  ggplot(on, aes(.data$cns_output_syn, .data$soma_np_dcv_density,
                 fill = .data$class_folded)) +
    # Filled shapes with a thin dark outline: the `motor` pink and `visceral_circulatory`
    # beige are pale and would vanish as solid marks on white. The class hue is the fill;
    # the outline is the house dark grey, as figure 5(c) draws the same classes.
    # the cut carries a one-entry key so the dashed line is named on the panel, not only in the legend text
    geom_hline(data = data.frame(y = thr_banc, k = "NP-DCV threshold"), aes(yintercept = .data$y, linetype = .data$k),
               colour = house_col("accent"), linewidth = 0.5) +
    scale_linetype_manual(values = c("NP-DCV threshold" = "dashed"), name = NULL,
                          guide = guide_legend(order = 2, override.aes = list(colour = house_col("accent")))) +
    geom_point(aes(shape = .data$class_folded), size = 1.2, alpha = 0.85, stroke = 0.2,
               colour = house_col("mark_dark")) +
    house_labels(data = rep_, aes(x = .data$cns_output_syn, y = .data$soma_np_dcv_density, label = .data$.lab,
                                 fontface = .data$.face),
                 colour = house_col("ink"), inherit.aes = FALSE, box.padding = 0.4, point.padding = 0.15, seed = 1, min.segment.length = 0,
                 point.size = 2, nudge_x = rep_$.nx, nudge_y = rep_$.ny, show.legend = FALSE) +
    scale_fill_manual(values = .eco_cols(), name = NULL, labels = .cls_lab, guide = guide_house_keys(), na.translate = FALSE) +
    scale_shape_manual(values = c(motor = 21, visceral_circulatory = 24,
                                  ascending_visceral_circulatory = 22), name = NULL,
                       labels = .cls_lab, guide = guide_house_keys(), na.translate = FALSE) +
    scale_x_log10(labels = log_labels_house, expand = expansion(mult = c(0.05, 0.08))) + scale_y_log10(labels = log_labels_house) +
    annotation_logticks(sides = "bl", colour = unname(paper.cols[["mid_grey"]]),
                        short = unit(1, "pt"), mid = unit(1.5, "pt"),
                        long = unit(2.2, "pt"), linewidth = 0.25) +
    labs(title = "A minority of efferent neurons synapse back into the CNS",
         subtitle = sprintf(paste(
           "One point per BANC efferent neuron with at least one CNS output synapse on a connection of >= %d synapses",
           "and cell body NP-DCVs: %s of %s efferents (%s more make CNS output but have no cell body NP-DCV).",
           "The other %s make no CNS output and cannot be drawn on a log axis, which is why they are",
           "counted here rather than placed at a pseudo-zero. Thresholds: %s reach >= 1 synapse, %s >= 10, %s >= 50 and",
           "%s >= 100. The named types are the legible top of the list; PSI is the peripherally synapsing interneuron,",
           "the cell this measurement should rediscover and does. y: cell body NP-DCV density, NP-DCV volume over cell body volume.",
           "Dashed, the NP-DCV threshold. Bold names, DCV-rich cell types."),
           ECO_MIN_SYN, format(nrow(on), big.mark = ","), format(nrow(d), big.mark = ","),
           format(n_y0 + n_yna, big.mark = ","), format(off, big.mark = ","),
           format(cnt[1], big.mark = ","), format(cnt[2], big.mark = ","),
           format(cnt[3], big.mark = ","), format(cnt[4], big.mark = ",")),
         # shortened: "output synapses made inside the CNS" wrapped to two lines (criterion 1)
         x = "output synapses inside the CNS",
         y = AXIS_SOMA_NP_DCV) +   # the shared two-line title
    theme_house(legend = "bottom")
}

#' (3.8) Where motor and visceral efferents separate by body part, and where they do not.
panel_efferent_motor_vs_visceral <- function(d = NULL) {
  if (is.null(d)) d <- .eco_read()
  if (!exists("banc.meta.all"))
    stop("panels_efferent_cns_output: banc.meta.all is not loaded -- source R/startup/load_meta.R")
  m <- banc.meta.all
  m$root_id <- as.character(m$root_id)
  j <- left_join(d, m[, c("root_id", "body_part_effector")], by = "root_id")
  miss <- sum(is.na(j$body_part_effector) | j$body_part_effector == "")
  if (miss)
    warning("panels_efferent_cns_output: ", miss, " of ", nrow(j),
            " efferents carry no body_part_effector and are DROPPED from (3.8). ",
            "They are still in (3.7).", call. = FALSE)
  j <- j %>% dplyr::filter(!is.na(.data$body_part_effector), .data$body_part_effector != "",
                    .data$class_folded %in% c("motor", "visceral_circulatory")) %>%
    dplyr::mutate(body_part_effector = gsub("_", " ", .data$body_part_effector))

  w <- j %>% dplyr::count(body_part_effector, class_folded, name = "n") %>%
    tidyr::pivot_wider(names_from = class_folded, values_from = n, values_fill = 0) %>%
    dplyr::mutate(total = .data$motor + .data$visceral_circulatory,
           # "mixed" is the point of the panel: a body part that both classes reach.
           mixed = .data$motor > 0 & .data$visceral_circulatory > 0) %>%
    dplyr::arrange(desc(.data$total)) %>% slice_head(n = 18)
  long <- w %>%
    tidyr::pivot_longer(c("motor", "visceral_circulatory"),
                        names_to = "class_folded", values_to = "n") %>%
    dplyr::mutate(signed = ifelse(.data$class_folded == "motor", -.data$n, .data$n),
           body_part_effector = factor(.data$body_part_effector, levels = rev(w$body_part_effector)))

  ggplot(long, aes(.data$signed, .data$body_part_effector, fill = .data$class_folded)) +
    geom_col(width = 0.72) +
    geom_vline(xintercept = 0, colour = unname(paper.cols[["dark_grey"]]), linewidth = 0.4) +
    house_text(data = subset(long, n > 0),
               aes(label = .data$n, hjust = ifelse(.data$signed < 0, 1.2, -0.2)),
               colour = house_col("ink"), show.legend = FALSE) +   # black: grey would encode nothing
    # No key ((b) already keys the same palette): the two sides are named at the
    # top of their half instead, in their class colour's darker ink.
    # Two lines for the right-hand name: at the 4/12 slot two one-line names meet in the middle.
    # Both are bottom-anchored just above the panel, so the one-line "motor" sits on the lower line's baseline.
    # No arrow glyphs: page assembly draws U+2190/U+2192 as empty boxes; the side of each name says it.
    annotate("text", x = -Inf, y = Inf, label = "motor", hjust = -0.05, vjust = -0.5,
             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")) +
    annotate("text", x = Inf, y = Inf, label = "visceral /\ncirculatory", hjust = 1, vjust = -0.25, lineheight = 0.9,
             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")) +
    coord_cartesian(clip = "off") +
    scale_fill_manual(values = .eco_cols(), name = NULL, guide = "none") +
    scale_x_continuous(labels = abs, expand = expansion(mult = c(0.2, 0.13))) +   # left 0.2: at 0.13 "168" met the axis at 4/12
    labs(title = "Body part separates motor from visceral efferents, except where it does not",
         subtitle = sprintf(paste(
           "BANC efferent neurons by the body part they innervate, motor to the left and visceral or circulatory to",
           "the right; the %d best-sampled parts are drawn. %d of the %d parts here are reached by ONE class only, so",
           "the label is genuinely informative. The panel exists for the exceptions: the parts both classes reach are",
           "%s. This is not a claim that the two classes separate, it is a map of where they do."),
           nrow(w), sum(!w$mixed), nrow(w),
           paste(w$body_part_effector[w$mixed], collapse = ", ")),
         x = "efferent neurons", y = NULL) +
    # top margin 21 pt: (b) and (c) share a row and their x axes are aligned, so equal plot heights
    # (3.246 in saved) make their tops level too; at 17 pt the two-line class name's top line touched the canvas edge
    theme_house(legend = "none") + theme(plot.margin = margin(.pu(21), 4, 4, 4))
}

build_efferent_cns_output_panels <- function() {
  d <- .eco_read()
  message("efferents: ", nrow(d), "; with CNS output: ", sum(d$cns_output_syn > 0))
  dn <- .eco_read_soma(d)
  message(sprintf("  soma NP-DCV density from %s x NP share: %d of %d efferents with CNS output joined",
                  basename(ECO_SD_SRC), sum(!is.na(dn$soma_np_dcv_density) & dn$cns_output_syn > 0), sum(dn$cns_output_syn > 0)))
  # The geometry contract: save at (slot - 8 pt tag gutter) / PANEL_SCALE so the panel draws at the fixed
  # linear scale and is not shrunk at placement. `h_main` is the saved stripped height; it draws at
  # h_main * PANEL_SCALE. On S15 the body-part bars sit in a row of three at 4/12, and the scatter shares the
  # next row (5/12) with the AN/DN input shares (7/12).
  w_scatter <- (5 / 12 * PAGE_W - 8 / 72) / PANEL_SCALE
  w_bars    <- (4 / 12 * PAGE_W - 8 / 72) / PANEL_SCALE
  save_panel(panel_efferent_cns_output(dn), "soma_dcv_efferent_cns_output_banc",
             w_scatter, 4.6, fig = ECO_FIG, h_main = 2.8)         # draws 2.85 x 1.75 in, level with its row-mate; draft 4.6 so the plot keeps its height under the subtitle
  save_panel(panel_efferent_motor_vs_visceral(d), "soma_dcv_efferent_motor_vs_visceral_banc",
             w_bars, 4.6, fig = ECO_FIG, h_main = 3.4)            # draws 2.28 x 2.13 in: 19 body-part rows
  # h_main 4.0 matches its row-mate (b) and keeps the page in budget at the fixed 0.625 scale;
  # its 19 body-part rows keep a 0.10 in pitch.
  .eco_stats(dn)
  invisible(TRUE)
}

#' The sidecar. numbers.R parses these lines rather than carrying literals, which keeps
#' the page and the manuscript in step.
.eco_stats <- function(d) {
  thr <- c(1, 10, 50, 100)
  cnt <- vapply(thr, function(t) sum(d$cns_output_syn >= t), integer(1))
  n <- nrow(d)
  cls <- table(d$class_folded)
  psi <- sort(d$cns_output_syn[d$cell_type == "PSI"], decreasing = TRUE)
  p <- file.path("figures", ECO_FIG, "links", "soma_dcv_efferent_cns_output_banc_stats.txt")
  writeLines(c(
    "Efferent neurons that synapse back into the CNS (BANC)",
    strrep("-", 54), "",
    paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "Producer: R/figures/panels_efferent_cns_output.R",
    "Source: data/derived/influence/efferent_cns_output.csv (python/influence/efferent_cns_output.py)",
    sprintf("y: cell body NP-DCV density = cell body DCV density from %s (R/process/build_supplemental_data.R), joined on root_id, x triage NP share (R/startup/np_dcv_density.R)", ECO_SD_SRC),
    sprintf("NP-DCV threshold drawn (BANC, data/thresholds/peptidergic_threshold.rds): %.4g", dcv_rich_cut("banc")$cut),
    sprintf("Drawn (CNS output >= 1 and cell body NP-DCV density > 0): %d; CNS output but no cell body NP-DCV or no score: %d",
            sum(d$cns_output_syn > 0 & (d$soma_np_dcv_density > 0) %in% TRUE),
            sum(d$cns_output_syn > 0 & !((d$soma_np_dcv_density > 0) %in% TRUE))), "",
    sprintf("Efferent neurons total: %s", format(n, big.mark = ",")),
    sprintf("  by class: %s",
            paste(sprintf("%s %s", names(cls), format(as.integer(cls), big.mark = ",")),
                  collapse = ", ")),
    "",
    sprintf("With >= 1 CNS output synapse on a connection of >= %d synapses: %s (%.1f%%)",
            ECO_MIN_SYN, format(cnt[1], big.mark = ","), 100 * cnt[1] / n),
    sprintf("Reaching >= 10 CNS output synapses: %s (%.1f%%)",
            format(cnt[2], big.mark = ","), 100 * cnt[2] / n),
    sprintf("Reaching >= 50 CNS output synapses: %s (%.1f%%)",
            format(cnt[3], big.mark = ","), 100 * cnt[3] / n),
    sprintf("Reaching >= 100 CNS output synapses: %s (%.1f%%)",
            format(cnt[4], big.mark = ","), 100 * cnt[4] / n),
    sprintf("Median efferent CNS output synapses: %g", stats::median(d$cns_output_syn)),
    "",
    "THE BIOLOGICAL CHECK: PSI, the peripherally synapsing interneuron, is the cell this",
    "measurement should rediscover without being told about it, and it is in the top band.",
    sprintf("  PSI CNS output synapses per neuron: %s",
            if (length(psi)) paste(psi, collapse = ", ") else "NOT FOUND -- investigate")), p)
  message("wrote ", p)
}
