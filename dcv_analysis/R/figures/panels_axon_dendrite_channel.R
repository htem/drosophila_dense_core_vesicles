########################################################################
# #### Figure 4 (i) -- the axon/dendrite DCV load plane, with the bands ####
########################################################################
#
# >= 100 DCV detections per neuron (within axon + dendrite), on the graded load measure, with bands for DCV+ and
# DCV- (with a hinterland between).
#
# `median_load_250` sums exp(-d / 250 nm) over every own vesicle within 3 um, so it is graded and
# counts crowding rather than presence (a hard 200 nm presence rule is a coin-flip on placement noise and
# undercounts). Regressed over 23,172 neurons it is a local volumetric DCV
# density readout and essentially nothing else (beta on log10 DCV per um3 +1.41, R2 0.783; drop
# that term and R2 falls to 0.334, while dropping somatic density or presynapse count costs 0.004
# and 0.012). That is what lets a line on this axis mean something physical.
#
# The bands are a stated convention, because log10(load) is unimodal (Hartigan dip p = 1 over
# 154,373 compartments): there is no natural cut. They are the pooled tertiles, they are drawn, and the legend
# gives each in DCV per um3.
#
# Colour is somatic DCV density, so the reader can see which types produce many DCVs. Somatic because that is
# the paper's measure of how much a neuron makes; sensory neurons have no soma in the volume and none is in this
# cohort.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_axon_dendrite_channel.R")
#   build_axon_dendrite_channel_panel()

suppressMessages({ library(dplyr); library(ggplot2); library(scales) })

AD_LOAD_TYPES <- "data/derived/presynapse/fafb_783_dcv_load_types_all.csv"
AD_LABEL_N    <- 7    # types named on the panel; the rest are in the sidecar. Down from 10
                      # because the panel is half-width (it shares a row with the ranked
                      # cell-type panel) and restricted to 56 points, so fewer labels fit.

# Plain log ticks one value at a time (0.0001, 1, 10, 1000, 10000; no "1k"/"10k").
# log_labels_house() formats the whole vector at once, so a mixed vector would come out "1e+01k".
.hx_log_lab <- function(x) vapply(x, function(v) if (is.na(v)) NA_character_ else
  format(v, scientific = FALSE, drop0trailing = TRUE, trim = TRUE, big.mark = ""), "")

build_axon_dendrite_channel_panel <- function() {
  if (!file.exists(AD_LOAD_TYPES))
    stop("axon-dendrite channel panel: ", AD_LOAD_TYPES, " is missing -- run ",
         "python/presynapse/dcv_load_channel_calibration.py first; nothing is substituted.")
  # Restricted on the arbour, not the soma: this panel's axes are arbour load, and somatic and arbour density rank
  # types differently (Spearman 0.47 across types), so a soma cut would drop the phenotype the panel shows (it keeps
  # two of the 51 types with a DCV+ axon and a DCV- dendrite, losing hDelta types with essentially empty dendrites,
  # e.g. hDeltaL at a 9,438-fold axon/dendrite ratio, hDeltaH at 24,256).
  #
  # The restriction is on the quantity plotted: the type is DCV+ (above the pooled upper
  # tertile) in the axon or the dendrite. 528 -> 260 types, and all 51 corner types survive.
  #
  # No partner-separation fill: the partner-targeting census needs >= 3 DCV-rich neurons per type, which only 28 of
  # these 260 have, and one of the 51 corner types, so a fill would cover 11% of the points and 2% of the phenotype.
  # The partner-separation counts are on the supplement panel built for them.
  RICH <- file.path("data/derived", "presynapse/channel_arbour_rich.csv")
  if (!file.exists(RICH))
    stop("axon-dendrite channel panel: ", RICH, " is missing. It carries the arbor-based ",
         "DCV-rich restriction; nothing is substituted.")
  d <- readr::read_csv(RICH, show_col_types = FALSE,
                       col_types = readr::cols(cell_type = "c", .default = readr::col_guess())) %>%
    dplyr::filter(is.finite(med_load_axon), is.finite(med_load_dend),
                  med_load_axon > 0, med_load_dend > 0)
  # Named from the table, not typed: the types with no dendritic load change with the DCV set, and a typed name
  # would print "-Inf-fold" once it left d.
  .rich_all <- readr::read_csv(RICH, show_col_types = FALSE,
                               col_types = readr::cols(cell_type = "c", .default = readr::col_guess()))
  .zero_dend <- .rich_all$cell_type[is.finite(.rich_all$med_load_axon) & .rich_all$med_load_axon > 0 &
                                      is.finite(.rich_all$med_load_dend) & .rich_all$med_load_dend == 0]
  .hd_top <- d[d$family == "hDelta", ]
  .hd_top <- .hd_top[order(-.hd_top$fold_axon_over_dend), ]
  .bands <- readr::read_csv(AD_LOAD_TYPES, show_col_types = FALSE,
                            col_types = readr::cols(cell_type = "c", .default = readr::col_guess()))
  d$lo_band <- .bands$lo_band[1]; d$hi_band <- .bands$hi_band[1]
  LO <- d$lo_band[1]; HI <- d$hi_band[1]
  if (!is.finite(LO) || !is.finite(HI))
    stop("axon-dendrite channel panel: the band edges are absent from ", AD_LOAD_TYPES)
  ch <- d %>% dplyr::filter(axon_channel)
  n_no_soma <- sum(is.na(d$soma_dcv_density))
  if (n_no_soma > 0)
    warning(sprintf(paste("axon-dendrite channel panel: %d of %d types have no somatic DCV",
                          "density and draw gray rather than being dropped."),
                    n_no_soma, nrow(d)), call. = FALSE)
  ch <- d %>% dplyr::filter(axon_channel)
  # Label the hDelta family (the point of the panel) plus the two largest
  # non-hDelta corner populations, so the corner is not read as a single family's quirk.
  lab <- dplyr::bind_rows(
    d %>% dplyr::filter(family == "hDelta"),
    ch %>% dplyr::filter(family != "hDelta") %>% dplyr::arrange(dplyr::desc(n_neurons)) %>%
      utils::head(2))
  # The panel plots the ratio, for readability. Plotting axonal load against dendritic load puts the
  # claim ("the axon carries more") on the diagonal y = x, which is only read correctly when one decade is the same
  # length on both axes; here the dendritic axis spans ~6.5 decades against the axon's ~1.9, and `coord_fixed` would
  # demand a 3.4:1 strip that leaves ~1.0 in of plot height in this half-page slot.
  #
  # Plotting the ratio moves the claim onto y = 1, a horizontal line, which is read correctly at
  # any aspect ratio, and the hDelta extremes become the highest points rather than the leftmost.
  #
  # The axon-channel region is still exact, not approximated. It is {dendritic load <= LO} and
  # {axonal load >= HI}; since y = axon/dend, the second condition is y >= HI/x, which on log-log
  # axes is a straight line of slope -1 through log10(HI). So the corner becomes a wedge bounded
  # by that line and the vertical x = LO, and it is drawn as a polygon along the exact boundary
  # rather than as a rectangle that would include types failing the axon test.
  .xmin <- min(d$med_load_dend, na.rm = TRUE) * 0.6
  # x 20: headroom for the two-line region name above the repelled hDelta labels, so no label sits on the
  # region name or the "DCV-" band label
  .top  <- max(d$fold_axon_over_dend, na.rm = TRUE) * 20
  .xs   <- 10^seq(log10(.xmin), log10(LO), length.out = 80)
  wedge <- data.frame(x = c(.xs, LO, .xmin),
                      y = c(pmax(HI / .xs, 1e-12), .top, .top))

  p <- ggplot(d, aes(med_load_dend, fold_axon_over_dend)) + theme_house() +
    # the axon-channel quadrant, shaded rather than only implied by two lines
    # The quadrant is named, not only shaded. At any alpha that does not fight the points a
    # tinted corner is easy to miss, and the corner is the panel's whole point.
    geom_polygon(data = wedge, aes(x, y), inherit.aes = FALSE,
                 fill = house_col("context"), alpha = 0.45) +  # house style: a region, not a series -- pale grey, not `highlight` red
    # Unity. Horizontal, so "above the line" means "the axon carries more" at any aspect ratio.
    geom_hline(yintercept = 1, linetype = "dashed", colour = house_col("ref"), linewidth = 0.4) +
    geom_vline(xintercept = c(LO, HI), linetype = "dotted", colour = unname(paper.cols[["reference_grey"]]), linewidth = 0.35) +
    # axonal load = HI, i.e. y = HI/x: a slope -1 line in log-log, and the upper edge of the
    # axon-channel wedge. The LO band is not drawn as a second line -- it would cross the cloud
    # without bounding anything the panel claims.
    geom_abline(slope = -1, intercept = log10(HI), linetype = "dotted",
                colour = unname(paper.cols[["reference_grey"]]), linewidth = 0.35) +
    # One fill: gold-brown is kept for DCV identity, DCV-rich calls and the threshold, so the hDelta points are
    # not filled with it. Every hDelta point is named by the repeller, so no fill key is needed.
    geom_point(aes(size = n_neurons), fill = unname(paper.cols[["line_grey"]]),
               shape = 21, colour = "black", stroke = 0.25, alpha = 0.9) +
    # Every point is handed to the repeller, the unnamed ones with an empty label:
    # given only the labelled rows, ggrepel cannot see the other points and prints labels
    # across the cloud and over neighbouring points.
    # Label, not text: a borderless white backing so "T2a" and "hDeltaJ", which land on the
    # unity line wherever the repeller puts them, mask it instead of being struck through by it.
    # the shaded corner and the two tertile lines are named once on the panel
    house_text(data = data.frame(x = c(LO, HI), y = .top, l = c("DCV\u2212", "DCV+"), h = c(1.15, -0.15)),
               aes(x, y, label = l, hjust = h), vjust = 1, colour = "black", inherit.aes = FALSE) +   # black: grey would encode nothing
    house_text(data = data.frame(x = .xmin, y = .top), aes(x, y), label = "DCV+ axon,\nDCV\u2212 dendrite",
               hjust = 0, vjust = 1, lineheight = 0.9, colour = "black", inherit.aes = FALSE) +
    # one label style for every name: house_labels(), 6 pt
    house_labels(data = d %>% dplyr::mutate(.lab = ifelse(cell_type %in% lab$cell_type, cell_type, "")),
                 aes(label = .lab), seed = 7, force = 20, force_pull = 0.3,
                 # A label ceiling 2.5x below the region name keeps the names under that line (ggrepel limits are in
                 # the scale's transformed space, hence log10).
                 # Floor at y = 3: every name sits above the cloud and the unity line and leads down to its point.
                 ylim = c(log10(3), log10(.top / 12)),    # /12 clears the two-line region name
                 min.segment.length = 0, box.padding = 1.1, point.padding = 0.7, direction = "both",
                 segment.colour = unname(paper.cols[["medium"]]), segment.size = 0.3) +
    scale_size(name = "neurons", guide = guide_house_keys(nrow = 1)) +   # key title "neurons", not the column name
    # plain labels, the house log vocabulary
    scale_x_log10(labels = .hx_log_lab, breaks = 10^seq(-6, 2, 2),
                  expand = expansion(mult = c(0.02, 0.13))) +
    # to 10^6, not 10^4: on NP-DCVs the hDelta ratios run past 100,000
    scale_y_log10(labels = .hx_log_lab, breaks = 10^seq(0, 6, 1),
                  expand = expansion(mult = c(0.02, 0.10))) +
    annotation_logticks(sides = "bl", outside = FALSE, colour = "black", linewidth = 0.3,
                        short = unit(1, "pt"), mid = unit(1.8, "pt"), long = unit(2.6, "pt")) +
    labs(title = "The axon carries the larger dense-core load in almost every cell type, and one family empties its dendrite entirely",
         subtitle = paste(
           sprintf("One point per cell type that is DCV+ (above the pooled upper tertile, %.2f) in its axon OR its dendrite: %d of the 528 types with at least eight neurons carrying >= 100 of their own DCV detections. The restriction is on the Arbor, the quantity plotted, not on cell body density -- across types the two agree only at Spearman 0.47, and cutting on the cell body keeps just 2 of the %d types below.",
                   HI, nrow(d), nrow(ch)),
           "Axes are the type's median presynaptic DCV LOAD -- the sum of exp(-d/250 nm) over every own vesicle within 3 um of a presynapse, which regression shows is a local volumetric DCV density and not a count of synapses or a measure of neuron size.",
           sprintf("Dashed line is y = 1, equal dense-core load in the two compartments: %d of %d types sit above it (median %.2f-fold). The y axis is a RATIO, so that reference is horizontal and is read the same way whatever shape the panel is drawn at. Vertical dotted lines are the dendritic DCV- and DCV+ band edges (%.2f, %.2f); the sloping dotted line is an axonal load equal to the DCV+ edge (%.2f), which in ratio space is y = %.2f/x and so falls at slope -1. The tinted wedge those two bound -- a DCV+ axon beside a DCV- dendrite -- holds %d types.",
                   sum(d$med_load_axon > d$med_load_dend), nrow(d),
                   stats::median(d$fold_axon_over_dend), LO, HI, HI, HI, nrow(ch)),
           sprintf("THE hDelta FAMILY IS THE EXTREME: %d of its %d types are in that corner against %d of the other %d, and its median axon-over-dendrite ratio is %.0f-fold against %.1f-fold for every other type (Mann-Whitney one-sided P = %.1g). %s reaches %.0f-fold and %s %.0f-fold -- a loaded axon beside a dendrite with almost no dense-core cargo at all.",
                   sum(as.logical(.rich_all$axon_channel) & .rich_all$family == "hDelta"), sum(.rich_all$family == "hDelta"),
                   sum(ch$family != "hDelta"), sum(d$family != "hDelta"),
                   stats::median(d$fold_axon_over_dend[d$family == "hDelta"], na.rm = TRUE),
                   stats::median(d$fold_axon_over_dend[d$family != "hDelta"], na.rm = TRUE),
                   suppressWarnings(stats::wilcox.test(
                     d$fold_axon_over_dend[d$family == "hDelta"],
                     d$fold_axon_over_dend[d$family != "hDelta"],
                     alternative = "greater")$p.value),
                   .hd_top$cell_type[1], .hd_top$fold_axon_over_dend[1],
                   .hd_top$cell_type[2], .hd_top$fold_axon_over_dend[2]),
           sprintf("%d further types (%s) have a median dendritic load of exactly zero and cannot be placed on a log axis, so %d of the %d restricted types are drawn. Point area is the number of neurons. No partner-separation fill: few of these types have the three or more DCV-rich neurons the targeting census needs.",
                   length(.zero_dend), paste(.zero_dend, collapse = ", "), nrow(d), nrow(d) + length(.zero_dend)),
           sep = " "),
         # the unit: load is per presynapse, as S11b's "mean DCV load per synapse"
         x = "dendritic weighted DCVs per presynapse",   # one line; "type median" is in the legend; the unit follows S11b's "weighted DCVs per synapse"
         # 21 characters: `axis_one_line` defaults TRUE here and collapses an embedded newline,
         # and wrap_axis_titles warns that only ~23 fit this 3.00 in run. "DCV load" is dropped
         # rather than the word "ratio": the x title already says what the quantity is, and
         # losing "ratio" would let the axis be read as an axonal load. Says what the ratio is of, in words rather than
         # a formula.
         y = "axon-to-dendrite DCV load ratio") +
    # the two keys stacked in the top-right corner: bottom-left is where the repeller puts "Tm21" once the labels
    # are 6 pt; above the cloud and right of the dotted cut nothing is drawn. One line per key (house maximum two).
    house_legend("bottom") +
    # stacked in the top-right corner (side by side they reach the hDeltaD label)
    theme(legend.box = "vertical", legend.box.just = "right", plot.title.position = "plot")

  # Taller: width cannot grow (these two share a row and the row is the page), so the room goes into height:
  # h_main 5.4 makes the drawn panel roughly square, which spreads a dense labelled scatter without changing
  # any text size (PANEL_SCALE is fixed, so pt sizes are untouched).
  save_panel(p, "cell_dcv_axon_dendrite_channel_fafb", w = (PAGE_W / 2 - 8 / 72) / 0.625, h = 9.0, fig = "figure_3",   # S11(e) half slot less the tag gutter
             h_main = 3.229)   # x axis level with (d), cell_dcv_partner_contrasts_fafb
  write_stat_sidecar("figures/figure_3/links/cell_dcv_axon_dendrite_channel_fafb",
    "Axon vs dendrite DCV LOAD per cell type (FAFB, cell-DCV, exp(-d/250 nm))",
    lines = c(
      sprintf("Source: %s (python/presynapse/dcv_load_channel_calibration.py)", AD_LOAD_TYPES),
      sprintf("Types plotted: %d (>= 8 neurons, each with >= 100 own DCV detections across axon and dendrite).", nrow(d)),
      sprintf("Bands: DCV- <= %.3f, hinterland, DCV+ >= %.3f -- the pooled tertiles of the compartment load distribution.", LO, HI),
      "log10(load) is UNIMODAL over both compartments (Hartigan dip p = 1, n = 154,373), so the bands are a convention and are labeled as one.",
      "The load is a local volumetric DCV density: log10(axon load) ~ log10(DCV per um3) gives beta +1.41 and R2 0.783 over 23,172 neurons; dropping that term leaves R2 0.334, while dropping cell body density or presynapse count costs 0.004 and 0.012.",
      # These two lines are parsed by figure_3()'s lead in assemble_manuscript.R, which refuses to assemble if
      # they are missing.
      sprintf("Types with a DCV+ axon and a DCV- dendrite: %d", nrow(ch)),
      sprintf("Types with a DCV+ dendrite and a DCV- axon: %d",
              sum(d$band_dend == "DCV+" & d$band_axon == "DCV-")),
      sprintf("Axon-channel types (DCV+ axon, DCV- dendrite): %d of %d.", nrow(ch), nrow(d)),
      sprintf("The binary 200 nm rule this panel used to draw found 7; the graded load finds %d.", nrow(ch))),
    # `frac_axon_channel` is a per-neuron share and is not carried by the arbour-restricted
    # table, so the ranking is by the axon-over-dendrite ratio the panel leads on. Every
    # corner type is listed, with its family and its somatic density, so a
    # reader can see which of these a soma cut would remove.
    table = ch %>% dplyr::arrange(dplyr::desc(fold_axon_over_dend)) %>%
      dplyr::transmute(cell_type, family, n_neurons,
                       med_load_axon = signif(med_load_axon, 4),
                       med_load_dend = signif(med_load_dend, 4),
                       fold_axon_over_dend = signif(fold_axon_over_dend, 4),
                       soma_dcv_density = signif(soma_dcv_density, 4),
                       kept_by_retired_soma_cut = soma_dcv_density >= 0.00319))
  message(sprintf("wrote cell_dcv_axon_dendrite_channel_fafb | %d types, %d axon-channel",
                  nrow(d), nrow(ch)))
  invisible(p)
}

if (sys.nframe() == 0 || identical(environment(), globalenv())) build_axon_dendrite_channel_panel()
