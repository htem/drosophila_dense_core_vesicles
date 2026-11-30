########################################################################
#### The visceral-control ANs/DNs, output and input budgets        ####
########################################################################
# ASB, 2026-09-22: "We want stacked bar plots of the ANs/Dns in the viscerla control cluster,
# which show the proportion of direct output they give to brain/vnc efferent neurons (colour by
# region, chunk by cell type), and another that shows their input budget, coloured and grouped
# the same way."
#
# WHICH CLUSTER. Not a connectivity-UMAP cluster -- ASB: "It's a 'super cluster' in the BANC meta
# data." `super_cluster == "visceral control"` holds 91 neurons, 67 ascending and 24 descending,
# which is the population the sentence describes. The column exists ONLY in the SeaTable and is
# cached by R/analysis/banc_super_cluster.R; see that file for the four routes that do not have
# it.
#
# THE TWO PANELS ARE ONE STATEMENT, so they share their grouping, their colours and their order:
# the same cell types on the same x, so a reader can put an input bar against its output bar.
#
#   source("R/startup/load_light.R"); source("R/startup/load_meta.R")
#   source("R/figures/panels_visceral_control_budget.R"); build_visceral_control_budget()
suppressMessages({ library(dplyr); library(ggplot2) })

VCB_SC    <- "data/derived/clusters/banc_super_cluster.csv"
VCB_EDGES <- "data/banc/banc_888_edgelist_simple_v3.feather"
VCB_FIG   <- "figure_4"
# Efferent = a neuron that leaves the CNS. In banc_888 that is motor plus the visceral/
# circulatory classes; `ascending_visceral_circulatory` is folded in, the paper's convention.
VCB_EFF   <- c("motor", "visceral_circulatory", "ascending_visceral_circulatory")
VCB_MIN_N <- 3      # synapses below this are not a budget line, they are noise

.vcb_need <- function(p, how) {
  if (!file.exists(p)) stop("panels_visceral_control_budget: ", p, " ABSENT. Make it with: ", how)
  p
}

#' The visceral-control ANs and DNs, with their region.
vcb_members <- function() {
  sc <- readr::read_csv(.vcb_need(VCB_SC, "Rscript R/analysis/banc_super_cluster.R"),
                        show_col_types = FALSE, progress = FALSE,
                        col_types = readr::cols(root_id = "c"))
  m <- sc %>% filter(.data$super_cluster == "visceral control",
                     grepl("^ascending|^descending", .data$super_class)) %>%
    # CELL TYPES, NOT CONNECTIVITY TYPES:
    # ANXXX202_a/_b/_c, AN05B101_b and AN09B018_b are within-type wiring splits, and figure 5(l)
    # already pools ANXXX202 -- so the bars pool their members under the cell type.
    mutate(cell_type = sub("_[a-z]$", "", .data$cell_type))
  if (!nrow(m))
    stop("panels_visceral_control_budget: no ascending or descending neuron in the ",
         "'visceral control' super cluster. The typology has changed; do not draw an empty panel.")
  message("  visceral control: ", nrow(m), " AN/DN neurons over ",
          n_distinct(m$cell_type), " cell types")
  m
}

#' Budget of one direction, as a share per cell type.
#'
#' `dir` is "out" (the members are PRE) or "in" (the members are POST). The classification of the
#' PARTNER is the same in both: brain efferent, nerve-cord efferent, or neither.
.vcb_budget <- function(mem, dir = c("out", "in"), scheme = c("efferent", "sensory")) {
  dir <- match.arg(dir); scheme <- match.arg(scheme)
  e <- arrow::open_dataset(.vcb_need(VCB_EDGES, "it ships with the repo's BANC cache"),
                           format = "arrow")
  ids <- unique(mem$root_id)
  self <- if (dir == "out") "pre" else "post"; other <- if (dir == "out") "post" else "pre"
  d <- e %>% filter(.data[[self]] %in% ids) %>%
    dplyr::select(all_of(c(self, other, "count"))) %>% collect() %>%   # dplyr:: -- a later-attached package masks select() after load_meta (2026-10-16)
    rename(me = !!self, them = !!other)
  # PARTNER CLASS, FROM `banc.meta.all` AND NOT `banc.dcv`: `banc.dcv` CANNOT SEE SENSORY NEURONS: the loaders NA-out sensory and
  # afferent cells because they have no soma in the volume -- correct for SOMA DCV, and silently
  # wrong here, because the exclusion follows the table into a connectivity join it was never
  # meant to govern. Measured: banc.dcv holds 39 sensory neurons, banc.meta.all holds 16,563.
  # The three sensory inputs Theresa's ANXXX202_b circuit names (SNabg02, ENS5, ENS4) are absent
  # from banc.dcv entirely and would be counted as `unclassified partner` -- 41% of that cell's
  # input. A partner we still cannot classify is SHOWN, never dropped, so each
  # bar remains a whole budget.
  # NB the column names differ between the two tables: banc.meta.all is `root_id` / `region`,
  # banc.dcv is `banc_root_id` / `banc_region`. Using the banc.dcv names here fails loudly
  # ("Column `banc_root_id` doesn't exist").
  ann <- banc.meta.all %>% dplyr::select(root_id, super_class, banc_region = "region") %>%
    mutate(root_id = as.character(.data$root_id)) %>% distinct(.data$root_id, .keep_all = TRUE)
  d <- d %>% mutate(them = as.character(.data$them)) %>%
    left_join(ann, by = c("them" = "root_id")) %>%
    mutate(kind = if (identical(scheme, "sensory")) dplyr::case_when(
      # THE INPUT PANEL COLOURS BY SENSORY, NOT EFFERENT (ASB, 2026-09-23: "figure_S18 c should
      # change the color focus from 'efferent' to brain/nerve cord sensory neurons"). An input
      # budget asks what DRIVES these cells, and the efferent split answered the output panel's
      # question twice. This is only meaningful on banc.meta.all -- see the note above.
      is.na(.data$super_class) ~ "unclassified",
      .data$super_class %in% "sensory" & .data$banc_region %in% "ventral_nerve_cord" ~
        "nerve-cord sensory",
      .data$super_class %in% "sensory" ~ "brain sensory",
      TRUE ~ "not sensory") else dplyr::case_when(
      is.na(.data$super_class) ~ "unclassified",
      .data$super_class %in% VCB_EFF & .data$banc_region %in% "ventral_nerve_cord" ~
        "nerve-cord efferent",
      .data$super_class %in% VCB_EFF ~ "brain efferent",
      TRUE ~ "not efferent"))
  d %>% left_join(mem %>% dplyr::select(root_id, cell_type) %>%
                    mutate(root_id = as.character(.data$root_id)),
                  by = c("me" = "root_id")) %>%
    filter(!is.na(.data$cell_type)) %>%
    group_by(.data$cell_type, .data$kind) %>%
    summarise(syn = sum(.data$count, na.rm = TRUE), .groups = "drop") %>%
    group_by(.data$cell_type) %>%
    mutate(tot = sum(.data$syn), share = .data$syn / .data$tot) %>%
    ungroup() %>% filter(.data$tot >= VCB_MIN_N) %>%
    mutate(direction = if (dir == "out") "output" else "input")
}

VCB_LV <- c("brain efferent", "nerve-cord efferent", "not efferent", "unclassified")
VCB_LV_SENS <- c("brain sensory", "nerve-cord sensory", "not sensory", "unclassified")
.vcb_levels <- function(scheme) if (identical(scheme, "sensory")) VCB_LV_SENS else VCB_LV

# ONE PAIR OF REGION COLOURS FOR BOTH SCHEMES, so brain is the same colour on the output panel
# and the input panel and a reader learns the key once. Only the CATEGORY NAMES change.
.vcb_cols <- function(scheme = "efferent") {
  lv <- .vcb_levels(scheme)
  # BRAIN AND NERVE CORD IN THEIR REGION HUES (ASB, 2026-10-16: restore category colours; the
  # morning's black / mid-grey pair was reverted the same day). The bulk ("not efferent") stays
  # near-white and the rare unclassified remainder pale grey, so only the two efferent shares
  # carry hue.
  stats::setNames(c(unname(paper.cols[["brain"]]), unname(paper.cols[["ventral_nerve_cord"]]),
                    paper_col("unreviewed"), house_col("context")), lv)
}

.vcb_panel <- function(b, ord, ttl, sub, scheme = "efferent", ylab = NULL) {
  b <- b %>% mutate(kind = factor(.data$kind, levels = .vcb_levels(scheme)),
                    cell_type = factor(.data$cell_type, levels = ord))
  # HOUSE STYLE (2026-10-21): stacked bars from house_bar() (vertical: 28 named columns); "unclassified" is drawn
  # WHITE WITH A GREY OUTLINE so it cannot be mistaken for the light-grey "not efferent / not sensory" at bar width
  # (aesthetic review).
  # "unclassified" FILLED line_grey, stacked like the others (2026-11-09 style pass): the white box with a grey outline
  # drew as an open rectangle at the 0% baseline under several bars and read as an artefact. line_grey is two steps
  # darker than the near-white "not efferent / not sensory", so the two still tell apart.
  cl <- .vcb_cols(scheme); cl[["unclassified"]] <- paper_col("line_grey")
  # DCV-RICH NAMES IN BOLD (S18 aesthetic review 2026-11-04): a face vector over the drawn levels, from the type-level
  # call (median BANC soma density above data/thresholds/peptidergic_threshold.rds); black stays black.
  lv_drawn <- levels(droplevels(b$cell_type))
  rich_face <- ifelse(cell_type_from_connectivity(lv_drawn) %in% dcv_rich_types("banc"), "bold", "plain")
  house_bar(b, cell_type, share, fill = kind, horizontal = FALSE, width = 0.78) +
    scale_fill_manual(values = cl, name = NULL, drop = FALSE,
                      # TWO ROWS at the 4.5/12 slot (2026-10-16): one row clipped "unclassified".
                      guide = guide_house_keys(nrow = 2)) +
    # A SLIVER OF EXPANSION AT THE TOP. With expand = c(0, 0) the 100% label sits exactly on the
    # panel edge and the assembled page clipped its first glyph -- it read "0%". The bars still
    # start flush at zero, which is the property that matters for a share axis.
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.04))) +
    labs(title = ttl, subtitle = sub, x = NULL, y = ylab) +   # y label added 2026-11-03 (ASB, S16e)
    # ROOM FOR THE PANEL TAG, AND IT IS A LEFT MARGIN, NOT A TOP ONE. The note this replaces had
    # the occluder right -- the bold letter, not a clipped axis -- and the direction wrong. Measured
    # on the assembled S16 at 250 dpi (2026-09-30): the tag and the "100%" label sit at the SAME
    # height, side by side, with the tag's right edge over the "1". Top margin moves the plot down
    # and the tag moves with it, which is why `t = 9` was added on 09-23 and the collision was
    # still there a week later on an asset built after it. Horizontal separation is what the
    # geometry needs, so the room goes on the LEFT.
    # l 14 -> 24, tick size 6 -> 8, "unclassified partner" -> "unclassified" (design review
    # 2026-10-07): the page letter sat on "100%", the key clipped to "unclassified partne", and
    # 6 pt printed at 3.75 pt.
    # 28 cell-type names at the dense 5 pt (house ladder; rotated pitch ~6 pt at the 4.5/12 slot)
    theme(plot.margin = margin(t = 9, r = 2, b = 2, l = 24),
          axis.text.x = suppressWarnings(element_text(angle = 90, vjust = 0.5, hjust = 1, size = pt_theme(HOUSE_PT$dense),
                                                      face = rich_face)),
          panel.grid.major.x = element_blank())
}

#' Write the pair's numbers beside the assets, so a claim made about this panel can be checked.
#'
#' Note what this file does and does NOT settle -- it records SYNAPSE SHARE onto efferent neurons, which is
#' what these panels draw. It is not a count of endocrine partners, and must not be read as one.
.vcb_stats <- function(mem, out, inp, ord) {
  # THE TWO PANELS USE DIFFERENT CATEGORY NAMES, so this takes them as arguments. Hard-coding
  # the efferent names would filter the input panel's sensory
  # rows to nothing and print a table of ZEROS -- a silent wrong answer in the very file written
  # so a claim about these panels could be checked.
  eff <- function(b, b_lab, c_lab) b %>%
    dplyr::filter(.data$kind %in% c(b_lab, c_lab)) %>%
    dplyr::group_by(.data$cell_type) %>%
    dplyr::summarise(brain = sum(.data$share[.data$kind == b_lab]),
                     cord  = sum(.data$share[.data$kind == c_lab]),
                     tot   = sum(.data$share), .groups = "drop")
  eo <- eff(out, "brain efferent", "nerve-cord efferent")
  ei <- eff(inp, "brain sensory",  "nerve-cord sensory")
  line <- function(d, ct) {
    r <- d[d$cell_type == ct, ]
    if (!nrow(r)) return(sprintf("  %-16s  (not drawn -- under the %d-synapse floor)", ct, VCB_MIN_N))
    sprintf("  %-16s  efferent %5.1f%%   brain %5.1f%%   cord %5.1f%%", ct,
            100 * r$tot, 100 * r$brain, 100 * r$cord)
  }
  p <- file.path("figures", VCB_FIG, "links",
                 "soma_dcv_visceral_control_budget_banc_stats.txt")
  writeLines(c(
    "Visceral-control ANs and DNs: how much of their traffic touches efferent neurons (BANC)",
    strrep("-", 86), "",
    paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "Producer: R/figures/panels_visceral_control_budget.R",
    sprintf("Sources: %s; %s", VCB_SC, VCB_EDGES),
    "Panels: soma_dcv_visceral_control_output_budget_banc, ...input_budget_banc", "",
    sprintf("Members: %s neurons in %s cell types (%s ascending, %s descending)",
            format(nrow(mem), big.mark = ","), length(unique(mem$cell_type)),
            format(sum(grepl("^ascending", mem$super_class)), big.mark = ","),
            format(sum(mem$super_class == "descending"), big.mark = ",")),
    sprintf("Cell types drawn: %d (a type needs >= %d synapses in a direction)",
            length(ord), VCB_MIN_N),
    "",
    "OUTPUT -- share of each type's outgoing synapses landing on an efferent neuron,",
    "ordered as the panel orders them (most efferent-directed first):",
    vapply(ord, function(ct) line(eo, ct), character(1)),
    "",
    "INPUT -- share of each type's incoming synapses arriving from a SENSORY neuron",
    "(a different classification from the output block above, by design):",
    vapply(ord, function(ct) line(ei, ct), character(1)),
    "",
    "NB the four bar categories sum to 1 by construction: partners that are neither brain nor",
    "nerve-cord efferent are DRAWN, split into annotated non-efferent and unclassified, rather",
    "than dropped -- so a low efferent share here is a real budget, not a missing denominator."
  ), p)
  message("  wrote ", basename(p))
  invisible(p)
}

# THE DEFAULT MUST MATCH THE SLOT THE PAGE GIVES IT. `assemble_manuscript.R:4146-4147` places both
# panels at `6 / 12 * PAGE_W` = 3.425 in, so a no-argument rebuild at the old 6.85 default would
# have saved them 2x too wide and halved their apparent text size -- silently, because a panel that
# underfills its slot is legitimate. The committed assets are CORRECT (5.47 in saved, 3.42 drawn),
# so whoever last built them passed slot_in explicitly; the default was the trap, not the output.
# Second instance today: `build_efferent_agreement_test` had the same stale default.
build_visceral_control_budget <- function(slot_in = 6 / 12 * PAGE_W) {
  mem <- vcb_members()
  out <- .vcb_budget(mem, "out", scheme = "efferent")
  inp <- .vcb_budget(mem, "in",  scheme = "sensory")
  # ONE ORDER FOR BOTH PANELS, so an input bar sits under its own output bar. Ordered by the
  # efferent share of OUTPUT, descending: the panel's subject is where the output goes.
  ord <- out %>% filter(.data$kind %in% c("brain efferent", "nerve-cord efferent")) %>%
    group_by(.data$cell_type) %>% summarise(e = sum(.data$share), .groups = "drop") %>%
    arrange(desc(.data$e)) %>% pull(.data$cell_type)
  ord <- c(ord, setdiff(union(out$cell_type, inp$cell_type), ord))
  # SAVE WIDTH (lead, 2026-10-21): (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
  w <- (slot_in - 8 / 72) / 0.625
  n_ct <- length(ord)
  for (sp in list(
    list(b = out, nm = "soma_dcv_visceral_control_output_budget_banc", scheme = "efferent",
         t = "Where the visceral-control ANs and DNs send their output",
         s = sprintf(paste("Share of each cell type's direct synaptic output landing on efferent",
                           "neurons, split by the efferent's region; %d AN/DN cell types of the",
                           "BANC `super_cluster` \"visceral control\" (%d neurons, %d ascending",
                           "and %d descending). Bars sum to 1. Cell types with fewer than %d",
                           "synapses in this direction are not drawn."),
                     n_ct, nrow(mem), sum(grepl("^ascending", mem$super_class)),
                     sum(mem$super_class == "descending"), VCB_MIN_N)),
    list(b = inp, nm = "soma_dcv_visceral_control_input_budget_banc", scheme = "sensory",
         t = "What drives the same cells: sensory input, brain against nerve cord",
         s = paste("Share of each cell type's direct synaptic INPUT arriving from SENSORY",
                   "neurons, split by the ganglion the sensory neuron arborises in, in the same",
                   "cell-type order as the output panel. Classified against `banc.meta.all`:",
                   "the soma-DCV tables carry 39 sensory neurons against 16,563, so this panel",
                   "is meaningless built on them. Partners that are neither sensory nor",
                   "classifiable are drawn, so each bar is still a whole budget."))
  )) {
    p <- .vcb_panel(sp$b, ord, sp$t, sp$s, scheme = sp$scheme,
                    ylab = if (sp$scheme == "efferent") "output share" else "input share")
    # h_main 2.6 -> 3.4 (S18 aesthetic review 2026-11-04): the rotated names took the lower band, so the bars' axis sat
    # 0.49 in above the agreement test's beside them; a taller plot meets that axis instead of padding white space above.
    h <- 3.4 + label_block_height(plot_label_text(p), w)
    save_panel(p, sp$nm, w, h, fig = VCB_FIG, h_main = 3.4)
  }
  .vcb_stats(mem, out, inp, ord)
  invisible(TRUE)
}
