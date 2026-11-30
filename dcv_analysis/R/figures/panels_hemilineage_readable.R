########################################################################
#### Readable soma-DCV-by-hemilineage panels (fig 5 replacement)      ####
########################################################################
#
# Plotting every BANC hemilineage on one violin axis (several hundred) is
# unreadable, so this builds a legible per-hemilineage view for BOTH datasets:
#
#   * keep only hemilineages with n >= 20 neurons
#   * show the TOP 25 and BOTTOM 10 by median DCV density (drop the middle)
#   * horizontal boxplots+violins, ordered by median, log10 density axis
#   * dotted percentile reference lines (whole-distribution) with labels
#
# House style: geom_violin(alpha=0.6, scale="width") + white geom_boxplot,
# theme_paper(), paper.cols. Written once, parameterised over dataset.
#
# Usage (standalone):
#   Rscript R/figures/panels_hemilineage_readable.R

source("R/startup/load_light.R")

suppressMessages({ library(ggplot2); library(dplyr); library(scales); library(patchwork) })   # patchwork: `|` below (build_paper.sh 4z16 calls build_hemilineage_combined() without it)

PCTS    <- c(1, 5, 25, 50, 75, 95, 99)
N_MIN   <- 20
N_TOP   <- 15
N_BOT   <- 6

# One place that knows the FAFB/BANC column differences.
hl_dataset <- function(which = c("fafb", "banc")) {
  which <- match.arg(which)
  if (which == "fafb") {
    list(name = "fafb", label = "FAFB", colour = unname(paper.cols[["fafb"]]),
         data = fafb.meta, density = dcv_rich_density_col("fafb"))   # soma NP-DCV density, the cut's metric
  } else {
    list(name = "banc", label = "BANC", colour = unname(paper.cols[["banc"]]),
         data = banc.dcv, density = dcv_rich_density_col("banc"), facet_region = TRUE)
  }
}

# map raw region strings to a 2-level brain / VNC factor
region2_of <- function(x) {
  ifelse(grepl("nerve_cord|vnc|ventral", x, ignore.case = TRUE), "VNC", "Brain")
}

# THE GNG IS MANUFACTURED, BECAUSE NO COLUMN CARRIES IT (ASB, 2026-09-25: "colour the violins by
# 'region', manufacturing the regional 'GNG' for the known GNG hemilineages"). Measured the same
# day: `banc.meta.all$region` has exactly THREE values -- optic_lobe, central_brain,
# ventral_nerve_cord -- and there is no neuropil column, so a GNG level cannot be read off the
# annotation. It comes from the lineage NAMES instead.
#
# THE GNG IS AN INCLUSION LIST FROM THE LITERATURE, NOT A NAME PATTERN WE CHOSE (ASB, 2026-10-24:
# "the gnathal ganglion hemilineages are an inclusion list from the literature, there's a record
# in bancpipeline"). The record is bancpipeline fafb/fafb-meta.R:177, which assigns region "sez"
# to `^LB|^MX|^MD|^TRd|^WEDa1|^WEDd1|^PSp2|^FLA`. The segment prefixes MD/MX/LB alone would drop
# TRdl (drawn in both brain facets) and the WED/PS/FLA lineages from GNG.
GNG_HEMILINEAGE_PATTERN <- "^(LB|MX|MD|TRd|WEDa1|WEDd1|PSp2|FLA)"   # bancpipeline fafb/fafb-meta.R:177
is_gng_hemilineage <- function(x) grepl(GNG_HEMILINEAGE_PATTERN, x)

#' Region for COLOUR: brain / GNG / VNC, with the GNG carved out of the brain.
region3_of <- function(region_raw, hemilineage) {
  ifelse(region2_of(region_raw) == "VNC", "VNC",
         ifelse(is_gng_hemilineage(hemilineage), "GNG", "Brain"))
}

hl_prepare <- function(ds) {
  d <- ds$data
  if (!"hemilineage" %in% colnames(d))
    stop(ds$label, ": no hemilineage column")

  facet_region <- isTRUE(ds$facet_region) && "banc_region" %in% colnames(d)

  d <- d %>%
    mutate(hemilineage = hemilineage, dens = .data[[ds$density]],
           region2 = if (facet_region) region2_of(banc_region) else "all",
           region3 = if (facet_region) region3_of(banc_region, hemilineage)
                     else ifelse(is_gng_hemilineage(hemilineage), "GNG", "Brain"),
           kp = known_peptides_evidence %in% "protein_expression" &
                !is.na(known_peptides) & known_peptides != "" &
                !grepl("^KC", cell_type)) %>%
    dplyr::select(hemilineage, dens, region2, region3, kp) %>%
    filter(!is.na(hemilineage), hemilineage != "",
           !grepl("prim|Prim", hemilineage),        # drop putative primary bins
           !hemilineage %in% c("TBD", "unknown"),   # annotation placeholders, not lineages
           !is.na(dens), dens > 0)

  # per-region per-hemilineage summary; keep well-sampled lineages. Each
  # hemilineage is assigned to its DOMINANT region (most neurons) so it appears
  # in exactly one facet.
  summ0 <- d %>%
    group_by(region2, hemilineage) %>%
    summarise(n = n(), md = median(dens), .groups = "drop") %>%
    filter(n >= N_MIN)
  if (nrow(summ0) == 0) stop(ds$label, ": no hemilineage passes n >= ", N_MIN)
  dom <- summ0 %>% group_by(hemilineage) %>%
    slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>%
    dplyr::select(hemilineage, region2)
  summ <- summ0 %>% semi_join(dom, by = c("hemilineage", "region2"))
  n_avail <- nrow(summ)

  # within each region take top N_TOP and bottom N_BOT by median
  keep <- summ %>% group_by(region2) %>%
    arrange(desc(md), .by_group = TRUE) %>%
    group_modify(~ bind_rows(head(.x, N_TOP),
                             tail(.x, min(N_BOT, max(0, nrow(.x) - min(N_TOP, nrow(.x))))))) %>%
    ungroup() %>% distinct(hemilineage, .keep_all = TRUE)

  # restrict data to kept hemilineages, forcing each into its assigned facet
  dd <- d %>% dplyr::select(-region2) %>%
    inner_join(keep %>% dplyr::select(hemilineage, region2), by = "hemilineage")
  # ONE COLOUR PER HEMILINEAGE, by majority vote (ASB, 2026-10-24): the region where most of its
  # neurons sit, which is the facet `dom` already assigned -- except the GNG inclusion list, which
  # wins. Colouring per neuron drew a hemilineage with members in two regions (BANC LB5) as two
  # violins of different colour on one row.
  dd$region3 <- ifelse(is_gng_hemilineage(dd$hemilineage), "GNG",
                       ifelse(dd$region2 == "VNC", "VNC", "Brain"))
  list(d = d, dd = dd, keep = keep, n_avail = n_avail)
}

# ---------------------------------------------------------------------------
# THE FOURTH FACET: BANC nerves (ASB, 2026-08-25 for FAFB; moved to BANC 2026-10-24: "Change to
# BANC nerves and color by 'region', working out which should be assigned as gnathal ganglion").
#
# It is the same question the other three facets ask, for the neurons they cannot ask it of: a
# nerve is how an AFFERENT or EFFERENT neuron enters or leaves the CNS, and an afferent has no soma
# in the volume, so soma DCV is undefined for it. The cell model measures the whole arbour, so
# this facet is on a DIFFERENT METRIC (the subtitle says so; facet scales are free): neuropeptidergic
# whole-cell detections per micrometre of CABLE (n_dcv_total / cable_um in
# data/banc/banc_888_axonal_dcv_density.csv; n_dcv_total is NP-only there), the family FAFB's
# `dcv_density` belongs to. NOT per cubic micrometre of axon, although that is what the sensory cut
# is fitted on: efferents are unsplit in BANC's split SWCs, so none has an axon, and the axonal
# metric dropped every efferent nerve (corpus cardiacum 0 of 72, cervical 0 of 24; measured
# 2026-10-24). So NO CUT LINE is drawn here: no cut is fitted on this metric. The FAFB facet this
# replaced drew the FAFB axonal cut over count per micrometre of cable, a different unit.
#
# REGION, for colour: the gnathal nerves are an inclusion list from the literature, as for the
# hemilineages -- bancpipeline fafb/fafb-meta.R:178 assigns "sez" to `^aPhN|^MxLbN|^MD|^ON$`, i.e.
# the accessory pharyngeal, maxillary-labial and pharyngeal nerves, in BANC's long names below.
# Every other nerve takes the majority `region` of its neurons (central brain or optic lobe ->
# brain, ventral_nerve_cord -> nerve cord); by that vote the cervical and ventral cervical nerves
# are brain (their neurons are annotated central_brain, 20 of 24 and 22 of 23 on 2026-10-24).
#
# Left and right copies of one nerve are POOLED: they are the same nerve. Neurons annotated with
# SEVERAL nerves (a comma-separated list) are dropped and counted in a warning, since no one
# nerve can claim them.
NERVE_N_MIN <- 20
GNG_NERVES <- c("pharyngeal_nerve", "accessory_pharyngeal_nerve",
                "pharyngeal_nerve_or_accessory_pharyngeal_nerve", "maxillary-labial_nerve")
NERVE_TABLE <- "data/banc/banc_888_axonal_dcv_density.csv"

hl_prepare_nerves <- function() {
  if (!exists("banc.meta.all") || !all(c("nerve", "region", "root_id") %in% colnames(banc.meta.all))) {
    warning("hl_prepare_nerves(): banc.meta.all lacks nerve/region/root_id -- the nerve facet is ",
            "SKIPPED rather than drawn from another column.", call. = FALSE)
    return(NULL)
  }
  ax <- readr::read_csv(NERVE_TABLE, show_col_types = FALSE, col_types = readr::cols(id = "c")) %>%
    dplyr::filter(is.finite(cable_um), cable_um > 0) %>%
    dplyr::transmute(id, dens = n_dcv_total / cable_um)
  .kp_ids <- with(banc.dcv, as.character(banc_888_id)[known_peptides_evidence %in% "protein_expression" &
                  !is.na(known_peptides) & known_peptides != "" & !grepl("^KC", cell_type)])
  m <- banc.meta.all %>%
    dplyr::transmute(id = as.character(root_id), nerve = as.character(nerve), region = as.character(region),
                     # Black dots: protein-level peptide evidence lives on banc.dcv, which holds only
                     # neurons with a scored soma -- so in this facet only EFFERENTS can carry a dot;
                     # an afferent without one is unscored, not peptide-negative.
                     kp = as.character(root_id) %in% .kp_ids) %>%
    dplyr::filter(!is.na(nerve), nerve != "")
  multi <- grepl(",", m$nerve)
  if (any(multi)) warning(sprintf("hl_prepare_nerves(): %d neurons carry more than one nerve and are dropped.",
                                  sum(multi)), call. = FALSE)
  d <- m[!multi, ] %>%
    dplyr::mutate(nerve_pooled = sub("^(left|right)_", "", nerve)) %>%
    dplyr::filter(!nerve_pooled %in% c("TBD", "unknown")) %>%
    dplyr::inner_join(ax, by = "id") %>%
    dplyr::filter(!is.na(dens), dens > 0)
  summ <- d %>% group_by(hemilineage = nerve_pooled) %>%
    summarise(n = n(), md = median(dens),
              vnc_frac = mean(region %in% "ventral_nerve_cord"), .groups = "drop") %>%
    filter(n >= NERVE_N_MIN) %>%
    # the same top N_TOP and bottom N_BOT by median as the soma facets: 26 nerves pass n >= 20
    # and drawing all of them crowded the facet and squeezed its neighbours (2026-10-24)
    arrange(desc(md)) %>%
    { if (nrow(.) > N_TOP + N_BOT) dplyr::bind_rows(head(., N_TOP), tail(., N_BOT)) else . } %>%
    mutate(region3 = ifelse(hemilineage %in% GNG_NERVES, "GNG", ifelse(vnc_frac > 0.5, "VNC", "Brain")))
  if (!nrow(summ)) {
    warning("hl_prepare_nerves(): no nerve reaches n >= ", NERVE_N_MIN, " -- facet SKIPPED.", call. = FALSE)
    return(NULL)
  }
  message("nerves (region by majority vote; GNG by inclusion list): ",
          paste(sprintf("%s=%s", summ$hemilineage, summ$region3), collapse = ", "))
  dd <- d %>% dplyr::select(hemilineage = nerve_pooled, dens, kp) %>%
    dplyr::inner_join(summ %>% dplyr::select(hemilineage, region3), by = "hemilineage")
  # reference lines are the BANC cell-DCV distribution's own percentiles -- the soma-model
  # percentiles used by the other facets are a different measurement and would be a false reference.
  list(dd = dd, keep = summ %>% dplyr::select(hemilineage, n, md), ref_pop = ax$dens[ax$dens > 0])
}

# ---------------------------------------------------------------------------
# The COMBINED panel (supplement-6a): FAFB and BANC in one asset, three facets
# (FAFB brain | BANC brain | BANC VNC). ASB, 2026-08-10: the separate FAFB and
# BANC panels "are the same sort of plot -- show the BANC and FAFB data together
# and give it more space". Fill colour = dataset (the paper's fafb/banc pair),
# so the facet strip and the colour carry the same information redundantly.
# ---------------------------------------------------------------------------
build_hemilineage_combined <- function() {
  parts <- lapply(c("fafb", "banc"), function(which) {
    ds <- hl_dataset(which); pr <- hl_prepare(ds)
    lab <- function(r) if (ds$name == "fafb") "FAFB central brain"
                       else paste("BANC", ifelse(r == "VNC", "VNC", "central brain"))
    pr$dd$panel   <- lab(pr$dd$region2 %||NA% "all")
    # region2 was dropped from dd during the join; recover panel from keep
    pr$dd <- pr$dd %>% dplyr::select(-dplyr::any_of("panel")) %>%
      left_join(pr$keep %>% transmute(hemilineage, panel = lab(region2)), by = "hemilineage")
    pr$keep$panel <- lab(pr$keep$region2)
    pr$keep$dataset <- ds$label; pr$dd$dataset <- ds$label
    # dataset-level references: percentiles + 95th on the full n>=min distribution
    qs <- quantile(pr$d$dens, PCTS / 100, na.rm = TRUE)
    refs <- data.frame(q = as.numeric(qs), lab = .ord_suffix(PCTS), dataset = ds$label)
    q95 <- data.frame(q = as.numeric(quantile(pr$d$dens, 0.95, na.rm = TRUE)), dataset = ds$label)
    # the labelled subset of those lines, thinned by the house rule so no two labels overprint
    refl <- data.frame(.pct_h_ref(pr$d$dens[is.finite(pr$d$dens)], PCTS)$lab, dataset = ds$label)
    list(dd = pr$dd, keep = pr$keep, refs = refs, refl = refl, q95 = q95, n_avail = pr$n_avail,
         colour = ds$colour)
  })
  dd   <- bind_rows(lapply(parts, `[[`, "dd"))
  keep <- bind_rows(lapply(parts, `[[`, "keep"))

  # the nerve facet, appended as a fourth panel on its own metric (see hl_prepare_nerves)
  # SHORT strip label. "FAFB nerves (cell DCV)" is wider than the facet and ggplot clipped it
  # at BOTH ends ("B nerves (cell D"). The metric distinction moves to the axis title, which
  # has the whole panel's width to say it in.
  NERVE_LAB <- "BANC nerves"
  nrv <- hl_prepare_nerves()
  if (!is.null(nrv)) {
    # region3 TOO, or the nerve violins get an NA fill and ggplot drops them to grey with no
    # warning -- the silent-fallback failure this repo has hit twice.
    dd <- bind_rows(dd, nrv$dd %>% mutate(region2 = "nerve",
                                          panel = NERVE_LAB, dataset = "BANC"))
    keep <- bind_rows(keep, nrv$keep %>% mutate(region2 = "nerve", panel = NERVE_LAB,
                                                dataset = "BANC"))
  }
  lv   <- c("FAFB central brain", "BANC central brain", "BANC VNC", if (!is.null(nrv)) NERVE_LAB)
  dd$panel <- factor(dd$panel, lv); keep$panel <- factor(keep$panel, lv)
  # A facet gets the percentiles of the distribution it is DRAWN FROM. The soma-model
  # references belong to the three soma facets only; the nerve facet carries the cell model's.
  soma_panels <- setdiff(lv, NERVE_LAB)
  refs <- bind_rows(lapply(parts, `[[`, "refs")) %>%
    tidyr::crossing(panel = factor(soma_panels, lv)) %>%
    filter((dataset == "FAFB") == (panel == "FAFB central brain"))
  q95  <- bind_rows(lapply(parts, `[[`, "q95")) %>%
    tidyr::crossing(panel = factor(soma_panels, lv)) %>%
    filter((dataset == "FAFB") == (panel == "FAFB central brain"))
  # the DRAWN percentile guides: the three soma facets only, each from its own connectome (captured before the
  # nerve facet's cell-model references are appended to `refs` below, which stay for the stats)
  # NB tidyr::crossing() expands a factor to ALL its levels, the unused nerve level included, so the soma facets
  # are named explicitly here (refs/q95 above carry a BANC row for the nerve facet too; they feed stats only).
  pct_lines <- filter(refs, panel %in% soma_panels)
  pct_labs  <- bind_rows(lapply(parts, `[[`, "refl")) %>%
    tidyr::crossing(panel = factor(soma_panels, lv)) %>%
    filter(panel %in% soma_panels, (dataset == "FAFB") == (panel == "FAFB central brain"),
           # 50th and 99th only: in a ~1.3 in facet the thinned "1st" printed into "50th" ("1st50th")
           lab %in% c("50th", "99th"))
  # THE DCV-RICH THRESHOLD, per facet (ASB, 2026-08-28: "where the DCV rich threshold is missing
  # and can be applied ... it should be"). Each facet gets the cut for the measurement IT draws:
  # the FAFB soma cut on FAFB brain, the BANC soma cut on both BANC facets, and the
  # nerve facet none (no cut is fitted on per-cable whole-cell density). One cut drawn across
  # all four would be wrong on three of them.
  .thr <- tryCatch(readRDS("data/thresholds/peptidergic_threshold.rds"), error = function(e) { warning("panels_hemilineage_readable.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  cuts <- NULL
  if (is.null(.thr)) {
    warning("hemilineage panel: data/thresholds/peptidergic_threshold.rds is absent -- the DCV-rich lines ",
            "are OMITTED rather than drawn at a guess.", call. = FALSE)
  } else {
    cuts <- data.frame(
      panel = factor(c("FAFB central brain", "BANC central brain", "BANC VNC"), lv),
      q = c(.thr$threshold, .thr$banc_threshold, .thr$banc_threshold))
    # The nerve facet carries no cut: none is fitted on its metric (see hl_prepare_nerves).
  }

  if (!is.null(nrv)) {
    refs <- bind_rows(refs, data.frame(
      q = as.numeric(stats::quantile(nrv$ref_pop, PCTS / 100)), lab = .ord_suffix(PCTS),
      dataset = "FAFB", panel = factor(NERVE_LAB, lv)))
    q95 <- bind_rows(q95, data.frame(
      q = as.numeric(stats::quantile(nrv$ref_pop, 0.95)), dataset = "FAFB",
      panel = factor(NERVE_LAB, lv)))
  }

  # one hemilineage name can exist in more than one facet (FAFB and BANC brain share
  # nomenclature), so the axis key is facet-qualified and the label strips the suffix
  keep <- keep %>% mutate(key = paste(hemilineage, panel, sep = "⁣"))
  dd   <- dd %>% mutate(key = paste(hemilineage, panel, sep = "⁣")) %>%
    left_join(keep %>% dplyr::select(key, n, md), by = "key")
  lev  <- keep %>% arrange(md) %>% pull(key)
  dd$key <- factor(dd$key, levels = lev)
  # UNDERSCORES OUT OF THE NERVE NAMES (ASB criterion 13). A hemilineage name like
  # `SMPp&v1_ventral` is an IDENTIFIER and keeps its underscore; `antennal_nerve` is a
  # description and reads as "antennal nerve". The test is the suffix, so no identifier is
  # touched -- and shortening these also gives the fourth facet back the width its strip title
  # was being clipped for.
  # BANC nerves (2026-10-24) also drop the word "nerve" -- the strip says it -- and the long
  # either-or annotation is written "(accessory) pharyngeal".
  .is_nerve <- keep$panel %in% "BANC nerves"
  .lab <- ifelse(.is_nerve,
                 gsub("_", " ", sub("_nerve$", "", sub("^pharyngeal_nerve_or_accessory_pharyngeal_nerve$", "pharyngeal_or_accessory_pharyngeal",
                                                        keep$hemilineage))),
                 # COMPOUND hemilineage names read with spaces (aesthetic review 2026-11-04): the descriptive
                 # suffixes (`_ventral`, `_and_`) are words, not identifiers. A connectivity-style suffix
                 # (`TRdl_a`, `_` + one letter) is an identifier and is left alone.
                 gsub("_(and|dorsal|ventral|lateral|medial|anterior|posterior)\\b", " \\1",
                      gsub("_and_", " and ", keep$hemilineage)))
  # NO COUNTS IN THE LABELS (ASB 2026-11-09 panel rule): n per hemilineage / nerve goes to the stats sidecar (main()).
  nmap <- stats::setNames(.lab, keep$key)

  # KEYS FROM paper_colours.csv, never a hex here. `GNG` is already in the palette
  # as olive #8A865D, beside brain #EE4244 -- so this needed no new colour, which is the test
  # that the category was already part of the paper's vocabulary. Region is a palette category,
  # so every level takes its key.
  fills <- c(Brain = unname(paper.cols[["brain"]]),
             GNG   = unname(paper.cols[["GNG"]]),
             VNC   = unname(paper.cols[["ventral_nerve_cord"]]),
             nerve = unname(paper.cols[["mid_grey"]]))
  # CLIP PER FACET, not globally. `coord_flip(ylim = ...)` applies ONE range to every panel,
  # which is fine while all four facets carry the same metric and wrong the moment one does
  # not: the nerve facet is cell DCV, on a different scale entirely, so a global lower bound
  # taken from the pooled values stretched every panel's axis and crushed the labels together.
  # The clip is done on the DATA, per panel, and the coord keeps only `clip = "off"`.
  dd <- dd %>% group_by(panel) %>%
    mutate(.lo = stats::quantile(dens, 0.002, na.rm = TRUE)) %>% ungroup()
  n_below <- sum(dd$dens < dd$.lo, na.rm = TRUE)
  dd <- dd %>% filter(dens >= .lo) %>% dplyr::select(-.lo)

  # >= 2 LABELLED TICKS PER FACET (aesthetic review 2026-11-04): BANC central brain spans under two decades and
  # drew a lone "0.01" (1-3 steps collided in its narrow axis). A facet with one decade inside its range has its
  # range stretched to the nearer neighbouring decade by an invisible point; the data are unchanged.
  .ext <- dd %>% group_by(panel) %>%
    summarise(lo = min(dens), hi = max(dens), key = key[1], .groups = "drop") %>%
    mutate(n_dec = floor(log10(hi)) - ceiling(log10(lo)) + 1,
           dens = ifelse(log10(lo) - floor(log10(lo)) < ceiling(log10(hi)) - log10(hi),
                         10^floor(log10(lo)), 10^ceiling(log10(hi)))) %>%
    filter(n_dec < 2) %>% dplyr::select(panel, key, dens)
  # TWO PLOTS, NOT ONE FACET_WRAP (style review 2026-11-09): the nerve facet measures DCVs per um of cable, and a
  # shared x title labelled it as soma density. mk() draws a subset of facets with its own axis title; every layer's
  # data is filtered to the subset, or facet_wrap would open an empty facet for a layer's other panels.
  mk <- function(pp, ytitle) {
  .f <- function(z) if (is.null(z)) z else z[z$panel %in% pp, , drop = FALSE]
  ggplot(.f(dd), aes(x = key, y = dens)) +
    # DOTTED 1st-99th PERCENTILE GUIDES, LABELLED (aesthetic review 2026-11-04: every DCV axis on S4 drew the
    # threshold and none of the house percentile lines). Polish S3 d removed them because they were UNLABELLED;
    # now the thinned labels sit in a spare row at the top of each soma facet (scale_x_discrete expansion below).
    # Each soma facet carries its own connectome's percentiles; the nerve facet, a different measure, none.
    geom_hline(data = .f(pct_lines), aes(yintercept = q), linetype = "dotted", inherit.aes = FALSE,
               colour = unname(paper.cols[["dark_grey"]]), linewidth = 0.3) +
    geom_text(data = .f(pct_labs), aes(y = q, label = lab), x = Inf, inherit.aes = FALSE,
              vjust = 1.15, hjust = 0.5, size = pt_size(HOUSE_PT$dense), family = "Helvetica",
              colour = unname(paper.cols[["dark_grey"]])) +
    # ONLY THE THRESHOLD is drawn, and it is labelled (review polish S3 d: six unlabelled dotted / dash-dot
    # percentile lines per facet sat behind the violins). `refs` and `q95` stay computed for the stats.
    # the threshold is KEYED on the legend line (an in-facet label had no free space at the top of any facet)
    # NOT KEYED (style review 2026-11-09): the legend names the gold-brown dashed line.
    { if (!is.null(cuts) && nrow(.f(cuts))) list(geom_hline(data = .f(cuts), aes(yintercept = q, linetype = "NP-DCV threshold"),
                                          colour = house_col("accent"), linewidth = 0.5, inherit.aes = FALSE),
                               scale_linetype_manual(values = c(`NP-DCV threshold` = "dashed"), name = NULL,
                                                     guide = "none")) else NULL } +
    # FILL IS THE REGION, NOT THE DATASET (ASB, 2026-09-25). The dataset is already the facet
    # strip, so the fill was spending the paper's strongest channel on something the reader
    # already knows from where the panel sits. Region carries the new information -- and the
    # GNG level is the point: it splits the brain facet into gnathal and non-gnathal
    # hemilineages, which no other panel shows. The BANC nerve facet is coloured by region too
    # (see hl_prepare_nerves).
    # FULL-STRENGTH region fills (style spec 2026-11-09): at alpha 0.6 the nerve-cord green read as the optic-lobe teal.
    geom_violin(aes(fill = region3), colour = NA, alpha = 1, scale = "width") +
    geom_boxplot(width = 0.1, fill = "white", alpha = 0.5, outlier.shape = NA) +
    # known-peptide neurons as BLACK dots on their hemilineage's violin (ASB,
    # 2026-08-11): where the protein-level ground truth sits inside each lineage
    geom_point(data = .f(dd) %>% dplyr::filter(kp),
               position = position_jitter(width = 0.16, height = 0, seed = 42),
               colour = "black", size = 0.45, alpha = 0.7, shape = 16) +
    # THREE breaks. Four facets across a full-width panel leaves each about 2.7 in saved, and
    # the default log breaks printed "0.0001.110.000" as one run of digits.
    # THREE decade breaks with LOG labels. Four facets across a full-width panel leave each
    # about 2.7 in saved: the default number labels printed "0.0001.110.000" as one run of
    # digits, and rounding them printed a column of "0"s, because these densities are 1e-4 to
    # 1e-1 and no fixed accuracy suits every facet.
    # decade ticks, 2-3 per facet (one each before, review polish S3 d); a facet whose decades start below 0.001
    # labels every other decade, so the long "0.0001" does not run into "0.001" in a narrow facet
    scale_y_log10(labels = .hx_log_labels,
                  breaks = function(l) { b <- 10^(floor(log10(l[1])):ceiling(log10(l[2])))
                                         b <- b[b >= l[1] / 1.001 & b <= l[2] * 1.001]
                                         if (length(b) >= 3 && min(b) <= 1e-3 * 1.001) b[seq(1, length(b), by = 2)] else b },   # <=: a facet starting AT 0.001 printed "0.0010.01"
                  expand = expansion(mult = c(0.02, 0.02))) +
    # one spare row at the TOP of every facet (add = 1.3 above) holds the percentile labels clear of the violins
    scale_x_discrete(labels = function(z) ifelse(z %in% names(nmap), nmap[z], z),
                     expand = expansion(add = c(0.6, 1.3))) +
    # A KEY, NOW THAT THE FILL MEANS SOMETHING. It was `guide = "none"` while the fill was the
    # dataset, which the facet strip already said. `breaks` omits "nerve": that level exists so
    # the fourth facet has a colour, not as a region a reader should compare the others against.
    scale_fill_manual(values = fills, name = NULL,
                      breaks = c("Brain", "GNG", "VNC"),
                      labels = c(Brain = "central brain", GNG = "gnathal ganglion",
                                 VNC = "nerve cord")) +
    logticks_paper("b") +
    coord_flip(clip = "off") +
    # DISPLAY names (2026-11-04): "BANC nerve cord" matches the key's "nerve cord"; the nerve facet names its own
    # measurement, so the shared x title can name the soma measure alone.
    facet_wrap(~ panel, scales = "free", ncol = length(pp),
               labeller = as_labeller(c(`FAFB central brain` = "FAFB central brain",
                                        `BANC central brain` = "BANC central brain",
                                        `BANC VNC` = "BANC nerve cord",
                                        `BANC nerves` = "BANC nerves"))) +
    labs(x = NULL, y = ytitle) +
    theme_house(dense = FALSE, legend = "bottom") +
    theme(axis.text.y = element_text(size = pt_theme(HOUSE_PT$dense)),
          panel.grid.major.y = element_blank(),
          strip.clip = "off",
          plot.title.position = "plot") +
    guides(fill = guide_house_keys(nrow = 1, order = 1)) +
    # LAST, so the discrete axis is trained on the violins first (drawn first, it moved its key to the bottom row)
    geom_blank(data = .f(.ext))
  }
  # strips: theme_house() 7 pt bold, left-aligned (style spec 2026-11-09), in place of the right-aligned plain titles
  p_soma <- mk(soma_panels, AXIS_SOMA_NP_DCV)
  p <- if (is.null(nrv)) p_soma else
    (p_soma | mk(NERVE_LAB, "DCVs per \u03bcm cable")) +
      patchwork::plot_layout(widths = c(3, 1), guides = "collect")
  p <- p + patchwork::plot_annotation(
      theme = theme_house(legend = "bottom"),
      title = "Soma NP-DCV density by hemilineage, both connectomes",
      subtitle = paste0("Top ", N_TOP, " and bottom ", N_BOT, " hemilineages per panel by ",
                        "median soma NP-DCV density (n ≥ ", N_MIN, "), FAFB central brain | BANC ",
                        "central brain | BANC nerve cord | BANC nerves; fill = region (central brain, gnathal ganglion, nerve cord). ",
                        "Dashed gold-brown: NP-DCV threshold for that facet's measurement; no threshold on the nerve facet. Dotted: that connectome's 1st-99th percentiles of soma NP-DCV density (soma facets only). Densities are NOT comparable between ",
                        "datasets in absolute terms (~4x scale difference), which is why the ",
                        "x scales are free and no hemilineage is compared across panels. Axis ",
                        "clipped at the 0.2nd percentile; ", n_below, " neurons fall below ",
                        "the view but are included in every violin and box. Black dots: neurons ",
                        "with protein-level peptide evidence. ",
                        "THE FOURTH PANEL IS A DIFFERENT MEASUREMENT: nerve neurons are afferent or ",
                        "efferent and have no soma in the volume, so soma DCV is undefined for all of ",
                        "them; BANC nerves are shown on neuropeptidergic whole-cell DCVs per micrometer of cable ",
                        "instead, with no DCV-rich cut (none is fitted on that measure). Left and right copies of a nerve are pooled. ",
                        "Nerves with n ≥ ", NERVE_N_MIN, " are drawn, colored by region: gnathal ganglion for the ",
                        "pharyngeal, accessory pharyngeal and maxillary-labial nerves, otherwise the region of most of their neurons."),
      caption = NULL) & theme(legend.position = "bottom", legend.justification = "left")
  list(plot = p, keep = keep, n_avail = sum(vapply(parts, `[[`, 0, "n_avail")))
}

# NULL-safe %||NA% helper used above (region2 exists for both datasets here)
`%||NA%` <- function(a, b) if (is.null(a)) b else a

# (The per-dataset variant was deleted 2026-08-10: supplement-6 assembles the combined
# panel and nothing consumed the singles. History has it.)

# DELEGATE to theme.R's save_panel; do not reimplement it. A local definition SHADOWS the
# house function, and the cost is not cosmetic: panels written that way get no
# text-stripped `_main` asset and no `.labs.tsv`, so assemble_manuscript.R can neither lay
# them out nor collect their legends. Reimplementing it is what left figures 5, 6 and x as
# "panels exist, figure not assembled". See the note in panels_dcv_vs_neurotransmitter.R.
if (!exists("save_panel"))
  stop("panels_hemilineage_readable.R needs theme.R's save_panel: source('R/startup/load_light.R') first.")
# Capture the house function ONCE. Sourcing this file twice in a session would otherwise
# capture the delegating wrapper as `.house_save_panel` and the wrapper would call
# itself -- "C stack usage is too close to the limit". The marker attribute makes the
# capture idempotent regardless of how many times the file is sourced.
# save_panel: the house one from R/startup/theme.R, directly. A delegating wrapper here
# carried only `w = 8.22, h = 9.133` and `fig = "figure_1"` -- and "figure_1" IS the
# canonical default, so the wrapper added nothing a call site does not already state.
# Removed 2026-10-02 (ASB's type-size ruling, step 2). Every call in this file passes
# w and h explicitly, which is why this is behaviour-preserving; checked with R's own
# parser, not by grep.
# ---------------------------------------------------------------------------
if (!exists(".hx_log_labels")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers
main <- function() {
  # The combined FAFB+BANC panel is what supplement-6 assembles (ASB, 2026-08-10);
  # taller than the retired per-dataset pair so the ~3x21 rows can breathe.
  res_c <- build_hemilineage_combined()
  save_panel(res_c$plot, "soma_dcv_hemilineage_top_combined",
             # h_main 4.15: fits the S4 page budget; 21 rows give ~8.9 pt of pitch.
             w = .hx_w(PAGE_W), h = 5.55, h_main = 4.15, fig = "figure_1",
             axis_one_line = TRUE)
  # the per-row neuron counts that the labels no longer carry (ASB 2026-11-09 panel rule)
  .k <- res_c$keep %>% arrange(panel, desc(md))
  writeLines(c(paste("Date:", Sys.Date()), "Producer: R/figures/panels_hemilineage_readable.R",
               "soma_dcv_hemilineage_top_combined: neurons per row (n) and median density (md; soma facets DCV volume / soma volume, nerve facet DCVs per um cable).",
               sprintf("%s\t%s\tn = %d\tmd = %s", .k$panel, .k$hemilineage, .k$n, signif(.k$md, 2))),
             "figures/figure_1/links/soma_dcv_hemilineage_top_combined_stats.txt")
  message("combined: ", res_c$n_avail, " hemilineages with n >= ", N_MIN)
  print(res_c$keep %>% arrange(desc(md)) %>% head(6))
}


if (sys.nframe() == 0 || identical(environment(), globalenv())) {
  # Only auto-run when executed via Rscript, not when sourced interactively
}
main()
