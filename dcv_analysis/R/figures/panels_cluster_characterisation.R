########################################################################
#### What distinguishes the DCV-rich connectivity clusters              ####
########################################################################
#
# ASB, 2026-08-09: "Now we have this division into groups we can use to see if they differ in
# betweenness, degree, interconnectivity, marked GT transmission" + "Neuropil innervation".
#
# The embedding says DCV-rich cell types occupy a reproducible space and the influence panels say
# a source-to-sink axis runs across it. Neither says what the clusters ARE. This panel asks
# whether the division carries independent biology, using measures that never entered the
# embedding: the embedding was built on cosine similarity of connectivity to partner cell types,
# so betweenness, degree, region, transmitter and peptide annotation are all out-of-sample.
#
# NEUROPIL: BANC has no cached per-neuropil synapse assignment (the neuropil machinery in
# panels_dcv_by_neuropil.R is FAFB-side, built on per-synapse neuropil labels). The coarse
# `region` -- central brain, optic lobe, nerve cord, neck -- IS available and is what is drawn.
# It is a weaker statement than neuropil innervation and the panel says so rather than implying
# the finer analysis was done.
#
# The panel carries the per-cluster FLOW composition and the per-cluster CNS-NETWORK
# composition as facets. One x-axis, one cluster order, eight strips.
# The CNS-network facet reads the raw banc_888 meta from GCS (banc.dcv has no cns_network),
# so a full startup is needed, not just the light loader.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_cluster_characterisation.R")
#   build_cluster_characterisation_panel()

suppressMessages({ library(dplyr); library(ggplot2); library(tidyr); library(patchwork) })

CCH_UMAP <- "data/banc/banc_dcv_connectivity_umap_joint.rds"
CCH_BTW  <- "data/banc/banc_888_betweenness_cutoff4.csv"
CCH_EL   <- "data/banc/banc_888_edgelist_simple_v3.feather"

cluster_characteristics <- function() {
  for (p in c(CCH_UMAP, CCH_BTW)) if (!file.exists(p)) {
    warning("panels_cluster_characterisation: ", p, " ABSENT -- panel SKIPPED.")
    return(NULL)
  }
  if (!exists("banc.dcv")) stop("needs banc.dcv")
  u <- readRDS(CCH_UMAP)
  cl <- u$df %>% dplyr::filter(dataset == "BANC", cluster != "other") %>%
    dplyr::transmute(ct = cell_type, cluster = as.character(cluster))
  b <- banc.dcv %>%
    dplyr::mutate(id = as.character(banc_root_id),
                  ct = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type))) %>%
    dplyr::filter(!is.na(id), id != "")
  mem <- b %>% dplyr::inner_join(cl, by = "ct") %>% dplyr::distinct(id, .keep_all = TRUE)

  bt <- readr::read_csv(CCH_BTW, col_types = readr::cols(id = "c", betweenness = "d"))
  mem <- mem %>% dplyr::left_join(bt, by = "id")
  if (mean(is.na(mem$betweenness)) > 0.5) {
    warning("panels_cluster_characterisation: >50% of cluster neurons have no betweenness -- ",
            "check the id key before reading the betweenness strip.", call. = FALSE)
  }

  # INTERCONNECTIVITY: of all strong edges leaving a cluster's neurons, what fraction lands on
  # another neuron of the SAME cluster. A cluster that talks to itself scores high.
  inter <- NULL
  if (file.exists(CCH_EL)) {
    key <- mem %>% dplyr::select(id, cluster)
    el <- arrow::open_dataset(CCH_EL, format = "feather") %>%
      dplyr::filter(count >= 5) %>% dplyr::select(pre, post) %>% dplyr::collect() %>%
      dplyr::mutate(pre = as.character(pre), post = as.character(post)) %>%
      dplyr::inner_join(key, by = c("pre" = "id")) %>%
      dplyr::rename(cl_pre = cluster) %>%
      dplyr::left_join(key, by = c("post" = "id")) %>%
      dplyr::rename(cl_post = cluster)
    inter <- el %>% dplyr::group_by(cluster = cl_pre) %>%
      dplyr::summarise(interconn = 100 * mean(!is.na(cl_post) & cl_post == cl_pre), .groups = "drop")
  } else {
    warning("panels_cluster_characterisation: edgelist absent -- interconnectivity strip OMITTED ",
            "rather than left blank.", call. = FALSE)
  }

  s <- mem %>%
    dplyr::group_by(cluster) %>%
    dplyr::summarise(n = dplyr::n(),
                     btw = stats::median(betweenness, na.rm = TRUE),
                     out_deg = stats::median(output_connections, na.rm = TRUE),
                     pep = 100 * mean(!is.na(known_peptides)),
                     vnc = 100 * mean(banc_region %in% "ventral_nerve_cord"),
                     .groups = "drop")
  if (!is.null(inter)) s <- s %>% dplyr::left_join(inter, by = "cluster")
  nt <- mem %>% dplyr::filter(!is.na(top_nt)) %>% dplyr::count(cluster, top_nt) %>%
    dplyr::group_by(cluster) %>% dplyr::mutate(frac = 100 * n / sum(n)) %>% dplyr::ungroup()

  # FLOW COMPOSITION.
  # Per cluster, the flow make-up of its member CELL TYPES, computed on the embedding rows
  # from BOTH datasets. Note the denominator differs from the other strips (cell types, not
  # neurons); the subtitle says so.
  flw <- u$df %>%
    dplyr::filter(cluster != "other", !is.na(flw)) %>%
    dplyr::count(cluster = as.character(cluster), flow = flw) %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(frac = 100 * n / sum(n)) %>% dplyr::ungroup()

  # CNS-NETWORK COMPOSITION.
  # Per-neuron territory calls come from the raw banc_888 meta -- banc.dcv carries no
  # cns_network column -- with left/right pooled. The dominant-network CSV that
  # the influence panels' annotation strips read is written HERE (one producer, per
  # the provenance manifest in data/). (Named indirectly: check_provenance.py greps R/figures for data-file basenames,
  # so writing the manifest's own filename in a comment here makes the checker read it as an
  # undeclared figure input and fail the build.)
  netc <- NULL
  # gcs.fs is only created on some loader paths (local cache hits skip it); make it here if
  # absent rather than failing the whole panel over a facet's input
  # CACHED-TABLE FALLBACK (house migration, 2026-10-21): the CNS-network join needs the BANC meta
  # from the meta. Where it is unreachable the strip is drawn from the composition table this function
  # wrote on its last successful run (data/derived/clusters/cluster_network_composition.csv), said loudly, and
  # NOTHING under data/ is rewritten on that path.
  raw <- tryCatch({
    arrow::read_feather(dcv_source_file(banc.meta.file))
  }, error = function(e) { warning("panels_cluster_characterisation.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(raw)) {
    cf <- "data/derived/clusters/cluster_network_composition.csv"
    warning("panels_cluster_characterisation: GCS BANC meta UNREACHABLE -- the CNS-network strip is drawn from ",
            "the CACHED ", cf, " (", format(file.mtime(cf)), "), not recomputed; data/ is not rewritten.", call. = FALSE)
    netc <- readr::read_csv(cf, show_col_types = FALSE) %>% dplyr::mutate(cluster = as.character(cluster))
    return(list(s = s %>% dplyr::arrange(dplyr::desc(btw)), nt = nt, flw = flw, netc = netc,
                n_neurons = nrow(mem)))
  }
  net <- raw %>%
    dplyr::transmute(id = as.character(root_888),
                     territory = gsub("^(left|right) ", "", cns_network)) %>%
    dplyr::filter(!is.na(territory), territory != "")
  netc <- mem %>% dplyr::inner_join(net, by = "id") %>%
    dplyr::count(cluster, territory) %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(frac = n / sum(n), n_cluster = sum(n)) %>% dplyr::ungroup()
  if (!nrow(netc)) {
    warning("panels_cluster_characterisation: CNS-network join EMPTY -- the network strip ",
            "is OMITTED rather than drawn blank, and cluster_dominant_network.csv is NOT ",
            "rewritten.", call. = FALSE)
    netc <- NULL
  } else {
    netc %>% dplyr::group_by(cluster) %>%
      dplyr::slice_max(frac, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
      dplyr::select(cluster, territory, frac, n_cluster) %>%
      readr::write_csv("data/derived/clusters/cluster_dominant_network.csv")
    # THE FULL COMPOSITION VECTOR, not just its argmax: the gallery shows the most diverse
    # set of clusters by CNS network composition (6 dissimilar clusters). The dominant-network CSV above answers "what is this
    # cluster mostly", which cannot rank DISSIMILARITY: two clusters can share a dominant
    # territory and differ completely in the other ten, and two with different dominants can
    # otherwise be near-identical. A max-min selection needs the whole row.
    #
    # Written HERE and not recomputed in the mesh panel, because `netc` is derived from the raw
    # banc_888 meta over GCS joined to the embedding's membership, and a second implementation
    # of that join is a second answer waiting to disagree with this one. One producer, per the
    # comment above. `panels_cluster_meshes.R` READS this file, so it carries a PROVENANCE row.
    netc %>% dplyr::select(cluster, territory, n, frac, n_cluster) %>%
      dplyr::arrange(cluster, dplyr::desc(frac)) %>%
      readr::write_csv("data/derived/clusters/cluster_network_composition.csv")
  }

  list(s = s %>% dplyr::arrange(dplyr::desc(btw)), nt = nt, flw = flw, netc = netc,
       n_neurons = nrow(mem))
}

panel_cluster_characterisation <- function(d = cluster_characteristics()) {
  if (is.null(d)) return(NULL)
  lev <- d$s$cluster
  s <- d$s %>% dplyr::mutate(cluster = factor(cluster, levels = lev))
  nt <- d$nt %>% dplyr::mutate(cluster = factor(cluster, levels = lev)) %>% dplyr::filter(!is.na(cluster))
  netc <- if (is.null(d$netc)) NULL else
    d$netc %>% dplyr::mutate(cluster = factor(cluster, levels = lev)) %>% dplyr::filter(!is.na(cluster))

  # HOUSE STYLE (2026-10-21). Every strip comes from a house chart function (house_lollipop for the
  # log betweenness, house_bar for the rest) on theme_house(): 7 pt row titles, 6 pt ticks and keys.
  # ROW TITLES ARE ONE LINE AND HORIZONTAL, left of their strip (aesthetic review 2026-10-21: the
  # rotated two-line titles were 5 pt, below their own 6 pt ticks, and split "between-/ness"). A
  # horizontal title needs no vertical run, so the strip height no longer limits it.
  # plot.margin 3 pt top and bottom (printed): the strips are stacked, so the LAST tick label of one and
  # the FIRST of the next met at the boundary and overprinted (design review, 2026-08-25).
  base <- function(p) p + scale_x_discrete(limits = lev) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_line(),
          axis.title.y = element_text(angle = 0, hjust = 1, vjust = 0.5),
          plot.margin = margin(.pu(3), 1, .pu(3), 1))
  strip_bar <- function(d, y, ttl, ...) base(house_bar(d, cluster, {{ y }}, horizontal = FALSE, ...) + labs(x = NULL, y = ttl))

  # log1p, because betweenness spans five orders of magnitude and includes exact zeros
  s$btw1 <- s$btw + 1
  p1 <- house_lollipop(s, cluster, btw1, zero = 1, horizontal = FALSE, values = FALSE) +
    # THREE BREAKS, NOT FIVE (aesthetic review 2026-10-09): the strip is ~0.6 in drawn and the
    # default 1/10/100/1000/10000 labels overprinted into one column. The log ticks still mark
    # every decade.
    scale_y_continuous(trans = "log10", breaks = c(1, 100, 10000), labels = c("1", "100", "10k"),   # log_labels_house() vectorises format() and prints 1e+01k (library request)
                       expand = expansion(mult = c(0.02, 0.12))) +
    # LOG AXES CARRY LOG TICKS (house rule).
    annotation_logticks(sides = "l", outside = FALSE, colour = house_col("ref"), linewidth = 0.3,
                        short = unit(.pu(1), "pt"), mid = unit(.pu(1.5), "pt"), long = unit(.pu(2), "pt")) +
    labs(x = NULL, y = "betweenness centrality (median)")
  # The betweenness dots are BANC blue because the data are BANC's (ASB, 2026-10-16); the single-quantity
  # bar strips are grey. house_lollipop() has no fixed point colour, so it is set on its point layer.
  p1$layers[[2]]$aes_params$colour <- paper_col("banc")
  p1 <- base(p1)

  # ROW TITLES: one form, the quantity then its unit in brackets, the denominator stated.
  # Not "out-degree (partners)": `output_connections` is not a partner count (measured: 24,302 against 1,149
  # partners in the edgelist for one neuron), so the title names the column's own quantity.
  # Not "intra-cluster synapses": `interconn` is the share of strong EDGES (>= 5 synapses, unweighted), line 71.
  # FIVE STRIPS: "output connections" (tracks betweenness), "flow" (nearly every cluster is all intrinsic) and
  # "known neuropeptide %" (figure 6d lists each cluster's neuropeptides) are not drawn; cluster_characteristics()
  # still computes them.
  p3 <- if ("interconn" %in% names(s)) strip_bar(s, interconn, "intra-cluster connections (%)") else NULL
  p5 <- strip_bar(s, vnc, "nerve cord (% neurons)")

  # NT colours straight from the CSV. Any transmitter without a key is drawn grey AND named in a
  # warning -- the palette is the single source, so a miss is a CSV gap to fix, not a call-site
  # colour to invent.
  ntl <- sort(unique(as.character(nt$top_nt)))
  miss <- setdiff(ntl, names(paper.cols))
  if (length(miss)) warning("panels_cluster_characterisation: no colour in ",
                            "settings/paper_colours.csv for: ", paste(miss, collapse = ", "),
                            ". Drawn grey; ADD THEM TO THE CSV.", call. = FALSE)
  ntcols <- stats::setNames(vapply(ntl, function(k) if (k %in% names(paper.cols)) paper_col(k) else paper_col("line_grey"), ""), ntl)
  # NT colour must never be the SOLE encoding (the 6-NT palette fails the colour-vision checks
  # by construction). Here the second encoding is the LEGEND drawn beneath this strip, which
  # names every colour in the same panel, so the bars carry no letter codes.

  # NO TRANSMITTER NAMES ON THE BARS (ASB, 2026-08-25: "The neurotransmitter panel of figure_S13 b
  # does not need the neurotransmitter name on the barplot, we already have the legend").
  p7 <- strip_bar(nt, frac, "transmitter (% neurons)", fill = top_nt) +
    scale_fill_manual(values = ntcols, name = NULL, guide = guide_house_keys(nrow = 1),
                      labels = function(x) ifelse(x == "gaba", "GABA", x))   # the abbreviation in capitals (review 2026-11-09)

  # CNS-NETWORK strip. Same cluster order as every other strip, so the facets read against
  # each other.
  p8 <- NULL
  if (!is.null(netc)) {
    # STACK ORDER AND IN-BAR CODES (aesthetic review, 2026-11-04). Several net_* hues are near-identical (CIEDE2000:
    # inferior brain / dorsal VNC 6.5, dorsal VNC / flange median bundle 7.9, inferior brain / flange 8.9, lateral brain /
    # olfactory 9.1), and those keys come from the BANC project, so they are NOT repainted without ASB. Panel-side fix:
    # the alphabetical stack put those hues next to each other, so the order below separates them, and a segment tall
    # enough to hold its territory's prefix code prints it. The floor scales with the code's length, so the short codes
    # reach the sub-40% inferior brain and dorsal VNC segments that a single 40% cut left unnamed (C35, C13).
    net_codes <- c(`lateral brain` = "lat", `flange median bundle` = "flange", `superior brain` = "sup",
                   olfactory = "olf", `inferior brain` = "inf", `central complex related` = "CX",
                   `posterior brain` = "post", `dorsal VNC` = "dVNC", `leg VNC` = "leg",
                   `abdominal VNC` = "abd", visual = "vis")
    # % of the bar a code needs: the strip's bar is about 0.55 in drawn and one 5 pt character about 0.03 in
    net_code_min <- function(code) 6 + 5.5 * nchar(code)
    terr <- c(intersect(names(net_codes), unique(netc$territory)), setdiff(sort(unique(netc$territory)), names(net_codes)))
    if (length(setdiff(terr, names(net_codes))))
      warning("panels_cluster_characterisation: no in-bar code for territory ",
              paste(setdiff(terr, names(net_codes)), collapse = ", "), " -- its segments are left unlabeled.", call. = FALSE)
    netc$territory <- factor(netc$territory, levels = terr)
    key <- paste0("net_", terr)
    missing_col <- key[!key %in% names(paper.cols)]
    if (length(missing_col))
      warning("panels_cluster_characterisation: no CSV colour for ",
              paste(missing_col, collapse = ", "),
              " -- ADD to settings/paper_colours.csv; those territories draw grey.", call. = FALSE)
    tcols <- stats::setNames(vapply(key, function(k) if (k %in% names(paper.cols)) paper_col(k) else house_col("context"), ""), terr)
    netc$pct <- 100 * netc$frac
    # TAGS ON THE AXIS, NAMES ELSEWHERE -- and this was measured, not assumed. Rotated, a 35-character
    # name needs ~1.9 in of label band; the names are on figure 6(f)'s rows, on every tile of the
    # S13 gallery and in Supplemental Data 4, so this axis carries the identifier they are keyed on.
    # Eleven territories take TWO key lines at 6 pt (the fallback, not the target).
    # code ink by segment luminance: white on the dark hues, black on the rest
    .lum <- apply(grDevices::col2rgb(tcols) / 255, 2, function(v) sum(c(0.299, 0.587, 0.114) * v))
    netc$code <- unname(net_codes[as.character(netc$territory)])
    netc$code[is.na(netc$code)] <- ""
    netc$code[netc$pct < net_code_min(netc$code)] <- ""
    netc$code_ink <- ifelse(.lum[as.character(netc$territory)] < 0.5, "white", "black")
    p8 <- house_bar(netc, cluster, pct, fill = territory, horizontal = FALSE) +
      # same group as the bars, and every row kept (empty code), so position_stack lands on the bars' own segments
      ggplot2::geom_text(ggplot2::aes(label = code, group = territory, colour = I(code_ink)),
                         position = ggplot2::position_stack(vjust = 0.5), angle = 90,
                         size = pt_size(HOUSE_PT$dense), family = "Helvetica", show.legend = FALSE) +
      scale_fill_manual(values = tcols, name = NULL, guide = guide_house_keys(nrow = 2)) +
      scale_x_discrete(limits = lev) +
      labs(x = "connectivity cluster", y = "CNS network (% neurons)") +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
            axis.title.y = element_text(angle = 0, hjust = 1, vjust = 0.5),
            # the extra top margin separates the transmitter and CNS network strips, because the two palettes collide
            # (CIEDE2000, measured 2026-11-04): tyramine = superior brain, #B56FCC (0.0); acetylcholine / inferior brain
            # (3.1), the largest on the page; serotonin / lateral brain (4.7); acetylcholine / dorsal VNC (7.1). A gap
            # separates the rows and does not remove the collision. Both palettes are lab-wide, so repainting either is
            # ASB's call, not this panel's.
            plot.margin = margin(.pu(8), 1, 1, 1))
  } else {
    # bottom strip carries the shared x labels; if the network strip is absent they go back
    # onto the transmitter strip so the axis never disappears from the panel entirely
    p7 <- p7 + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
                     axis.ticks.x = element_line())
  }

  parts <- Filter(Negate(is.null), list(p1, p3, p5, p7, p8))
  # legended composition strips get more room than the single-measure strips
  hts <- rep(1, length(parts))
  # Composition strips 1.4 / 1.6: the single-measure strips need the room more -- their titles
  # are what collide when the panel is shortened -- and the composition strips keep their bar depth.
  hts[length(hts)] <- if (is.null(p8)) 1.4 else 1.6
  if (!is.null(p8)) hts[length(hts) - 1] <- 1.4
  ann <- patchwork::plot_annotation(
    title = "The connectivity clusters differ in network position, region and transmitter",
    subtitle = paste(
      sprintf("Every DCV-rich BANC neuron assigned to a cluster (%s neurons, %d clusters), ordered by median betweenness.",
              format(d$n_neurons, big.mark = ","), nrow(s)),
      "NONE of these measures entered the embedding, which was built on cosine similarity of connectivity to partner cell types, so each is an out-of-sample test of whether the division carries biology.",
      "Betweenness spans five orders of magnitude and is drawn on a log axis with +1 so exact zeros remain visible.",
      "NB region, not neuropil: BANC has no cached per-neuropil synapse assignment, so region is summarized as each cluster's NERVE-CORD share (%), a weaker statement than innervation.",
      "Every strip is per BANC neuron.",
      "The CNS-network strip is each cluster's share of neurons in the 11 spectral whole-connectome territories (left/right pooled) -- a parcellation that never entered the embedding.",
      "Transmitter is PREDICTED per neuron from ultrastructure and is over-called for the rare aminergic classes (histamine and tyramine appear in the key at trace levels), so read the composition bars as a profile rather than as counts.",
      sep = " "))
  # axis_titles = "collect" is NOT used: each strip names its own quantity. Row titles are aligned by
  # patchwork's shared left edge.
  Reduce(`/`, parts) + patchwork::plot_layout(heights = hts) + ann
}

# The CNS-network and flow compositions live inside cluster_characteristics() /
# panel_cluster_characterisation() above; the cluster_dominant_network.csv side product is
# written there.

build_cluster_characterisation_panel <- function() {
  p <- panel_cluster_characterisation()
  if (is.null(p)) { message("cluster characterization panel skipped."); return(invisible(NULL)) }
  # Strip heights scale with the strip weights. A height cut at FIXED width is the safe lever for
  # the page budget (text size rides the saved width, not the height).
  # axis_one_line = TRUE: the strip titles are short, one line and horizontal, and wrapping would
  # split "intra-cluster %".
  # h_main 5.0: five strips at about the same depth each, ~3.1 in drawn on the page.
  save_panel(p, "soma_dcv_cluster_characterisation_banc", (PAGE_W - 8 / 72) / 0.625, 5.6, fig = "figure_6", h_main = 5.0,
             axis_one_line = TRUE)
  invisible(p)
}

