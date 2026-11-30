# panels_vc_andn_sharing.R -- figure 5: visceral/circulatory (VC) cell types share their ascending and
# descending inputs (ASB, 2026-10-16: "promote a version of S19 d ... make clear that VCs are often linked to
# the same ANs/DNs"; all VC types).
#
# Reads data/derived/connectivity/nsc_andn_connectivity.csv (python/connectivity/nsc_andn_connectivity.py; AN/DN -> VC connections of >= 5
# synapses, share of the TARGET's total input), the same table as S17(d)'s panel_en_nsc_andn_share().
#
# The panel is a matrix: rows are AN/DN CELL types that supply >= MIN_SHARE of the input of >= MIN_VC VC
# types, ordered by how many they supply; columns are every VC type in the table, brain and cord apart, ordered
# by total AN/DN share; fill is the row's share of the column's input. The strip above gives each VC type's
# total AN/DN share, ascending and descending stacked (S17(d)'s quantity). Row labels carry the number of VC
# types the row supplies. Connectivity types (`_` + one lower-case letter) are pooled into their cell type,
# so ANXXX202_b reads ANXXX202. Row names in bold are DCV-RICH types (median soma DCV density above
# the BANC threshold), the paper-wide meaning of bold; the vignette types of figure 4h-j are named in the legend.
#
#   source("R/startup/startup.R"); source("R/figures/panels_vc_andn_sharing.R"); build_vc_andn_sharing()

VC_ANDN_SRC   <- "data/derived/connectivity/nsc_andn_connectivity.csv"
VC_MIN_SHARE  <- 0.02                                    # a row must supply >= 2% of the input ...
VC_MIN_VC     <- 3                                       # ... of >= 3 VC types (20 rows; they carry a median
                                                         # 90% of a VC type's AN/DN input; >= 2 gave 29 rows,
                                                         # 95%, and did not fit figure 5's page budget)
VC_VIGNETTES  <- c("AN05B096", "ANXXX202", "DNp58")      # figure 5l-n
VC_SLOT_IN    <- 64 / 96 * 6.85 - 8 / 72                 # 64/96 less the 8 pt letter gutter (ASB: "economise on space
                                                         # a bit"; the AN/DN/VC render beside it takes 32/96 so it fills the taller row)

.vc_cell_type <- function(x) sub("_[a-z]$", "", x)

vc_andn_sharing_data <- function(min_share = VC_MIN_SHARE, min_vc = VC_MIN_VC) {
  if (!file.exists(VC_ANDN_SRC))
    stop("vc_andn_sharing_data(): ", VC_ANDN_SRC, " ABSENT -- build it with python3 python/connectivity/nsc_andn_connectivity.py",
         call. = FALSE)
  d <- readr::read_csv(VC_ANDN_SRC, show_col_types = FALSE, progress = FALSE)
  pooled <- sum(d$pre_cell_type != .vc_cell_type(d$pre_cell_type))
  if (pooled) message(sprintf("  vc_andn_sharing: %d connectivity-type rows pooled into their cell type", pooled))
  d <- d |>
    dplyr::mutate(pre = .vc_cell_type(pre_cell_type)) |>
    dplyr::group_by(pre, pre_super_class, post_cell_type, target_ganglion) |>
    dplyr::summarise(share = sum(share_of_target_input), .groups = "drop")
  cls <- dplyr::distinct(d, pre, pre_super_class)
  if (any(duplicated(cls$pre))) stop("vc_andn_sharing_data(): a pooled AN/DN type has two super classes")

  vc <- d |>
    dplyr::group_by(post_cell_type, target_ganglion, pre_super_class) |>
    dplyr::summarise(share = sum(share), .groups = "drop")
  vc_tot <- vc |> dplyr::group_by(post_cell_type, target_ganglion) |>
    dplyr::summarise(tot = sum(share), .groups = "drop") |>
    dplyr::arrange(target_ganglion, dplyr::desc(tot))

  rows <- d |> dplyr::filter(share >= min_share) |>
    dplyr::count(pre, name = "n_vc") |>
    dplyr::filter(n_vc >= min_vc) |>
    dplyr::left_join(cls, by = "pre") |>
    dplyr::arrange(dplyr::desc(n_vc), pre)
  if (!nrow(rows)) stop("vc_andn_sharing_data(): no AN/DN type supplies two VC types at min_share = ", min_share)
  miss <- setdiff(VC_VIGNETTES, d$pre)
  if (length(miss)) warning("vc_andn_sharing: vignette type(s) absent from the table: ", paste(miss, collapse = ", "),
                            call. = FALSE)

  # DCV-rich AN/DN types (bold rows): the paper's type-level call on BANC soma DCV, connectivity types pooled
  rich <- character()
  if (exists("banc.dcv") && file.exists("data/thresholds/peptidergic_threshold.rds")) {
    .rc <- dcv_rich_cut("banc"); thr <- .rc$cut; .dc <- .rc$col   # soma NP-DCV density
    rich <- banc.dcv |>
      dplyr::filter(!is.na(cell_type), !is.na(.data[[.dc]]), .data[[.dc]] > 0) |>
      dplyr::mutate(ct = .vc_cell_type(cell_type)) |>
      dplyr::group_by(ct) |> dplyr::summarise(med = stats::median(.data[[.dc]]), .groups = "drop") |>
      dplyr::filter(med > thr) |> dplyr::pull(ct)
  } else warning("vc_andn_sharing: banc.dcv or the threshold RDS is absent -- FELL BACK FROM bolding DCV-rich ",
                 "rows TO no bold row at all", call. = FALSE)
  # KNOWN NEUROPEPTIDES per AN/DN type (ASB 2026-11-09: "if peptides known add in brackets"): the union over the type's
  # neurons of banc.dcv$known_peptides (the curated literature map, ported via fafb_cell_type / nerve-cord ground truth),
  # connectivity types pooled as the rows are; FlyBase symbols via np_symbol().
  peps <- stats::setNames(character(), character())
  if (exists("banc.dcv") && "known_peptides" %in% names(banc.dcv)) {
    kp <- banc.dcv |> dplyr::filter(!is.na(cell_type), !is.na(known_peptides), nzchar(known_peptides)) |>
      dplyr::mutate(ct = .vc_cell_type(cell_type)) |> dplyr::filter(ct %in% rows$pre)
    if (nrow(kp)) {
      kp <- split(kp$known_peptides, kp$ct)
      peps <- vapply(kp, function(v) paste(sort(unique(np_symbol(trimws(unlist(strsplit(v, ",")))))), collapse = ", "), "")
    }
  } else warning("vc_andn_sharing: banc.dcv$known_peptides absent -- FELL BACK FROM peptide brackets TO none", call. = FALSE)
  message("  vc_andn_sharing: rows with known neuropeptides: ", paste(sprintf("%s (%s)", names(peps), peps), collapse = "; "))
  carried <- d |> dplyr::group_by(post_cell_type) |>
    dplyr::summarise(f = sum(share[pre %in% rows$pre]) / sum(share), .groups = "drop")
  message("  vc_andn_sharing: DCV-rich (bold) rows: ", paste(intersect(rows$pre, rich), collapse = ", "))
  message("  vc_andn_sharing: DCV-rich (bold) columns: ",
          paste(intersect(vc_tot$post_cell_type[.vc_cell_type(vc_tot$post_cell_type) %in% rich], vc_tot$post_cell_type), collapse = ", "))
  list(d = d, vc = vc, vc_tot = vc_tot, rows = rows, min_share = min_share, min_vc = min_vc, rich = rich, peps = peps,
       carried_median = stats::median(carried$f),
       n_vc = nrow(vc_tot), n_andn = dplyr::n_distinct(d$pre[d$share >= min_share]))
}

panel_vc_andn_sharing <- function(x = vc_andn_sharing_data()) {
  col_lv <- x$vc_tot$post_cell_type
  gang   <- c(brain = "brain", cord = "nerve cord")
  # NO COUNTS ON THE PANEL (ASB 2026-11-09 panel rule): the facet titles are the ganglion alone and the row names the
  # cell type alone; the row order already ranks by the number of VC types supplied, and both counts go to the stats
  # sidecar (build_vc_andn_sharing) and the legend.
  strip_lab <- function(g) unname(gang[g])
  row_lab <- x$rows$pre
  row_lv  <- rev(row_lab)
  # BOLD = DCV-RICH, not "drawn in h-j" (aesthetic review 2026-11-04: DNp58, bold as a vignette type, is a
  # low-percentile node in (j), so the old bold told the reader the opposite of the paper's convention). The
  # call is the paper's: a cell type is DCV-rich when the median soma DCV density of its neurons (connectivity
  # types pooled, as the rows are) exceeds the BANC threshold read from data/thresholds/peptidergic_threshold.rds.
  face    <- ifelse(rev(x$rows$pre) %in% x$rich, "bold", "plain")
  # ROW LABELS ARE INK; the AN/DN cue is the square beside each name and the strip above, both in
  # the super-class hues from the palette (ASB, 2026-10-16: restore category colours -- the
  # morning's two greys were reverted the same day). The name prefix carries AN/DN too.
  sc_cols <- c(ascending = unname(paper.cols[["ascending"]]),
               descending = unname(paper.cols[["descending"]]))
  # THE CUE IS A COLUMN OF ITS OWN, the first one of the brain block, so it sits beside the row
  # names and is blank in the strip above. A separate left-hand plot was the obvious build and is
  # wrong: patchwork aligns the strip's y-axis gutter with the matrix's, which opens a gap.
  cue_col <- " "
  col_lv  <- c(cue_col, col_lv)
  cue <- data.frame(col = factor(cue_col, levels = col_lv),
                    row = factor(row_lab, levels = row_lv),
                    g   = factor(strip_lab("brain"), levels = strip_lab(c("brain", "cord"))),
                    src = factor(x$rows$pre_super_class, levels = c("ascending", "descending")))

  tiles <- x$d |>
    dplyr::inner_join(x$rows, by = c("pre", "pre_super_class")) |>
    dplyr::mutate(row = factor(pre, levels = row_lv),
                  col = factor(post_cell_type, levels = col_lv),
                  g   = factor(strip_lab(target_ganglion), levels = strip_lab(c("brain", "cord"))))
  bars <- x$vc |>
    dplyr::mutate(col = factor(post_cell_type, levels = col_lv),
                  g   = factor(strip_lab(target_ganglion), levels = strip_lab(c("brain", "cord"))),
                  src = factor(pre_super_class, levels = c("ascending", "descending")))

  blank_x <- ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  # LIMITS IN col_lv ORDER, per facet: without this the free-x scale appended the cue column at
  # the END of the brain block, between the two ganglia, not beside the row names.
  x_in_order <- ggplot2::scale_x_discrete(limits = function(l) intersect(col_lv, l))
  # COLUMN NAMES FOLLOW THE SAME BOLD RULE AS THE ROWS (aesthetic review 2026-11-04: no VC column was bold, though
  # many neurosecretory types are DCV-rich). The facets give each ganglion its own x axis, so a face vector in
  # element_text cannot address a column; the labels are plotmath, bold() for a DCV-rich type (connectivity types
  # pooled, as for the rows).
  col_labels <- function(l) as.expression(lapply(l, function(s)
    if (.vc_cell_type(s) %in% x$rich) bquote(bold(.(s))) else bquote(.(s))))
  x_in_order_lab <- ggplot2::scale_x_discrete(limits = function(l) intersect(col_lv, l), labels = col_labels)
  top <- ggplot2::ggplot(bars, ggplot2::aes(col, share, fill = src)) +
    ggplot2::geom_col(width = 0.85) +
    ggplot2::geom_blank(data = cue, ggplot2::aes(col, 0), inherit.aes = FALSE) +
    ggplot2::facet_grid(~ g, scales = "free_x", space = "free_x") +
    x_in_order +
    ggplot2::scale_fill_manual(values = sc_cols, name = NULL, guide = guide_house_keys()) +
    # 0 / 50 / 100%: the share cannot pass 100%, and the bars reach ~95% (aesthetic review 2026-10-21)
    # "(%)" in the title and bare ticks (style spec 2026-11-09: not both)
    ggplot2::scale_y_continuous(labels = function(b) 100 * b, breaks = c(0, 0.5, 1), limits = c(0, 1),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::labs(x = NULL, y = "AN + DN share of input (%)") +   # units in brackets (ASB 2026-11-01)
    theme_house(legend = "inside") + blank_x +
    ggplot2::theme(legend.position.inside = c(0.995, 1.0), legend.justification = c(1, 0),
                   # house strips (7 pt bold, left; style spec 2026-11-09), no longer plain: bold type names are
                   # set at 6 / 5 pt, so the 7 pt ganglion strip does not read as one of them
                   panel.spacing.x = grid::unit(.pu(4), "pt"),
                   plot.margin = ggplot2::margin(2, 2, 0, 2))
  # HOUSE STYLE (2026-10-21): the matrix is house_heatmap() (tiles, dense 5 pt names, no axis furniture); the builder
  # adds the facets, the AN/DN cue column and the one sequential ramp.
  heat <- house_heatmap(tiles, col, row, share, scale = "none", cells = FALSE, dense = TRUE, tile_border = "white") +
    ggplot2::facet_grid(~ g, scales = "free_x", space = "free_x") +
    x_in_order_lab +
    # row names: the cell type, then its known neuropeptides in brackets (bold = DCV-rich, set on axis.text.y below)
    ggplot2::scale_y_discrete(labels = function(l) ifelse(l %in% names(x$peps), sprintf("%s (%s)", l, x$peps[l]), l)) +
    # every VC column in its own ganglion, fed or not, so the columns line up with the bars above
    ggplot2::geom_blank(data = dplyr::distinct(bars, col, g), ggplot2::aes(col, factor(row_lv[1], levels = row_lv)),
                        inherit.aes = FALSE) +
    ggplot2::geom_point(data = cue, ggplot2::aes(col, row, colour = src), inherit.aes = FALSE,
                        shape = 15, size = 2.1, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = sc_cols, guide = "none") +
    scale_fill_paper_seq(trans = "sqrt", limits = c(0, NA),
                         breaks = c(0.05, 0.25, 0.75), labels = scales::percent_format(accuracy = 1),
                         name = "share of input", guide = guide_house_bar()) +   # house 0.6 in bar, title left (style spec 2026-11-09)
    ggplot2::labs(x = "visceral / circulatory cell types", y = NULL) +
    # COLUMN NAMES ON (ASB 2026-10-16: "Can we get cell type labels in 5g, even if they are small?"), at the house
    # dense size (5 pt printed); the 52-column pitch at full width is ~8 pt, so they clear.
    # ROW AND COLUMN NAMES AT 5.5 pt printed (aesthetic review 2026-11-04: at the 5 pt dense size they drew smaller
    # than the axis text of b, c and f on this MAIN page). 6 pt was tried and the 20 row names overprinted each
    # other; the panel was given height (h 4.8 -> 5.2, from the band under figure 4 d/e) for the 5.5 pt rows.
    ggplot2::theme(plot.margin = ggplot2::margin(4, 2, 7, 2),
                   # 6 pt rows (5.5 pt is off the 5/6/7 ladder): h 5.7 takes the height from figure 4's unused space
                   axis.text.y = suppressWarnings(ggplot2::element_text(face = face, size = pt_theme(HOUSE_PT$text))),
                   # 5 pt columns: at 34/48 of the page the 52-column pitch is ~5.4 pt
                   axis.text.x = ggplot2::element_text(size = pt_theme(5), angle = 90, hjust = 1, vjust = 0.5),
                   strip.text = ggplot2::element_blank(),
                   panel.spacing.x = grid::unit(.pu(4), "pt"),
                   # THE COLORBAR SITS BESIDE THE AXIS TITLE, bottom right (2026-11-04), not on a line of its
                   # own under it: figure 4 needed that line's height for the vignette key (Wei-Chung Lee's Doc
                   # comment on 4h-j). The inside y is below the panel, past the rotated cord names, which end
                   # short of the longest brain names; the corner under the row names was tried first and is
                   # too narrow for the bar (it clipped at the canvas edge).
                   # BELOW THE PLOT, left, title left since the 2026-11-09 style pass (house colour bar); the page
                   # has the line's height now
                   legend.position = "bottom", legend.justification = "left", legend.direction = "horizontal",
                   legend.title.position = "left")   # bottom margin 7 pt keeps the key's tick labels inside the canvas edge

  # bars 0.8: the 20 rows need the pitch
  p <- patchwork::wrap_plots(top, heat, ncol = 1, heights = c(0.75, 4.85)) +
    patchwork::plot_annotation(
      title = "Visceral/circulatory cell types share their ascending and descending inputs",
      subtitle = sprintf(paste(
        "Rows: the %d AN/DN cell types supplying at least %.0f%% of the input of %d or more of the %d VC types",
        "together they carry a median %.0f%% of a VC type's AN/DN input.",
        "Columns: every VC type, by total AN/DN share. Fill, share of the column's input synapses (connections",
        ">= 5 synapses). Bold, DCV-rich types. The types drawn in (h-j) are %s."),
        nrow(x$rows), 100 * x$min_share, x$min_vc, x$n_vc, 100 * x$carried_median,
        paste(intersect(VC_VIGNETTES, x$rows$pre), collapse = ", ")))
  p
}

build_vc_andn_sharing <- function(w = VC_SLOT_IN / 0.625, h = 5.7) {   # 5.7: figure 4 had 2.35 in unused; 6 pt row names; below 4.7 the 20 row labels overprint
  x <- vc_andn_sharing_data()
  message(sprintf("  vc_andn_sharing: %d VC types; %d AN/DN types supply >= %.0f%% of some VC type, %d of them %d or more (median %.0f%% of a VC type's AN/DN input); top: %s",
                  x$n_vc, x$n_andn, 100 * x$min_share, nrow(x$rows), x$min_vc, 100 * x$carried_median,
                  paste(sprintf("%s (%d)", head(x$rows$pre, 5), head(x$rows$n_vc, 5)), collapse = ", ")))
  save_panel(panel_vc_andn_sharing(x), "soma_dcv_vc_andn_sharing_banc", w, h, fig = "figure_4", h_main = h)
  n_g <- table(x$vc_tot$target_ganglion)
  write_stat_sidecar(file.path("figures", "figure_4", "links", "soma_dcv_vc_andn_sharing_banc"),
    "Visceral / circulatory cell types share their AN/DN inputs (BANC)", c(
    "Producer: R/figures/panels_vc_andn_sharing.R (build_vc_andn_sharing); input data/derived/connectivity/nsc_andn_connectivity.csv.",
    sprintf("VC columns: brain %d, nerve cord %d (total %d).", as.integer(n_g[["brain"]]), as.integer(n_g[["cord"]]), x$n_vc),
    sprintf("AN/DN rows: %d cell types supplying >= %.0f%% of the input of >= %d VC types; median %.0f%% of a VC type's AN/DN input carried.",
            nrow(x$rows), 100 * x$min_share, x$min_vc, 100 * x$carried_median),
    paste0("VC types supplied per row: ", paste(sprintf("%s %d", x$rows$pre, x$rows$n_vc), collapse = ", "), "."),
    "Bold names: DCV-rich cell types (median soma NP-DCV density above the BANC threshold, data/thresholds/peptidergic_threshold.rds)."))
  invisible(x)
}

# ---- figure 4(f): the same AN/DN rows and VC columns as anatomy (ASB 2026-11-09) -------------------------------
# ASB: "add a BANC main view rendering of the selected ANs and DNs (in their green and purple colours), and VCs (in
# brain and VNC, in black), to bring home the 'axis' point. Should be in the same row as g." The neurons are EXACTLY
# the matrix's: every BANC neuron of the 20 AN/DN row types (connectivity types pooled, as the rows are) and of the
# 51 VC column types, read from banc.dcv.all (the scored neurons, the population the gallery renders draw from).
# Hues are the matrix's own AN/DN keys (`ascending`, `descending` in paper_colours.csv); VCs are ink. View: bancr's
# "main" (frontal, brain above the cord, neck between), over the brain and nerve-cord neuropil surfaces.
# Meshes go through the house decimated cache (.cag_cache_read_small, data/banc/cluster_meshes/), drawn as filled,
# outlined polygons as the LM/EM galleries do, so a thin neurite keeps a printed stroke.
# FACE BUDGET 20,000 since the 2026-11-09 review: at 3,000 faces the decimation broke the thin DN and AN neurites
# into separate fragments and the arbors printed as a stipple of dots, not a mesh (cache suffix _f20000).
VC_RENDER_NAME  <- "soma_dcv_vc_andn_render_banc"
VC_RENDER_FACES <- 20000L
VC_RENDER_LWD   <- 0.18   # 0.1 left the decimated DN neurites as pink speckle (2026-11-09)
VC_RENDER_DPI   <- 600

vc_andn_render_members <- function(x = vc_andn_sharing_data()) {
  m <- banc.dcv.all
  m$ctp <- .vc_cell_type(m$cell_type)
  an <- m[m$ctp %in% x$rows$pre, , drop = FALSE]
  vc <- m[m$cell_type %in% x$vc_tot$post_cell_type, , drop = FALSE]
  miss_an <- setdiff(x$rows$pre, an$ctp); miss_vc <- setdiff(x$vc_tot$post_cell_type, vc$cell_type)
  if (length(miss_an) || length(miss_vc))
    warning("vc_andn_render: types of the matrix with no neuron in banc.dcv.all, NOT drawn -- AN/DN: ",
            paste(miss_an, collapse = ", "), "; VC: ", paste(miss_vc, collapse = ", "), call. = FALSE)
  grp <- x$rows$pre_super_class[match(an$ctp, x$rows$pre)]
  rbind(data.frame(id = as.character(an$banc_root_id), cell_type = an$ctp, group = grp),
        data.frame(id = as.character(vc$banc_root_id), cell_type = vc$cell_type, group = rep("visceral_circulatory", nrow(vc))))
}

.vc_render_layer <- function(meshes, rot, col) {
  d <- dplyr::bind_rows(lapply(seq_along(meshes), function(i) {
    p <- nat.ggplot:::ggplot2_neuron_path.mesh3d(meshes[[i]], rotation_matrix = rot); p$group <- paste(i, p$group); p }))
  ggrastr::rasterise(ggplot2::geom_polygon(data = d, ggplot2::aes(x = .data$X, y = .data$Y, group = .data$group),
                                           fill = col, colour = col, linewidth = VC_RENDER_LWD, inherit.aes = FALSE),
                     dpi = VC_RENDER_DPI)
}

build_vc_andn_render <- function(slot_in = 32 / 96 * PAGE_W, h_max = 5.7) {   # 14/48, 4.6 until the 2026-11-09 style pass
  if (!exists(".cag_cache_read_small")) source("R/figures/panels_cluster_anatomy_gallery.R")
  x <- vc_andn_sharing_data()
  mem <- vc_andn_render_members(x)
  message(sprintf("  vc_andn_render: %d neurons (%s)", nrow(mem),
                  paste(sprintf("%s %d", names(table(mem$group)), as.integer(table(mem$group))), collapse = ", ")))
  meshes <- lapply(mem$id, function(id) {
    v <- .cag_cache_read_small("banc", id, .cag_fetch_banc, tarface = VC_RENDER_FACES)
    if (inherits(v, "neuronlist")) v <- v[[1]]
    if (!inherits(v, "mesh3d")) { warning("vc_andn_render: no drawable mesh for ", id, " -- neuron NOT drawn", call. = FALSE); NULL } else v
  })
  ok <- !vapply(meshes, is.null, NA)
  n_drawn <- table(factor(mem$group[ok], levels = c("ascending", "descending", "visceral_circulatory")))
  n_all   <- table(factor(mem$group, levels = c("ascending", "descending", "visceral_circulatory")))
  message("  vc_andn_render: drawn ", paste(sprintf("%s %d of %d", names(n_all), as.integer(n_drawn), as.integer(n_all)), collapse = "; "))
  if (sum(!ok)) warning("vc_andn_render: ", sum(!ok), " of ", length(ok), " neurons have no mesh and are missing from the render",
                        call. = FALSE)
  rot <- bancr:::banc_rotation_matrices[["main"]]
  surfs <- list(bancr::banc_brain_neuropil.surf, bancr::banc_vnc_neuropil.surf)
  proj <- function(v) { q <- t(rot[1:3, 1:3] %*% t(nat::xyzmatrix(v))); data.frame(X = q[, 1], Y = q[, 2]) }
  pts <- dplyr::bind_rows(c(lapply(surfs, proj), lapply(meshes[ok], proj)))
  xr <- range(pts$X); yr <- range(pts$Y)
  # DRAW ORDER = names(cols): the VCs (ink) FIRST, then DNs, then ANs on top.
  cols <- c(visceral_circulatory = house_col("ink"), descending = unname(paper.cols[["descending"]]),
            ascending = unname(paper.cols[["ascending"]]))
  g <- ggplot2::ggplot()
  for (s in surfs)
    g <- g + ggrastr::rasterise(nat.ggplot::geom_neuron(x = s, cols = rep(paper_col("structural_grey"), 2), rotation_matrix = rot,
                                                        alpha = 0.3, show.legend = FALSE), dpi = VC_RENDER_DPI)
  # VCs UNDER the ANs and DNs (ASB 2026-11-09, later ruling, which reverses the same day's review that put them on top):
  # the black VC neurons are layered beneath, so the green and pink AN/DN arbours show over them; pink for descending
  # is approved.
  for (k in names(cols)) {
    sel <- ok & mem$group == k
    if (any(sel)) g <- g + .vc_render_layer(meshes[sel], rot, cols[[k]])
  }
  # KEY in the empty band beside the cord (lower left), colored words; SCALE BAR lower right (house: bottom right)
  dx <- diff(xr); dy <- diff(yr)
  key <- data.frame(lab = c("ascending", "descending", "visceral / circulatory"),
                    col = unname(cols[c("ascending", "descending", "visceral_circulatory")]),
                    x = xr[1] + 0.01 * dx, y = yr[1] + dy * c(0.36, 0.31, 0.26))   # 0.30-0.20 touched the abdominal VC fibres
  bar_nm <- 1e5   # 100 um
  g <- g +
    ggplot2::geom_text(data = key, ggplot2::aes(x = .data$x, y = .data$y, label = .data$lab), colour = key$col,
                       hjust = 0, vjust = 0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica", inherit.aes = FALSE) +
    ggplot2::annotate("segment", x = xr[2] - bar_nm, xend = xr[2], y = yr[1] + 0.02 * dy, yend = yr[1] + 0.02 * dy,
                      linewidth = 0.5, colour = house_col("ink")) +
    ggplot2::annotate("text", x = xr[2] - bar_nm / 2, y = yr[1] + 0.045 * dy, label = "100 \u03bcm", vjust = 0,   # upright mu (style spec 2026-11-09)
                     
                      size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    ggplot2::coord_fixed(xlim = xr, ylim = yr, expand = FALSE, clip = "off") + ggplot2::theme_void() +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(2, 2, 2, 2)) +
    ggplot2::labs(title = "The AN/DN rows and visceral / circulatory columns of (e), in BANC",
                  subtitle = sprintf(paste("Frontal view of brain and nerve cord. Every BANC neuron of the %d AN/DN cell types",
                                           "(ascending %d neurons, descending %d) and the %d visceral / circulatory cell types",
                                           "(%d neurons) of (e); neuropil gray."),
                                     nrow(x$rows), as.integer(n_drawn[["ascending"]]), as.integer(n_drawn[["descending"]]),
                                     nrow(x$vc_tot), as.integer(n_drawn[["visceral_circulatory"]])))
  w <- (slot_in - 8 / 72) / 0.625
  h_main <- min(h_max, w * dy / dx)
  save_panel(g, VC_RENDER_NAME, w, h_main + 0.8, fig = "figure_4", h_main = h_main)
  write_stat_sidecar(file.path("figures", "figure_4", "links", VC_RENDER_NAME),
    "AN/DN rows and VC columns of figure 4(e), rendered (BANC, frontal view)", c(
    "Producer: R/figures/panels_vc_andn_sharing.R (build_vc_andn_render); members from vc_andn_sharing_data() joined to banc.dcv.all.",
    sprintf("AN/DN cell types: %d (connectivity types pooled); VC cell types: %d.", nrow(x$rows), nrow(x$vc_tot)),
    sprintf("Neurons: %s.", paste(sprintf("%s %d drawn of %d", names(n_all), as.integer(n_drawn), as.integer(n_all)), collapse = "; ")),
    sprintf("Meshes: bancr::banc_read_neuron_meshes, decimated to %d faces (data/banc/cluster_meshes/<id>_f%d.rds).", VC_RENDER_FACES, VC_RENDER_FACES),
    "View: bancr:::banc_rotation_matrices[['main']]; surfaces banc_brain_neuropil.surf + banc_vnc_neuropil.surf.",
    sprintf("Colors: ascending %s, descending %s (paper_colours.csv keys), visceral / circulatory ink.", cols[["ascending"]], cols[["descending"]]),
    "Scale bar: 100 um."))
  invisible(g)
}
