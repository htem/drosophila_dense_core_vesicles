#!/usr/bin/env Rscript
# Supplemental-information gallery: one tile per BANC DCV-rich cell type, in the file python/manuscript/si_gallery_pdf.py lays out
# (intrinsic, efferent, afferent, each by descending DCV density; tiles are gitignored in figures/si_dcv_rich_gallery/).
# Per type, one neuron (the member with the most whole-cell DCV detections, si_gallery_neurons()) as large as it fits over
# pale neuropil, cropped to the neuropil and soma, dark grey mesh with small amber NP-DCVs and its own scale bar; in the
# view's bottom left a standard-size brain or cord context (ascending and descending neurons: both, side by side, cut at
# the neck) with the whole type in both hemispheres, coloured by depth in magma; then a square of nine NP-DCV crops from
# its primary neurite and linker, or its soma where those run short, with the surround blurred as in figure
# 2 (O2 script si_gallery_crops.py). Printed: super class, percentile of the type's soma NP-DCV density and median soma
# DCV count (afferents: axonal density percentile and median axonal DCV count), known peptides, all on Table S1's neurons (si_type_facts()).
# Which types: Table S1's dcv_rich call (R/process/build_supplemental_data.R), the call the paper counts: the type median of soma
# NP-DCV density (thr$density_col_banc, above the cut in data/thresholds/peptidergic_threshold.rds; connectivity subtypes pooled)
# for every type with an in-volume soma, and the axonal cut fitted for afferents (data/thresholds/cell_dcv_threshold_banc.rds)
# for afferent types, whose somata lie outside the volume; placeholder names (a cut nerve, "_cut") are not cell types and get no tile. The call and the printed facts are computed on the laptop
# (si_gallery_roster()) and written into the roster, so the O2 tile array never recomputes them from its own checkout.
#
#   roster:     Rscript -e 'source("R/startup/startup.R"); source("R/startup/load_meta.R"); source("R/figures/si_dcv_rich_gallery.R"); si_gallery_roster()'
#   detections: O2 script gallery_np_final_extract.py --roster <roster.csv> --out <dir>, on O2
#   crops:      O2 script si_gallery_crops.py <neurons.tsv> <dir>, on O2
#   tiles:      Rscript R/figures/si_dcv_rich_gallery.R m_NSC_DILP SNabg11; the full set as an O2 array, O2 script si_gallery_run.sh
#   file:       python/manuscript/si_gallery_pdf.py
suppressMessages(source("R/figures/panels_chosen_cell_types.R"))   # guarded main: functions only

SI_DIR     <- Sys.getenv("DCV_SI_DIR", "figures/si_dcv_rich_gallery")
SI_AXON    <- "data/banc/banc_888_axonal_dcv_density.csv"
SI_NP      <- Sys.getenv("DCV_SI_NP", "data/si_gallery/si_gallery_np_final_banc.parquet")    # O2 script gallery_np_final_extract.py, final NP call
SI_CELL_COUNTS <- "data/derived/supplemental_data/supplemental_data_np_banc.csv.gz"   # whole-cell detections per neuron, v888 ids; O2 script supplemental_data_np_counts.py
SI_NEURONS <- Sys.getenv("DCV_SI_NEURONS", "data/derived/supplemental_information/si2_gallery_neurons.tsv")   # si_gallery_roster(), in page order
SI_AXON_CUT <- "data/thresholds/cell_dcv_threshold_banc.rds"   # the axonal cut S2 draws; afferents are called on it
SI_TABLE_S1 <- "manuscript/supplemental_data/table_s1_banc_888_neuron_dcv.csv"   # Table S1, whose dcv_rich call picks the types (si_gallery_types())

si_dataset <- function() {
  # out_dir is relative to figures/figure_6/links, so this lands in the gitignored SI_DIR
  ds <- chosen_ct_dataset("banc", force_mode = "density", out_dir = "../../si_dcv_rich_gallery")
  ds
}

#' One name per cell type: connectivity subtypes (`_a`, `_b`) pool into their cell type, as the DCV-rich call pools them.
si_collapse_types <- function(ct) unique(cell_type_from_connectivity(ct))

#' The BANC neurons of a type: its cell_type with connectivity subtypes pooled (cell_type_from_connectivity(), the
#' grouping dcv_rich_call_types() uses), so a tile's members are the neurons the call was made on.
si_type_rows <- function(ct, meta = banc.meta.all) cell_type_from_connectivity(as.character(meta$cell_type)) %in% ct

#' Every type the gallery draws, and the basis of its call: Table S1's dcv_rich call (R/process/build_supplemental_data.R, call_rich():
#' every neuron carries its BANC cell type's call, connectivity subtypes pooled; afferents on the axonal cut, every other neuron on its
#' type's median cell body NP-DCV density over the table's own neurons), so the gallery and the paper's count are one call (ASB 2026-12-19).
#' A type is drawn on the soma basis when any of its non-afferent neurons is called rich, else on the axonal basis. Placeholder
#' labels that are not cell types (a nerve name ending "_cut", and "auto:" names; dcv_rich_placeholder_type() in R/startup/theme.R)
#' are dropped by name, whatever the table says.
si_gallery_types <- function(table_s1 = SI_TABLE_S1) {
  s1 <- read_csv_robust(table_s1, col_types = readr::cols(.default = "c"), col_select = c("cell_type", "flow", "dcv_rich"))
  s1 <- s1[s1$dcv_rich %in% "TRUE", ]
  ph <- dcv_rich_placeholder_type(s1$cell_type)
  if (any(ph)) warning("si_gallery_types: not a cell type, dropped: ", paste(sort(unique(s1$cell_type[ph])), collapse = ", "), call. = FALSE)
  s1 <- s1[!ph, ]
  s1$ct <- cell_type_from_connectivity(s1$cell_type)
  s1 <- s1[!is.na(s1$ct) & nzchar(s1$ct) & !dcv_rich_placeholder_type(s1$ct), ]
  soma <- sort(unique(s1$ct[!s1$flow %in% "afferent"]))
  aff <- sort(setdiff(unique(s1$ct[s1$flow %in% "afferent"]), soma))
  data.frame(cell_type = c(soma, aff), basis = rep(c("soma", "axon"), c(length(soma), length(aff))))
}

#' One neuron per type: the member with the most whole-cell DCV detections, on either side, and no neuron
#' twice: overlapping types are served smallest first, so a type takes its next neuron when a smaller type has used the top
#' one. Counts join on root_id, the v888 id in banc.meta.all (186,954 of 188,508 neurons match; root_id_live, 170,663). A
#' type with no counted member warns and takes the member with the most synapses.
si_gallery_neurons <- function(types = si_gallery_types()) {
  det <- read_csv_robust(SI_CELL_COUNTS, col_types = readr::cols(root_id = "c", .default = "c"))
  det <- stats::setNames(as.numeric(det$dcv_count), det$root_id)
  m <- banc.meta.all %>%
    dplyr::transmute(root_id = as.character(root_id), nucleus_id = as.character(nucleus_id),
                     cell_type, fafb_cell_type, side,
                     n_syn = dplyr::coalesce(as.numeric(input_connections), 0) +
                             dplyr::coalesce(as.numeric(output_connections), 0)) %>%
    dplyr::mutate(n_det = unname(det[root_id]))
  members <- lapply(types$cell_type, function(ct) { me <- m[si_type_rows(ct, m), ]; me[order(-dplyr::coalesce(me$n_det, -1), -me$n_syn), ] })
  used <- character(); out <- vector("list", nrow(types))
  for (i in order(vapply(members, nrow, 0L))) {
    me <- members[[i]]; ct <- types$cell_type[i]
    if (!nrow(me)) next
    if (all(is.na(me$n_det))) warning("si_gallery_neurons: ", ct, " has no member in ", SI_CELL_COUNTS, "; chose by synapses", call. = FALSE)
    free <- me[!me$root_id %in% used, ]
    if (!nrow(free)) warning("si_gallery_neurons: every neuron of ", ct, " is already drawn; it repeats one", call. = FALSE)
    r <- if (nrow(free)) free[1, ] else me[1, ]
    used <- c(used, r$root_id)
    out[[i]] <- data.frame(cell_type = ct, basis = types$basis[i], root_id = r$root_id, nucleus_id = r$nucleus_id, side = r$side,
                           n_det = r$n_det, n_syn = r$n_syn, n_type = nrow(me))
  }
  miss <- types$cell_type[vapply(out, is.null, TRUE)]
  if (length(miss)) warning("si_gallery_neurons: no BANC neuron for ", length(miss), " type(s): ",
                            paste(head(miss, 10), collapse = ", "), call. = FALSE)
  dplyr::bind_rows(out)
}

#' The soma position in BANC nanometers (the meta's root position, for a neuron with a nucleus); NA for one with no nucleus
#' in the volume, such as an afferent, whose root is only where its nerve enters.
si_soma_nm <- function(id) {
  i <- match(as.character(id), as.character(banc.meta.all$root_id))
  r <- banc.meta.all$root_position_nm[i]; n <- banc.meta.all$nucleus_id[i]
  if (is.na(i) || is.na(n) || !nzchar(n) || is.na(r) || !nzchar(r)) return(rep(NA_real_, 3))
  as.numeric(strsplit(r, ",")[[1]])
}

#' Every BANC neuron of a type, both hemispheres.
si_type_member_ids <- function(ct) as.character(banc.meta.all$root_id[si_type_rows(ct)])

#' Table S1's neurons, read once per session (the rows its DCV-rich call was made on), with each row's pooled type, the
#' per-type medians the soma call ranks and which rows enter them.
si_table_s1 <- local({
  cache <- NULL
  function(table_s1 = SI_TABLE_S1) {
    if (is.null(cache)) {
      s1 <- read_csv_robust(table_s1, col_types = readr::cols(.default = "c"),
        col_select = c("root_id", "cell_type", "super_class", "known_peptides", "soma_dcv_count", "soma_np_dcv_density"))
      soma <- dcv_rich_soma_input(s1, "banc")
      cache <<- list(s1 = s1, pool = cell_type_from_connectivity(as.character(s1$cell_type)),
                     dom = dcv_rich_type_medians(soma, "banc"), ok = dcv_rich_type_medians(soma, "banc", rows = TRUE))
    }
    cache
  }
})

#' The numbers printed on a tile, on Table S1's neurons, so a tile prints the numbers its call rests on (ASB 2026-12-19).
#' Soma types: the type median of soma NP-DCV density (the call's column, thr$density_col_banc), its percentile among the
#' medians of every BANC type with a positive value, and the median soma DCV count over the same neurons; the medians are
#' dcv_rich_type_medians() on dcv_rich_soma_input() (R/startup/theme.R), the input Table S1's call_rich() passes to
#' dcv_rich_call_types(). Super class (the type's majority) and known peptides also come from Table S1's rows of the type.
#' Afferents: the axonal cut's type median and its percentile among BANC neurons with an axonal measure, and the median
#' axonal DCV count, from the axonal cut Table S1's afferent call reads.
si_type_facts <- function(ct, afferent_types = NULL) {
  cut <- readRDS(SI_AXON_CUT)
  if (is.null(afferent_types)) afferent_types <- si_gallery_types()$cell_type[si_gallery_types()$basis == "axon"]
  afferent <- ct %in% afferent_types
  t1 <- si_table_s1(); s1 <- t1$s1
  mine <- !is.na(t1$pool) & t1$pool %in% ct
  sc <- stats::na.omit(s1$super_class[mine])
  super_class <- if (afferent) "sensory" else if (length(sc)) names(sort(table(sc), decreasing = TRUE))[1] else NA_character_
  kp <- sort(unique(trimws(unlist(strsplit(stats::na.omit(s1$known_peptides[mine]), "[,;]")))))
  peps <- if (length(kp <- kp[nzchar(kp)])) paste(kp, collapse = ", ") else NA_character_
  if (!afferent) {
    dom <- t1$dom; ok <- t1$ok
    if (!ct %in% names(dom)) stop("si_type_facts: ", ct, " has no Table S1 neuron with a positive ", dcv_rich_density_col("banc"))
    cnt <- suppressWarnings(as.numeric(s1$soma_dcv_count[mine & ok]))
    list(afferent = FALSE, density = unname(dom[ct]), super_class = super_class, pct = 100 * mean(dom <= dom[ct]),
         count = stats::median(cnt[is.finite(cnt)]), n = sum(mine & ok), what = "soma", peptides = peps)
  } else {
    ax <- readr::read_csv(SI_AXON, show_col_types = FALSE, col_types = readr::cols(id = "c"))
    ax <- ax[is.finite(ax$dcv_per_um3_axon) & ax$axon_um > 0, ]
    st <- cut$sensory_types[cell_type_from_connectivity(cut$sensory_types$cell_type) %in% ct & cut$sensory_types$dcv_rich, ]
    me <- ax[cell_type_from_connectivity(ax$cell_type) %in% ct & ax$id %in% cut$sensory_ids, ]
    med <- st$f[1]                                   # the value the cut was applied to, not a recomputation
    if (abs(stats::median(me$dcv_per_um3_axon) - med) > 1e-6 * med)
      warning("si_type_facts: ", ct, " axonal median ", signif(stats::median(me$dcv_per_um3_axon), 4),
              " differs from the cut's ", signif(med, 4), " -- the axonal table has moved since the fit", call. = FALSE)
    # percentile of the type median among every BANC neuron with an axonal measure
    list(afferent = TRUE, density = med, super_class = super_class, pct = 100 * mean(ax$dcv_per_um3_axon <= med),
         count = stats::median(me$n_dcv_axon), n = st$n[1], what = "axon", peptides = peps)
  }
}

.si_fmt_pct <- function(p) {
  # floor, never round up into a bracket the type is not in; two decimals above 99.9 (99.97th)
  p <- if (p >= 99.9) floor(p * 100) / 100 else floor(p * 10) / 10
  txt <- format(p, nsmall = if (p != round(p)) 1 else 0)
  # the suffix follows the last printed digits, not p's units: 99.91 is "99.91st", which p %% 10 would call "th"
  last2 <- as.integer(substr(gsub("[^0-9]", "", txt), nchar(gsub("[^0-9]", "", txt)) - 1, nchar(gsub("[^0-9]", "", txt))))
  last1 <- last2 %% 10
  suf <- if (last1 == 1 && last2 != 11) "st" else if (last1 == 2 && last2 != 12) "nd" else if (last1 == 3 && last2 != 13) "rd" else "th"
  paste0(txt, suf)
}

#' One gallery tile: a two-line header, then context, zoomed neuron and nine NP-DCV crops. 60 tiles per 6.85 x 9 in
#' page is five across and twelve down, so a tile is SI_COMPACT_IN. The crops sit beside the neuron, never over it,
#' because many cell types live where an inset would fall.
SI_COMPACT_IN <- c(w = 1.37, h = 0.76)
SI_SPANS_NECK <- c("ascending", "descending")
SI_BODY_IN <- c(zoom = 0.87, crops = 0.50)   # column widths of the tile body
SI_CONTEXT_W_IN <- 0.36                      # width of a standard context view, inset at the zoom's bottom left
SI_BODY_H_IN <- 0.58
SI_SOMA_RADIUS_NM <- 6000                    # mesh within this of the root position counts as soma when cropping a view

#' One view in the figure S2 look: pale neuropil clipped to the view, the mesh dark grey, NP-DCVs on top in `dcv_em`
#' amber, cropped to the neuron, with its own scale bar in a band below it. Mesh and DCVs go through one rotation, so the frames cannot part.
si_mesh_view <- function(m, np, rot, surf, frame, aspect = SI_BODY_H_IN / SI_BODY_IN[["zoom"]], panel_in = SI_BODY_IN[["zoom"]], reserve = c(0, 0), bar_top = TRUE) {
  project <- function(v) t(rot[1:3, 1:3] %*% t(as.matrix(v))) / 1000   # micrometers
  nat::xyzmatrix(m) <- project(nat::xyzmatrix(m))
  nat::xyzmatrix(surf) <- project(nat::xyzmatrix(surf))
  v <- project(frame)                               # the crop follows these vertices; cable beyond them runs off the view
  p <- if (nrow(np)) project(np[, c("x", "y", "z")]) else matrix(numeric(0), 0, 3)
  rx <- range(v[, 1]); ry <- range(v[, 2])
  steps <- c(5, 10, 20, 50, 100, 200, 500)
  pick_bar <- function(w) steps[max(1, findInterval(w / 4, steps))]
  pad <- 1.02
  # the neuron fills the view along its limiting axis; the scale bar takes the slack on the other axis. Only when neither
  # axis has room for it does the fit give up a band of the height.
  bar_h <- 0.10                                     # share of the view's height the scale bar needs
  w <- pad * max(diff(rx), diff(ry) / aspect); h <- w * aspect
  um <- pick_bar(w); bar_w <- um + 0.17 / panel_in * w   # the bar plus its label
  tall <- diff(ry) / aspect >= diff(rx)
  fits <- if (tall) w - pad * diff(rx) >= bar_w else h - pad * diff(ry) >= bar_h * h
  if (!fits) {
    w <- pad * max(diff(rx), diff(ry) / (aspect * (1 - bar_h))); h <- w * aspect
    um <- pick_bar(w); bar_w <- um + 0.17 / panel_in * w
  }
  # any slack goes to the left and below, so the neuron sits clear of the context in the bottom left corner; a neuron
  # that still reaches the corner backs off just enough to clear it, up to 35% of its size
  if (all(reserve > 0)) {
    for (f in seq(1, 1.35, by = 0.025)) {
      hit <- v[, 1] < rx[2] + 0.01 * w * f - w * f + reserve[1] * w * f & v[, 2] < ry[2] + 0.01 * h * f - h * f + reserve[2] * h * f
      if (!any(hit)) break
    }
    if (any(hit)) warning("si_mesh_view: the neuron still reaches the context corner at the largest back-off", call. = FALSE)
    w <- w * f; h <- h * f
    um <- pick_bar(w); bar_w <- um + 0.17 / panel_in * w
  }
  xl <- rx[2] + 0.01 * w + c(-w, 0)
  yw <- ry[2] + 0.01 * h + c(-h, 0)
  # the bar and its label take the first of four places clear of the mesh, or the least occupied, and never the context
  whole <- nat::xyzmatrix(m)
  margin <- 0.03 / (panel_in * aspect)          # keep the label's 0.03 in half-height inside the view, whatever its size
  places <- list(list(r = if (fits && tall) rx[1] - 0.02 * w else xl[2] - 0.03 * w, y = yw[1] + margin * h),
                 list(r = xl[2] - 0.03 * w, y = yw[1] + margin * h),
                 list(r = xl[1] + 0.03 * w + bar_w, y = yw[2] - margin * h),
                 list(r = xl[2] - 0.03 * w, y = yw[1] + reserve[2] * h + margin * h))
  ink <- vapply(places, function(a) {
    if (a$r - bar_w < xl[1]) return(Inf)
    if (!bar_top && a$y > yw[2] - 0.2 * h) return(Inf)     # the lower of two stacked views keeps its bar away from the upper view's
    if (a$r - bar_w < xl[1] + reserve[1] * w && a$y < yw[1] + reserve[2] * h) return(Inf)
    sum(whole[, 1] > a$r - bar_w & whole[, 1] < a$r & abs(whole[, 2] - a$y) < 0.05 * h)
  }, 0)
  bar_right <- places[[which.min(ink)]]$r; bar_y <- places[[which.min(ink)]]$y
  # dot opacity follows how many dots fall on each part of the drawn neuron: dots per occupied cell of the
  # mesh on a 3 px grid, in this view. A sparse neuron's dots stay opaque, and a dense neuron's mesh still shows through.
  cell <- w / (panel_in * 600 / 3)
  on_view <- function(q) q[, 1] >= xl[1] & q[, 1] <= xl[2] & q[, 2] >= yw[1] & q[, 2] <= yw[2]
  mesh_cells <- length(unique(paste(floor(whole[on_view(whole), 1] / cell), floor(whole[on_view(whole), 2] / cell))))
  dots_per_cell <- sum(on_view(p)) / max(mesh_cells, 1)
  dot_alpha <- min(1, max(0.06, 1 / dots_per_cell))
  message(sprintf("si_mesh_view: %s dots on %s mesh cells, %.2f per cell, alpha %.2f", sum(on_view(p)), mesh_cells, dots_per_cell, dot_alpha))
  ggplot2::ggplot() +
    ggrastr::rasterise(nat.ggplot::geom_neuron(x = surf, cols = unname(paper.cols[["pale_grey"]]), rotation_matrix = diag(4), alpha = 0.1, show.legend = FALSE), dpi = 600) +
    ggrastr::rasterise(nat.ggplot::geom_neuron(x = m, cols = rep(house_col("mark_dark"), 2), rotation_matrix = diag(4),
                                               alpha = 1, show.legend = FALSE), dpi = 600) +
    ggrastr::rasterise(ggplot2::geom_point(data = data.frame(X = p[, 1], Y = p[, 2]), ggplot2::aes(.data$X, .data$Y),
                                           colour = paper_col("dcv_em"), alpha = dot_alpha, stroke = 0, shape = 16, size = 0.02,
                                           show.legend = FALSE), dpi = 600) +
    ggplot2::annotate("segment", x = bar_right - um, xend = bar_right, y = bar_y, yend = bar_y,
                      colour = house_col("ink"), linewidth = 0.15, lineend = "butt") +
    ggplot2::annotate("text", x = bar_right - um - 0.02 * w, y = bar_y, label = paste0(um, "\u00a0\u03bcm"), hjust = 1, vjust = 0.5,
                      size = 2.6 / ggplot2::.pt, family = "Helvetica", colour = house_col("ink")) +
    ggplot2::coord_equal(xlim = xl, ylim = yw, expand = FALSE, clip = "on") + ggplot2::theme_void(base_family = "Helvetica")
}

#' The vertices a view crops to: those inside the neuropil, plus the soma, so a long run of cable outside the neuropil (the
#' neck connective, a nerve) goes off the view and does not shrink the arbour. A neuron with under 5% of
#' its vertices inside this surface warns and crops to the whole mesh.
si_frame_vertices <- function(m, surf, soma_nm) {
  v <- nat::xyzmatrix(m)
  inside <- nat::pointsinside(v, surf)
  if (mean(inside) < 0.05) {
    warning("si_frame_vertices: ", round(100 * mean(inside), 1), "% of the mesh lies in this view's neuropil; cropped to the whole mesh", call. = FALSE)
    return(v)
  }
  near_soma <- if (length(soma_nm) == 3 && all(is.finite(soma_nm))) sqrt(colSums((t(v) - soma_nm)^2)) < SI_SOMA_RADIUS_NM else FALSE
  v[inside | near_soma, , drop = FALSE]
}

#' One side of the neck (bancr::banc_decapitate; invert = TRUE keeps the head). NULL when nothing lies on that side.
si_neck_side <- function(m, np, head) {
  cut <- withCallingHandlers(bancr::banc_decapitate(m, invert = head),
                             warning = function(w) if (grepl("nothing left", conditionMessage(w))) invokeRestart("muffleWarning"))
  n <- tryCatch(nrow(nat::xyzmatrix(cut)), error = function(e) 0L)
  if (!n) return(NULL)
  list(m = cut, np = if (nrow(np)) as.data.frame(bancr::banc_decapitate(np, invert = head)) else np)
}

#' The type's meshes for the context, streamed from GCS and simplified: at this size a neuron needs few faces, and the
#' faces are shared across the type so a type of 200 draws as fast as a type of 2.
si_context_meshes <- function(ids, ds, total_faces = 150000) {
  faces <- max(2000, min(30000, total_faces %/% length(ids)))
  out <- lapply(ids, function(i) {
    msh <- tryCatch(ds$read_mesh(i, savedir = ds$cache_dir), error = function(e) { warning("si_dcv_rich_gallery.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
    unlink(file.path(ds$cache_dir, paste0(i, ".obj")))
    if (is.null(msh) || !length(msh)) { warning("si_context_meshes: no mesh for ", i, "; left out of the context", call. = FALSE); return(NULL) }
    m <- msh[[1]]
    if (ncol(m$it) > faces) Rvcg::vcgQEdecim(m, tarface = faces, silent = TRUE) else m
  })
  out[!vapply(out, is.null, TRUE)]
}

#' The context: one standard window per region, the neuropil pale, the whole type in both hemispheres as meshes, each
#' face coloured by depth on the magma scale over that region's own depth range, bright nearest. Every
#' brain context in the gallery is the same size, and so is every cord context. Faces draw back to front.
si_context_view <- function(region, meshes, ds, spans) {
  rot <- ds$rotations[[region]]; surf <- ds$surfaces[[region]]
  project <- function(v) t(rot[1:3, 1:3] %*% t(as.matrix(v)))
  sv <- project(nat::xyzmatrix(surf))
  tri <- lapply(meshes, function(m) {
    if (spans) {
      m <- withCallingHandlers(tryCatch(bancr::banc_decapitate(m, invert = region == "brain"), error = function(e) NULL),
                               warning = function(w) if (grepl("nothing left", conditionMessage(w))) invokeRestart("muffleWarning"))
      if (is.null(m) || is.null(m$it) || !ncol(m$it)) return(NULL)   # nothing on this side of the neck
    }
    v <- project(nat::xyzmatrix(m)); f <- as.vector(m$it)
    data.frame(X = v[f, 1], Y = v[f, 2], Z = v[f, 3], group = rep(seq_len(ncol(m$it)), each = 3))
  })
  tri <- tri[!vapply(tri, is.null, TRUE)]
  g <- ggplot2::ggplot() +
    nat.ggplot::geom_neuron(x = surf, cols = unname(paper.cols[["pale_grey"]]), rotation_matrix = rot, alpha = 0.1, show.legend = FALSE)
  if (length(tri)) {
    off <- cumsum(c(0, vapply(tri, function(d) max(d$group), 0)))[seq_along(tri)]
    d <- do.call(rbind, Map(function(x, o) transform(x, group = group + o), tri, off))
    depth <- ave(d$Z, d$group)
    d$depth <- depth
    d <- d[order(depth, d$group), ]
    g <- g + ggrastr::rasterise(ggplot2::geom_polygon(data = d, ggplot2::aes(.data$X, .data$Y, group = .data$group, fill = .data$depth, colour = .data$depth), linewidth = 0.06, show.legend = FALSE), dpi = 600) +
      ggplot2::scale_fill_gradientn(colours = viridisLite::magma(256, end = 0.85), limits = range(sv[, 3]), oob = scales::squish) +
      ggplot2::scale_colour_gradientn(colours = viridisLite::magma(256, end = 0.85), limits = range(sv[, 3]), oob = scales::squish)
  }
  g + ggplot2::coord_fixed(xlim = range(sv[, 1]), ylim = range(sv[, 2]), expand = FALSE, clip = "on") + ggplot2::theme_void()
}

#' The tile subtitle, sized to its width: 3.6 pt where it fits, down to 3 pt, and past that the last neuropeptides give
#' way to "+n", so a long list cannot overrun the tile. Measured in Helvetica on a throwaway device.
si_fit_subtitle <- function(base, peps, width_in, pt_max = 3.6, pt_min = 3) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  inches <- function(txt, pt) grid::convertWidth(grid::grobWidth(grid::textGrob(txt, gp = grid::gpar(fontsize = pt, fontfamily = "Helvetica"))), "in", valueOnly = TRUE)
  line <- function(k) paste0(base, if (length(peps)) paste0(" · ", paste(peps[seq_len(k)], collapse = ", "), if (k < length(peps)) paste0(" +", length(peps) - k) else ""))
  for (k in rev(seq_len(max(length(peps), 1)))) {
    txt <- line(k); pt <- min(pt_max, pt_max * width_in / inches(txt, pt_max))
    if (pt >= pt_min) return(list(text = txt, pt = pt))
  }
  warning("si_fit_subtitle: '", txt, "' overruns at ", pt_min, " pt", call. = FALSE)
  list(text = txt, pt = pt_min)
}

#' The tile title's size: 5 pt, smaller for a name too long for the tile (motor neuron names run to 45 characters).
si_fit_title <- function(ct, width_in, pt_max = 5) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  w <- grid::convertWidth(grid::grobWidth(grid::textGrob(ct, gp = grid::gpar(fontsize = pt_max, fontface = "bold", fontfamily = "Helvetica"))), "in", valueOnly = TRUE)
  min(pt_max, pt_max * width_in / w)
}

si_compact_tile <- function(ct, nr, ds, facts, np, crops_png = NULL) {
  id <- nr$root_id
  reg <- banc.meta.all$region[as.character(banc.meta.all$root_id) %in% id][1]
  msh <- ds$read_mesh(id, savedir = ds$cache_dir)
  if (is.null(msh) || !length(msh)) stop("si_compact_tile: no mesh for ", ct, " ", id)
  m <- msh[[1]]; np <- np[np$is_np, c("x", "y", "z")]
  home <- if (reg %in% "ventral_nerve_cord") "vnc" else "brain"
  spans <- facts$super_class %in% SI_SPANS_NECK
  sides <- if (spans) list(si_neck_side(m, np, TRUE), si_neck_side(m, np, FALSE)) else list(list(m = m, np = np))
  regs <- if (spans) c("brain", "vnc") else home
  got <- !vapply(sides, is.null, TRUE)
  if (!all(got)) warning("si_compact_tile: ", ct, " ", id, " has no mesh on one side of the neck; one view drawn", call. = FALSE)
  sides <- sides[got]; regs <- regs[got]
  soma_nm <- si_soma_nm(id)
  frames <- lapply(seq_along(sides), function(i) si_frame_vertices(sides[[i]]$m, ds$surfaces[[regs[i]]], soma_nm))
  # the context in the zoom's bottom left. A neuron spanning the neck has two contexts, which fill the bottom of the zoom,
  # so its views sit above them; any other neuron's view runs behind its one context and keeps clear of it.
  ZW <- SI_BODY_IN[["zoom"]]; BH <- SI_BODY_H_IN
  ctx_regs <- if (spans) c("brain", "vnc") else home
  cw <- min(SI_CONTEXT_W_IN, ZW / length(ctx_regs))
  type_meshes <- si_context_meshes(si_type_member_ids(ct), ds)
  context <- lapply(ctx_regs, si_context_view, meshes = type_meshes, ds = ds, spans = spans)
  ctx_h <- max(vapply(ctx_regs, function(r) {
    e <- apply(t(ds$rotations[[r]][1:3, 1:3] %*% t(nat::xyzmatrix(ds$surfaces[[r]])))[, 1:2], 2, function(x) diff(range(x)))
    e[[2]] / e[[1]]
  }, 0)) * cw
  VH <- if (spans) BH - ctx_h else BH     # height the views have
  V0 <- BH - VH
  stack <- FALSE
  if (length(sides) > 1) {
    # stacked or side by side, whichever draws the two parts larger
    ext <- lapply(seq_along(sides), function(i) apply(t(ds$rotations[[regs[i]]][1:3, 1:3] %*% t(frames[[i]]))[, 1:2], 2, function(x) diff(range(x))))
    fit <- function(a) sum(vapply(ext, function(e) min(1 / e[1], a / e[2]), 0))
    asp <- VH / ZW
    stack <- fit(asp / 2) > fit(asp * 2) * 0.5
  }
  boxes <- lapply(seq_along(sides), function(i) if (length(sides) == 1) c(0, V0, ZW, VH) else if (stack) c(0, V0 + VH / 2 * (2 - i), ZW, VH / 2) else c(ZW / 2 * (i - 1), V0, ZW / 2, VH))
  views <- lapply(seq_along(sides), function(i) {
    box <- boxes[[i]]
    res <- if (spans) c(0, 0) else c(cw / box[3], ctx_h / box[4])
    si_mesh_view(sides[[i]]$m, sides[[i]]$np, ds$rotations[[regs[i]]], ds$surfaces[[regs[i]]], frames[[i]], box[4] / box[3], box[3], res, bar_top = !(stack && i == 2))
  })
  crops <- if (!is.null(crops_png) && file.exists(crops_png)) grid::rasterGrob(png::readPNG(crops_png), interpolate = FALSE) else {
    warning("si_compact_tile: no crops for ", ct, " -- ", crops_png, " absent; the tile draws a blank square", call. = FALSE)
    grid::nullGrob()
  }
  peps <- if (!is.na(facts$peptides) && nzchar(facts$peptides))
    sort(unique(np_symbol(trimws(unlist(strsplit(facts$peptides, "[,;]")))))) else character(0)
  sc <- c(visceral_circulatory = "visc./circ.", central_brain_intrinsic = "CB intrinsic", optic_lobe_intrinsic = "OL intrinsic",
          ventral_nerve_cord_intrinsic = "VNC intrinsic", visual_projection = "vis. proj.", visual_centrifugal = "vis. centrif.")
  scl <- if (facts$super_class %in% names(sc)) sc[[facts$super_class]] else gsub("_", " ", facts$super_class)
  line2 <- sprintf("%s · %s %s · %s", scl, if (facts$afferent) "axon" else "soma", .si_fmt_pct(facts$pct),
                   format(round(facts$count), big.mark = ","))
  sub_fit <- si_fit_subtitle(line2, peps, 0.98 * SI_COMPACT_IN[["w"]])
  head <- ggplot2::ggplot() + ggplot2::theme_void() +
    ggplot2::annotate("text", x = 0.01, y = 1, label = ct, hjust = 0, vjust = 1, size = si_fit_title(ct, 0.98 * SI_COMPACT_IN[["w"]]) / ggplot2::.pt, fontface = "bold", family = "Helvetica") +
    ggplot2::annotate("text", x = 0.01, y = 0.35, label = sub_fit$text, hjust = 0, vjust = 1, size = sub_fit$pt / ggplot2::.pt, family = "Helvetica") +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.08), expand = FALSE, clip = "off")
  # every piece at fixed tile coordinates, in inches from the bottom left
  W <- SI_COMPACT_IN[["w"]]; H <- SI_COMPACT_IN[["h"]]
  at <- function(canvas, p, x, y, w, h) canvas + cowplot::draw_plot(p, x / W, y / H, w / W, h / H)
  tile <- at(cowplot::ggdraw(), head, 0, BH, W, H - BH)
  for (i in seq_along(views)) {
    tile <- at(tile, views[[i]], boxes[[i]][1], boxes[[i]][2], boxes[[i]][3], boxes[[i]][4])
  }
  tile <- tile + cowplot::draw_grob(grid::rectGrob(gp = grid::gpar(fill = "white", col = NA)), 0, 0,
                                    length(context) * cw / W, ctx_h / H)
  for (i in seq_along(context)) {
    tile <- at(tile, context[[i]], (i - 1) * cw, 0, cw, ctx_h)
    tile <- tile + cowplot::draw_grob(grid::rectGrob(gp = grid::gpar(fill = NA, col = "black", lwd = 0.4)), (i - 1) * cw / W, 0, cw / W, ctx_h / H)
  }
  tile + cowplot::draw_grob(crops, ZW / W, 0, SI_BODY_IN[["crops"]] / W, BH / H)
}

#' The facts a roster row carries (si_gallery_roster()), in si_type_facts()'s shape.
si_row_facts <- function(nr) {
  need <- c("afferent", "density", "super_class", "pct", "count", "peptides")
  if (!all(need %in% names(nr))) stop("si_row_facts: the roster has no ", paste(setdiff(need, names(nr)), collapse = ", "),
                                      " column(s); rebuild it with si_gallery_roster()")
  list(afferent = as.logical(nr$afferent), density = as.numeric(nr$density), super_class = as.character(nr$super_class),
       pct = as.numeric(nr$pct), count = as.numeric(nr$count), peptides = as.character(nr$peptides))
}

si_type_tile <- function(ct, nr, ds = si_dataset()) {
  dir.create(SI_DIR, showWarnings = FALSE, recursive = TRUE)
  stem <- file.path(SI_DIR, gsub("[^A-Za-z0-9]+", "_", ct))
  facts <- si_row_facts(nr)
  ids <- nr$root_id
  np <- as.data.frame(dplyr::collect(dplyr::filter(arrow::open_dataset(SI_NP), root_id %in% ids)))
  if (!nrow(np)) warning("si_type_tile: ", ct, " neuron ", ids, " is not in ", SI_NP, ", so it draws no dots", call. = FALSE)
  g <- si_compact_tile(ct, nr, ds, facts, np, crops_png = paste0(stem, "_crops.png"))
  ggplot2::ggsave(paste0(stem, "_tile.png"), g, width = SI_COMPACT_IN[["w"]], height = SI_COMPACT_IN[["h"]], dpi = 600, bg = "white")
  message("wrote ", stem, "_tile.png")
  invisible(g)
}

#' The page order: intrinsic, then efferent, then afferent, each ranked by descending DCV density, on the
#' density the type's call rests on (soma median, or axonal median for types called on the axonal cut). The two are
#' different scales, so within a flow a type ranks by its percentile among types on its own scale. A type's flow is the
#' majority among its members. The facts printed on each tile ride along as columns.
si_gallery_order <- function(nn) {
  nn$flow <- vapply(nn$cell_type, function(ct) {
    f <- stats::na.omit(banc.meta.all$flow[si_type_rows(ct)])
    if (length(f)) names(sort(table(f), decreasing = TRUE))[1] else NA_character_
  }, "")
  if (anyNA(nn$flow)) warning("si_gallery_order: no flow for ", paste(nn$cell_type[is.na(nn$flow)], collapse = ", "), "; placed last", call. = FALSE)
  aff <- nn$cell_type[nn$basis == "axon"]
  f <- lapply(nn$cell_type, si_type_facts, afferent_types = aff)
  nn$afferent <- vapply(f, `[[`, TRUE, "afferent"); nn$density <- vapply(f, function(x) as.numeric(x$density), 0)
  nn$pct <- vapply(f, function(x) as.numeric(x$pct), 0); nn$count <- vapply(f, function(x) as.numeric(x$count), 0)
  nn$super_class <- vapply(f, function(x) as.character(x$super_class), ""); nn$peptides <- vapply(f, function(x) as.character(x$peptides), "")
  nn$rank_key <- ave(nn$density, nn$basis, FUN = function(x) rank(x, na.last = FALSE) / length(x))
  nn[order(match(nn$flow, c("intrinsic", "efferent", "afferent")), -nn$rank_key), ]
}

#' The roster the O2 run and the PDF read: the call's types, one neuron each, in page order, with the printed facts.
si_gallery_roster <- function(out = SI_NEURONS) {
  nn <- si_gallery_order(si_gallery_neurons())
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  readr::write_tsv(nn, out, na = "")
  message(sprintf("si_gallery_roster: %d types (%s) -> %s", nrow(nn),
                  paste(names(table(nn$flow)), table(nn$flow), sep = " ", collapse = ", "), out))
  invisible(nn)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) stop("usage: Rscript R/figures/si_dcv_rich_gallery.R <cell type> [...] | --task k n")
  ds <- si_dataset()
  nn <- readr::read_tsv(SI_NEURONS, show_col_types = FALSE, col_types = readr::cols(root_id = "c", nucleus_id = "c", peptides = "c", super_class = "c"))
  if (args[1] == "--task") {
    # the k-th of n array tasks draws every n-th type and skips a tile already on disk, so a rerun picks up only what failed
    todo <- nn$cell_type[seq_len(nrow(nn)) %% as.integer(args[3]) == as.integer(args[2]) %% as.integer(args[3])]
    for (ct in todo) {
      if (file.exists(file.path(SI_DIR, paste0(gsub("[^A-Za-z0-9]+", "_", ct), "_tile.png")))) next
      tryCatch(si_type_tile(ct, nn[nn$cell_type == ct, ][1, ], ds), error = function(e) message("FAILED ", ct, ": ", conditionMessage(e)))
    }
  } else for (ct in args) si_type_tile(ct, nn[nn$cell_type == ct, ][1, ], ds)
}
