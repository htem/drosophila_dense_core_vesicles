# LM-EM match galleries: Figure S4 (a, b) and Figure S21.
#
#   S4 (a) FAFB, (b) BANC: one row per neuropeptide -- the matched cell type(s) as meshes on the neuropil,
#       and to the right of each row a slot for the light-microscopy image matched to it.
#   S21: the 11 MANC MNad types matched to LM -- skeleton on the cord, and a 10 um circular EM field
#       through one soma.
#
# Source renders: the meshes and EM crops come from the curated gallery scripts
#   R/analysis/thm/{fafb,banc}_np_gallery.R, R/analysis/thm/manc_mnad_gallery.R
#   -> figures/exploratory/{fafb_np_gallery,banc_np_gallery,manc_mnad}/*.pdf (+ *_members.csv).
# The rows of S4 (a) and (b) are redrawn here in the S2 idiom with NP-DCVs (LMEM_REDRAW); the curated
# FAFB and BANC pages are still read for the row order and peptide names.
# Those scripts need CAVE / neuPrint tokens, mesh fetches and the system R (nat, bancr, malevnc), so this
# producer does not re-render them: it reads their 300 dpi PNGs, removes the text (word boxes from the matching
# PDFs, which carry the text layer), cuts one tile
# per row, and lays the tiles out at house size with labels redrawn on the house ladder
# (7 pt peptide, 6 pt cell types). Re-running those scripts and then this one picks up any change.
#
# LM images. data/derived/lm_images/<dataset>_<peptide>.(png|jpg|jpeg|tif|tiff), e.g. fafb_CNMa.png. When present
# the image is fitted into its slot (aspect kept, centred); when absent the slot is a dashed box reading
# "LM image in preparation". Nothing else changes when the images arrive.
#
# Figure numbers: S4 and S21.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_lmem_galleries.R"); build_lmem_galleries()

LMEM_DPI  <- 300      # the curated PNG renders are 300 dpi of the page (2055 px / 6.85 in)
LMEM_OUT_DPI <- 600   # tiles are resampled down to their printed size at this resolution, never up
# The curated final pages (with their LM images). python/em_panels/extract_lm_images.py
# renders each to <name>.png at 300 dpi and writes the LM images + their scales to data/derived/lm_images/.
LMEM_PDF  <- c(fafb = "data/external/meet_galleries/fafb_np_gallery.pdf",
               banc = "data/external/meet_galleries/banc_np_gallery.pdf",
               manc = "data/external/meet_galleries/manc_mnad_gallery.pdf")
LMEM_LM_INDEX <- "data/derived/lm_images/lm_images_index.csv"
LMEM_BAR_UM <- 50     # LM scale bar, as on the curated pages
LMEM_LM_MIN_H <- 1.00  # a portrait LM image gets at least this x the LM column width of height (see the row-height rule)
LMEM_LM_DIR <- "data/derived/lm_images"
# LM images turned as drawn here (degrees counter-clockwise; quarter turns). The curated BANC page shows these two cords
# lying on their side, abdomen to the left, beside a cord drawn the same way; .lmem_view() turns the drawn cord a quarter
# counter-clockwise so the neck is up, and the image takes the same turn. The files and the index stay as extracted.
LMEM_LM_ROTATE <- list(banc = c(FMRFa = 90, CAPA = 90))
# Label colours for rows still cut from the curated renders (BANC): their type colours.
# Palette keys only. Amber vs blue for two-type rows overrides the one-amber-per-render rule here.
LMEM_TYPE_COLS <- function() c(paper_col("dcv_em"), paper_col("dcv_em_second"))
LMEM_EM_FIELD_UM <- 10        # manc_mnad_gallery.R: EM_HALF_UM = 5, so each circular field is 10 um across

# ---- rows redrawn in the S2 idiom ---------------------------------------------------------------------------------------
# Grey neurons (rendered meshes, .lmem_mesh_layer: point clouds leave a speckled edge, and plain geom_neuron draws faces
# with no outline, so thin neurons vanish) on the pale neuropil, with each type's neuropeptidergic whole-cell DCV
# detections on top. Where a row has two types, the meshes are dark vs light grey and the DCVs amber vs blue (first vs
# second type).
# NP-DCVs: the final class call in both datasets, one rule and one code path (O2 script fig3_write_flags.py):
# non-NP iff the class is enriched in DCV-poor neurons. Read from the per-neuron extract of
# O2 script gallery_np_final_extract.py. The class fits are separate, FAFB's K = 30 and BANC core3 K = 20.
# Cell types per peptide follow the curated final pages: LNd_b is not drawn (out of the ground truth) and the
# CCAP/DNp32 row is not on the final page. Members come from the current meta.
LMEM_REDRAW <- c(fafb = TRUE, banc = TRUE)
LMEM_NP_TYPES <- list(
  fafb = list(CNMa = c("ISN", "DN1pA"), CAPA = c("SEZ_NSC_CAPA", "SLP374"), Trissin = "DNp27", CCHa1 = "Sm15",
              # extra rows (figure_S4.ai): Deng et al. 2019 optic-lobe confocals, bars 50 um. AstA is
              # Pm05 and Pm09 (Pm05 AstA: Deng et al. 2019, in the ground truth); the curated page has no sNPF row
              AstA = c("Pm05", "Pm09"), AstC = "MLt5"),
  banc = list(FMRFa = "EN27X010", CAPA = c("ENXXX012", "SNpp54"), ITP = "AN27X013",
              # not on the curated page (an extra row, after its rows): CCHa1-M nerve-cord confocal from Deng et al. 2019,
              # matched to AN05B100. LM image from python/em_panels/extract_lm_images.py extra.
              CCHa1 = "AN05B100"))
LMEM_NP_EXTRACT <- c(fafb = "data/si_gallery/np_dcv_final_fafb.parquet",   # gitignored; written on O2, the flag files stay there
                     banc = "data/si_gallery/np_dcv_final_banc.parquet")
source("R/startup/o2_paths.R")   # np_dcv_source(): the NP-DCV call the O2 extract was cut with (settings/np_dcv_source.csv)
LMEM_NP_RULE <- c(fafb = paste0("the triage NP-DCV call (", np_dcv_source(), ")"),
                  banc = paste0("the triage NP-DCV call (", np_dcv_source(), ")"))
LMEM_MESH_CACHE <- c(fafb = "data/cache/fafb_np_gallery",   # curated 20,000-vertex point clouds, <root>_pts.rds (gitignored)
                     banc = "data/cache/banc_np_gallery")
LMEM_MESH_PTS <- 20000          # the point clouds now only set each row's view and window; the drawing is the mesh
LMEM_MESH_FACES <- 30000L       # decimated mesh drawn (.cag_cache_read_small key; shared cache data/<ds>/cluster_meshes)
LMEM_MESH_BAR_UM <- 100         # one mesh scale bar per column, under the last row (50 um was ~0.08 in at this scale)
LMEM_BANC_BRAIN_FRAC <- 0.01   # a BANC row is drawn brain + cord if > 1% of any neuron's vertices are in the brain
# Rendered as S2 renders its tiles: at 1/0.625 of the printed width (here lmem_np_gallery's 1.62 in mesh column) with
# S2's marker size, then drawn at 0.625. A tile rendered at its printed width draws every mark 1.6x too big, because a
# point's stroke sets a floor on its size whatever `size` says (dots ~1 pt across at size 0.11).
LMEM_TILE_PRINT_IN <- 1.62
LMEM_TILE_W_IN <- LMEM_TILE_PRINT_IN / 0.625
LMEM_ANAT_SIZE <- 0.18      # S2's (panels_chosen_cell_types.R render_chosen_ct)
LMEM_DCV_MAX <- round(DCV_MARKER_MAX_POINTS * (LMEM_TILE_PRINT_IN / (PAGE_W / 3))^2)   # same marks per printed square inch as S2
.lmem_mesh_cols <- function() c(paper_col("np_gallery_mesh_first"), paper_col("np_gallery_mesh_second"))
.lmem_dcv_cols  <- function() c(paper_col("dcv_em"), paper_col("dcv_em_second"))

# ---- reading the curated renders ----------------------------------------------------------------------------------
.lmem_words <- function(pdf) {
  d <- pdftools::pdf_data(pdf, font_info = TRUE)[[1]]
  d$bold <- grepl("Bold", d$font_name)
  d
}
# The PNG, not the PDF rasterised: the BANC PDF's embedded point images render garbled at 600 dpi (stripes, speckle,
# a magenta bar), and the speckle widens the ITP row to the whole page.
.lmem_raster <- function(pdf, words) {
  png <- sub("\\.pdf$", ".png", pdf); stopifnot(file.exists(png))
  im <- magick::image_read(png)
  stopifnot(abs(as.numeric(magick::image_info(im)$width) / LMEM_DPI - pdftools::pdf_pagesize(pdf)$width[1] / 72) < 0.02)
  # Text is blanked IN A PIXEL array. magick::image_draw() + rect() on these 300 dpi pages striped every tile and laid a
  # yellow cast over the MANC top row; the array route touches only the word boxes.
  a <- as.integer(magick::image_data(im, "rgba"))            # height x width x 4
  al <- a[, , 4] / 255; for (ch in 1:3) a[, , ch] <- round(a[, , ch] * al + 255 * (1 - al))   # flatten onto white
  a <- a[, , 1:3]
  k <- LMEM_DPI / 72
  for (i in seq_len(nrow(words))) {
    # 2.5 pt margin (3.5 below, for descenders and parentheses): at 1-2 pt, antialiased edges of the glyphs survived
    r0 <- max(1, floor((words$y[i] - 2.5) * k)); r1 <- min(dim(a)[1], ceiling((words$y[i] + words$height[i] + 3.5) * k))
    c0 <- max(1, floor((words$x[i] - 2.5) * k)); c1 <- min(dim(a)[2], ceiling((words$x[i] + words$width[i] + 2.5) * k))
    a[r0:r1, c0:c1, ] <- 255L
  }
  magick::image_read(a / 255)
}
# bounding box (pixels) of non-white content in an image region
# `edges` = which sides get the border guard. Left and top keep it (the region's top edge cuts through the circle of the
# row above, whose sliver the guard drops); right and bottom drop it for interior regions.
# Applied to every side it would clip the right and bottom of each MANC EM circle by ~0.04 in: the region edge
# is a cut through white space just outside the circle, not a page edge.
.lmem_bbox <- function(im, thr = 245, edges = c(left = TRUE, right = TRUE, top = TRUE, bottom = TRUE)) {
  a <- as.integer(magick::image_data(im, "gray"))[, , 1]
  ink <- a < thr
  # the rasteriser leaves a non-white line on the page's last pixel row/column; a band that runs to the page edge
  # then spans the whole page. Ignore a 0.05 in border; no content comes that close to a page or band edge.
  b <- round(0.05 * LMEM_DPI)
  if (edges[["top"]]) ink[seq_len(b), ] <- FALSE
  if (edges[["bottom"]]) ink[nrow(ink) - seq_len(b) + 1, ] <- FALSE
  if (edges[["left"]]) ink[, seq_len(b)] <- FALSE
  if (edges[["right"]]) ink[, ncol(ink) - seq_len(b) + 1] <- FALSE
  r <- which(rowSums(ink) > 0); c <- which(colSums(ink) > 0)
  if (!length(r)) return(NULL)
  c(x0 = min(c) - 1, x1 = max(c), y0 = min(r) - 1, y1 = max(r))
}
.lmem_crop <- function(im, x0, y0, x1, y1)
  magick::image_crop(im, magick::geometry_area(round(x1 - x0), round(y1 - y0), round(x0), round(y0)))

# ---- redraw ---------------------------------------------------------------------------------------------------------
# members of every type, from today's meta (ids as character: 18-digit ints lose precision as doubles). BANC: the v888
# root id (banc.meta.all$root_id), which is what the whole-cell export is keyed on.
.lmem_members <- function(ds, np_types = LMEM_NP_TYPES[[ds]]) {
  want <- unique(unlist(np_types))
  m <- if (ds == "fafb") data.frame(id = as.character(fafb.meta$root_783), cell_type = as.character(fafb.meta$cell_type),
                                    stringsAsFactors = FALSE)
       else data.frame(id = as.character(banc.meta.all$root_id), cell_type = as.character(banc.meta.all$cell_type),
                       stringsAsFactors = FALSE)
  m <- m[m$cell_type %in% want & !is.na(m$id) & nchar(m$id) > 6, ]
  m <- m[!duplicated(m$id), ]
  miss <- setdiff(want, m$cell_type)
  if (length(miss)) stop(".lmem_members(", ds, "): cell type(s) not in the meta: ", paste(miss, collapse = ", "))
  m
}

.lmem_mesh <- function(ds, id) {
  f <- file.path(LMEM_MESH_CACHE[[ds]], paste0(id, "_pts.rds"))
  if (file.exists(f)) return(readRDS(f))
  message("  .lmem_mesh: fetching ", ds, " mesh ", id, " (not in ", LMEM_MESH_CACHE[[ds]], ")")
  dir.create(LMEM_MESH_CACHE[[ds]], recursive = TRUE, showWarnings = FALSE)
  m <- if (ds == "fafb") fafbseg::read_cloudvolume_meshes(id) else bancr::banc_read_neuron_meshes(id)
  if (!length(m)) stop("no ", ds, " mesh for ", id)
  v <- nat::xyzmatrix(m[[1]]); set.seed(42)
  if (nrow(v) > LMEM_MESH_PTS) v <- v[sample.int(nrow(v), LMEM_MESH_PTS), , drop = FALSE]
  saveRDS(v, f); v
}

# The neurons of one type as a neuronlist of decimated meshes, for geom_neuron (the drawing); .lmem_mesh's point cloud
# still sets the view and the window, so the scale and framing do not change.
.lmem_meshlist <- function(ds, ids) {
  if (!exists(".cag_cache_read_small")) source("R/figures/panels_cluster_anatomy_gallery.R")
  fetch <- if (ds == "fafb") .cag_fetch_fafb else .cag_fetch_banc
  ms <- lapply(ids, function(id) {
    v <- .cag_cache_read_small(ds, id, fetch, tarface = LMEM_MESH_FACES)
    if (inherits(v, "neuronlist")) v <- v[[1]]
    if (!inherits(v, "mesh3d")) { warning(".lmem_meshlist: no drawable ", ds, " mesh for ", id, " -- neuron NOT drawn", call. = FALSE); NULL } else v
  })
  ms <- ms[!vapply(ms, is.null, NA)]
  if (!length(ms)) stop(".lmem_meshlist: no drawable mesh for any of ", length(ids), " ", ds, " neuron(s)")
  nat::as.neuronlist(ms)
}

# The meshes as one rasterised polygon layer, with an outline. nat.ggplot::geom_neuron() draws mesh faces with colour = NA,
# and at this scale (a whole brain in 1.6 in) a neurite is ~0.001 in wide: the first rebuild with it left DNp27
# and most arbors invisible. The outline (same colour) gives each face a minimum printed stroke, as the point size did for
# the clouds, while keeping the mesh's continuous edge. Triangles from geom_neuron's own projection (same rotation).
LMEM_MESH_LWD <- 0.12
.lmem_mesh_layer <- function(meshes, rot, col) {
  d <- dplyr::bind_rows(lapply(seq_along(meshes), function(i) {
    x <- nat.ggplot:::ggplot2_neuron_path.mesh3d(meshes[[i]], rotation_matrix = rot); x$group <- paste(i, x$group); x }))
  ggrastr::rasterise(ggplot2::geom_polygon(data = d, mapping = ggplot2::aes(x = .data$X, y = .data$Y, group = .data$group),
                                           fill = col, colour = col, linewidth = LMEM_MESH_LWD, inherit.aes = FALSE),
                     dpi = LMEM_OUT_DPI)
}

# Whole-cell detections with their final NP call (native nm, the meshes' frame) of the given neurons.
.lmem_np_dcvs <- function(ds, ids) {
  f <- LMEM_NP_EXTRACT[[ds]]
  if (!file.exists(f)) stop(".lmem_np_dcvs: ", f, " ABSENT: run O2 script gallery_np_final_extract.py on O2 and copy it here.")
  ids <- as.character(ids)
  d <- arrow::open_dataset(f) %>% dplyr::filter(root_id %in% ids) %>%
    dplyr::select(root_id, global_x_nm = x, global_y_nm = y, global_z_nm = z, is_np) %>% dplyr::collect() %>% as.data.frame()
  miss <- setdiff(ids, d$root_id)
  if (length(miss)) warning(".lmem_np_dcvs(", ds, "): ", length(miss), " of ", length(ids), " neurons have NO whole-cell detections in ", f,
                            ": ", paste(head(miss, 5), collapse = ", "), call. = FALSE)
  mem <- .lmem_members(ds)                        # a type with no detection at all is a gap in the extract's roster, not a result
  none <- setdiff(mem$cell_type[mem$id %in% ids], mem$cell_type[mem$id %in% d$root_id])
  if (length(none)) stop(".lmem_np_dcvs(", ds, "): no neuron of ", paste(none, collapse = ", "), " is in ", f,
                         " -- add them to O2 script npdcv/gallery_roster_extra.csv and re-run the extract.", call. = FALSE)
  d
}

# BANC (banc_np_gallery.R): the nerve cord alone, unless a neuron reaches the brain, when the row is brain + cord
# in bancr's "main" view. bancr's "vnc" view lays the cord out horizontally while "main" has it vertical, so one column
# drew the same neuropil turned 90 degrees between rows. The cord-only view is turned a quarter
# so the neck is at the top, as in "main" and as on the S14 MNad tiles (.lmem_banc_mnad_tiles).
.lmem_view <- function(ds, verts) {
  if (ds == "fafb") return(list(name = "brain", surfs = list(elmr::FAFB14.surf), rot = diag(c(1, -1, 1, 1))))
  brain <- any(vapply(verts, function(v) mean(nat::pointsinside(v, bancr::banc_brain_neuropil.surf)) > LMEM_BANC_BRAIN_FRAC, NA))
  if (brain) list(name = "brain + nerve cord", surfs = list(bancr::banc_brain_neuropil.surf, bancr::banc_vnc_neuropil.surf),
                  rot = bancr:::banc_rotation_matrices[["main"]])
  else list(name = "nerve cord", surfs = list(bancr::banc_vnc_neuropil.surf),
            rot = local({ m <- bancr:::banc_rotation_matrices[["vnc"]]; m[1:3, 4] <- 0; r <- m; r[1, ] <- -m[2, ]; r[2, ] <- m[1, ]; r }))
}

# One PNG per peptide row. Rows in the same view share one window (the surface and every neuron drawn in that view), and
# every row is drawn at one scale (inches per nm), so the anatomy is comparable down the column. Returns per peptide
# list(file, types, view, n_neurons, n_dcv, n_np, n_drawn, w_in, h_in).
.lmem_tiles <- function(ds, np_types = LMEM_NP_TYPES[[ds]], dir = tempfile(paste0("lmem_", ds, "_"))) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  proj <- function(v, rot) { p <- t(rot[1:3, 1:3] %*% t(as.matrix(v))); data.frame(X = p[, 1], Y = p[, 2]) }
  mem <- .lmem_members(ds, np_types)
  dcv <- .lmem_np_dcvs(ds, mem$id)
  dcv$cell_type <- mem$cell_type[match(dcv$root_id, mem$id)]
  rows <- lapply(names(np_types), function(np) {
    types <- np_types[[np]]
    verts <- lapply(types, function(t) lapply(mem$id[mem$cell_type == t], function(id) .lmem_mesh(ds, id)))
    view <- .lmem_view(ds, unlist(verts, recursive = FALSE))
    message(sprintf("  %s %s: %s view", ds, np, view$name))
    mesh <- dplyr::bind_rows(lapply(seq_along(types), function(j)
      dplyr::bind_rows(lapply(verts[[j]], proj, rot = view$rot)) %>% dplyr::mutate(k = j)))
    d <- dcv[dcv$cell_type %in% types, ]
    d$is_np <- d$is_np %in% TRUE        # an unlabelled detection (kind -1, is_np NA) is not drawn as NP
    n_np <- vapply(types, function(t) sum(d$is_np & d$cell_type == t), 0)
    n_all <- vapply(types, function(t) sum(d$cell_type == t), 0)
    d <- d[d$is_np, ]
    # house cap on drawn detections (theme.R DCV_MARKER_MAX_POINTS, set for an S2 tile printed PAGE_W / 3 wide), scaled
    # by printed area to this smaller tile so the marks per square inch match S2; uniform over the row's NP-DCVs
    if (nrow(d) > LMEM_DCV_MAX) { set.seed(42); d <- d[sample.int(nrow(d), LMEM_DCV_MAX), ] }
    xy <- proj(d[, c("global_x_nm", "global_y_nm", "global_z_nm")], view$rot); xy$k <- match(d$cell_type, types)
    list(peptide = np, types = types, view = view, mesh = mesh, dcv = xy,
         meshes = lapply(types, function(t) .lmem_meshlist(ds, mem$id[mem$cell_type == t])),
         n_neurons = vapply(types, function(t) sum(mem$cell_type == t), 0L), n_dcv = n_all, n_np = n_np,
         n_drawn = vapply(seq_along(types), function(j) sum(xy$k == j), 0L))
  })
  # one window per view: its surface(s) and every neuron drawn in it
  vnames <- vapply(rows, function(r) r$view$name, "")
  win <- lapply(split(seq_along(rows), vnames), function(ii) {
    v <- rows[[ii[1]]]$view
    sv <- dplyr::bind_rows(lapply(v$surfs, function(s) proj(nat::xyzmatrix(s), v$rot)))
    allp <- dplyr::bind_rows(lapply(rows[ii], `[[`, "mesh"))
    list(x = range(c(sv$X, allp$X)), y = range(c(sv$Y, allp$Y)))
  })
  in_per_nm <- LMEM_TILE_W_IN / max(vapply(win, function(w) diff(w$x), 0))   # the widest window fills the tile width
  mc <- .lmem_mesh_cols(); dc <- .lmem_dcv_cols()
  for (i in seq_along(rows)) {
    r <- rows[[i]]; w <- win[[r$view$name]]
    w_in <- diff(w$x) * in_per_nm; h_in <- diff(w$y) * in_per_nm
    g <- ggplot2::ggplot()
    for (s in r$view$surfs)
      g <- g + ggrastr::rasterise(nat.ggplot::geom_neuron(x = s, cols = rep(paper_col("structural_grey"), 2), rotation_matrix = r$view$rot,
                                                          alpha = 0.3, show.legend = FALSE), dpi = LMEM_OUT_DPI)
    # all meshes first (first type on top of the second), then every type's DCVs over them
    for (j in rev(seq_along(r$types)))
      g <- g + .lmem_mesh_layer(r$meshes[[j]], r$view$rot, mc[j])
    for (j in rev(seq_along(r$types)))
      if (any(r$dcv$k == j)) g <- g + dcv_points(r$dcv[r$dcv$k == j, ], LMEM_ANAT_SIZE, colour = dc[j], dpi = LMEM_OUT_DPI)
    g <- g + ggplot2::coord_fixed(xlim = w$x, ylim = w$y, expand = FALSE) + ggplot2::theme_void() +
      ggplot2::theme(legend.position = "none")   # geom_neuron adds a depth colour scale per call
    f <- file.path(dir, paste0(r$peptide, ".png"))
    ggplot2::ggsave(f, g, width = w_in, height = h_in, dpi = LMEM_OUT_DPI, bg = "white")
    rows[[i]]$file <- f; rows[[i]]$w_in <- w_in; rows[[i]]$h_in <- h_in
    rows[[i]]$view <- r$view$name; rows[[i]]$mesh <- NULL; rows[[i]]$dcv <- NULL; rows[[i]]$meshes <- NULL
    rows[[i]]$in_per_nm <- in_per_nm   # rendered tile inches per nm (the mesh scale bar)
  }
  stats::setNames(rows, names(np_types))
}

# One tile per peptide row (FAFB, BANC): the band from a bold peptide title to the next.
.lmem_rows <- function(ds) {
  pdf <- LMEM_PDF[[ds]]; stopifnot(file.exists(pdf))
  w <- .lmem_words(pdf); im <- .lmem_raster(pdf, w); k <- LMEM_DPI / 72
  H <- as.numeric(magick::image_info(im)$height)
  ix <- .lmem_index(); x_lm <- min(ix$x0_in[ix$dataset == ds]); stopifnot(is.finite(x_lm))
  w <- w[(w$x + w$width) / 72 < x_lm - 0.05 & !grepl("\u00b5m$|um$", w$text), ]   # mesh-side labels only
  lines <- do.call(rbind, lapply(split(w, w$y), function(g)
    data.frame(y = g$y[1], bold = g$bold[1], text = paste(g$text[order(g$x)], collapse = " "))))
  lines <- lines[order(lines$y), ]
  ti <- which(lines$bold); stopifnot(length(ti) >= 1)
  cols <- LMEM_TYPE_COLS()
  redraw <- isTRUE(LMEM_REDRAW[[ds]])
  if (redraw) {
    rd <- .lmem_tiles(ds)
    # the redraw covers every curated row; rows beyond the curated page (LMEM_NP_TYPES entries it does not draw,
    # each with an LM image in the index) are appended after them, in LMEM_NP_TYPES order
    stopifnot(all(lines$text[ti] %in% names(rd)))
    extra <- setdiff(names(rd), lines$text[ti])
    if (length(extra)) {
      miss <- extra[!extra %in% ix$peptide[ix$dataset == ds]]
      if (length(miss)) stop(".lmem_rows(", ds, "): extra row(s) with no LM image in ", LMEM_LM_INDEX, ": ", paste(miss, collapse = ", "))
    }
    cols <- .lmem_dcv_cols()
  }
  out <- lapply(seq_along(ti), function(i) {
    y_top <- lines$y[ti[i]] * k - 6 * k
    y_bot <- if (i < length(ti)) lines$y[ti[i + 1]] * k - 6 * k else H
    band <- .lmem_crop(im, 0, y_top, (x_lm - 0.05) * LMEM_DPI, y_bot)       # the meshes; the LM images come from the index
    bb <- .lmem_bbox(band); stopifnot(!is.null(bb))
    tile <- .lmem_crop(band, bb["x0"], bb["y0"], bb["x1"], bb["y1"])
    j_end <- if (i < length(ti)) ti[i + 1] - 1 else nrow(lines)
    types <- if (j_end > ti[i]) lines$text[(ti[i] + 1):j_end] else character()
    w_in <- (bb["x1"] - bb["x0"]) / LMEM_DPI; h_in <- (bb["y1"] - bb["y0"]) / LMEM_DPI; stats <- NULL
    type_names <- NULL; type_n <- NULL
    if (redraw) {
      # the redrawn tile replaces the curated one; labels carry the current neuron counts
      r <- rd[[lines$text[ti[i]]]]
      tile <- magick::image_read(r$file); w_in <- r$w_in; h_in <- r$h_in
      types <- r$types; stats <- r
      type_names <- r$types; type_n <- r$n_neurons
    }
    list(dataset = ds, peptide = lines$text[ti[i]], types = types, type_names = type_names, type_n = type_n,
         type_cols = cols[seq_along(types)], tile = tile, w_in = unname(w_in), h_in = unname(h_in), redraw = stats)
  })
  if (redraw && length(extra)) out <- c(out, lapply(extra, function(pp) {
    r <- rd[[pp]]
    list(dataset = ds, peptide = pp, types = r$types, type_names = r$types, type_n = r$n_neurons,
         type_cols = cols[seq_along(r$types)], tile = magick::image_read(r$file), w_in = r$w_in, h_in = r$h_in, redraw = r)
  }))
  out
}

# a tile resampled to its printed size at 600 dpi (the curated renders are rasterised at 600 dpi of their page
# size, so a tile drawn at scale s < 1 would otherwise embed 1/s^2 too many pixels)
.lmem_fit <- function(tile, w_print_in) {
  want <- round(w_print_in * LMEM_OUT_DPI)
  if (want >= as.numeric(magick::image_info(tile)$width)) tile else magick::image_resize(tile, paste0(want, "x"))
}

.lmem_index <- function() {
  stopifnot(file.exists(LMEM_LM_INDEX))
  x <- utils::read.csv(LMEM_LM_INDEX, stringsAsFactors = FALSE); stopifnot(all(file.exists(x$file))); x
}
# a white LM scale bar (50 um) with its label, bottom-right inside an image drawn at [x0, x1] x [y0, y1] printed inches
.lmem_bar <- function(x1, y0, img_w_in, width_um, um = LMEM_BAR_UM, pad = 0.04, colour = "white") {
  L <- img_w_in * um / width_um; bx1 <- x1 - pad; by <- y0 + pad
  list(ggplot2::annotate("segment", x = bx1 - L, xend = bx1, y = by, yend = by, linewidth = 0.5, colour = colour, lineend = "butt"),
       # label centred above the bar, 6 pt, upright mu (μ: Helvetica slants the micro sign), but
       # never past the image's right edge: over a bar shorter than its label (FAFB's wide LM fields) a centred label runs
       # off the panel and is clipped. Label width ~0.55 em per character at 6 pt.
       ggplot2::annotate("text", x = min(bx1 - L / 2, x1 - 0.02 - nchar(sprintf("%g um", um)) * 0.55 * HOUSE_PT$text / 72 / 2),
                         y = by + 0.015, label = sprintf("%g \u03bcm", um), vjust = 0,
                         size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = colour))
}
# the row's index rows with each image's turn (LMEM_LM_ROTATE): `rot`, and px_w, px_h and width_um as drawn
.lmem_lm_oriented <- function(imgs) {
  imgs$rot <- vapply(seq_len(nrow(imgs)), function(i) {
    r <- LMEM_LM_ROTATE[[imgs$dataset[i]]][imgs$peptide[i]]
    if (is.null(r) || is.na(r)) 0 else unname(r) }, 0)
  stopifnot(all(imgs$rot %in% c(0, 90, 180, 270)))
  q <- imgs$rot %in% c(90, 270); w <- imgs$px_w
  imgs$px_w[q] <- imgs$px_h[q]; imgs$px_h[q] <- w[q]
  imgs$width_um[q] <- imgs$px_w[q] * imgs$um_per_px[q]
  imgs
}
# all LM images for one row, stacked top to bottom, fitted to width w and total height h, centred in the box. The scale
# bar is drawn after any turn, so it stays horizontal.
.lmem_lm_stack <- function(p, imgs, x0, x1, y_top, y_bot, gap = 0.02) {
  a <- imgs$px_h / imgs$px_w; bw <- x1 - x0; bh <- y_top - y_bot
  wd <- min(bw, (bh - gap * (nrow(imgs) - 1)) / sum(a)); hts <- wd * a
  y <- y_top - (bh - sum(hts) - gap * (nrow(imgs) - 1)) / 2; cx <- (x0 + x1) / 2
  for (j in seq_len(nrow(imgs))) {
    im <- magick::image_read(imgs$file[j])
    rot <- if ("rot" %in% names(imgs)) imgs$rot[j] else 0
    if (rot != 0) im <- magick::image_rotate(im, 360 - rot)   # image_rotate() turns clockwise
    im <- .lmem_fit(im, wd)
    p <- p + ggplot2::annotation_raster(grDevices::as.raster(im), xmin = cx - wd / 2, xmax = cx + wd / 2, ymin = y - hts[j], ymax = y)
    p <- p + .lmem_bar(cx + wd / 2, y - hts[j], wd, imgs$width_um[j])
    y <- y - hts[j] - gap
  }
  p
}

# ---- EM inset per row: exemplar EM cut-outs in the style of S2 -----------------------------------------------------
# One circular EM cut-out per row through one soma of the row's first type (python/em_panels/build_exemplar_em_insets.py LMEM_TYPES,
# sets lmem_fafb / lmem_banc; coordinates from O2 script export_em_coords_v6.py insets_lmem_<ds>, NP-only). The PNGs are
# S2's (panels_chosen_cell_types.R render_chosen_ct): same field, NP-DCV masks in dcv_em amber, grey rim, white 500 nm bar,
# and here the same "500 nm" label on a white plaque. Size on the page is S2's: S2 tries 28% down to 20% of its tile's
# printed width (PAGE_W / 3), so 0.64 to 0.46 in. Position is S2's overlap test against the row's own neuron ink
# (meshes and DCVs; the pale neuropil may be covered), over the row's mesh half and its label band clear of the labels.
LMEM_INSET_DIR <- c(fafb = "figures/figure_1/links/lmem_insets_fafb", banc = "figures/figure_1/links/lmem_insets_banc")
LMEM_INSET_COORDS <- c(fafb = "data/derived/dcv_appearance/fafb_lmem_em_coords.csv", banc = "data/derived/dcv_appearance/banc_lmem_em_coords.csv")
LMEM_INSET_W_IN <- seq(0.28, 0.20, by = -0.01) * PAGE_W / 3
LMEM_INSET_CLEAR_MAX <- 10L    # ink pixels (of the 240 px wide tile) under the disc plus a 6% rim still counted as clear

# The inset of the first of `types` that has a current one (its type in the coordinate export, as S2 checks: the PNGs are
# never deleted, so a type that left the export would otherwise composite an older inset). Stops if none.
.lmem_em_inset <- function(ds, types) {
  co <- if (file.exists(LMEM_INSET_COORDS[[ds]]))
    utils::read.csv(LMEM_INSET_COORDS[[ds]], colClasses = "character") else NULL
  redo <- paste0("re-run on O2: DCV_EM_NP_ONLY=1 python3 O2 script export_em_coords_v6.py insets_lmem_", ds,
                 ", then python3 python/em_panels/build_exemplar_em_insets.py lmem_", ds, ".")
  for (ct in types) {
    f <- file.path(LMEM_INSET_DIR[[ds]], paste0("em_inset_", gsub("[^0-9A-Za-z_.-]", "_", ct), ".png"))
    if (!file.exists(f)) next
    if (is.null(co) || !ct %in% co$cell_type) {
      warning("S4 EM inset for ", ct, " is STALE: ", f, " exists but ", ct, " is not in ", LMEM_INSET_COORDS[[ds]],
              "; not drawn. ", redo, call. = FALSE, immediate. = TRUE)
      next
    }
    r <- co[co$cell_type == ct, ]
    return(list(file = f, cell_type = ct, soma_id = r$soma_id[1], z_index = r$z_index[1], n_masks = nrow(r)))
  }
  stop("S4 EM inset ABSENT for row (", paste(types, collapse = ", "), "): ", redo, call. = FALSE)
}

# Where the inset goes, by S2's rule (render_chosen_ct): the largest size with a clear position, trying the corners of
# the box first (bottom right, top right, bottom left), then a grid, taking the clear spot farthest from the ink. Ink is
# read from the row's own tile raster (dark mesh grey, light mesh grey, amber and blue DCVs; not the pale neuropil).
# tile_box = c(x0, x1, y0, y1) of the drawn tile, box = the area the inset may use, lab_box = the labels' area.
.lmem_inset_place <- function(tile, tile_box, box, lab_box, what) {
  sm <- magick::image_resize(tile, "240x")
  a <- as.integer(magick::image_data(sm, "rgb"))
  lum <- (a[, , 1] + a[, , 2] + a[, , 3]) / 3
  chroma <- pmax(a[, , 1], a[, , 2], a[, , 3]) - pmin(a[, , 1], a[, , 2], a[, , 3])
  idx <- which(lum < 165 | chroma > 40, arr.ind = TRUE)
  ink <- data.frame(X = tile_box[1] + (idx[, 2] - 0.5) / ncol(lum) * diff(tile_box[1:2]),
                    Y = tile_box[4] - (idx[, 1] - 0.5) / nrow(lum) * diff(tile_box[3:4]))
  hidden <- function(o, w) sum((ink$X - o[1] - w / 2)^2 + (ink$Y - o[2] - w / 2)^2 < (1.06 * w / 2)^2)
  on_label <- function(o, w) o[1] < lab_box[2] && o[1] + w > lab_box[1] && o[2] < lab_box[4] && o[2] + w > lab_box[3]
  pick <- NULL
  for (w in LMEM_INSET_W_IN) {
    if (w > diff(box[1:2]) || w > diff(box[3:4])) next
    corners <- list(br = c(box[2] - w, box[3]), tr = c(box[2] - w, box[4] - w), bl = c(box[1], box[3]))
    corners <- corners[!vapply(corners, on_label, NA, w = w)]
    h <- vapply(corners, hidden, 0, w = w)
    if (any(h <= LMEM_INSET_CLEAR_MAX)) {
      k <- which(h <= LMEM_INSET_CLEAR_MAX)[1]
      pick <- list(o = corners[[k]], w = w, where = names(corners)[k], hidden = h[[k]]); break
    }
    grid <- expand.grid(x = seq(box[1], box[2] - w, length.out = 30), y = seq(box[3], box[4] - w, length.out = 20))
    grid <- grid[!apply(grid, 1, on_label, w = w), , drop = FALSE]
    gh <- apply(grid, 1, hidden, w = w)
    cand <- which(gh <= LMEM_INSET_CLEAR_MAX)
    if (length(cand)) {
      clr <- vapply(cand, function(j) min(sqrt((ink$X - grid$x[j] - w / 2)^2 + (ink$Y - grid$y[j] - w / 2)^2)), 0)
      j <- cand[which.max(clr)]
      pick <- list(o = c(grid$x[j], grid$y[j]), w = w, where = "free", hidden = gh[j]); break
    }
  }
  if (is.null(pick)) {
    j <- which.min(gh)
    pick <- list(o = c(grid$x[j], grid$y[j]), w = w, where = "free", hidden = gh[j])
    warning(sprintf("S3 EM inset for %s: NO clear position even at %.2f in; drawn over %d ink pixels.", what, w,
                    as.integer(pick$hidden)), call. = FALSE, immediate. = TRUE)
  }
  message(sprintf("  S3 inset %s: %s, %.2f in, %d ink pixels under it", what, pick$where, pick$w, as.integer(pick$hidden)))
  pick
}

# The inset drawn at `pick`, with S2's "500 nm" label on a white plaque just above the PNG's own bar (the bar is drawn by
# build_exemplar_em_insets.py at 0.80 of the radius, r = 0.49 of the square, below the centre). Coordinates are printed
# inches, so one drawn point is 1/72.
.lmem_inset_layers <- function(inset, pick) {
  o <- pick$o; w <- pick$w; pt <- 1 / 72
  cx <- o[1] + w / 2; by <- o[2] + w / 2 - 0.392 * w; ly <- by + 0.035 * w + 3.6 * pt
  list(ggplot2::annotation_raster(png::readPNG(inset$file, native = TRUE), xmin = o[1], xmax = o[1] + w, ymin = o[2], ymax = o[2] + w),
       ggplot2::annotate("rect", xmin = cx - 12 * pt, xmax = cx + 12 * pt, ymin = by + 0.035 * w, ymax = ly + 3.6 * pt,
                         fill = "white", colour = NA),
       ggplot2::annotate("text", x = cx, y = ly, label = "500 nm", hjust = 0.5, vjust = 0.5,
                         size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black"))
}

# ---- (a, b) one dataset's column ---------------------------------------------------------------------------------
# Layout in printed inches; saved at house_w(slot) so it places at 0.625 with type on the ladder.
lmem_np_gallery <- function(ds, slot_in = PAGE_W / 2, gap = 0.08, row_gap = 0.10) {
  rows <- .lmem_rows(ds); ix <- .lmem_index(); ix <- ix[ix$dataset == ds, ]
  stopifnot(setequal(unique(ix$peptide), vapply(rows, function(r) r$peptide, "")))
  # printed width inside the tag gutter, less a house gap: at slot_in - 8/72 the LM column ran to the cell edge and (b)'s
  # letter sat 0.03 in from it, so (a) and (b) read as one strip
  W  <- slot_in - 8 / 72 - 0.10
  lm_w <- (W - gap) / 2; Wm <- W - lm_w - gap  # mesh and LM halves, as on the curated pages
  s  <- Wm / max(vapply(rows, function(r) r$w_in, 0))   # One scale for every row: anatomy comparable down the column
  lh_t <- HOUSE_PT$title * 1.2 / 72; lh <- HOUSE_PT$text * 1.2 / 72
  # DCV-rich types (median soma NP-DCV density above data/thresholds/peptidergic_threshold.rds, dcv_rich_types()) are named in bold, the house marking
  rich <- dcv_rich_types(ds)
  # printed width of a string at HOUSE_PT$text (coordinates here are printed inches), to set "(n = N)" beside its name
  str_in <- function(x) { grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    grid::convertWidth(grid::grobWidth(grid::textGrob(x, gp = grid::gpar(fontsize = HOUSE_PT$text, fontfamily = "Helvetica"))),
                       "inches", valueOnly = TRUE) }
  bar_h <- 0.03 + HOUSE_PT$text * 1.2 / 72 + 0.02    # the mesh scale bar's band under the last row: bar with its label above
  p <- ggplot2::ggplot() + ggplot2::theme_void()
  y <- 0; slots <- list()
  for (ri in seq_along(rows)) {
    r <- rows[[ri]]; last <- ri == length(rows)
    lab_h <- lh_t + lh * length(r$types)
    mh <- r$h_in * s; mw <- r$w_in * s
    im_r <- ix[ix$peptide == r$peptide, ]; im_r <- .lmem_lm_oriented(im_r[order(im_r$k), ])
    # the row is as tall as its meshes or its LM images at the LM column's width, whichever is taller -- but a portrait
    # image may not stretch the row past its meshes (e.g. Pm09's AstA image at full column
    # width would make a 2.6 in row and a 9.24 in page). It is capped at the mesh height, or LMEM_LM_MIN_H of the column width
    # if that is taller, and .lmem_lm_stack() then fits it inside the box at a narrower width.
    mesh_rh <- lab_h + mh + if (last && !is.null(r$redraw)) bar_h else 0
    lm_h <- lm_w * sum(im_r$px_h / im_r$px_w) + 0.02 * (nrow(im_r) - 1)
    rh <- max(mesh_rh, min(lm_h, max(mesh_rh, LMEM_LM_MIN_H * lm_w)))
    # labels: left-aligned at the mesh area's left edge, in a band above the mesh (tile titles
    # top-left on every gallery). The peptide is plain black at the title size (bold is for DCV-rich type names).
    p <- p + ggplot2::annotate("text", x = 0, y = -(y + lh_t / 2), label = r$peptide, hjust = 0, vjust = 0.5,
                               size = pt_size(HOUSE_PT$title), family = "Helvetica", colour = "black")
    for (j in seq_along(r$types)) {
      yj <- -(y + lh_t + lh * (j - 0.5))
      if (is.null(r$type_n)) {   # rows cut from the curated render: one label in its type colour
        p <- p + ggplot2::annotate("text", x = 0, y = yj, label = r$types[j], hjust = 0, vjust = 0.5,
                                   size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = r$type_cols[j])
        next
      }
      # the name in black, bold when DCV-rich, after a swatch in its DCV colour (the key to the dots): amber text on
      # white is the least legible label colour. No "(n = N)": counts go to the
      # stats sidecar (build_lmem_galleries()).
      sw <- HOUSE_PT$text * 0.7 / 72
      p <- p + ggplot2::annotate("point", x = sw / 2, y = yj, shape = 16, size = sw * 25.4 / 0.625 * 0.9,
                                 colour = r$type_cols[j]) +
        ggplot2::annotate("text", x = sw + 0.03, y = yj, label = r$type_names[j], hjust = 0, vjust = 0.5,
                          fontface = if (r$type_names[j] %in% rich) "bold" else "plain",
                          size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black")
    }
    x0 <- (Wm - mw) / 2
    p <- p + ggplot2::annotation_raster(grDevices::as.raster(.lmem_fit(r$tile, mw)), xmin = x0, xmax = x0 + mw,
                                        ymin = -(y + lab_h + mh), ymax = -(y + lab_h))
    # EM inset (see .lmem_em_inset): anywhere in the row's mesh half -- label band included, clear of the labels -- down to
    # the row's foot, or to the mesh's foot on the last row, whose scale bar sits below it
    inset <- if (!is.null(r$type_n)) .lmem_em_inset(ds, r$types) else NULL
    inset_txt <- NA_character_
    if (!is.null(inset)) {
      lab_w <- max(str_in(r$peptide) * HOUSE_PT$title / HOUSE_PT$text,
                   HOUSE_PT$text * 0.7 / 72 + 0.03 + 1.1 * max(vapply(r$type_names, str_in, 0))) + 0.04
      pick <- .lmem_inset_place(r$tile, tile_box = c(x0, x0 + mw, -(y + lab_h + mh), -(y + lab_h)),
                                box = c(0, Wm, if (last) -(y + lab_h + mh) else -(y + rh), -y),
                                lab_box = c(0, lab_w, -(y + lab_h), -y), what = paste(ds, r$peptide, inset$cell_type))
      p <- p + .lmem_inset_layers(inset, pick)
      inset_txt <- sprintf("%s, cell body %s (the type's neuron with the most cell body detections), section %s, %s NP-DCV masks; %.2f in on the page, %s",
                           inset$cell_type, inset$soma_id, inset$z_index, inset$n_masks, pick$w, pick$where)
    }
    # one mesh scale bar per column (one scale per column), under the last row's tile at its right edge, its label
    # centred above the bar, 6 pt, upright mu
    if (last && !is.null(r$redraw)) {
      L <- LMEM_MESH_BAR_UM * 1000 * r$redraw$in_per_nm * s; bx1 <- x0 + mw; by <- -(y + lab_h + mh) - bar_h + 0.012
      p <- p + ggplot2::annotate("segment", x = bx1 - L, xend = bx1, y = by, yend = by, linewidth = 0.5, colour = "black", lineend = "butt") +
        ggplot2::annotate("text", x = bx1 - L / 2, y = by + 0.012, label = sprintf("%g \u03bcm", LMEM_MESH_BAR_UM), hjust = 0.5, vjust = 0,
                          size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black")
    }
    # LM images beside the row
    p <- .lmem_lm_stack(p, im_r, Wm + gap, W, -y, -(y + rh))
    f <- paste(im_r$file, collapse = "; ")
    slots[[r$peptide]] <- data.frame(dataset = ds, peptide = r$peptide, types = paste(r$types, collapse = "; "),
                                     type_n = if (is.null(r$type_n)) NA_character_ else
                                       paste(sprintf("%s n = %d", r$type_names, r$type_n), collapse = "; "),
                                     lm_image = f, lm_width_um = paste(round(im_r$width_um), collapse = "; "),
                                     lm_rot = paste(im_r$rot, collapse = "; "),
                                     view = if (is.null(r$redraw)) NA_character_ else r$redraw$view,
                                     np_dcv = if (is.null(r$redraw)) NA_character_ else
                                       paste(sprintf("%s %s of %s detections NP, %s drawn", r$redraw$types,
                                                     format(r$redraw$n_np, big.mark = ","), format(r$redraw$n_dcv, big.mark = ","),
                                                     format(r$redraw$n_drawn, big.mark = ",")), collapse = "; "),
                                     em_inset = inset_txt, stringsAsFactors = FALSE)
    y <- y + rh + row_gap
  }
  H <- y - row_gap
  p <- p + ggplot2::coord_fixed(xlim = c(0, W), ylim = c(-H, 0), expand = FALSE)
  attr(p, "lmem") <- list(W = W, H = H, scale = s, rows = do.call(rbind, slots), rich = intersect(unlist(lapply(rows, `[[`, "type_names")), rich))
  p
}


# ---- BANC meshes for the MNad tiles ------------------------------------------------------------------------------
# BANC meshes, not MANC ones, for the given cell types. The left half of each S16
# tile is drawn from BANC meshes (the S2 idiom: pale neuropil, neurons in opaque dark grey, one shared window), of
# renamed many MANC types (many-to-many: MNad13 is EFFabg44/48/49, MNad03 is EFFabg47/48 ...), so the match is made on the
# type-name columns, and
# only the neurons carrying the MNad name are drawn, never the whole renamed cell type. Types with no BANC
# counterpart keep their tile (the neuropil and a note) rather than a drawing from another type.
# The window is the posterior cord: every MNad arbour lies in the metathoracic and abdominal
# neuromeres, and the whole-cord window drew them in ~0.5 in of a tall, narrow cord. The shared window is cut to the
# T3 + abdominal neuropils (BANC court regions) plus the drawn neurons below them; processes running further anterior
# (MNad18, MNad21) leave the top of the frame, which the legend states.
LMEM_MNAD_CROP_REGIONS <- c("COURT_vnc_MetaNM-T3", "COURT_vnc_ABDNM")
LMEM_MNAD_BAR_UM <- 100        # the mesh scale bar, first tile only (one window, one scale)
# The EM circle is drawn at 0.85 of its column-filling size so the mesh column gains its width;
# the circle still shows the whole soma. The LM image keeps its height.
LMEM_MNAD_EM_K <- 0.85
# No NP-DCV overlay on these tiles: the BANC whole-cell NP flags are on GCS only and
# O2 script gallery_np_final_extract.py has no extract for these MNad neurons. The neurons are grey, as in the
# S2/S3 idiom, with no DCVs.
LMEM_MNAD_TYPES <- c("MNad13", "MNad59", "MNad38", "MNad27", "MNad18", "MNad21", "MNad25", "MNad52", "MNad03", "MNad07", "MNad37")

.lmem_banc_mnad_members <- function(types = LMEM_MNAD_TYPES) {
  if (!exists("banc.meta.all")) { source("R/startup/load_meta.R") }
  m <- banc.meta.all
  # Match rule: manc_cell_type OR malecns_cell_type equals the MNad name (plus BANC cell_type, which
  # carries an MNad name for MNad07 only). NBLAST-only matches (manc_nblast_match, malecns_nblast_match) stay out, as
  # do "auto:" type calls. malecns_cell_type is not among the loader's annot.cols, so it is read from the same meta
  # feather and joined on the v888 id (banc.meta.all$root_id is banc_888_id after normalise_root_id()).
  mf <- as.data.frame(arrow::read_feather(dcv_source_file(paste0(banc.version, "_meta.feather")),
                                          col_select = c("banc_888_id", "malecns_cell_type")))
  if (!"malecns_cell_type" %in% colnames(mf)) stop(".lmem_banc_mnad_members: no malecns_cell_type in the BANC meta feather")
  m$malecns_cell_type <- mf$malecns_cell_type[match(as.character(m$root_id), as.character(mf$banc_888_id))]
  if (mean(is.na(match(as.character(m$root_id), as.character(mf$banc_888_id)))) > 0.01)
    warning(".lmem_banc_mnad_members: over 1% of banc.meta.all root_ids miss the meta feather's banc_888_id -- the maleCNS match is incomplete")
  out <- do.call(rbind, lapply(types, function(t) {
    h <- (m$manc_cell_type %in% t) | (m$malecns_cell_type %in% t) | (m$cell_type %in% t)
    if (!any(h)) return(NULL)
    data.frame(ct = t, id = as.character(m$root_id[h]), side = as.character(m$side[h]),
               banc_cell_type = as.character(m$cell_type[h]), dcv_val = NA_real_, stringsAsFactors = FALSE)
  }))
  for (t in types) message(sprintf("  BANC match %s: %d neuron(s)%s", t, sum(out$ct == t),
    if (any(out$ct == t)) paste0(" (cell_type ", paste(names(table(out$banc_cell_type[out$ct == t])), table(out$banc_cell_type[out$ct == t]), collapse = ", "), ")") else " -- NO BANC counterpart"))
  out
}

# One PNG per type at its printed size (mesh_h_in tall), all in one shared window. Returns list(files, n_drawn, aspect).
.lmem_banc_mnad_tiles <- function(types, mesh_h_in, max_w_in, dir = tempfile("lmem_banc_")) {
  if (!exists(".cag_panel")) source("R/figures/panels_cluster_anatomy_gallery.R")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  mem <- .lmem_banc_mnad_members(types)
  surf <- bancr::banc_vnc_neuropil.surf
  # the "vnc" view lays the cord out horizontally; turned a quarter so the neck is at the top, as on the curated tiles
  rot <- local({ m <- bancr:::banc_rotation_matrices[["vnc"]]; m[1:3, 4] <- 0; r <- m; r[1, ] <- -m[2, ]; r[2, ] <- m[1, ]; r })
  preps <- lapply(types, function(t) {
    pick <- mem[mem$ct == t, , drop = FALSE]
    if (!nrow(pick)) return(list(cluster = t, surf = surf, rot = rot, blank = TRUE, labels = "", label_cols = "black",
                                 label_face = "plain", draw = list(), bb = NULL, n_drawn = 0L))
    pr <- .cag_tile_prep(cluster = t, ds_name = "banc", mem = NULL, surf = surf, rot = rot, fetch = .cag_fetch_banc,
                         vnc_panel = TRUE, pick_in = pick, all_members = TRUE, faces_in = 40000L, faces_frac_in = 0.12)
    if (is.null(pr)) stop("no usable BANC mesh for ", t, " although ", nrow(pick), " neuron(s) match")
    pr$labels <- ""; pr$label_cols <- "black"; pr$label_face <- "plain"; pr
  })
  win <- .cag_window(surf, rot, bbs = lapply(preps, `[[`, "bb"), n_labels = 1L, what = "BANC nerve cord, MNad tiles", cell_w = 0.5)
  win$n_labels <- 1L
  # crop to the posterior cord (see LMEM_MNAD_CROP_REGIONS): the T3 + abdominal neuropils, widened to the drawn neurons'
  # posterior ends and side extents, plus a 4% pad. No label band: the gallery draws its own labels.
  crop <- subset(bancr::banc_vnc_neuropils.surf, LMEM_MNAD_CROP_REGIONS)
  cxy <- t(rot[1:3, 1:3] %*% t(nat::xyzmatrix(crop)))
  nbb <- do.call(rbind, lapply(Filter(Negate(is.null), lapply(preps, `[[`, "bb")), function(b) unlist(b)))
  xr <- range(cxy[, 1], nbb[, 1:2]); yr <- c(min(cxy[, 2], nbb[, 3]), max(cxy[, 2]))
  pad <- 0.04 * max(diff(xr), diff(yr))
  win$x <- xr + c(-pad, pad); win$y <- yr + c(-pad, pad)
  aspect <- diff(win$y) / diff(win$x)
  w_in <- mesh_h_in / aspect; h_in <- mesh_h_in
  if (w_in > max_w_in) { w_in <- max_w_in; h_in <- w_in * aspect }
  files <- character(); n_drawn <- integer()
  for (pr in preps) {
    # opaque dark grey (the S2/S3 mesh grey), not the amber reserved for DCVs
    g <- .cag_panel(pr, win = win, neuron_col = unname(paper.cols[["np_gallery_mesh_first"]]), neuron_alpha = 1, surf_alpha = 0.22)
    f <- file.path(dir, paste0(pr$cluster, ".png"))
    ggplot2::ggsave(f, g, width = w_in, height = h_in, dpi = LMEM_OUT_DPI, bg = "white", limitsize = FALSE)
    files[pr$cluster] <- f; n_drawn[pr$cluster] <- pr$n_drawn
  }
  list(files = files, n_drawn = n_drawn, w_in = w_in, h_in = h_in, members = mem, win_w_nm = diff(win$x), win = win)
}

# ---- S21: MANC MNad types ---------------------------------------------------------------------------------------
# One EM circle's own ring, on the curated grey page (height x width): radial rays from a seed, each stopping at the first
# run of white past 0.85 r0, then a least-squares circle with outliers dropped. Rays that catch the near-touching circle
# of the next row, or a pale stretch of EM inside the ring, are the outliers. Returns the outer edge of the ring.
.lmem_ring_fit <- function(a, cx0, cy0, r0, white = 245, run = 4L) {
  th <- seq(0, 2 * pi, length.out = 721)[-721]; cx <- cx0; cy <- cy0; r <- r0; keep <- rep(TRUE, length(th))
  for (pass in 1:3) {
    edge <- vapply(th, function(t) {
      rr <- seq(0.85 * r, 1.08 * r, by = 0.5)
      v <- a[cbind(pmin(nrow(a), pmax(1, ceiling(cy + rr * sin(t)))), pmin(ncol(a), pmax(1, ceiling(cx + rr * cos(t)))))] > white
      w <- stats::filter(v, rep(1, 2L * run + 1L), sides = 1) == 2L * run + 1L    # run px of white along the ray (0.5 px steps)
      h <- which(w); if (length(h)) rr[h[1]] - run else NA_real_
    }, 0)
    x <- cx + edge * cos(th); y <- cy + edge * sin(th); keep <- !is.na(edge)
    for (it in 1:5) {          # Kasa fit, then drop rays more than 2 px off it
      f <- stats::lm.fit(cbind(1, x[keep], y[keep]), x[keep]^2 + y[keep]^2)$coefficients
      cx <- f[[2]] / 2; cy <- f[[3]] / 2; r <- sqrt(f[[1]] + cx^2 + cy^2)
      keep <- !is.na(edge) & abs(sqrt((x - cx)^2 + (y - cy)^2) - r) <= 2
    }
  }
  c(cx = cx, cy = cy, r = r, frac_rays = mean(keep))
}
# The complete disc from the curated page: a square around the fitted ring, everything outside the ring transparent
# (antialiased over 1 px), so no neighbouring circle or page white comes with it.
.lmem_disc <- function(im, ring) {
  pad <- 2L; x0 <- floor(ring[["cx"]] - ring[["r"]]) - pad; y0 <- floor(ring[["cy"]] - ring[["r"]]) - pad
  side <- ceiling(2 * ring[["r"]]) + 2L * pad + 1L
  a <- as.integer(magick::image_data(magick::image_crop(im, magick::geometry_area(side, side, x0, y0)), "rgba"))   # h x w x 4
  stopifnot(dim(a)[1] == side, dim(a)[2] == side)
  d <- sqrt(outer((seq_len(side) - 0.5 + y0 - ring[["cy"]])^2, (seq_len(side) - 0.5 + x0 - ring[["cx"]])^2, `+`))
  a[, , 4] <- round(255 * pmin(1, pmax(0, ring[["r"]] + 0.5 - d)))
  magick::image_read(a / 255)
}
# The curated page is a 3 x 4 grid of (skeleton | EM circle) tiles; each tile's label is two lines ("MNad13", "n = 12").
lmem_manc_gallery <- function(slot_in = PAGE_W, ncol = 3, col_gap = 0.10, row_gap = 0.08) {
  pdf <- LMEM_PDF[["manc"]]; stopifnot(file.exists(pdf))
  w <- .lmem_words(pdf); im <- .lmem_raster(pdf, w); k <- LMEM_DPI / 72
  Wpx <- as.numeric(magick::image_info(im)$width); Hpx <- as.numeric(magick::image_info(im)$height)
  nm <- w[grepl("^MNad", w$text), ]
  nn <- w[w$text != "n" & w$text != "=" & !grepl("^MNad", w$text), ]       # the counts
  ys <- sort(unique(nm$y)); colw <- Wpx / ncol
  # row boundaries: the emptiest pixel row in the 0.6 in above each label row (a fixed offset would cut through the
  # circles of the row above)
  gray <- as.integer(magick::image_data(im, "gray"))[, , 1]
  g <- gray < 245
  cut <- vapply(ys, function(y) { hi <- round(y * k); lo <- max(1, hi - round(0.6 * LMEM_DPI))
                                  lo - 1 + which.min(rowSums(g[lo:hi, , drop = FALSE])) }, 0)
  # column boundaries: just right of each column's EM circles. The circles end past the page's thirds (column 1's at
  # 4.22 in of 12.6), so an even split -- or the emptiest column near the third -- clipped them.
  dk <- colSums(gray < 120) > 50
  rr <- rle(dk); e <- cumsum(rr$lengths); st <- e - rr$lengths + 1
  circ <- data.frame(x0 = st[rr$values], x1 = e[rr$values]); circ <- circ[circ$x1 - circ$x0 > 1.5 * LMEM_DPI, ]
  stopifnot(nrow(circ) == ncol)
  cb <- c(0, circ$x1[seq_len(ncol - 1)] + round(0.015 * LMEM_DPI), Wpx)
  tiles <- lapply(seq_len(nrow(nm)), function(i) {
    r <- match(nm$y[i], ys); cl <- findInterval(nm$x[i] * k, cb, rightmost.closed = TRUE) - 1
    y0 <- cut[r]; y1 <- if (r < length(ys)) cut[r + 1] else Hpx
    reg <- .lmem_crop(im, cb[cl + 1], y0, cb[cl + 2], y1)
    bb <- .lmem_bbox(reg, edges = c(left = TRUE, right = cl == ncol - 1, top = TRUE, bottom = r == length(ys))); stopifnot(!is.null(bb))
    cnt <- nn[abs(nn$y - (nm$y[i] + 12)) < 8 & abs(nn$x - nm$x[i]) < 60, ]
    stopifnot(nrow(cnt) == 1)
    # The EM circle is cut by its own ring, not by the tile region. The curated circles run past the emptiest pixel
    # row that bounds a region, so a circle cropped to its region would lose its bottom (9 of 11 flat). The fit
    # searches across the row boundary.
    r0 <- (circ$x1[cl + 1] - circ$x0[cl + 1]) / 2
    ring <- .lmem_ring_fit(gray, (circ$x0[cl + 1] + circ$x1[cl + 1]) / 2, nm$y[i] * k + r0, r0)
    message(sprintf("  EM ring %s: centre (%.1f, %.1f) px, diameter %.1f px, %.0f%% of rays on the fit",
                    nm$text[i], ring[["cx"]], ring[["cy"]], 2 * ring[["r"]], 100 * ring[["frac_rays"]]))
    stopifnot(ring[["frac_rays"]] > 0.8)
    em_x1 <- ring[["cx"]] + ring[["r"]] - cb[cl + 1] - bb["x0"]         # the ring's right edge, in tile pixels
    list(type = nm$text[i], n = cnt$text, order = (r - 1) * ncol + cl, disc = .lmem_disc(im, ring), ring = ring,
         w_in = unname(max(bb["x1"] - bb["x0"], em_x1)) / LMEM_DPI, h_in = 2 * ring[["r"]] / LMEM_DPI,
         em = c(x0 = unname(em_x1) - 2 * ring[["r"]], x1 = unname(em_x1)) / LMEM_DPI)
  })
  tiles <- tiles[order(vapply(tiles, function(t) t$order, 0))]
  W <- slot_in - 8 / 72; cw <- (W - col_gap * (ncol - 1)) / ncol
  s <- cw / max(vapply(tiles, function(t) t$w_in, 0))
  lh <- HOUSE_PT$text * 1.25 / 72
  rowh0 <- lh + max(vapply(tiles, function(t) t$h_in, 0)) * s       # the row at the curated circle size (sets the LM image)
  K <- LMEM_MNAD_EM_K; rowh <- lh + max(vapply(tiles, function(t) t$h_in, 0)) * s * K
  lk <- .lmem_index(); lk <- lk[lk$dataset == "manc", ]; stopifnot(nrow(lk) == 1)
  # the left half of each tile is a BANC mesh drawing (not the MANC skeleton); only the EM circle is kept
  # the circle keeps its right edge and shrinks by K, so the mesh column runs to its new left edge
  em_l <- function(t) t$em[["x1"]] * s - (t$em[["x1"]] - t$em[["x0"]]) * s * K     # circle's left edge, tile inches
  mesh_w <- min(vapply(tiles, em_l, 0)) - 0.04
  mesh_h <- min(vapply(tiles, function(t) t$h_in, 0)) * s * K
  bm <- .lmem_banc_mnad_tiles(vapply(tiles, function(t) t$type, ""), mesh_h, mesh_w)
  for (i in seq_along(tiles)) {
    t <- tiles[[i]]
    tiles[[i]]$n <- as.character(bm$n_drawn[[t$type]])
  }
  nrow_ <- ceiling((length(tiles) + 1) / ncol)
  p <- ggplot2::ggplot() + ggplot2::theme_void()
  for (i in seq_along(tiles)) {
    t <- tiles[[i]]; r <- (i - 1) %/% ncol; cl <- (i - 1) %% ncol
    x0 <- cl * (cw + col_gap); y0 <- r * (rowh + row_gap)
    p <- p + ggplot2::annotate("text", x = x0, y = -(y0 + lh / 2), hjust = 0, vjust = 0.5,
                               # "(n = N)" kept on this panel, an exception to the panel rule: the reader needs to see how many BANC neurons
                               # each tile draws
                               label = sprintf("%s (n = %s)", t$type, t$n),
                               size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black") +
      ggplot2::annotation_raster(grDevices::as.raster(.lmem_fit(t$disc, (t$em[["x1"]] - t$em[["x0"]]) * s * K)),
                                 xmin = x0 + em_l(t), xmax = x0 + t$em[["x1"]] * s,
                                 ymin = -(y0 + lh + t$h_in * s * K), ymax = -(y0 + lh)) +
      ggplot2::annotation_raster(grDevices::as.raster(magick::image_read(bm$files[[t$type]])),
                                 xmin = x0 + (mesh_w - bm$w_in) / 2, xmax = x0 + (mesh_w + bm$w_in) / 2,
                                 ymin = -(y0 + lh + bm$h_in), ymax = -(y0 + lh))
    # "no BANC match" on a type with no BANC counterpart
    if (bm$n_drawn[[t$type]] == 0L)
      p <- p + ggplot2::annotate("text", x = x0 + mesh_w / 2, y = -(y0 + lh + bm$h_in * 0.5), label = "no BANC\nmatch",
                                 fontface = "italic", lineheight = 0.9, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black")
    if (i == 1)     # 100 um bar on the first mesh tile, bottom right (the cord tip is central, so the corner is clear)
      p <- p + .lmem_bar(x0 + (mesh_w + bm$w_in) / 2, -(y0 + lh + bm$h_in), bm$w_in, bm$win_w_nm / 1000,
                         um = LMEM_MNAD_BAR_UM, pad = 0.02, colour = "black")
    if (i == 1) {   # 2 um scale bar inside the first EM field, bottom right, white, label above
      d_in <- (t$em[["x1"]] - t$em[["x0"]]) * s * K; bar <- d_in * 2 / LMEM_EM_FIELD_UM; R <- d_in / 2
      cx <- x0 + em_l(t) + R; cy <- -(y0 + lh) - R
      bx1 <- cx + 0.55 * R; by <- cy - 0.72 * R      # (0.55, -0.72) R lies inside the disc, as does the bar's left end
      p <- p + ggplot2::annotate("segment", x = bx1 - bar, xend = bx1, y = by, yend = by, linewidth = 0.5, colour = "white",
                                 lineend = "butt") +
        ggplot2::annotate("text", x = bx1 - bar / 2, y = by + 0.015, label = "2 \u03bcm", vjust = 0,
                          size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "white")
    }
  }
  # the light-microscopy image ("Lk > GFP") in the next grid slot, at the tiles' height, with its own 50 um bar
  i <- length(tiles) + 1; r <- (i - 1) %/% ncol; cl <- (i - 1) %% ncol
  x0 <- cl * (cw + col_gap); y0 <- r * (rowh + row_gap)
  ih <- rowh0 - lh; iw <- ih * lk$px_w / lk$px_h; if (iw > cw) { iw <- cw; ih <- cw * lk$px_h / lk$px_w }
  p <- p + ggplot2::annotate("text", x = x0, y = -(y0 + lh / 2), hjust = 0, vjust = 0.5, label = lk$label,
                             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black") +
    ggplot2::annotation_raster(grDevices::as.raster(.lmem_fit(magick::image_read(lk$file), iw)),
                               xmin = x0, xmax = x0 + iw, ymin = -(y0 + lh + ih), ymax = -(y0 + lh)) +
    .lmem_bar(x0 + iw, -(y0 + lh + ih), iw, lk$width_um)
  H <- (nrow_ - 1) * rowh + max(rowh, lh + ih) + (nrow_ - 1) * row_gap + 0.10   # the LM image may make the last row taller
  p <- p + ggplot2::coord_fixed(xlim = c(0, W), ylim = c(-H, 0), expand = FALSE)
  attr(p, "lmem") <- list(W = W, H = H, scale = s, n_tiles = length(tiles),
                          types = vapply(tiles, function(t) t$type, ""), lm = lk, banc = bm,
                          rings = do.call(rbind, lapply(tiles, function(t) t$ring)))
  p
}

# ---- build -------------------------------------------------------------------------------------------------------
build_lmem_galleries <- function(datasets = c("fafb", "banc"), manc = TRUE) {
  out <- list()
  for (ds in datasets) {
    p <- lmem_np_gallery(ds); a <- attr(p, "lmem")
    nm <- sprintf("lmem_np_gallery_%s", ds)
    save_panel(p, nm, a$W / 0.625, a$H / 0.625, fig = "figure_1", h_main = a$H / 0.625)
    write_stat_sidecar(file.path("figures", "figure_1", "links", nm),
      sprintf("LM-EM matches, %s: neuropeptide cell types (M. Zandawala)", toupper(ds)), c(
        sprintf("Rows: %d peptides; mesh scale %.2f of Meet's render (one scale per column; mesh scale bar %g um under the last row)",
                nrow(a$rows), a$scale, LMEM_MESH_BAR_UM),
        sprintf("Type names in bold: DCV-rich (cell type median cell body NP-DCV density above data/thresholds/peptidergic_threshold.rds, dcv_rich_types()): %s",
                if (length(a$rich)) paste(a$rich, collapse = ", ") else "none"),
        sprintf("Row %s: %s; LM image(s): %s (field width as drawn %s um; turned %s degrees counter-clockwise); scale bars 50 um",
                a$rows$peptide, a$rows$types, a$rows$lm_image, a$rows$lm_width_um, a$rows$lm_rot),
        # neurons per type, which the tile titles no longer print
        sprintf("Row %s neurons per type: %s", a$rows$peptide, a$rows$type_n),
        sprintf("Row %s EM inset: %s", a$rows$peptide, a$rows$em_inset),
        sprintf(paste("EM insets: python/em_panels/build_exemplar_em_insets.py lmem_%s (S2's builder and style: 3 um field, one section, NP-DCV masks",
                      "of the v6 instance volume in dcv_em amber, white 500 nm bar) from %s (O2 script export_em_coords_v6.py insets_lmem_%s,",
                      "DCV_EM_NP_ONLY=1); S2's size and overlap rule (0.64 to 0.46 in, clear of the neuron's ink)"), ds, LMEM_INSET_COORDS[[ds]], ds),
        if (isTRUE(LMEM_REDRAW[[ds]])) c(
          sprintf("Row %s NP-DCVs (whole-cell v2, is_np of %s; %s): %s",
                  a$rows$peptide, LMEM_NP_RULE[[ds]], basename(LMEM_NP_EXTRACT[[ds]]), a$rows$np_dcv),
          sprintf("Row %s view: %s", a$rows$peptide, a$rows$view),
          sprintf(paste("Meshes REDRAWN here: rendered meshes (filled, outlined mesh faces, decimated to %d faces; %d-vertex clouds set the window), dark grey %s (first type) / light grey %s (second type),",
                        "NP-DCVs amber / blue; at most %s detections drawn per row (uniform subsample, S2's cap scaled by tile area); members from",
                        "%s (cell_type); cell types per peptide from Meet's final page (FAFB: LNd_b out of the ground truth); one scale per column"),
                  LMEM_MESH_FACES, LMEM_MESH_PTS, paper_col("np_gallery_mesh_first"), paper_col("np_gallery_mesh_second"),
                  format(LMEM_DCV_MAX, big.mark = ","), if (ds == "fafb") "fafb.meta" else "banc.meta.all, v888 root_id"))
        else "Meshes cut from Meet's render (types colored amber / blue); not redrawn with NP-DCVs",
        sprintf("Source: %s (M. Zandawala, final 2026-10-23)", LMEM_PDF[[ds]]),
        "producer: R/analysis/thm/{fafb,banc}_np_gallery.R (Meet's rows, LM placement); python/em_panels/extract_lm_images.py (LM images, scales); O2 script gallery_np_final_extract.py (NP-DCV extract); R/figures/panels_lmem_galleries.R (redraw, layout, labels)"))
    out[[ds]] <- a
  }
  if (manc) out$manc <- lmem_save_manc_gallery()
  invisible(out)
}
lmem_save_manc_gallery <- function() {
  p <- lmem_manc_gallery(); a <- attr(p, "lmem")
  save_panel(p, "lmem_mnad_gallery_manc", a$W / 0.625, a$H / 0.625, fig = "figure_4", h_main = a$H / 0.625)
  write_stat_sidecar(file.path("figures", "figure_4", "links", "lmem_mnad_gallery_manc"),
    "MNad types matched to light microscopy (M. Zandawala): BANC meshes and one MANC cell body EM field", c(
      sprintf("Types: %d (%s); EM tile scale %.2f of Meet's render", a$n_tiles, paste(a$types, collapse = ", "), a$scale),
      sprintf("BANC neurons drawn per type (manc_cell_type, malecns_cell_type or cell_type == the MNad name, ASB 2026-11-09; NBLAST-only and 'auto:' calls left out; banc_888): %s",
              paste(sprintf("%s %d", names(a$banc$n_drawn), a$banc$n_drawn), collapse = ", ")),
      sprintf("BANC neurons matched before the neck cut: %s",
              paste(sprintf("%s %d", a$types, vapply(a$types, function(t) sum(a$banc$members$ct == t), 0L)), collapse = ", ")),
      "Types with no BANC counterpart (n = 0) keep their tile, with the neuropil and the note \"no BANC match\"; tile titles give n, BANC neurons drawn",
      paste("MNad59, MNad37: no BANC neuron by any of seven routes (manc_cell_type, cell_type, malecns_cell_type, manc_match,",
            "manc_nblast_match, malecns_match, malecns_nblast_match; checked 2026-11-09)"),
      paste("MNad27: no BANC match by type name. Three BANC neurons NBLAST-match MANC MNad27 (720575941628672825,",
            "720575941632513004, 720575941513405786; BANC EFFabg36, EFFabg36, EFFabg38), but both type columns call them MNad18",
            "(one MNad21 by malecns_cell_type), so they are drawn on those tiles, not on MNad27's"),
      sprintf("BANC meshes: opaque dark grey %s; window cut to %s plus the drawn neurons (x [%.0f, %.0f], y [%.0f, %.0f] rotated nm, %.0f nm wide); mesh scale bar %g um on the first tile",
              paper_col("np_gallery_mesh_first"), paste(LMEM_MNAD_CROP_REGIONS, collapse = " + "),
              a$banc$win$x[1], a$banc$win$x[2], a$banc$win$y[1], a$banc$win$y[2], a$banc$win_w_nm, LMEM_MNAD_BAR_UM),
      sprintf("EM fields %d um across (MANC, one cell body per type); scale bar 2 um", LMEM_EM_FIELD_UM),
      sprintf("EM circles cut from Meet's page by their own fitted ring, transparent outside it; ring diameters on his 300 dpi page, %.1f-%.1f px",
              min(2 * a$rings[, "r"]), max(2 * a$rings[, "r"])),
      sprintf("LM image: %s, '%s', field %.0f um wide; scale bar 50 um", a$lm$file, a$lm$label, a$lm$width_um),
      sprintf("Source of the EM circles and LM image: %s (M. Zandawala, final 2026-10-23)", LMEM_PDF[["manc"]]),
      "producer: R/figures/panels_lmem_galleries.R (BANC meshes via panels_cluster_anatomy_gallery.R, EM crops from Meet's page, layout, labels)"))
  a
}
