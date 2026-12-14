########################################################################
#### Figure 4a -- one DCV-rich neuron, as a mesh                      ####
########################################################################
#
# The house form: a nat.ggplot image of the neuron mesh, divided into compartments by the
# skeleton split, with DCVs and synapses (including postsynapses on the neuron) shown on it.
# Skeletons are for analysis; meshes are what the reader should see.
#
# The construction, in the order it has to happen:
#   1. mesh   -- fafbseg::read_cloudvolume_meshes(), 351,656 vertices / 707,132 faces.
#   2. Decimate. 707k triangles is 2.1M ggplot rows; it does not render in reasonable time and
#      the PDF is unopenable. Rvcg::vcgQEdecim to ~MESH_FACES faces, which at this neuron's
#      scale is well below the width of a drawn line, so nothing visible is lost.
#   3. compartment per vertex by nearest skeleton node (the skeleton carries the split, the
#      mesh does not), then per face by majority vote of its three vertices. Faces whose
#      vertices disagree sit exactly on the axon/dendrite boundary and are drawn as `other`.
#   4. synapses from fafb_783_synapses.parquet -- both directions. Presynapses are where this
#      neuron outputs (pre == id) and postsynapses where it receives (post == id).
#   5. one geom_neuron() call per compartment. Each adds a ggnewscale::new_scale_fill(), so
#      the three compartments can carry three different depth gradients in one plot.
#
# A silent shadowing trap. Filtering the synapse table with `filter(pre == id | post == id)`
# returns zero rows -- not an error -- because the table has a column called `id`, so arrow
# resolves the bare `id` to that column and compares two columns. The variable must be named
# something else (`tgt` below). Same failure mode as reading root ids as doubles: a join that
# misses everything and reports nothing.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_example_neuron_mesh.R")
#   build_example_neuron_mesh_panel()

suppressMessages({
  library(dplyr); library(ggplot2); library(nat); library(nat.ggplot); library(arrow)
})

# Model-specific name: panels_within_neuron_dcv.R writes within_neuron_results_<model>.rds; a mismatched name
# would skip all three panels with "ABSENT" although the producer had run.
EX_CACHE   <- paste0("data/cache/within_neuron_results_", cell_dcv_version(), ".rds")
EX_MESH    <- "data/cache/example_neuron_mesh.rds"
EX_SYN     <- "data/cache/example_neuron_synapses.rds"
EX_NUC     <- "data/cache/example_neuron_nucleus_mesh.rds"
EX_SYN_SRC <- "data/fafb/fafb_783_synapses.parquet"
# FAFB nucleus segmentation (the flat_segmentation_source of CAVE table nuclei_v1 in
# flywire_fafb_production, read via get_table_metadata; the example neuron's nucleus 6467238
# fetches at 8,622 vertices). BANC has bancr::banc_nuclei(); this URL is the FAFB equivalent.
NUCLEUS_SEG_URL <- "precomputed://gs://neuroglancer/drosophila_v0/nucleus/v5_z_intp_intp/seg"
MESH_FACES <- 30000   # decimation target; see note 2 above
# The top row of figure 4 is four across. The raw-detection panel goes "in the middle of the 3
# neuroanatomy images", and then: "a-c are thin. We can have a-c in the same
# row as e": the three neuron renders are height-limited, so each would leave ~0.95 in of the
# row empty, and the enrichment panel fits in that space. All four are saved
# at PAGE_W / 4 / PANEL_SCALE so they draw at the same scale beside each other -- re-slotting
# without re-saving makes apparent text size (slot width / saved width), and they would not
# match. One constant, because four literals is how they drift apart.
# The row is cut 6:6:6:10 of 28 columns, not evenly: the three neuron renders are
# height-limited and their ink is only 1.28-1.36 in drawn, while the enrichment panel needs
# every inch it can get (at an even quarter it clipped its own facet strip and legend). So the
# renders take exactly what they use and the enrichment panel takes the remainder.
# At the slot less the 8 PT tag gutter: saved at the full slot the trimmed ink overruns the cell and the assembler
# shrinks the panel. 5.5/28 (row 1 = a 5.5 | b 5.5 | c 5 | d 6 | e 6 of 28); a and b keep one width so the
# neuron is drawn at the same scale in both.
ROW1_W_IN <- (5.5 / 28 * PAGE_W - 8 / 72) / 0.625   # PAGE_W and PANEL_SCALE live in assemble_manuscript.R
# The detection scatter's own width: S11(g), half a row.
SCATTER_W_IN <- (PAGE_W / 2 - 8 / 72) / 0.625
# House style: 3-D renders are exempt from the chart functions but their text follows the house type ladder:
# theme_void() in Helvetica, titles 7 pt, subtitles 6 pt printed.
.hx_render_theme <- function() ggplot2::theme_void(base_family = "Helvetica") +
  ggplot2::theme(plot.title = ggplot2::element_text(size = pt_theme(HOUSE_PT$title), face = "bold", colour = "black", hjust = 0),
                 plot.subtitle = ggplot2::element_text(size = pt_theme(HOUSE_PT$text), colour = "black", hjust = 0),
                 legend.position = "none")
UM         <- 1000

# Frontal view of a FAFB14 neuron. In FAFB14 X is medial-lateral, Y is dorsoventral with Y
# increasing ventrally, and Z is anteroposterior, so the anterior view is XY with Y negated to
# put dorsal at the top. nat.ggplot applies `t(rot[, 1:3] %*% t(xyz))`, so the same matrix is
# reused below for the point clouds -- if the mesh and the synapses were rotated by different
# code they would drift apart and nobody would be able to tell by looking.
.EX_ROT <- local({ m <- diag(4); m[2, 2] <- -1; m })
#' The anterior view turned in the image plane by `deg` (counter-clockwise; Figure 3a/b, so they fill
#' their space better"): SMP168's arbour runs from its dendrite (lower left) to its axon (upper right), so at 0 deg it
#' is width-limited in a 5.5/28 x 2.1 in slot; 8 deg stands it upright and draws it 17% larger (bounding box 156 x 278 um
#' against 189 x 275 um; searched -6 to 16 deg in 2-deg steps on the mesh, aspect of the saved canvas 0.58).
.ex_rot_inplane <- function(deg) { a <- deg * pi / 180; r <- diag(4); r[1:2, 1:2] <- matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
  r %*% local({ m <- diag(4); m[2, 2] <- -1; m }) }
EX_AB_DEG <- 8; EX_AB_PAD <- 0.015      # Figure 3a/b only (build_example_neuron_mesh_panel); other views keep .EX_ROT / EX_WIN_PAD
.rot_xyz <- function(xyz, rot = .EX_ROT) {
  out <- as.data.frame(t(rot[, 1:3] %*% t(as.matrix(xyz[, 1:3]))))[, 1:3]
  stats::setNames(out, c("X", "Y", "Z"))
}

# ---------------------------------------------------------------------------------------------
# One drawing window for all three views of this neuron, so the neuroanatomies align.
# align properly"). Figure 3 (a), (b) and (c) draw the same mesh through the same rotation, and
# each would otherwise end in a bare `coord_equal()`, which fits the axes to whatever that panel
# happened to plot. So (a) framed on mesh + synapses + labels, (c) on mesh + a key whose text sat
# at `yr[2] + 0.035 * diff(yr)` and pushed the range out, and (b) on mesh + detections. Measured
# so the same soma would draw at different scales (1.011x vs 0.977x) and positions in (b) and (c).
# low: one neuron at three magnifications, side by side, on a main figure.
#
# The window is taken from the mesh alone, so it does not move when a panel adds or drops a
# layer, and it is padded once. Everything drawn outside it is clipped deliberately -- which is
# why each panel's own label geometry is re-anchored to the frame below rather than to its data.
EX_WIN_PAD <- 0.06

#' The shared x/y window, from the mesh, in the rotated frame every panel draws in.
.ex_window <- function(m, pad = EX_WIN_PAD) {
  xyz <- tryCatch(nat::xyzmatrix(m), error = function(e) NULL)
  if (is.null(xyz) || !nrow(xyz))
    stop(".ex_window(): the example mesh has no vertices, so the three views cannot share a ",
         "frame. A bare coord_equal() would still render three differently-zoomed panels, ",
         "which is the defect this exists to remove -- so this stops rather than falls back.")
  r <- .rot_xyz(as.data.frame(xyz))
  xr <- range(r$X, na.rm = TRUE); yr <- range(r$Y, na.rm = TRUE)
  list(x = xr + c(-1, 1) * diff(xr) * pad,
       y = yr + c(-1, 1) * diff(yr) * pad)
}

#' `coord_equal()` on that window. expand = FALSE because the window already carries the pad;
#' leaving ggplot's default expansion on top would reintroduce a per-panel term.
.ex_coord <- function(win) ggplot2::coord_equal(xlim = win$x, ylim = win$y,
                                                expand = FALSE, clip = "off")


#' Synapses of an example neuron, both polarities, from the enriched FAFB table.
#' `cache` defaults to the original exemplar's file; the second exemplar passes its own.
.example_synapses <- function(tgt, cache = EX_SYN) {
  # Same staleness hazard as the mesh cache: keyed on nothing, this would hand back a
  # different neuron's synapses without a word. The id travels with the cache.
  if (file.exists(cache)) {
    cached <- readRDS(cache)
    if (identical(as.character(cached$id), as.character(tgt))) return(cached)
    warning("synapse cache ", cache, " holds neuron ", cached$id, ", not ", tgt,
            " -- refetching rather than drawing the wrong neuron's synapses.")
  }
  if (!file.exists(EX_SYN_SRC)) {
    warning("panels_example_neuron_mesh: ", EX_SYN_SRC, " is ABSENT, so the panel would be ",
            "drawn with NO synapses -- which looks like a neuron that has none. SKIPPING.")
    return(NULL)
  }
  s <- arrow::open_dataset(pinned_input(EX_SYN_SRC))
  # `tgt`, never `id`: the table has an `id` column that would shadow the variable and
  # silently match nothing (see header).
  pre  <- s %>% dplyr::filter(pre  == tgt) %>% dplyr::select(x, y, z) %>% dplyr::collect()
  post <- s %>% dplyr::filter(post == tgt) %>% dplyr::select(x, y, z) %>% dplyr::collect()
  if (!nrow(pre) && !nrow(post))
    warning("no synapses matched ", tgt, " in ", EX_SYN_SRC, " -- check the id is a ",
            "CHARACTER 783 root id, not a double.")
  out <- list(id = as.character(tgt), pre = pre, post = post)
  saveRDS(out, cache); out
}

#' Split a decimated mesh into compartments using the skeleton's node labels.
#'
#' Returns a named list of mesh3d, one per compartment present. A face is assigned by majority
#' of its three vertices; a face whose three vertices give no majority straddles the boundary
#' and goes to `other`, which is drawn in grey rather than being silently forced into one side.
#' Split a mesh into sub-meshes by any per-skeleton-node label.
#'
#' The compartment split and the DCV-density split are the same operation on different labels --
#' nearest skeleton node per vertex, majority vote per face -- so they are one function called
#' twice rather than two copies.
.split_mesh_by <- function(m, skel_xyz, node_label, keep_order = NULL) {
  v <- t(m$vb[1:3, , drop = FALSE])
  nn <- nabor::knn(skel_xyz, v, k = 1)$nn.idx[, 1]
  vlab <- as.character(node_label)[nn]
  fc <- matrix(vlab[as.vector(m$it)], nrow = 3)
  # a face whose three vertices disagree sits on a boundary and is drawn as `other`
  flab <- apply(fc, 2, function(z) {
    z <- z[!is.na(z)]
    if (!length(z)) return("other")
    t <- table(z); if (max(t) >= 2) names(t)[which.max(t)] else "other"
  })
  keep <- if (is.null(keep_order)) sort(unique(flab)) else intersect(keep_order, unique(flab))
  stats::setNames(lapply(keep, function(k) {
    sub <- m; sub$it <- m$it[, flab == k, drop = FALSE]; sub
  }), keep)
}

.split_mesh_by_compartment <- function(m, skel, node_comp) {
  vcomp <- as.character(node_comp)
  vcomp[!vcomp %in% c("axon", "dendrite", "primary_neurite", "linker")] <- "other"
  # draw order = z-order: bulky arbours first, the thin cables (linker, primary neurite) last
  .split_mesh_by(m, nat::xyzmatrix(skel$d), vcomp,
                 keep_order = c("dendrite", "axon", "other", "linker", "primary_neurite"))
}

#' An example neuron's decimated mesh, with the id check that stops one neuron's morphology
#' being drawn under another's data. Used by both panels of each exemplar pair.
#' `fetch = TRUE` fetches a missing mesh via fafbseg::read_cloudvolume_meshes() and caches it
#' (file.exists() skip -- the first CloudVolume call in a session is ~30 s); the default keeps
#' the original behaviour of refusing to build without the cache, because the original
#' exemplar's mesh is expected to exist and a silent refetch would hide a deleted cache.
.example_mesh <- function(tgt, cache = EX_MESH, fetch = FALSE) {
  if (!file.exists(cache) && fetch) {
    message("  fetching mesh for ", tgt, " via CloudVolume (~30 s first call) ...")
    mf <- tryCatch(fafbseg::read_cloudvolume_meshes(tgt), error = function(e) {
      warning("mesh fetch for ", tgt, " FAILED (", conditionMessage(e), ") -- panel SKIPPED ",
              "rather than drawn without its neuron.", call. = FALSE)
      NULL
    })
    if (is.null(mf)) return(NULL)
    if (inherits(mf, "neuronlist") || (is.list(mf) && !inherits(mf, "mesh3d"))) mf <- mf[[1]]
    attr(mf, "dcv_root_id") <- as.character(tgt)
    saveRDS(mf, cache)
  }
  if (!file.exists(cache)) {
    warning("panels_example_neuron_mesh: mesh cache ", cache, " ABSENT. Fetch it with ",
            "fafbseg::read_cloudvolume_meshes('", tgt, "') -- ~30 s for the first CloudVolume ",
            "call in a session. Panel SKIPPED rather than falling back to a skeleton drawing, ",
            "which would look like a finished panel.", call. = FALSE)
    return(NULL)
  }
  m <- readRDS(cache)
  if (inherits(m, "neuronlist") || (is.list(m) && !inherits(m, "mesh3d"))) m <- m[[1]]
  cached_id <- attr(m, "dcv_root_id")
  if (is.null(cached_id)) {
    attr(m, "dcv_root_id") <- tgt; saveRDS(m, cache)
    message("  stamped mesh cache with root id ", tgt)
  } else if (!identical(as.character(cached_id), as.character(tgt))) {
    warning("mesh cache ", cache, " holds neuron ", cached_id, " but the example neuron is now ",
            tgt, ". REFUSING to draw one neuron's mesh under another's data. Delete the cache ",
            "and re-fetch. Panel SKIPPED.", call. = FALSE)
    return(NULL)
  }
  n_face0 <- ncol(m$it)
  if (n_face0 > MESH_FACES) {
    m <- Rvcg::vcgQEdecim(m, tarface = MESH_FACES, silent = TRUE)
    message(sprintf("  mesh decimated %s -> %s faces for drawing",
                    format(n_face0, big.mark = ","), format(ncol(m$it), big.mark = ",")))
  }
  m
}

#' The example neuron's nucleus mesh, from the FAFB nucleus segmentation (a real mesh, never
#' a disc or scattered points imitating the look).
#'
#' The nucleus id is looked up live (fafbseg::flywire_nuclei on the root id, retried on the
#' latest id if the 783 root has been superseded in CAVE), then the mesh comes from
#' NUCLEUS_SEG_URL. Cached with the root id stamped, same staleness guard as the neuron mesh.
#' Returns NULL -- with a warning naming what the panel will lack -- on any failure, so the
#' panel draws without a nucleus rather than dying, but never silently.
.example_nucleus_mesh <- function(tgt, cache = EX_NUC) {
  if (file.exists(cache)) {
    nm <- readRDS(cache)
    if (identical(as.character(attr(nm, "dcv_root_id")), as.character(tgt))) return(nm)
    warning("nucleus cache ", cache, " holds neuron ", attr(nm, "dcv_root_id"), ", not ",
            tgt, " -- refetching rather than drawing the wrong neuron's nucleus.", call. = FALSE)
  }
  nuc <- tryCatch({
    tab <- fafbseg::flywire_nuclei(rootids = tgt)
    if (!nrow(tab)) {
      # a 783 root id can be superseded in the live CAVE materialisation
      latest <- fafbseg::flywire_latestid(tgt)
      message("  no nucleus row for ", tgt, "; retrying with latest id ", latest)
      tab <- fafbseg::flywire_nuclei(rootids = latest)
    }
    if (!nrow(tab)) stop("no nucleus row in nuclei_v1 for ", tgt)
    nuc_id <- as.character(tab$id[1])
    message("  fetching nucleus mesh ", nuc_id, " for neuron ", tgt, " ...")
    mf <- fafbseg::read_cloudvolume_meshes(nuc_id, cloudvolume.url = NUCLEUS_SEG_URL)
    if (inherits(mf, "neuronlist") || (is.list(mf) && !inherits(mf, "mesh3d"))) mf <- mf[[1]]
    attr(mf, "dcv_root_id")     <- as.character(tgt)
    attr(mf, "dcv_nucleus_id")  <- nuc_id
    mf
  }, error = function(e) {
    warning("nucleus mesh fetch for ", tgt, " FAILED (", conditionMessage(e), ") -- the ",
            "panel will draw WITHOUT its nucleus.", call. = FALSE)
    NULL
  })
  if (!is.null(nuc)) saveRDS(nuc, cache)
  nuc
}

#' The compartment view of an example neuron: mesh split into compartments, with both
#' synapse polarities drawn on it.
#'
#' NO DCV overlay. The ~1,500 subsampled fuchsia dots sat over
#' the whole arbour and the axon/dendrite colours and presynapse marks -- the panel's actual
#' claim -- fought them for the same pixels. The vesicles have a whole panel of their own
#' (the companion density view, which shows all of them with no occlusion), so this panel
#' now draws compartments and synapses only.
#'
#' `ex` is an example-neuron list (id, n, node_comp, dcv); NULL loads the within-neuron
#' cache's `example`, i.e. the original figure-4(a) neuron. The second exemplar passes its
#' own list plus its own mesh/synapse caches.
panel_example_neuron_mesh <- function(ex = NULL, mesh_cache = EX_MESH, syn_cache = EX_SYN,
                                      nuc_cache = EX_NUC, fetch_mesh = FALSE, title = NULL,
                                      lab_at = NULL, key_at = NULL, bar_um = NULL) {
  # Synapse colours from the palette CSV, defined here, not inherited from panels_within_neuron_dcv being sourced in
  # the same session.
  # Colour: pre/post are palette
  # categories (`pre`, `post` in paper_colours.csv), so they keep their paper-wide hues.
  # presynapses in ink, not the paper's "pre" red: red is the axon compartment on this same render
  col_pre  <- house_col("ink")
  # Postsynapses mid grey (ink and the paper's navy `post` cannot be told apart in the key or on the arbour).
  # Presynapses are not drawn in the house presynapse red: the axon is red on this render, so red dots on it would
  # hide the panel's claim. White is not used for postsynapses either: the
  # dots are wider than the cable, so on the white page they vanished. Ink and mid grey separate on every compartment.
  col_post <- house_col("mark")

  if (is.null(ex)) {
    if (!file.exists(EX_CACHE)) {
      warning("panels_example_neuron_mesh: ", EX_CACHE, " ABSENT. It is the output of the ",
              "expensive within-neuron run, NOT regenerated here. Panel SKIPPED.")
      return(NULL)
    }
    ex <- readRDS(EX_CACHE)$example
  }
  if (is.null(ex)) { warning("cache holds no `example` neuron -- panel SKIPPED."); return(NULL) }
  tgt <- as.character(ex$id)

  m <- .example_mesh(tgt, cache = mesh_cache, fetch = fetch_mesh)
  if (is.null(m)) return(NULL)

  # The cache's node_comp collapses to axon/dendrite only, losing the
  # primary neurite (SWC Label 7) and linker (Label 4) that the split SWC carries. Prefer
  # the GCS split skeleton (cached locally); fall back to the cache loudly.
  swc <- file.path("data/fafb/swc_cache", paste0(tgt, ".swc"))
  if (file.exists(swc)) {
    n4 <- nat::read.neuron(swc)
    comp4 <- c(`2` = "axon", `3` = "dendrite", `4` = "linker", `7` = "primary_neurite")
    node_comp <- dplyr::coalesce(comp4[as.character(n4$d$Label)], "other")
    parts <- .split_mesh_by_compartment(m, n4, node_comp)
  } else {
    warning("split SWC ", swc, " ABSENT -- falling back to the cache, which has NO primary ",
            "neurite or linker labels. Fetch gs://.../fafb_fafb_space_swc/", tgt, ".swc.",
            call. = FALSE)
    parts <- .split_mesh_by_compartment(m, ex$n, ex$node_comp)
  }
  syn   <- .example_synapses(tgt, cache = syn_cache)
  nuc   <- .example_nucleus_mesh(tgt, cache = nuc_cache)

  # n_dcv is quoted in the subtitle only; the detections themselves are not drawn (item 18).
  n_dcv <- nrow(ex$dcv)
  pre_r  <- if (!is.null(syn) && nrow(syn$pre))  .rot_xyz(syn$pre)  else NULL
  post_r <- if (!is.null(syn) && nrow(syn$post)) .rot_xyz(syn$post) else NULL

  # Compartment colours from settings/paper_colours.csv; the mesh is drawn as a depth gradient
  # from a pale tint of the compartment colour to the colour itself, so near-surface and deep
  # faces are distinguishable without a second hue.
  cc <- c(dendrite        = unname(paper.cols[["dendrite"]]),
          axon            = unname(paper.cols[["axon"]]),
          # Colour restore: every compartment is a palette category, so the
          # two trunk compartments keep their paper-wide hues too.
          linker          = unname(paper.cols[["linker"]]),
          primary_neurite = unname(paper.cols[["primary_neurite"]]),
          nucleus         = unname(paper.cols[["nucleus"]]),
          other           = unname(paper.cols[["structural_grey"]]))
  # The light end of the DEPTH gradient comes from the CSV, not from arithmetic here: scaling
  # the channels would be a second, invisible colour definition and does not preserve hue.
  # `axon_light` / `dendrite_light` are CSV keys, derived once by mixing 55% toward white in Lab
  # space, which keeps the hue.
  pale <- function(key) {
    k <- paste0(key, "_light")
    if (k %in% names(paper.cols)) return(unname(paper.cols[[k]]))
    if (key %in% c("linker", "primary_neurite", "other")) return(cc[[key]])  # thin cables: flat colour
    stop("settings/paper_colours.csv is missing `", k, "` -- add it rather than computing a ",
         "lighter shade here; a call-site color silently wins over the CSV.")
  }

  p <- ggplot()
  # Dendrite first, then axon, then boundary: geom_polygon has no depth test, so draw order is
  # z-order. Dendrite is the proximal, bulkier arbour and belongs behind.
  # Alpha 1.0: the neuron volume, split by compartment, must read under the detections. At this
  # zoom a neurite is barely a pixel wide, so any transparency lets the ~4,000 detection dots drawn
  # over it win and the panel reads as a dot cloud with a faint outline. The surface is opaque and
  # the dots are drawn smaller and fainter below, so the compartments carry the image and the
  # detections sit on them.
  for (k in names(parts))
    p <- p + nat.ggplot::geom_neuron(parts[[k]], rotation_matrix = .EX_ROT,
                                     cols = c(pale(k), cc[[k]]), alpha = 1.0)
  # Nucleus last, so it draws over the (opaque) soma surface -- geom_polygon has no depth
  # test, and the nucleus is inside the soma, so painting it after the compartments is what
  # makes it read as the organelle within the cell body rather than being buried. Flat
  # near-black from the CSV: it is one small
  # blob, so a depth gradient would just be noise at this size.
  if (!is.null(nuc))
    p <- p + nat.ggplot::geom_neuron(nuc, rotation_matrix = .EX_ROT,
                                     cols = c(cc[["nucleus"]], cc[["nucleus"]]), alpha = 1.0)

  # The key must be drawn, not written in the subtitle. Five colours carry all the meaning here
  # and the subtitle is stripped out of the `_main` asset by design, so a subtitle-only key
  # leaves the assembled page undecodable. These are geom_text/geom_point layers, so they
  # survive stripping -- and labelling in place rather than with a legend is the house style.
  bb <- do.call(rbind, lapply(parts, function(q) .rot_xyz(as.data.frame(t(q$vb[1:3, ])))))
  xr <- range(bb$X); yr <- range(bb$Y); span <- diff(xr)
  # Ink-aware label placement (a fixed position can put a label, e.g. "linker", unreadably on the arbour; "axon"
  # clipped at the top). Candidate positions ring each compartment's bounding
  # box; each is scored against a 2D histogram of everything drawn (mesh
  # vertices + detection points) and the emptiest spot inside the frame wins.
  # Generic, so it survives a neuron swap.
  # (dcv_r is not part of the ink: the dots are not drawn, so they do not repel labels --
  # only what the reader will actually see counts as ink.)
  ink <- rbind(bb[, c("X", "Y")],
               if (!is.null(pre_r))  pre_r[, c("X", "Y")],
               if (!is.null(post_r)) post_r[, c("X", "Y")])
  nb <- 60
  gx <- seq(xr[1] - span * 0.1, xr[2] + span * 0.1, length.out = nb + 1)
  gy <- seq(yr[1] - diff(yr) * 0.1, yr[2] + diff(yr) * 0.1, length.out = nb + 1)
  H2 <- matrix(0, nb, nb)
  ci <- pmin(pmax(findInterval(ink$X, gx), 1), nb)
  cj <- pmin(pmax(findInterval(ink$Y, gy), 1), nb)
  for (ii in seq_along(ci)) H2[ci[ii], cj[ii]] <- H2[ci[ii], cj[ii]] + 1
  H2 <- log1p(H2)
  .dens_at <- function(x, y) {
    i <- pmin(pmax(findInterval(x, gx), 2), nb - 1)
    j <- pmin(pmax(findInterval(y, gy), 2), nb - 1)
    mean(H2[(i - 1):(i + 1), (j - 1):(j + 1)])
  }
  # The nucleus joins the labelled set: it is drawn in a colour nothing else uses, so like
  # the compartments it needs its in-place name (the key is for the synapse dots only).
  lab_parts <- parts
  if (!is.null(nuc)) lab_parts$nucleus <- nuc
  # Sequential, not independent: each placed label is stamped into the ink histogram before
  # the next one scores its candidates. Scored independently, two labels are free to pick
  # the same empty spot -- which is exactly what happened when `nucleus` joined the set: it
  # landed dead on `linker`, because around a soma every part's emptiest neighbourhood is
  # the same neighbourhood.
  cl <- NULL
  for (k in intersect(c("axon", "dendrite", "linker", "primary_neurite", "nucleus"),
                      names(lab_parts))) {
    v <- .rot_xyz(as.data.frame(t(lab_parts[[k]]$vb[1:3, unique(as.vector(lab_parts[[k]]$it)), drop = FALSE])))
    off <- diff(yr) * 0.05
    cand <- data.frame(
      X = c(stats::median(v$X), stats::median(v$X),
            max(v$X) + off, min(v$X) - off,
            stats::quantile(v$X, .9) + off, stats::quantile(v$X, .1) - off,
            stats::quantile(v$X, .9) + off, stats::quantile(v$X, .1) - off),
      Y = c(max(v$Y) + off, min(v$Y) - off,
            stats::median(v$Y), stats::median(v$Y),
            max(v$Y) + off, max(v$Y) + off,
            min(v$Y) - off, min(v$Y) - off))
    # a wider ring too, for a part whose bounding box is tiny (the nucleus): its eight near
    # candidates all cluster within `off` of the soma, and once the other soma-side labels
    # have stamped that neighbourhood there is no clean spot left among them. Distant
    # candidates only win when every near one is fouled, so big parts are unaffected.
    ctr_x <- stats::median(v$X); ctr_y <- stats::median(v$Y)
    th <- seq(0, 2 * pi, length.out = 9)[-9]
    cand <- rbind(cand, data.frame(X = ctr_x + 2.5 * off * cos(th),
                                   Y = ctr_y + 2.5 * off * sin(th)))

    # frame clamp; the top margin is the larger one because the _main crop
    # eats the title strip ("axon" lost its top half there)
    cand$X <- pmin(pmax(cand$X, xr[1] + span * 0.06), xr[2] - span * 0.06)
    cand$Y <- pmin(pmax(cand$Y, yr[1] + diff(yr) * 0.03), yr[2] - diff(yr) * 0.06)
    # Pulled towards the PART'S own median. Scored on emptiness alone, every soma-side part chooses
    # the same clean neighbourhood, stacking "nucleus", "linker", "dendrite" and "primary neurite"
    # shoulder to shoulder at the soma. The distance term
    # sends "dendrite" to its arbour and "linker" along its cable, leaving the soma to the nucleus.
    .pull <- sqrt((cand$X - ctr_x)^2 + (cand$Y - ctr_y)^2) / span
    # (not the axon: its arbour is dense and the pull dragged the word onto it)
    lab_txt <- sub("_", " ", k)
    # Scored over the label's own footprint, not its anchor alone (an anchor cell can be clean while its text runs
    # into another label). Same half-width as the stamp below.
    .hw <- nchar(lab_txt) * span * 0.014; .hh <- diff(yr) * 0.045
    .foot_at <- function(x, y) {
      ii <- pmin(pmax(findInterval(c(x - .hw, x + .hw), gx), 1), nb)
      jj <- pmin(pmax(findInterval(c(y - .hh, y + .hh), gy), 1), nb)
      max(.dens_at(x, y), mean(H2[ii[1]:ii[2], jj[1]:jj[2]]))
    }
    b <- which.min(mapply(.foot_at, cand$X, cand$Y) + if (k == "axon") 0 else 1.2 * .pull)
    # nearest vertex of the part, for a leader line when the label sits off it
    .dv <- (v$X - cand$X[b])^2 + (v$Y - cand$Y[b])^2; .nv <- which.min(.dv)
    cl <- rbind(cl, data.frame(X = cand$X[b], Y = cand$Y[b], lab = lab_txt, col = cc[[k]],
                               x0 = v$X[.nv], y0 = v$Y[.nv], far = sqrt(.dv[.nv]) > 3 * off))
    # stamp the label's footprint (~0.024 x span per character at size 3.6 bold, centred)
    # heavily enough that no later candidate inside it can win
    half_w <- nchar(lab_txt) * span * 0.014
    half_h <- diff(yr) * 0.045
    ii <- pmin(pmax(findInterval(c(cl$X[nrow(cl)] - half_w, cl$X[nrow(cl)] + half_w), gx), 1), nb)
    jj <- pmin(pmax(findInterval(c(cl$Y[nrow(cl)] - half_h, cl$Y[nrow(cl)] + half_h), gy), 1), nb)
    H2[ii[1]:ii[2], jj[1]:jj[2]] <- H2[ii[1]:ii[2], jj[1]:jj[2]] + max(H2) + 1
  }
  # Anchor-aware hjust. The clamp above constrains where a label's anchor sits, not how far
  # its text reaches -- and geom_text centres on the anchor, so a label clamped to 6% inside
  # the right edge still runs half its width past the panel. That is how "dendrite" came back
  # clipped (e.g. "dendrit") for a new exemplar. Labels in the
  # outer fifth of the frame are aligned inward instead of centred, so the text grows away
  # from the edge it is near.
  cl$hj <- ifelse(cl$X > xr[2] - span * 0.2, 1,
           ifelse(cl$X < xr[1] + span * 0.2, 0, 0.5))
  # Hand placement for a named exemplar (the search can put "primary neurite" on the
  # primary-neurite/linker junction and "dendrite" on dendritic cable). `lab_at` gives, per part, the anchor as a
  # fraction of the shared window, the hjust (0 or 1 puts the anchor at the text's near edge) and whether to draw a
  # leader from the part's nearest vertex to that edge. Parts it does not name keep the search's placement.
  cl$lab_draw <- cl$lab
  if (!is.null(lab_at)) {
    w0 <- .ex_window(m)
    for (r in seq_len(nrow(lab_at))) {
      k <- which(cl$lab == sub("_", " ", lab_at$part[r])); if (!length(k)) next
      cl$X[k] <- w0$x[1] + lab_at$fx[r] * diff(w0$x); cl$Y[k] <- w0$y[1] + lab_at$fy[r] * diff(w0$y)
      cl$hj[k] <- lab_at$hj[r]; cl$far[k] <- lab_at$leader[r]
      if (!is.null(lab_at$txt) && !is.na(lab_at$txt[r])) cl$lab_draw[k] <- lab_at$txt[r]   # drawn text (e.g. on two lines)
      pk <- if (lab_at$part[r] == "nucleus") nuc else parts[[lab_at$part[r]]]
      v <- .rot_xyz(as.data.frame(t(pk$vb[1:3, unique(as.vector(pk$it)), drop = FALSE])))
      # the leader runs to the part's vertex nearest `tx`, `ty` (fractions of the window) when given, else nearest the label
      tx <- if (!is.null(lab_at$tx) && !is.na(lab_at$tx[r])) w0$x[1] + lab_at$tx[r] * diff(w0$x) else cl$X[k]
      ty <- if (!is.null(lab_at$ty) && !is.na(lab_at$ty[r])) w0$y[1] + lab_at$ty[r] * diff(w0$y) else cl$Y[k]
      nv <- which.min((v$X - tx)^2 + (v$Y - ty)^2); cl$x0[k] <- v$X[nv]; cl$y0[k] <- v$Y[nv]
    }
    # the leader stops just short of the text
    cl$xe <- cl$X + ifelse(cl$hj == 0, -1, ifelse(cl$hj == 1, 1, 0)) * span * 0.012
  } else cl$xe <- cl$X

  # The key is ink-aware too. A fixed corner can be empty for one exemplar and the middle of the
  # axon arbour for this one -- "presynapse (output)" and "postsynapse (input)" drew straight
  # through the ink and neither would be readable. `example` is whichever analysed neuron has the
  # most detections, so it changes whenever the upstream subset changes (it just did, when the
  # within-neuron run went from a capped subset to all 4,472 neurons). Any fixed corner is a
  # bet on one neuron's shape. Score all four corners against the same ink histogram the
  # compartment labels use, and take the emptiest.
  # Score the whole block the key occupies, and score it by its worst cell, not its mean.
  # Sampling one point mid-string is not enough: "presynapse (output)" is ~0.33 of the frame
  # wide at this size, so a corner whose first third is empty still drives the rest of the
  # string through the arbour. A mean also
  # forgives a block that is mostly empty and badly overlapping in one row, and a key that
  # overlaps in one row is unreadable in that row.
  KEY_W <- 0.39            # block width as a fraction of the x span, at the house 6 pt text
  # Two key rows now, not three: the DCV row left with the DCV overlay (item 18).
  .key_dens <- function(x0, y0, dy) {
    xs <- x0 + span * seq(0.01, KEY_W, length.out = 9)
    ys <- y0 - diff(yr) * c(0.02, 0.06) * dy
    g  <- expand.grid(x = xs, y = ys)
    max(mapply(.dens_at, g$x, g$y))
  }
  # Candidates: the four corners plus the two vertical midpoints. A neuron that fills the top
  # (this one) or the bottom leaves the flanks free, and a corner-only set cannot use them.
  kc <- data.frame(
    X  = c(xr[1] + span * 0.02, xr[2] - span * (KEY_W + 0.02),
           xr[1] + span * 0.02, xr[2] - span * (KEY_W + 0.02),
           xr[1] + span * 0.02, xr[2] - span * (KEY_W + 0.02),
           xr[1] + span * 0.02, xr[2] - span * (KEY_W + 0.02)),
    Y  = c(yr[2], yr[2],
           yr[1] + diff(yr) * 0.12, yr[1] + diff(yr) * 0.12,
           yr[1] + diff(yr) * 0.58, yr[1] + diff(yr) * 0.58,
           # flank midpoints lower down (other candidates put the key on the arbour)
           yr[1] + diff(yr) * 0.45, yr[1] + diff(yr) * 0.45),
    dy = c(1, 1, -1, -1, 1, 1, 1, 1))
  kb <- which.min(mapply(.key_dens, kc$X, kc$Y, kc$dy))
  # "presynapse" / "postsynapse" without "(output)" / "(input)" since the 5.5/28 re-save:
  # the longer pair ran past the panel's left edge; the polarity is in the legend
  key <- data.frame(lab = c("presynapse", "postsynapse"),
                    col = c(col_pre, col_post),
                    X = kc$X[kb],
                    Y = kc$Y[kb] - diff(yr) * c(0.02, 0.06) * kc$dy[kb])
  # hand placement (the search's pick can run "(output)" and "(input)" across the linker)
  if (!is.null(key_at)) {
    w0 <- .ex_window(m)
    key$X <- w0$x[1] + key_at[1] * diff(w0$x)
    key$Y <- w0$y[1] + key_at[2] * diff(w0$y) - diff(yr) * c(0, 0.055)   # 0.04 -> 0.055: rows touched at the 5.5/28 save
  }
  p <- p +
    # outlined swatches, so the white postsynapse swatch reads on the white page
    geom_point(data = key, aes(X, Y), fill = key$col, colour = house_col("ink"), shape = 21, stroke = 0.3,
               size = 1.8, inherit.aes = FALSE) +
    house_text(data = key, aes(X, Y, label = lab), colour = house_col("ink"), hjust = 0,
               nudge_x = span * 0.035, inherit.aes = FALSE)

  # Points are drawn over the mesh in the order post -> pre; presynapses are the claim of
  # the figure and go on top. The DCV layer is gone: even at
  # size 0.07 / alpha 0.4 the subsampled dots tinted every compartment fuchsia and the
  # axon/dendrite split -- what the panel exists to show -- never read cleanly. The
  # companion density panel keeps every detection; this panel shows the compartments and
  # where the synapses sit on them.
  p <- p +
    # Synapse marks small and translucent. The axon arbour carries
    # both polarities at high density, so at larger sizes the red and navy dots covered the
    # axon compartment entirely and its colour -- the thing the panel is meant to show -- never
    # reached the page.
    { if (!is.null(post_r)) geom_point(data = post_r, aes(X, Y), colour = col_post,
                                       size = 0.16, alpha = 0.55, shape = 16) } +
    { if (!is.null(pre_r))  geom_point(data = pre_r,  aes(X, Y), colour = col_pre,
                                       size = 0.22, alpha = 0.55, shape = 16) } +
    { if (any(cl$far)) geom_segment(data = cl[cl$far, ], aes(x = x0, y = y0, xend = xe, yend = Y),
                                    colour = "grey45", linewidth = 0.25, inherit.aes = FALSE) } +
    # plain, not bold: bold is for panel letters and DCV-rich type names; the
    # compartment hue carries the identity
    house_text(data = cl, aes(X, Y, label = lab_draw), colour = cl$col, hjust = cl$hj, lineheight = 0.85,
               pt = HOUSE_PT$title, fontface = "plain", inherit.aes = FALSE) +
    # scale bar, bottom right of the shared window; one bar
    # serves the density view beside it, which draws the same neuron in the same window
    { if (!is.null(bar_um)) { w0 <- .ex_window(m); bx1 <- w0$x[2] - diff(w0$x) * 0.03; by <- w0$y[1] + diff(w0$y) * 0.03
        list(annotate("segment", x = bx1 - bar_um * UM, xend = bx1, y = by, yend = by, colour = house_col("ink"),
                      linewidth = 0.6, lineend = "butt"),
             # right-aligned to the bar's end (centred, it runs past the right edge at 5.5/28)
             annotate("text", x = bx1, y = by + diff(w0$y) * 0.022, label = paste(bar_um, "\u00b5m"),
                      hjust = 1, vjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                      colour = house_col("ink"))) } } +
    # The shared window, not a per-panel fit. The head-room the two scale_*_continuous calls
    # added by hand is inside .ex_window()'s pad, applied identically to all three views --
    # asymmetric head-room (0.06 x, 0.04 y) would frame (a) differently from
    # (b) and (c). Labels still have somewhere to grow; they just grow in the same frame.
    .ex_coord(.ex_window(m)) +
    labs(title = if (is.null(title))
                   sprintf("Presynapses fill the axon; the dendrite takes the input (FAFB %s)", tgt)
                 else title,
         subtitle = paste(
           # The subtitle must describe what is drawn: the DCV overlay is gone (item 18),
           # so it does not name a fuchsia dot layer that is not on the page -- the
           # companion density panel carries the vesicles.
           sprintf("Segmentation mesh split by the skeleton's compartment labels transferred to the nearest mesh vertex: axon, dendrite, linker and primary neurite; boundary faces are gray.%s",
                   if (is.null(nuc)) "" else
                     " The nucleus (near-black) is its own mesh from the FAFB nucleus segmentation."),
           sprintf("%s presynapses and %s postsynapses drawn; the neuron's %s DCV detections are not overlaid here -- the companion density panel shows them.",
                   if (is.null(pre_r))  "0" else format(nrow(pre_r),  big.mark = ","),
                   if (is.null(post_r)) "0" else format(nrow(post_r), big.mark = ","),
                   format(n_dcv, big.mark = ",")),
           sprintf("Mesh decimated to %s faces for drawing. Anterior view, dorsal up%s.",
                   format(ncol(m$it), big.mark = ","),
                   if (isTRUE(all.equal(.EX_ROT, .ex_rot_inplane(EX_AB_DEG)))) sprintf(", turned %d deg counter-clockwise in the image plane so the arbour fills the slot (Figure 3a/b, 2026-11-11)", EX_AB_DEG) else ""),
           sep = " ")) +
    .hx_render_theme()
  p
}

# =============================================================================
# Figure 4(a2): the same neuron, coloured by local DCV density along its cable
# -----------------------------------------------------------------------------
# The DCV dots overlap heavily, so
# additional nat.ggplot of the same view of the same neuron, that shows the DCV density through
# the arbour, i.e. a magma colour scale that tracks DCV density in 0.1 um bins across the
# geodesic lengths of the neuron?"
#
# Why this is the right answer to over-plotting. The dot panel draws one mark per detection --
# ~15,000 on one arbour -- so wherever the density is actually interesting the marks saturate
# and the eye reads "purple", not "more". A density along the cable shows the same information
# with no occlusion at all, because each piece of cable draws once whatever it carries.
#
# The measure: DCVs per micrometre of cable, computed in a geodesic window around each node.
# Every detection is assigned to its nearest skeleton node; a node's density is then the DCV
# count within `DENS_WIN_UM` of it along the tree (not through space) divided by the cable length
# inside that same window. A per-node count alone would be noise -- node spacing is not uniform,
# so the denominator has to be cable, and the window is what makes it a density rather than a
# tally.
#
# House convention: magma, bright = high, on log10.
DENS_WIN_UM <- 2      # geodesic half-window, micrometres

#' DCVs per um of cable at every skeleton node of `nn` (nm units): each detection goes to its nearest
#' node, and a node's density is the DCV count within DENS_WIN_UM of it along the tree divided by the
#' cable length in that window. One function for figure 3b and S11g (the same measure).
.cable_density <- function(nn, dcv_xyz) {
  xyz <- nat::xyzmatrix(nn)
  # nearest node per detection (squared euclidean; a skeleton has ~1-10k nodes so this is cheap)
  nnid <- FNN::get.knnx(xyz, as.matrix(dcv_xyz[, 1:3]), k = 1)$nn.index[, 1]
  cnt  <- tabulate(nnid, nbins = nrow(xyz))
  # geodesic distances along the tree, in the neuron's own units (nm -> um)
  g  <- nat::as.ngraph(nn, weights = TRUE)
  # cable length attributable to each node: half of each incident edge
  el <- igraph::as_edgelist(g, names = FALSE)
  ew <- igraph::E(g)$weight / 1000
  cab <- rep(0, nrow(xyz))
  for (i in seq_len(nrow(el))) {
    cab[el[i, 1]] <- cab[el[i, 1]] + ew[i] / 2
    cab[el[i, 2]] <- cab[el[i, 2]] + ew[i] / 2
  }
  # in blocks of 2,000 source nodes: a 10k-node arbour (l-LNv) would need a 0.8 GB dense matrix at once
  n_dcv <- n_cab <- numeric(nrow(xyz))
  for (b in split(seq_len(nrow(xyz)), ceiling(seq_len(nrow(xyz)) / 2000))) {
    inwin <- (igraph::distances(g, v = b) / 1000) <= DENS_WIN_UM
    n_dcv[b] <- as.numeric(inwin %*% cnt)
    n_cab[b] <- as.numeric(inwin %*% cab)
  }
  n_dcv / pmax(n_cab, 1e-6)
}

.EX_DENSITY_KEY <- new.env()   # the last density panel's colour bins (build_example_neuron_density_panel sidecar)
panel_example_neuron_density <- function(ex = NULL, mesh_cache = EX_MESH, title = NULL) {
  if (is.null(ex)) {
    if (!file.exists(EX_CACHE)) {
      warning("panel_example_neuron_density: ", EX_CACHE, " ABSENT -- panel SKIPPED.", call. = FALSE)
      return(NULL)
    }
    ex <- readRDS(EX_CACHE)$example
  }
  if (is.null(ex) || is.null(ex$n) || is.null(ex$dcv)) {
    warning("panel_example_neuron_density: cache lacks the example neuron or its DCVs -- SKIPPED.",
            call. = FALSE)
    return(NULL)
  }
  nn <- ex$n
  xyz <- nat::xyzmatrix(nn)
  d   <- as.data.frame(ex$dcv)[, 1:3]
  names(d) <- c("X", "Y", "Z")
  dens <- .cable_density(nn, d)
  if (!any(is.finite(dens) & dens > 0)) {
    warning("panel_example_neuron_density: no positive densities -- SKIPPED.", call. = FALSE)
    return(NULL)
  }

  # The mesh, coloured by density -- not the skeleton, which is for analysis only. The construction is the same
  # split (a) uses, with a different label: each skeleton node gets a density bin, every mesh
  # vertex takes the bin of its nearest node, every face the majority bin of its vertices, and
  # each bin is drawn as its own sub-mesh in the magma colour for that bin (bright = high,
  # the house convention).
  m <- .example_mesh(as.character(ex$id), cache = mesh_cache)
  if (is.null(m)) return(NULL)

  # Bins on the log scale, over the 2nd-98th percentile of the positive node densities, so the
  # ends do not take the whole ramp. Six is the most a reader can tell apart in a thin neurite.
  NB <- 6
  pos <- dens[is.finite(dens) & dens > 0]
  lim <- stats::quantile(pos, c(0.02, 0.98), na.rm = TRUE)
  brk <- 10 ^ seq(log10(lim[1]), log10(lim[2]), length.out = NB + 1)
  bin <- cut(pmin(pmax(dens, brk[1]), brk[NB + 1]), breaks = brk,
             include.lowest = TRUE, labels = FALSE)
  bin[!is.finite(dens) | dens <= 0] <- NA
  # end = 0.9: the top of magma is near-white and hides the soma. begin = 0.2, as the sister helper
  # below: from 0 the lowest bin and its key entry drew pure black; DCV_RAMP_FLOOR
  # alone is not enough: magma(0.1) is still near-black, so this takes the sister helper's 0.2.
  cols <- viridis::viridis(NB, option = "magma", direction = 1, begin = max(DCV_RAMP_FLOOR, 0.2), end = 0.9)
  lab  <- sprintf("%.2g", brk[-1])

  parts <- .split_mesh_by(m, xyz, ifelse(is.na(bin), NA_character_, as.character(bin)),
                          keep_order = as.character(seq_len(NB)))
  if (!length(parts)) {
    warning("panel_example_neuron_density: the density split produced no faces -- SKIPPED.",
            call. = FALSE)
    return(NULL)
  }
  p <- ggplot()
  # Low bins first: draw order is z-order, so the dense stretches -- the claim of the panel --
  # end up on top rather than buried under the sparse cable that surrounds them.
  for (k in names(parts))
    p <- p + nat.ggplot::geom_neuron(parts[[k]], rotation_matrix = .EX_ROT,
                                     cols = c(cols[as.integer(k)], cols[as.integer(k)]),
                                     alpha = 1)
  # A drawn key, not a scale: geom_neuron carries its own fill scale per call, so there is no
  # single mapped aesthetic to build a colour bar from. This is the same reason (a) draws its
  # key as points and text -- and it survives save_panel()'s subtitle stripping, which a
  # legend built from a subtitle would not.
  # The key is placed in the shared window, not in this panel's own data range. A key laid out
  # above the data on `bb` (the drawn parts' bbox) would make a bare coord_equal() grow the window
  # and draw the neuron smaller than (a) and (b); under the shared frame anything above the window
  # is clipped, so the heading has to come inside it.
  win <- .ex_window(m)
  xr <- win$x; yr <- win$y
  KEY_DROP <- 0.28   # fraction of the window the key block sits below its top
  # Not 0.02 of the window width: at 0.02 at the top of the window the key sits hard
  # against the left edge, which is exactly where assemble_manuscript.R draws the bold panel
  # letter -- at 300 dpi the "c" is printed ON the "DCVs per um of cable" heading and on the first
  # swatch. Moving the key right is the fix that keeps this panel's geometry: the key lives in
  # data coordinates inside the shared window, so shifting it changes nothing about the window or
  # the neuron's scale, whereas a left plot.margin would shrink the plotting area and draw this
  # neuron smaller than (a) and (b) -- the precise defect the shared frame above exists to prevent.
  # 0.03: at 0.12 the "NP-DCVs per um of cable" heading runs onto the descending neurite, and KEY_DROP puts the
  # key 0.28 of the window down, clear of the letter, so the left edge is safe.
  key <- data.frame(X = xr[1] + diff(xr) * 0.03,
                    # 0.09 down, not 0.02: the heading now sits inside the window at 0.035 and
                    # the swatches start below it, not at the very top.
                    # + KEY_DROP: at the top of the window the heading ran onto
                    # the axon arbour; the left of the window below the arbour is empty.
                    Y = yr[2] - diff(yr) * (KEY_DROP + 0.115 + 0.045 * (seq_len(NB) - 1)),
                    col = cols, lab = lab)
  p <- p +
    geom_point(data = key, aes(X, Y), colour = key$col, size = 2.0, inherit.aes = FALSE) +
    # pt_size, not 2.6 mm. This is the panel's drawn key -- the bin
    # labels and the "DCVs per um of cable" caption a reader needs to read the colours -- and a
    # geom_text `size` is in MILLIMETRES, so 2.6 reached the page at 4.6 pt against Neuron's 5 pt
    # floor. `pt_size()` takes the drawn pt, converts, and warns under 5; 5.5 clears the floor at
    # the measured 0.58 scale as well as the nominal 0.625 (SS636at).
    house_text(data = key, aes(X, Y, label = lab), colour = "black", hjust = 0,
               nudge_x = diff(xr) * 0.04, inherit.aes = FALSE) +
    house_text(data = data.frame(X = key$X[1], Y = yr[2] - diff(yr) * (KEY_DROP + 0.035)),
               # two lines since the 5.5/28 re-save: on one line it crossed the descending neurite
               aes(X, Y), label = "NP-DCVs per \u00b5m\nof cable", colour = "black", hjust = 0, vjust = 0.25, lineheight = 0.85,   # NP-DCV in keys
               inherit.aes = FALSE)

  p <- p +
    # The shared window. This panel's key text sits at yr[2] + 0.035 * diff(yr), i.e. Above the
    # data range, and a bare coord_equal() therefore enlarged this panel's window by that much
    # and shrank the neuron inside it relative to (a) and (b). Inside the shared frame the key
    # would be clipped instead, so the key block above is anchored to the window and its
    # heading moved inside it.
    .ex_coord(.ex_window(m)) +
    # The subtitle does not say "same neuron as (a)": the compartment view does not draw the
    # vesicles, so this panel is the only place they appear, and panel letters move.
    labs(title = if (is.null(title)) "The same neuron, as NP-DCV density along its cable" else title,
         subtitle = sprintf(paste("The mesh of the same neuron as the compartment view, split by the local density",
                                  "of its %s NP-DCVs: NP-DCVs within %g um of each node ALONG THE TREE,",
                                  "divided by the cable length in that window, binned on a log scale over the",
                                  "2nd-98th percentile and drawn in magma, bright = high. Same rotation and frame",
                                  "as the compartment view, which carries the compartments and synapses; this",
                                  "panel is where the vesicles themselves appear."),
                            format(nrow(d), big.mark = ","), DENS_WIN_UM),
         x = NULL, y = NULL) +
    # Same TITLE/SUBTITLE sizes as the compartment panel. Left to theme_void()'s defaults the
    # subtitle rendered ~2pt larger than wrap_plot_labels()'s budget assumes, so its longest
    # lines clipped at the right edge of the draft asset (found rebuilding for item 18).
    .hx_render_theme()
  # the drawn bins, for the sidecar (a ggplot 4 plot is an S7 object: no attributes on it)
  assign("key", list(lab = lab, brk = brk, lim = unname(lim), med = stats::median(pos)), envir = .EX_DENSITY_KEY)
  p
}

#' The exemplar's cell type, named on figure 3(a) and (b): bold, house
#' text size, in the top-right corner, which is empty on both renders of this exemplar. Read from the cache, never typed.
.ex_ct_label <- function(x = 0.98, hjust = 1) {
  # b passes x = 0.02, hjust = 0: at the top-right the label ran into the next cell's tag
  ex <- readRDS(EX_CACHE)$example
  ct <- as.character(ex$cell_type)
  # the cache stores no cell_type: look the root up in the FAFB annotations (fw.meta, root_783 read as text)
  fm <- if (exists("fafb.meta")) fafb.meta else if (exists("fw.meta")) fw.meta else NULL
  if ((!length(ct) || is.na(ct[1]) || !nzchar(ct[1])) && !is.null(fm))
    ct <- as.character(fm$cell_type[match(as.character(ex$id), as.character(fm$root_783))])
  if (!length(ct) || is.na(ct) || !nzchar(ct)) {
    warning("example neuron has no cell_type in ", EX_CACHE, " -- FELL BACK FROM a cell-type label TO none", call. = FALSE)
    return(NULL)
  }
  ggplot2::annotation_custom(grid::textGrob(ct, x = grid::unit(x, "npc"), y = grid::unit(0.98, "npc"), hjust = hjust, vjust = 1,
                                            gp = grid::gpar(fontfamily = "Helvetica", fontface = "bold",
                                                            fontsize = pt_theme(HOUSE_PT$text), col = house_col("ink"))))
}

build_example_neuron_mesh_panel <- function() {
  # Figure 3a/b view: the anterior view turned EX_AB_DEG in plane and a tighter window pad, set for these two
  # panels only and reset on exit (S11g, the KC exemplar and the other views keep the plain anterior view)
  r0 <- .EX_ROT; p0 <- EX_WIN_PAD
  assign(".EX_ROT", .ex_rot_inplane(EX_AB_DEG), envir = globalenv()); assign("EX_WIN_PAD", EX_AB_PAD, envir = globalenv())
  on.exit({ assign(".EX_ROT", r0, envir = globalenv()); assign("EX_WIN_PAD", p0, envir = globalenv()) }, add = TRUE)
  # Labels, key and scale bar placed by hand for this exemplar; fractions of the shared
  # window, read off the rendered panel. A new exemplar needs new values (or NULL, which restores the search).
  p <- panel_example_neuron_mesh(
    # re-placed for the 5.5/28 save: at 7 pt on the narrower canvas "primary neurite" and
    # "dendrite" ran off the right and left edges; the key moves inside the window, left of the linker
    # re-placed for the 8-deg view: axon and linker by hand too (the search put them on one line), linker left
    # of its cable, primary neurite right of the linker cable, nucleus below the soma
    lab_at = data.frame(part = c("primary_neurite", "nucleus", "dendrite", "axon", "linker"),
                        fx = c(0.71, 0.64, 0.31, 0.19, 0.63), fy = c(0.375, 0.185, 0.355, 0.735, 0.575),
                        hj = c(0, 0, 1, 0.5, 1), leader = c(TRUE, FALSE, TRUE, FALSE, FALSE),
                        tx = c(0.59, NA, 0.27, NA, NA), ty = c(0.29, NA, 0.30, NA, NA),   # primary neurite: leader to mid-cable, not the soma
                        txt = c("primary\nneurite", NA, NA, NA, NA)),
    key_at = c(0.03, 0.49), bar_um = 20)
  if (is.null(p)) { message("example-neuron mesh panel skipped."); return(invisible(NULL)) }
  p <- p + .ex_ct_label()
  # Figure 4 slot is 6 of 12 columns = 3.75 in, so save at 3.75 / 0.625 = 6.0 in.
  # Height 4.6: this render and the six-violin extrasynaptic panel sit in different rows, and a
  # row is sized by its tallest member. This render has margin around the neuron to give; the
  # violins are data-dense. Height is the only safe lever against the 9.0 in page budget:
  # apparent text size is set by the saved width against the slot (PANEL_SCALE), so cutting `h`
  # at fixed `w` shrinks the plotting area and leaves every label at its pt size. Scaling the
  # assembled page, or narrowing `w`, would shrink the type.
  # The draft's height is the panel plus its own title block: at this width the title and subtitle wrap to more than a
  # fixed height holds, and a label block taller than the canvas leaves nothing for the panel (a blank draft).
  save_panel(p, "cell_dcv_example_neuron_fafb", ROW1_W_IN, 3.4 + label_block_height(plot_label_text(p), ROW1_W_IN),
             fig = "figure_3", h_main = 3.4)
  # what the panel draws, and that it draws no NP-DCV (the density panel beside it does): read from the same caches
  ex <- readRDS(EX_CACHE)$example; tgt <- as.character(ex$id); syn <- .example_synapses(tgt, cache = EX_SYN)
  swc <- file.path("data/fafb/swc_cache", paste0(tgt, ".swc"))
  write_stat_sidecar(file.path("figures", "figure_3", "links", "cell_dcv_example_neuron_fafb"),
    "One neuron as a mesh split by compartment, with its synapses (FAFB)",
    c(sprintf("Neuron %s: FlyWire v783 mesh decimated to about %s faces; compartment of each face from the nearest node of the split skeleton (%s; axon, dendrite, linker, primary neurite; faces on a boundary gray); nucleus from the FAFB nucleus segmentation.",
              tgt, format(MESH_FACES, big.mark = ","), if (file.exists(swc)) swc else paste(EX_CACHE, "(no split SWC: axon and dendrite only)")),
      sprintf("Synapses drawn: %s presynapses and %s postsynapses of this neuron (%s).",
              format(if (is.null(syn)) 0L else nrow(syn$pre), big.mark = ","), format(if (is.null(syn)) 0L else nrow(syn$post), big.mark = ","), EX_SYN_SRC),
      sprintf("No DCV is drawn on this panel. The neuron's %s NP-DCVs (the active NP-DCV call, settings/np_dcv_source.csv; data/derived/presynapse/example_np_dcv.csv.gz via %s) are drawn on the companion panel cell_dcv_example_neuron_density_fafb.",
              format(nrow(ex$dcv), big.mark = ","), EX_CACHE),
      sprintf("View: anterior, dorsal up, turned %g deg counter-clockwise in the image plane; the same window as the density panel.", EX_AB_DEG),
      "producer: R/figures/panels_example_neuron_mesh.R build_example_neuron_mesh_panel()"))

  # The companion view: the same neuron as DCV density along its cable. Saved at
  # the same width and height as (a), because the two are the same view of the same neuron and
  # must be drawn at the same size for a reader to compare them.
  build_example_neuron_density_panel()
  invisible(p)
}

#' Figure 3(b) alone: the density view, its NP-DCV count and colour breaks in a stats sidecar.
build_example_neuron_density_panel <- function() {
  pd <- panel_example_neuron_density()
  if (is.null(pd)) return(invisible(NULL))
  pd <- pd + .ex_ct_label(x = 0.93, hjust = 1)   # inset from the right edge: flush, it touched the next cell's tag
  save_panel(pd, "cell_dcv_example_neuron_density_fafb", ROW1_W_IN, 4.131,
             fig = "figure_3", h_main = 3.4)
  ex <- readRDS(EX_CACHE)$example
  k <- get("key", envir = .EX_DENSITY_KEY)
  write_stat_sidecar(file.path("figures", "figure_3", "links", "cell_dcv_example_neuron_density_fafb"),
    "NP-DCVs only -- one neuron as NP-DCV density along its cable (FAFB)",
    c(sprintf("Neuron %s (SMP168): %s NP-DCVs, %d SWC nodes; density = NP-DCVs within %g um of a node along the tree / cable in that window.",
              ex$id, format(nrow(ex$dcv), big.mark = ","), nrow(ex$n$d), DENS_WIN_UM),
      sprintf("Colour bins (log, 2nd-98th percentile of positive node densities; upper edges, NP-DCVs per um): %s.",
              paste(k$lab, collapse = ", ")),
      sprintf("Node density: median %.3g, 2nd percentile %.3g, 98th %.3g NP-DCVs per um.", k$med, k$lim[1], k$lim[2]),
      paste("NP-DCVs: data/derived/presynapse/example_np_dcv.csv.gz (O2 script fig3_example_np_tables.py, on",
            "the active NP-DCV call, settings/np_dcv_source.csv), via build_example_cache_swc() ->", paste0(EX_CACHE, "."))))
  invisible(pd)
}

# =============================================================================
# Figure 4, second exemplar: a KENYON cell
# -----------------------------------------------------------------------------
# Why a KC. Figure 1's soma-vs-cell panel (panels_soma_vs_cell_dcv.R) singles out KC types
# sitting above the soma-vs-cell trend: their cell-model detection load is high for their
# somatic density, i.e. the vesicles are packed distally, which is the sNPF story the
# Discussion turns on (sNPF is the KCs' highest-expressed neuropeptide by a wide margin --
# panels_mb_np_expression.R -- yet their somata sit low on the somatic-DCV axis). The first
# exemplar is a conventionally DCV-rich neuron; this one shows the complementary anatomy.
#
# Why KCab-p specifically. It is the type figure 1's KC inset uses (assemble_manuscript.R),
# and it dominates the KC detection-load ranking as a type (126 of the top-200 KC neurons by
# cell-DCV count are KCab-p), so the pick reproduces across members rather than resting on one
# outlier neuron.
# The type name is a filter with a loud fallback, not a hardcoded root id: the highest-load
# KCab-p is chosen fresh from meta + dcv_counts, so the pick survives annotation refreshes.
EX2_CACHE <- "data/cache/example_neuron2_kc.rds"
EX2_MESH  <- "data/cache/example_neuron2_mesh.rds"
EX2_SYN   <- "data/cache/example_neuron2_synapses.rds"
EX2_NUC   <- "data/cache/example_neuron2_nucleus_mesh.rds"
EX2_TYPE  <- "KCab-p"

#' Assemble the KC exemplar list (same shape as the within-neuron cache's `example`):
#' id, cell_type, side, ndcv, n (L2 skeleton), node_comp, dcv. Cached; delete EX2_CACHE
#' to re-pick.
.kc_example <- function() {
  if (file.exists(EX2_CACHE)) {
    ex <- readRDS(EX2_CACHE)
    message("Reusing cached KC exemplar ", ex$id, " (", ex$cell_type, ") -- delete ",
            EX2_CACHE, " to re-pick.")
    return(ex)
  }
  meta_f <- "data/fafb/fafb_783_meta.feather"
  cnt_f  <- "data/cache/dcv_counts.rds"
  # resolved via R/startup/cell_dcv_source.R
  for (f in c(meta_f, cnt_f, cell_dcv_path())) if (!file.exists(f)) {
    warning(".kc_example: ", f, " ABSENT -- KC exemplar SKIPPED (dcv_counts.rds is written ",
            "by panels_within_neuron_dcv.R).", call. = FALSE)
    return(NULL)
  }
  meta <- arrow::read_feather(meta_f)
  cnt  <- readRDS(cnt_f)
  kcs <- meta %>%
    # 18-digit root ids as character (as doubles they lose digits and every join misses)
    dplyr::mutate(id = as.character(fafb_783_id)) %>%
    dplyr::filter(grepl("^KC", cell_type),
                  !(status %in% c("outlier_seg", "outlier_bio", "duplicate"))) %>%
    dplyr::left_join(cnt, by = c("id" = "root_783")) %>%
    dplyr::filter(!is.na(n))
  if (!nrow(kcs)) {
    warning(".kc_example: no KC neuron carries a cell-DCV count -- exemplar SKIPPED.",
            call. = FALSE)
    return(NULL)
  }
  pick <- kcs %>% dplyr::filter(cell_type == EX2_TYPE)
  if (!nrow(pick)) {
    warning(".kc_example: no scored ", EX2_TYPE, " neurons -- falling back FROM ", EX2_TYPE,
            " TO the highest-load neuron of any ^KC type, which may not be the type the ",
            "figure-1 inset shows.", call. = FALSE)
    pick <- kcs
  }
  pick <- pick %>% dplyr::arrange(dplyr::desc(n)) %>% dplyr::slice(1)
  tgt <- pick$id
  message(sprintf("KC exemplar: %s (%s, %s, %s cell-DCV detections)",
                  tgt, pick$cell_type, pick$side, format(pick$n, big.mark = ",")))

  # detections for this neuron; the filter variable is `tgt`, never `id`, because the
  # table-column shadowing in the file header applies to any bare name a table also carries
  dcv <- cell_dcv_open() %>%
    dplyr::filter(root_783 == tgt) %>%
    dplyr::select(x, y, z) %>% dplyr::collect() %>%
    dplyr::mutate(x = as.numeric(x), y = as.numeric(y), z = as.numeric(z))
  if (!nrow(dcv)) {
    warning(".kc_example: 0 detections matched ", tgt, " in ", dcv_f, " -- check the id is ",
            "a CHARACTER 783 root id. Exemplar SKIPPED.", call. = FALSE)
    return(NULL)
  }

  # L2 skeleton -- the geodesic substrate the density panel needs -- cached beside the
  # within-neuron subset's skeletons
  skf <- file.path("data/cache/l2skel", paste0(tgt, ".rds"))
  n <- if (file.exists(skf)) readRDS(skf) else {
    sk <- tryCatch(fafbseg::read_l2skel(tgt), error = function(e) { warning("panels_example_neuron_mesh.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
    if (is.null(sk) || !length(sk)) NULL else { saveRDS(sk[[1]], skf); sk[[1]] }
  }
  if (is.null(n)) {
    warning(".kc_example: L2 skeleton fetch FAILED for ", tgt, " -- exemplar SKIPPED rather ",
            "than drawn without its geodesic substrate.", call. = FALSE)
    return(NULL)
  }

  # split SWC for the compartment view (axon/dendrite/linker/primary neurite); fetch from
  # GCS on a cache miss, exactly as R/process/axonal_dcv_density.R does
  swc <- file.path("data/fafb/swc_cache", paste0(tgt, ".swc"))
  if (!file.exists(swc)) {
    ok <- tryCatch({
      fs <- reticulate::import("gcsfs")$GCSFileSystem(token = "google_default")
      src <- paste0("brain-and-nerve-cord_exports/processed_data/fafb/fafb_fafb_space_swc/",
                    tgt, ".swc")
      if (fs$exists(src)) { fs$get(src, swc); TRUE } else FALSE
    }, error = function(e) FALSE)
    if (!ok)
      warning(".kc_example: split SWC for ", tgt, " could not be fetched from GCS -- the ",
              "compartment view will fall back to `node_comp` (below), which is then NA ",
              "and draws every face as `other` gray.", call. = FALSE)
  }
  # node_comp is only panel_example_neuron_mesh's fallback (it prefers the SWC file), but
  # populate it properly while the SWC is at hand rather than leaving a silent NA vector
  node_comp <- rep(NA_character_, nrow(n$d))
  if (file.exists(swc)) {
    n4 <- nat::read.neuron(swc)
    comp4 <- c(`2` = "axon", `3` = "dendrite", `4` = "linker", `7` = "primary_neurite")
    lab4 <- dplyr::coalesce(comp4[as.character(n4$d$Label)], "other")
    nn <- nabor::knn(nat::xyzmatrix(n4$d), nat::xyzmatrix(n$d), k = 1)$nn.idx[, 1]
    node_comp <- lab4[nn]
  }

  ex <- list(id = tgt, cell_type = pick$cell_type, side = pick$side, ndcv = nrow(dcv),
             n = n, node_comp = node_comp, dcv = dcv)
  saveRDS(ex, EX2_CACHE)
  ex
}


# =============================================================================
# The raw detection view -- one purple dot per DCV, on a flat grey mesh
#
# A panel that is just a dot for the location of each DCV detection,
# with an alpha = 0.3, on the grey neuron mesh."
#
# The point is that it asserts nothing. Figure 4 goes on to derive a great deal from these
# detections -- compartment assignment, geodesic position, density along cable, distance to the
# nearest presynapse -- and every one of those panels shows the reader a model of the
# detections rather than the detections. This panel shows the detections. No compartment
# colouring, no synapses, no nucleus, no density mapping, no threshold.
#
# Why it exists: (a) carries no DCV overlay, deliberately, because at
# this zoom ~15,000 dots over a neurite barely a pixel wide read as a dot cloud with a faint
# outline: the compartments would be erased by the very thing they are meant to carry.
# That is the right call for (a), whose job is the compartment split, so the DCV locations are here.
# no panel that simply shows where the vesicles are, and this is that panel: the mesh drops to
# flat grey precisely so the dots can dominate, which is what (a) could not allow.
#
# It reuses `.example_mesh()` and the cached `example$dcv` -- no second mesh-fetch path, and no
# scan of the 142.5M-row detection feather, because the expensive within-neuron run already
# cached this neuron's 14,995 detections with coordinates.
panel_dcv_detection_scatter <- function(ex = NULL, mesh_cache = EX_MESH, fetch_mesh = FALSE) {
  if (is.null(ex)) {
    if (!file.exists(EX_CACHE)) {
      warning("panel_dcv_detection_scatter: ", EX_CACHE, " ABSENT -- it is the output of the ",
              "expensive within-neuron run and is NOT regenerated here. Panel SKIPPED.",
              call. = FALSE)
      return(NULL)
    }
    ex <- readRDS(EX_CACHE)$example
  }
  if (is.null(ex)) {
    warning("panel_dcv_detection_scatter: cache holds no `example` neuron -- SKIPPED.", call. = FALSE)
    return(NULL)
  }
  if (is.null(ex$dcv) || !nrow(ex$dcv)) {
    warning("panel_dcv_detection_scatter: the cached example neuron carries NO detections, so ",
            "the panel would draw a bare gray mesh and look like a neuron without vesicles ",
            "rather than a missing input. SKIPPED.", call. = FALSE)
    return(NULL)
  }
  tgt <- as.character(ex$id)
  m <- .example_mesh(tgt, cache = mesh_cache, fetch = fetch_mesh)
  if (is.null(m)) return(NULL)

  # The same rotation as (a) and (b). If the mesh and the points were rotated differently the
  # dots would sit off the neuron, and it would look like a detection error rather than a
  # drawing one.
  dcv_r <- .rot_xyz(as.data.frame(ex$dcv))

  # Colours from the CSV, never a call-site hex: a hex here would be a second, invisible
  # definition that does not travel to any other panel needing this purple.
  col_dcv  <- unname(paper.cols[["dcv_detection"]])
  col_mesh <- unname(paper.cols[["structural_grey"]])

  p <- ggplot() +
    # Flat grey, one colour for both faces of the gradient: this panel deliberately carries no
    # compartment information, so a depth gradient would imply structure it is not showing.
    nat.ggplot::geom_neuron(m, rotation_matrix = .EX_ROT,
                            cols = c(col_mesh, col_mesh), alpha = 1.0) +
    geom_point(data = dcv_r, aes(X, Y), colour = col_dcv, alpha = 0.3,
               size = 0.35, stroke = 0, shape = 16) +
    # The key is drawn, not written in the subtitle. save_panel() strips the subtitle out of the
    # `_main` asset by design, so a panel whose only colour is explained there arrives on the
    # page as unexplained purple dots. One in-place label in the ink's own colour is the house
    # form (it is what (a) does for its compartments) and it survives the strip. Placed at the
    # bottom-right, not top-left. The top-left of a panel is where `.tags()` draws the figure's
    # panel letter, so a label placed in the emptiest corner of the data collided with the "b"
    # on the assembled page and read as "bCV detection" -- invisible in the standalone asset,
    # which carries no tag. The arbour runs top-centre to bottom-left, so bottom-right is the
    # free corner that the tag does not claim. Derived from the data range, so it travels if the
    # exemplar neuron is swapped.
    # Anchored to the frame, not to the detections. The comment above says the corner is
    # "derived from the data range, so it travels if the exemplar neuron is swapped" -- true,
    # and it also travelled between the three views, because each had a different range. In the
    # shared window the corner is the window's corner, so it is the same corner in every view.
    annotate("text", x = .ex_window(m)$x[2], y = .ex_window(m)$y[1],
             label = "DCV detection", hjust = 1, vjust = 0, family = "Helvetica",
             size = pt_size(HOUSE_PT$title), colour = col_dcv, fontface = "bold") +
    .ex_coord(.ex_window(m)) +
    theme_void() +
    # No legend. `geom_neuron` maps mesh depth to fill, so it emits a "Z" colour bar even when
    # both ends of the gradient are the same grey -- a key to a variable this panel does not
    # encode, in nanometres, taking a fifth of the width. theme_void() does not remove it.
    theme(legend.position = "none") +
    labs(title = "Every DCV detection in one neuron",
         subtitle = paste0(format(nrow(dcv_r), big.mark = ","),
                           " detections in ", tgt, ", drawn as one point each on the ",
                           "neuron's mesh. No model, no threshold: the panel shows the ",
                           "detector's raw output, which every later panel derives from."))
  attr(p, "n_dcv") <- nrow(dcv_r)
  p
}

#' Build and save the raw-detection panel.
#'
#' Saved at `ROW1_W_IN`, with `cell_dcv_example_neuron_fafb` and its density companion: the three
#' share figure 4's top row, three across (this panel goes in the middle of
#' the 3 neuroanatomy images"). All three re-saved together, never re-slotted: apparent text
#' size is (slot width / saved width), so a panel saved at half width would draw its
#' labels half again as large as the two beside it.
# Three neurons, not one:
# an EPG neuron and l-LNv. Will fit in the space already assigned"). The two extra neurons' every
# detection and their meshes come from data/cache/example_neurons_extra.rds, written by a one-off
# arrow filter over the 142M-row cell-DCV table plus fafbseg::read_cloudvolume_meshes(); the ids
# are the member of each type with the most detections in data/derived/fig4_transit_per_neuron.csv
# (EPG 720575940642634532, l-LNv 720575940622355894). Each neuron keeps its own window -- the
# three are drawn at different scales and the panel says so in the legend; the point of the panel
# is the raw detector output, not a size comparison.
EX_EXTRA <- "data/cache/example_neurons_extra.rds"

# S12g AS NP-DCV density along the cable. One point per detection saturates on the dense arbours (l-LNv carries ~150k),
# so the three neurons are drawn exactly as 3b draws SMP168 -- the mesh split by DCVs per um of cable (.cable_density) --
# counting NP-DCVs only. No point layer: points on a density-coloured mesh hide the colour they sit on.
# NP-DCVs: data/derived/presynapse/example_np_dcv.csv.gz, O2 script fig3_example_np_tables.py, from the final is_np. Skeletons: the split SWCs in data/fafb/swc_cache.
# One colour scale for the three, so a colour means the same density in each; the windows are still not to one scale.
EX_NP_TABLE  <- "data/derived/presynapse/example_np_dcv.csv.gz"
EX_SWC_DIR   <- "data/fafb/swc_cache"

#' NP-DCV x/y/z (nm, FlyWire frame) of the given root ids. Stops if the table lacks one of them: no panel is drawn with every detection.
.trio_np_dcv <- function(ids) {
  d <- utils::read.csv(gzfile(EX_NP_TABLE), colClasses = c(root_783 = "character"))
  miss <- setdiff(ids, d$root_783)
  if (length(miss)) stop("example panels: ", EX_NP_TABLE, " has no NP-DCVs for ", paste(miss, collapse = ", "))
  lapply(stats::setNames(ids, ids), function(id) d[d$root_783 == id, c("x", "y", "z")])
}

# The soma is not cable. A soma's DCVs all land on the root node and the few nodes inside the
# soma, whose cable is a few um, so per-cable density there reads 100-400 per um -- the top of the scale -- on SMP168 and EPG
# (measured: SMP168 root window 96 per um against a neuron median of 2.0; EPG 398 against 0.9). That is the denominator, not
# biology. So the soma is left unscored (grey, with the no-NP-DCV cable), and the NP-DCVs whose nearest node is in it are
# dropped before the cable windows are counted, or they would spill into the first um of neurite. The soma = the root and the
# nodes joined to it through nodes at least EX_SOMA_F x the root's radius: SMP168 7 nodes (to 3.2 um), EPG 6 (to 2 um). A
# a sphere of the root's radius misses l-LNv's soma, whose skeleton stays thick for several um.
EX_SOMA_F <- 0.5

#' Logical over the nodes of `nn`: TRUE in the soma (see above).
.soma_nodes <- function(nn) {
  r <- nat::rootpoints(nn); w <- nn$d$W
  thick <- which(w >= EX_SOMA_F * w[r])
  g <- nat::as.ngraph(nn)
  sub <- igraph::induced_subgraph(g, thick)
  comp <- igraph::components(sub)$membership
  out <- rep(FALSE, length(w))
  out[thick[comp == comp[match(r, thick)]]] <- TRUE
  out
}

#' S12g's density: .cable_density() with the soma's NP-DCVs removed and its nodes set NA.
.trio_density <- function(nn, dcv) {
  soma <- .soma_nodes(nn); xyz <- nat::xyzmatrix(nn); D <- as.matrix(dcv[, 1:3])
  near <- FNN::get.knnx(xyz, D, k = 1)$nn.index[, 1]
  # in the soma: nearest node is a soma node, OR within 1.5 x a soma node's radius of it (the skeleton radius under-reads a
  # soma, so its outer DCVs otherwise go to the first neurite nodes and rebuild the artefact one node further out)
  ks <- FNN::get.knnx(xyz[soma, , drop = FALSE], D, k = 1)
  in_soma <- soma[near] | ks$nn.dist[, 1] <= 1.5 * nn$d$W[which(soma)][ks$nn.index[, 1]] / 2
  d <- .cable_density(nn, dcv[!in_soma, , drop = FALSE])
  d[soma] <- NA
  attr(d, "n_soma_nodes") <- sum(soma); attr(d, "n_soma_dcv") <- sum(in_soma)
  d
}

# S11g layout: tile widths and the neurons/key height split, the _main height, and the window shares (of tile height) kept
# for the name + count above the neuron, for the scale bar below it, and the bar's baseline.
EX_TRIO_WIDTHS  <- c(0.7, 0.7, 1.8)
EX_TRIO_HEIGHTS <- c(1, 0.09)
EX_TRIO_H_MAIN  <- 2.2
EX_TRIO_TOP     <- 0.17
EX_TRIO_BOT     <- 0.11
EX_TRIO_BAR_Y   <- 0.06

#' One neuron's mesh, split into density bins and drawn low bins first (the dense cable ends on top).
.density_one <- function(m, nn, dcv, brk, cols, label, note = NULL, tile_aspect = NULL) {
  if (ncol(m$it) > MESH_FACES) m <- Rvcg::vcgQEdecim(m, tarface = MESH_FACES, silent = TRUE)
  # Frame check: detections and skeleton must share the FlyWire frame, or every density is wrong without an error.
  off <- stats::median(FNN::get.knnx(nat::xyzmatrix(nn), as.matrix(dcv), k = 1)$nn.dist[, 1])
  if (off > 2000) warning(sprintf("S11g %s: median NP-DCV to skeleton distance %.0f nm -- frames may differ.", label, off),
                          call. = FALSE)
  dens <- .trio_density(nn, dcv)
  bin <- cut(pmin(pmax(dens, brk[1]), brk[length(brk)]), breaks = brk, include.lowest = TRUE, labels = FALSE)
  bin[!is.finite(dens) | dens <= 0] <- NA
  parts <- .split_mesh_by(m, nat::xyzmatrix(nn), ifelse(is.na(bin), NA_character_, as.character(bin)),
                          keep_order = as.character(seq_along(cols)))
  win <- .ex_window(m)
  # The window fills its tile (so the labels and scale bars sit at one height on the page
  # heights, EPG's name 3 mm below the others and the 50 um label touching the key). coord_equal() centres a window whose
  # aspect differs from its tile's, so anything placed in npc or in a band of the window lands at a per-tile height. The
  # window is therefore widened or heightened to the tile's own aspect (`tile_aspect` = tile height / width, from the
  # trio's layout), and the text band (top EX_TRIO_TOP) and scale-bar band (bottom EX_TRIO_BOT) are shares of that height:
  # all three tiles share one height, so names, counts and bars share one line each. The neuron is centred in between.
  # A text band above the neuron stays (neurons and text must not overlap), and a band
  # below it for the scale bar (in a corner the bar would run over EPG's arbour).
  if (is.null(tile_aspect)) tile_aspect <- (diff(win$y) / (1 - EX_TRIO_TOP - EX_TRIO_BOT)) / diff(win$x)
  Hd <- max(diff(win$y) / (1 - EX_TRIO_TOP - EX_TRIO_BOT), tile_aspect * diff(win$x)); Wd <- Hd / tile_aspect
  win$x <- mean(win$x) + c(-1, 1) * Wd / 2
  y0 <- mean(win$y) - (EX_TRIO_BOT + (1 - EX_TRIO_TOP - EX_TRIO_BOT) / 2) * Hd
  win$y <- c(y0, y0 + Hd)
  p <- ggplot()
  # The skeleton under the mesh (l-LNv's thin cable otherwise draws washed out, its bright-end magma fills
  # nearly vanishing on white). Each skeleton segment, in its child node's density colour, under a thin dark halo, so
  # cable thinner than a line keeps its colour and the pale top bins keep an edge. Same bins and colours as the mesh.
  sx <- .rot_xyz(nat::xyzmatrix(nn)); pi_ <- match(nn$d$Parent, nn$d$PointNo); ok <- !is.na(pi_)
  seg <- data.frame(x = sx$X[ok], y = sx$Y[ok], xe = sx$X[pi_[ok]], ye = sx$Y[pi_[ok]],
                    col = ifelse(is.na(bin[ok]), unname(paper.cols[["structural_grey"]]), cols[bin[ok]]))
  p <- p + geom_segment(data = seg, aes(x, y, xend = xe, yend = ye), colour = house_col("mark"), linewidth = 0.3,
                        lineend = "butt") +
    geom_segment(data = seg, aes(x, y, xend = xe, yend = ye), colour = seg$col, linewidth = 0.2, lineend = "round")
  # Cable with NO NP-DCV in its window keeps the grey mesh: it is drawn first, under the binned parts.
  none <- .split_mesh_by(m, nat::xyzmatrix(nn), ifelse(is.na(bin), "none", "binned"), keep_order = "none")
  if (length(none))
    p <- p + nat.ggplot::geom_neuron(none[[1]], rotation_matrix = .EX_ROT,
                                     cols = rep(unname(paper.cols[["structural_grey"]]), 2), alpha = 1)
  for (k in names(parts))
    p <- p + nat.ggplot::geom_neuron(parts[[k]], rotation_matrix = .EX_ROT,
                                     cols = rep(cols[as.integer(k)], 2), alpha = 1)
  p +
    # labels in npc via annotation_custom: they survive save_panel()'s title strip and ignore the window size
    # Bold is correct, not unconditional by accident (bold marks DCV-rich types, and all three are:
    # as a code change): all three are DCV-rich by dcv_rich_celltypes() on FAFB soma density at the paper threshold
    # medians SMP168 0.0134, EPG 0.0110, l-LNv 0.0410 vs 0.00676), and this builder runs on
    # load_light.R with no fafb.meta, so a live test would add a 75 s meta load to change nothing. Re-check if a type changes.
    annotation_custom(grid::textGrob(label, x = 0.02, y = 0.98, hjust = 0, vjust = 1,
                                     gp = grid::gpar(fontsize = pt_theme(HOUSE_PT$title), fontface = "bold", fontfamily = "Helvetica"))) +
    # "n = ", not "... NP-DCVs": the key already names the unit, and the longer string ran into the next label
    # black: grey would encode nothing
    annotation_custom(grid::textGrob(paste0("n = ", format(nrow(dcv), big.mark = ",")),
                                     x = 0.02, y = 0.90, hjust = 0, vjust = 1,
                                     gp = grid::gpar(fontsize = pt_theme(HOUSE_PT$text), col = "black", fontfamily = "Helvetica"))) +
    (if (!is.null(note)) annotation_custom(grid::textGrob(note, x = 0.98, y = 0.98, hjust = 1, vjust = 1,
                                     gp = grid::gpar(fontsize = pt_theme(HOUSE_PT$text), col = "black", fontfamily = "Helvetica")))) +
    # A scale bar per window, bottom right: each neuron is in its own window, so one bar cannot
    # serve all three. The length is the largest of 10/20/50/100 um that fits a quarter of the window width.
    { bu <- max(c(10, 20, 50, 100)[c(10, 20, 50, 100) * UM <= 0.25 * diff(win$x)], 10)
      # in the band below the neuron, right-aligned, at one share of the (common) tile height: one baseline for all three
      by <- win$y[1] + diff(win$y) * EX_TRIO_BAR_Y; bx1 <- win$x[2] - diff(win$x) * 0.03
      list(annotate("segment", x = bx1 - bu * UM, xend = bx1, y = by, yend = by, colour = house_col("ink"),
                    linewidth = 0.6, lineend = "butt"),
           annotate("text", x = bx1 - bu * UM - diff(win$x) * 0.02, y = by, label = paste(bu, "\u00b5m"),
                    hjust = 1, vjust = 0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink"))) } +
    .ex_coord(win) + .hx_render_theme()
}

#' The shared key, one row of swatches under the three neurons (a mapped scale is impossible: each geom_neuron call
#' carries its own fill, as in 3b).
.density_key <- function(brk, cols) {
  # The grey class leads the key, so a reader can tell "none" from the low end.
  k <- data.frame(x = c(-1.5, seq_along(cols)), y = 0,
                  lab = c("none or cell body", formatC(signif(brk[-1], 2), format = "fg", big.mark = ",")),   # "140", not "1.4e+02"
                  col = c(unname(paper.cols[["structural_grey"]]), cols))
  ggplot(k, aes(x, y)) +
    house_text(data = data.frame(x = -1.75, y = 0), aes(x, y), label = "NP-DCVs per µm of cable", hjust = 1,
               colour = "black", inherit.aes = FALSE) +
    geom_point(colour = k$col, size = 2.0) +
    house_text(aes(label = lab), hjust = 0, nudge_x = 0.12, colour = "black") +
    scale_x_continuous(limits = c(-5.3, length(cols) + 0.9), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.5, 0.5), expand = c(0, 0)) +
    .hx_render_theme()
}

panel_dcv_detection_scatter_trio <- function() {
  if (!file.exists(EX_MESH) || !file.exists(EX_EXTRA)) {
    warning("panel_dcv_detection_scatter_trio: ", if (!file.exists(EX_MESH)) EX_MESH else EX_EXTRA,
            " ABSENT -- panel SKIPPED, not drawn with fewer neurons.", call. = FALSE)
    return(NULL)
  }
  ids <- c(SMP168 = EX_ID, EX_EXTRA_IDS)
  swc <- file.path(EX_SWC_DIR, paste0(ids, ".swc"))
  if (!all(file.exists(swc))) {
    warning("panel_dcv_detection_scatter_trio: split SWC absent: ", paste(swc[!file.exists(swc)], collapse = ", "),
            " -- panel SKIPPED.", call. = FALSE)
    return(NULL)
  }
  extra <- readRDS(EX_EXTRA)
  meshes <- list(.example_mesh(EX_ID), extra[["EPG"]]$mesh, extra[["l-LNv"]]$mesh)
  if (any(vapply(meshes, is.null, logical(1)))) return(NULL)
  np <- .trio_np_dcv(unname(ids))
  if (is.null(np)) return(NULL)
  sk <- lapply(swc, nat::read.neuron)
  dens <- lapply(seq_along(ids), function(i) .trio_density(sk[[i]], np[[ids[i]]]))
  # One scale: log bins over the 2nd-98th percentile of the pooled positive node densities (3b's rule, three neurons)
  NB <- 6
  pos <- unlist(lapply(dens, function(z) z[is.finite(z) & z > 0]))
  lim <- stats::quantile(pos, c(0.02, 0.98), na.rm = TRUE)
  brk <- 10 ^ seq(log10(lim[1]), log10(lim[2]), length.out = NB + 1)
  # 3b's ramp, but begin 0.2: at 0 the lowest bin is near-black, and on a thin dendrite it could not be told from the grey
  # "none" class. end 0.9 as 3b (the top of magma is near-white).
  cols <- viridis::viridis(NB, option = "magma", direction = 1, begin = 0.2, end = 0.9)
  lab <- names(ids)
  # each tile's aspect (height / width) in the _main asset, so every window fills its tile (see .density_one)
  asp <- (EX_TRIO_H_MAIN * EX_TRIO_HEIGHTS[1] / sum(EX_TRIO_HEIGHTS)) / (SCATTER_W_IN * EX_TRIO_WIDTHS / sum(EX_TRIO_WIDTHS))
  ps <- lapply(seq_along(ids), function(i)
    .density_one(meshes[[i]], sk[[i]], np[[ids[i]]], brk, cols, lab[i], tile_aspect = asp[i]))   # "not to common scale" is legend text (subtitle)
  # l-LNv gets the widest column: its arbour is the largest, and at a third of the row its cable drew too thin to read
  p <- patchwork::wrap_plots(patchwork::wrap_plots(ps, nrow = 1, widths = EX_TRIO_WIDTHS), .density_key(brk, cols),
                             ncol = 1, heights = EX_TRIO_HEIGHTS) +
    patchwork::plot_annotation(
      title = "NP-DCV density along the cable of three neurons",
      subtitle = paste0("As Figure 3b, counting NP-DCVs only: the mesh of each neuron split by the NP-DCVs within ",
                        DENS_WIN_UM, " um of each skeleton node along the tree, over the cable in that window; one log ",
                        "scale for all three (bright = high), gray where the window holds none and on the cell body, which is not ",
                        "cable and is left unscored. SMP168 (",
                        format(nrow(np[[ids[1]]]), big.mark = ","), " NP-DCVs), an EPG ellipsoid-body neuron (",
                        format(nrow(np[[ids[2]]]), big.mark = ","), ") and an l-LNv clock neuron (",
                        format(nrow(np[[ids[3]]]), big.mark = ","), "). Each neuron in its own window, not to one scale."),
      theme = .hx_render_theme())
  attr(p, "n_dcv") <- sum(vapply(np, nrow, 0))
  p
}

build_dcv_detection_scatter_panel <- function() {
  p <- panel_dcv_detection_scatter_trio()
  if (is.null(p)) return(invisible(NULL))
  save_panel(p, "cell_dcv_detection_scatter_fafb", SCATTER_W_IN, 4.131, fig = "figure_3", h_main = EX_TRIO_H_MAIN)
  invisible(p)
}

# =============================================================================
# The fresh-tree route: the recipe for example_neurons_extra.rds (EPG + l-LNv ids, detections by arrow filter, meshes
# via fafbseg).
# =============================================================================
EX_EXTRA_IDS <- c(EPG = "720575940642634532", `l-LNv` = "720575940622355894")

build_example_neurons_extra <- function() {
  ds <- cell_dcv_open()
  extra <- lapply(EX_EXTRA_IDS, function(id) {
    m <- fafbseg::read_cloudvolume_meshes(id)
    if (inherits(m, "neuronlist") || (is.list(m) && !inherits(m, "mesh3d"))) m <- m[[1]]
    dcv <- ds %>% dplyr::mutate(.rid = as.character(.data$root_783)) %>% dplyr::filter(.data$.rid == id) %>%
      dplyr::select("x", "y", "z") %>% dplyr::collect() %>% as.data.frame()
    dcv[] <- lapply(dcv, as.numeric)
    message(sprintf("  extra example %s: %s detections", id, format(nrow(dcv), big.mark = ",")))
    list(id = id, mesh = m, dcv = dcv)
  })
  saveRDS(extra, EX_EXTRA)
  invisible(extra)
}

#' The SMP168 example, from the split SWC instead of panels_within_neuron_dcv.R. That script keeps the richest neuron,
#' so the example could change with the table while the panel still printed "SMP168"; and it needs fafbseg::read_l2skel(),
#' whose FlyWire service can be unavailable from O2. Its only remaining consumer is this file (no panel
#' draws it). The id is the one the page draws (the panel's .labs.tsv).
EX_ID <- "720575940608029707"
build_example_cache_swc <- function() {
  swc <- file.path("data/fafb/swc_cache", paste0(EX_ID, ".swc"))
  if (!file.exists(swc)) stop("example neuron SWC absent: ", swc)
  n <- nat::read.neuron(swc)
  comp <- c(`2` = "axon", `3` = "dendrite", `4` = "linker", `7` = "primary_neurite")
  node_comp <- dplyr::coalesce(comp[as.character(n$d$Label)], "other")
  dcv <- .trio_np_dcv(EX_ID)[[EX_ID]]
  message(sprintf("example %s: %s NP-DCVs, %d SWC nodes", EX_ID, format(nrow(dcv), big.mark = ","), nrow(n$d)))
  saveRDS(list(example = list(id = EX_ID, ndcv = nrow(dcv), n = n, node_comp = unname(node_comp), dcv = dcv)), EX_CACHE)
}

#' Fetch whatever is missing, then build the three panels that read these caches.
build_example_panels_fresh <- function() {
  build_example_cache_swc()   # always: the cache holds the drawn DCVs, so an outdated one would keep 3a and 3b on old flags
  ex <- readRDS(EX_CACHE)$example
  .example_mesh(as.character(ex$id), fetch = TRUE)
  if (!file.exists(EX_EXTRA)) build_example_neurons_extra()
  build_example_neuron_mesh_panel()
  build_dcv_detection_scatter_panel()
}
