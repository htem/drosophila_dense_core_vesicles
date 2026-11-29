########################################################################
#### Figure 6c -- every DCV-rich connectivity cluster: its shape and what it reads and drives
########################################################################
# ASB, 2026-11-04, retiring the lollipop gallery (soma_dcv_cluster_influence_gallery_combined): "Figure 6c is an
# aesthetic tragedy. Needs a total re-design. We want 1. all cluster morphologies, back in black. And 2. Cluster
# influence summaries." One panel, one asset, soma_dcv_cluster_morphology_influence_combined, a grid of tiles:
#  * MORPHOLOGY: every intrinsic member of the cluster, one neuron per side per L/R-paired cell type (.cag_tile_prep,
#    the code S21 draws with), in black on one pale silhouette of the region. One view per block and ONE SCALE FOR THE
#    WHOLE PANEL, brain and cord alike: FAFB brain from the front for brain clusters, BANC nerve cord upright for
#    cord clusters (.cag_cluster_tissue). So the panel carries one scale bar.
#    "Back in black" is the 2026-11-03 tiles (79e895551), before the black-to-grey depth ramp (5f4167346). Sub-pixel
#    cables antialias to grey at this size, so the neuron layer's coverage is darkened after downsampling (CIG_DARKEN).
#  * INFLUENCE: two bars under the morphology, one share each. Upper, the cluster's sensory input by body part (total
#    influence of each sensory group on the cluster, other sensory channels silenced); lower, the
#    cluster's output by effector group (total influence on those neurons; the seeds are the cluster, so no sensory
#    channel is stimulated and the rule has nothing to silence). The number beside a bar is that block's total, a.u.:
#    a share hides that clusters C14-C16 drive effectors a hundred times less than C22 does.
#    Same quantity as the retired lollipops (raw total, ASB's ruling 2026-10-16), summed by body part.
# The per-channel ranking the lollipops drew stays in the stats sidecar; soma_dcv_influence_merged_banc (S23) is the
# per-channel view on a page.
#
# REJECTED, so the next review does not re-raise them:
#  * "normalize the lower bars because they look alike": the raw total is ASB's ruling (2026-10-16), the likeness is the
#    Results claim ("similar influence profiles over effector groups"), and the totals beside the bars carry the spread;
#  * relabel "visceral/circulatory" as "neurosecretory": ASB via dcv-writer, 2026-11-04, the class's name in the paper;
#  * white hairlines between bar segments, or folding small segments: hairlines erase them, and folding loses C26's pharynx
#    and C25's aorta at the small end; the sidecar lists every share;
#  * re-leveling the cord: the view is bancr's own "vnc" rotation turned -90 degrees (ASB 2026-11-02), and turned a
#    further 180 degrees at composition (ASB 2026-11-09), so the tile cache is the -90 view.
#  * a heatmap panel of clusters x body parts (tried 2026-11-04): grey rows dominated by how many seeds a body part has,
#    every column alike, and a reader has to carry a column index back to a tile;
#  * one left-side neuron and a hemisphere frame (ASB's device for size, 2026-11-02): arbors that cross the midline are
#    cut at the frame, and a one-scale tile only gains 1.5x;
#  * per-tile framing (ASB 2026-11-02): the reason the old tiles could not be compared; one scale is the brief now.
#
# Long render (~40 min, ~2,600 neurons at 30,000 faces): run detached, with DCV_CIG_TILE_DIR set to a directory
# outside the repo, which keeps finished tiles across runs. Delete it when the anatomy changes.
#   source("R/startup/load_light.R"); source("R/figures/panels_cluster_influence_gallery.R")
#   build_cluster_influence_gallery()

suppressMessages({ library(dplyr); library(ggplot2) })
if (!exists(".cag_tile_prep")) source("R/figures/panels_cluster_anatomy_gallery.R")
if (!exists("influence_sensory_function_matrix"))
  source("R/figures/panels_influence_function_heatmap.R")

CIG_FACES   <- 30000L   # per-neuron face budget; the _f30000 mesh cache (S21 keeps CAG_MAX_FACES)
CIG_W       <- (PAGE_W - 8 / 72) / 0.625   # full-width slot less the 8 pt tag gutter, authored inches
CIG_NCOL    <- 7        # tiles across (7 pays for the names and the neuropeptide key)
CIG_TILE_W  <- CIG_W / CIG_NCOL * 0.97     # authored inches per brain window, and so the panel's one scale
CIG_RENDER_PX_UM <- 3.4 # render density, px per um (rasterise is 300 dpi, so device inches = px / 300)
CIG_DOWN    <- 3L       # box downsample after rendering: 1.13 px/um, ~660 dpi at drawn size
CIG_STORE_GAMMA <- 0.55 # tile PNGs hold coverage^this, so 8 bits keep the faint cables and the darkening below needs no re-render
CIG_DARKEN  <- 0.65     # stored ink^this at composition (effective coverage^0.36): keeps sub-pixel cables black at print size
CIG_SIL_TONE <- 0.94    # the region silhouette's gray level (a level for a raster, not a palette color)
CIG_PAD_UM  <- 5        # window margin round the region surface
CIG_BAR_UM  <- 100      # the panel's one scale bar
CIG_TXT_PT  <- 6        # tile tags and key, drawn pt
CIG_HYPHEN  <- c(protocerebral = "proto")   # allowed title hyphenation points (prefix kept on line 1), see wrap_name()
CIG_NUM_PT  <- 5        # the totals, drawn pt (the dense size ASB approved for 6c, 2026-10-16)
CIG_BAR_H   <- 0.085    # bar height, authored in: 3.3 pt drawn
CIG_BAR_GAP <- 0.02     # between the two bars; pitch 4.7 pt drawn, which the 5 pt digits need
CIG_NUM_W   <- 0.24     # width kept for the totals to the right of the bars, authored in
CIG_ROW_GAP <- 0.06    # between a row's bars and the next row's title, authored in (titles sit above the tiles)
CIG_GROUP   <- 3L       # clusters per worker process (see .cig_worker)

# Head to tail, then the two that are not body parts. Every bar is stacked in this order, so segments line up.
CIG_KEYS <- c(eye = "eye", antenna = "antenna", maxillary_palp = "maxillary palp", labellum = "labellum",
              proboscis = "proboscis", pharynx = "pharynx", neck = "neck", thorax = "thorax", wing = "wing",
              haltere = "haltere", front_leg = "front leg", middle_leg = "middle leg", hind_leg = "hind leg",
              abdomen = "abdomen", reproductive_tract = "reproductive tract", digestive_tract = "digestive tract",
              aorta_hemolymph = "aorta, hemolymph", neurosecretory = "visceral/circulatory", other = "other")

#' Palette key for a sensory group's body part; anything not in CIG_KEYS folds into "other" (the caller reports what).
.cig_sensory_key <- function(group) {
  x <- gsub(",\\s+", ",", sub("^.*\\[(.*)\\]$", "\\1", group))
  x <- sub("^.*,", "", x)                                 # "coxa,front_leg" -> "front_leg"; ", pharynx" -> "pharynx"
  x <- sub("^(wing)_(base|margin|tegula)$", "\\1", x)
  x <- sub("^(retina|lamina)$", "eye", x)
  x <- sub("^(hemolymph_sensory|hemolymph|haemolymph|haemolymph_sensory|aorta)$", "aorta_hemolymph", x)
  x <- sub("^anterior_digestive_tract$", "digestive_tract", x)
  x <- sub("^abdominal_wall$", "abdomen", x)
  x <- sub("^uterus$", "reproductive_tract", x)
  x <- sub("^haustellum$", "proboscis", x)                # the proboscis tip
  x <- sub("^trochanter$", "front_leg", x)                # "front_leg,trochanter" is the only trochanter group
  x
}

#' Palette key for an effector group (`.ifh_effector_group`'s short names): neurosecretory first, motor by body part.
.cig_effector_key <- function(g) {
  key <- rep("other", length(g))
  pat <- c(abdomen = "^abdomen", front_leg = "^front leg", middle_leg = "^middle leg", hind_leg = "^hind leg",
           wing = "^wing (MN|power|steering|tension)", haltere = "^haltere", neck = "^neck", pharynx = "^pharynx",
           proboscis = "^proboscis", antenna = "^antenna", eye = "^eye", digestive_tract = "^(crop|salivary)",
           reproductive_tract = "^uterus")
  for (k in names(pat)) key[grepl(pat[[k]], g)] <- k
  key[grepl(" NS$", g)] <- "neurosecretory"
  key
}

#' EFFERENT MARKERS. Efferents stay in the joint UMAP, and the neuroanatomy panel MARKS the clusters that include them,
#' one marker for 'includes motor' and one for 'includes VC'. Efferent axons leave the dataset, so an efferent row of the joint embedding is placed partly by an incomplete output
#' vector; the markers say which clusters carry such rows. A cluster "includes motor" when any of its member cell types,
#' in EITHER dataset's rows of the joint embedding, has super_class motor in that dataset's annotation; "includes VC"
#' likewise for visceral_circulatory (BANC ascending_visceral_circulatory folded in, as everywhere). The morphology tiles
#' stay intrinsic-only. Shape AND label carry the marker, not colour alone (rule 22).
#' SHAPE AND COLOUR MATCH S13e: circle = motor, triangle = visceral/circulatory,
#' filled from the same paper_colours.csv keys (`motor`, `visceral_circulatory`) as panel_efferent_cns_output()
#' (R/figures/panels_efferent_cns_output.R), so one class reads the same on both pages. The key spells VC out; the
#' markers are a member-type tag, not the seed exclusion (C32 is marked through FAFB rows and lost no seeds), which
#' the legend says.
CIG_MARK <- data.frame(key = c("motor", "visceral_circulatory"), col_key = c("motor", "visceral_circulatory"),
                       shape = c(21L, 24L), tag = c("motor", "VC"),
                       key_lab = c("motor cell types", "VC: visceral/circulatory"), stringsAsFactors = FALSE)

#' Per cluster: does it include motor / visceral_circulatory member types, and how many neurons per dataset.
.cig_efferent_markers <- function(clusters) {
  u <- readRDS(CAG_UMAP)
  cl <- u$df %>% filter(cluster != "other") %>% transmute(dataset, ct = cell_type, cluster = as.character(cluster))
  for (nm in c("banc.dcv", "fafb.meta")) if (!exists(nm) || !all(c("super_class", "flow") %in% names(get(nm))))
    stop("cluster morphology: ", nm, " is absent or lacks super_class/flow -- cannot mark the efferent clusters.")
  ann <- rbind(
    banc.dcv %>% transmute(dataset = "BANC", ct = coalesce(as.character(fafb_cell_type), as.character(cell_type)),
                           super_class = as.character(super_class), flow = as.character(flow)),
    fafb.meta %>% transmute(dataset = "FAFB", ct = as.character(cell_type),
                            super_class = as.character(super_class), flow = as.character(flow))) %>%
    mutate(cls = ifelse(super_class %in% "motor", "motor",
                        ifelse(super_class %in% c("visceral_circulatory", "ascending_visceral_circulatory"),
                               "visceral_circulatory", NA_character_)))
  m <- cl %>% inner_join(ann, by = c("dataset", "ct"), relationship = "many-to-many")
  odd <- m %>% filter(flow %in% "efferent", is.na(cls))
  if (nrow(odd)) message(sprintf("cluster morphology: %d efferent member neuron(s) are neither motor nor VC (%s) -- no marker for them.",
                                 nrow(odd), paste(unique(paste(odd$dataset, odd$cluster, odd$ct, odd$super_class)), collapse = "; ")))
  out <- m %>% filter(!is.na(cls)) %>% count(cluster, cls, dataset, name = "n_neurons")
  attr(out, "summary") <- data.frame(cluster = clusters,
                                     motor = clusters %in% out$cluster[out$cls == "motor"],
                                     vc = clusters %in% out$cluster[out$cls == "visceral_circulatory"])
  out
}

#' Per cluster, each block's total influence by CIG_KEYS key, its share, and the block's total.
#' Sensory from IFH_SENSORY (silenced; `total_influence`), effector from influence_cluster_effector_matrix(total = TRUE).
cluster_influence_summary <- function() {
  if (!file.exists(IFH_SENSORY)) stop("cluster influence: ", IFH_SENSORY, " ABSENT.")
  x <- readr::read_csv(IFH_SENSORY, show_col_types = FALSE, progress = FALSE)
  if (!"total_influence" %in% names(x))
    stop("cluster influence: ", IFH_SENSORY, " has no `total_influence` column -- rerun ",
         "DCV_INFLUENCE_TARGETS=dcv_rich_clusters Rscript R/process/sensory_function_influence.R.")
  x <- x %>% filter(!is.na(source_body_part), source_body_part != "unknown",
                    n_target_neurons >= SCI_MIN_TARGETS, total_influence > 0) %>%
    mutate(raw_key = .cig_sensory_key(source_group),
           key = ifelse(raw_key %in% names(CIG_KEYS), raw_key, "other"))
  folded <- x %>% filter(key == "other") %>% group_by(raw_key) %>% summarise(t = sum(total_influence), .groups = "drop")
  message(sprintf("cluster influence: %.2f%% of sensory total folded into 'other': %s",
                  100 * sum(folded$t) / sum(x$total_influence), paste(folded$raw_key, collapse = ", ")))
  e <- influence_cluster_effector_matrix(total = TRUE)
  if (is.null(e)) stop("cluster influence: the effector matrix is ABSENT.")
  E <- exp(e$m_log - 24); E[is.na(E)] <- 0                        # m_log is log(total) + 24, clusters x effector groups
  ef <- data.frame(group = colnames(E), key = .cig_effector_key(colnames(E)))
  message("cluster influence: effector groups in 'other': ", paste(ef$group[ef$key == "other"], collapse = ", "))
  long_e <- do.call(rbind, lapply(rownames(E), function(cl)
    data.frame(cluster = cl, group = colnames(E), total_influence = E[cl, ], key = ef$key)))
  long_s <- x %>% transmute(cluster, group = source_group, total_influence, key)
  sumup <- function(d, b) d %>% group_by(cluster, key) %>% summarise(total = sum(total_influence), .groups = "drop") %>%
    group_by(cluster) %>% mutate(block = b, block_total = sum(total), share = total / block_total) %>% ungroup()
  out <- rbind(sumup(long_s, "sensory"), sumup(long_e, "effector"))
  attr(out, "channels") <- rbind(transform(long_s, block = "sensory"), transform(long_e, block = "effector"))
  out
}

#' The two blocks' views: rotation, surface and the window every tile of the block shares (rotated nm).
.cig_blocks <- function() {
  surf_f <- tryCatch(elmr::FAFB.surf, error = function(e) NULL)
  surf_v <- tryCatch(bancr::banc_vnc_neuropil.surf, error = function(e) NULL)
  if (is.null(surf_f) || is.null(surf_v))
    stop("cluster morphology: a neuropil surface is unavailable -- not drawing anatomy without its outline.")
  rot_f <- local({ m <- diag(4); m[2, 2] <- -1; m })
  rot_v <- local({ m <- bancr:::banc_rotation_matrices[["vnc"]]; m[1:3, 4] <- 0; m })
  rot_v <- matrix(c(0, -1, 0, 0,  1, 0, 0, 0,  0, 0, 1, 0,  0, 0, 0, 1), 4, 4) %*% rot_v   # the cord upright
  win <- function(surf, rot, what) {
    xy <- .cag_rot_xy(nat::xyzmatrix(surf), rot); p <- CIG_PAD_UM * 1000
    list(x = range(xy[, 1]) + c(-p, p), y = range(xy[, 2]) + c(-p, p), n_labels = 1L, h_need = 0, what = what)
  }
  list(brain = list(surf = surf_f, rot = rot_f, win = win(surf_f, rot_f, "FAFB brain (front)")),
       cord  = list(surf = surf_v, rot = rot_v, win = win(surf_v, rot_v, "BANC nerve cord (upright)")))
}

#' Coverage (0-1) of a ggplot drawn on a transparent device at CIG_RENDER_PX_UM, box-downsampled by CIG_DOWN.
.cig_coverage <- function(plot_obj, win, f) {
  px <- round(c(diff(win$x), diff(win$y)) / 1000 * CIG_RENDER_PX_UM)
  ragg::agg_png(f, width = px[1] / 300, height = px[2] / 300, units = "in", res = 300, background = "transparent")
  tryCatch(print(plot_obj), finally = grDevices::dev.off())
  a <- png::readPNG(f)[, , 4]; unlink(f)
  n <- dim(a) %/% CIG_DOWN
  a <- a[seq_len(n[1] * CIG_DOWN), seq_len(n[2] * CIG_DOWN)]
  r <- rep(seq_len(n[1]), each = CIG_DOWN); k <- rep(seq_len(n[2]), each = CIG_DOWN)
  rs <- rowsum(a, r, reorder = FALSE)                             # rows pooled
  t(rowsum(t(rs), k, reorder = FALSE)) / CIG_DOWN^2               # then columns
}

#' The region silhouette's coverage for one block, drawn once per tile directory.
.cig_silhouette <- function(b, name, tile_dir) {
  f <- file.path(tile_dir, paste0("silhouette_", name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  m <- .cag_panel(list(cluster = name, surf = b$surf, rot = b$rot, draw = list(), labels = "", label_cols = "black",
                       label_face = "plain"), b$win, surf_cols = c("black", "black"), surf_alpha = 1)
  s <- .cig_coverage(m, b$win, tempfile(fileext = ".png")) > 0.5
  saveRDS(s, f); s
}

#' One cluster's tile, written as a gray PNG of neuron ink (coverage^CIG_STORE_GAMMA, downsampled); returns its counts.
.cig_one_tile <- function(cl, S, tile_dir) {
  mem <- S$mem; vk <- isTRUE(S$tis$is_vnc[[cl]]); ds <- if (vk) "banc" else "fafb"; name <- if (vk) "cord" else "brain"
  b <- S$blk[[name]]
  cl_types <- mem$cl$ct[mem$cl$cluster == cl & mem$cl$dataset == toupper(ds)]
  all_mem <- (if (vk) mem$banc else mem$fafb) %>% filter(ct %in% cl_types)
  pk <- all_mem %>% filter(flow %in% "intrinsic")
  want <- pk %>% distinct(ct, side) %>% nrow()
  if (!nrow(pk)) stop("cluster morphology: ", cl, " has no intrinsic member.")
  pr <- .cag_tile_prep(cl, ds, mem, b$surf, b$rot, if (vk) .cag_fetch_banc else .cag_fetch_fafb,
                       vnc_panel = vk, pick_in = pk, faces_in = CIG_FACES)
  if (is.null(pr)) stop("cluster morphology: ", cl, " drew nothing.")
  drawn <- pr$n_drawn
  if (drawn < want) warning(sprintf("cluster morphology: %s drew %d of %d intrinsic neurons (one per side per paired type) -- on a cord tile usually members wholly in the brain, which the neck cut drops; the log names them.",
                                    cl, drawn, want), call. = FALSE)
  pr$surf <- NULL; pr$labels <- ""; pr$label_cols <- "black"; pr$label_face <- "plain"
  m <- .cag_panel(pr, b$win, neuron_col = "black", neuron_alpha = 1)
  cov <- .cig_coverage(m, b$win, tempfile(fileext = ".png"))
  .cig_silhouette(b, name, tile_dir)
  png::writePNG(cov^CIG_STORE_GAMMA, file.path(tile_dir, paste0(cl, ".png")))
  message(sprintf("  %s: drew %d of %d intrinsic neurons (%s); %d non-intrinsic member(s) left out", cl, drawn, want,
                  toupper(ds), nrow(all_mem) - nrow(pk)))
  list(cl = cl, block = name, dataset = toupper(ds), drawn = drawn, want = want, nonint = nrow(all_mem) - nrow(pk))
}

#' MEMORY: R's resident size grows ~0.5-1 GB per tile even after gc() (malloc keeps the mesh pages), and all tiles in one
#' process reached 13 GB and hung (2026-11-04). fork() segfaults here (CoreFoundation/ragg on macOS), so a fresh Rscript
#' draws each group, exits and returns its memory.
.cig_worker <- function(cls, tile_dir, out) {
  mem <- .cag_members(); clusters <- unique(mem$cl$cluster)
  S <- list(mem = mem, tis = .cag_cluster_tissue(mem, clusters), blk = .cig_blocks())
  res <- lapply(cls, .cig_one_tile, S = S, tile_dir = tile_dir)
  tmp <- paste0(out, ".tmp"); saveRDS(res, tmp); file.rename(tmp, out)
}

.cig_render_tiles <- function(clusters, tile_dir) {
  dir.create(tile_dir, showWarnings = FALSE, recursive = TRUE)
  groups <- split(clusters, ceiling(seq_along(clusters) / CIG_GROUP))
  res <- list()
  for (g in groups) {
    out <- file.path(tile_dir, paste0("res_", g[1], ".rds"))
    if (!file.exists(out)) {
      cmd <- sprintf('source("R/startup/load_light.R"); source("R/figures/panels_cluster_influence_gallery.R"); .cig_worker(%s, "%s", "%s")',
                     paste(deparse(g), collapse = ""), tile_dir, out)
      message("  worker for ", paste(g, collapse = " "), " ...")
      st <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(cmd)))
      if (st != 0L || !file.exists(out)) stop("cluster morphology: the worker for ", paste(g, collapse = " "), " failed (exit ", st, ")")
    } else message("  REUSING the tiles for ", paste(g, collapse = " "), " in ", tile_dir)
    res <- c(res, readRDS(out))
  }
  res
}

#' Build the panel. Absolute layout: one ggplot whose data units ARE authored inches, so every length below is a length
#' on the saved canvas, and PANEL_SCALE takes it to the page.
build_cluster_influence_gallery <- function(tile_dir = Sys.getenv("DCV_CIG_TILE_DIR", tempfile("cig_tiles_"))) {
  mem <- .cag_members()
  if (is.null(mem)) stop("cluster morphology: no cluster membership -- see the warning above.")
  clusters <- unique(mem$cl$cluster)
  clusters <- clusters[order(as.integer(sub("^C", "", clusters)))]
  tis <- .cag_cluster_tissue(mem, clusters)
  clusters <- clusters[order(tis$rank, as.integer(sub("^C", "", clusters)))]      # brain, crossing, cord
  is_cord <- vapply(clusters, function(cl) isTRUE(tis$is_vnc[[cl]]), logical(1))
  res <- .cig_render_tiles(clusters, tile_dir)
  inf <- cluster_influence_summary()
  miss <- setdiff(clusters, inf$cluster)
  # A cluster too small for either influence block (fewer than SCI_MIN_TARGETS BANC target neurons for the sensory block, and fewer
  # than 5 non-efferent seeds for the effector block; C33 at the 2026-11-29 refit) keeps its morphology tile and gets no bars.
  if (length(miss)) warning("cluster influence: NO influence rows for ", paste(miss, collapse = ", "),
                            " (too few BANC neurons for either block) -- tile(s) drawn WITHOUT bars", call. = FALSE)
  effm <- .cig_efferent_markers(clusters); effs <- attr(effm, "summary")
  message(sprintf("cluster morphology: %d clusters include motor neurons (%s); %d include VC neurons (%s)",
                  sum(effs$motor), paste(effs$cluster[effs$motor], collapse = " "),
                  sum(effs$vc), paste(effs$cluster[effs$vc], collapse = " ")))

  blk <- .cig_blocks()
  um_x <- diff(blk$brain$win$x) / 1000; um_y <- diff(blk$brain$win$y) / 1000
  in_per_um <- CIG_TILE_W / um_x                                                  # THE scale
  th <- um_y * in_per_um
  cord_w <- diff(blk$cord$win$x) / 1000 * in_per_um; cord_h <- diff(blk$cord$win$y) / 1000 * in_per_um
  bars_h <- 2 * CIG_BAR_H + CIG_BAR_GAP + 0.02
  cell_w <- CIG_W / CIG_NCOL
  line_h <- CIG_NUM_PT * 1.2 / 72 / 0.625                                         # one 5 pt line, authored in (PANEL_SCALE)

  # ---- titles and known neuropeptides (ASB 2026-11-09, later: "per tile, the cluster title ABOVE the neuroanatomy, the
  # known neuropeptides BELOW the anatomy in a smaller font, then the influence bars") ---------------------------------
  # Title: "Cn <approved name>" (cluster_label(), data/derived/clusters/cluster_names.csv; the sidecar is stamped) at the tile
  # size, CIG_TXT_PT, above the anatomy; a title wider than its cell breaks at a space onto a second line, and only that
  # row pays for it (C11 is the widest two-line title, 67 of 68 pt). Neuropeptides: under the anatomy at the dense size,
  # CIG_NUM_PT, gray, left-aligned like the title and wrapped inside the tile, so they cannot reach the next row's title
  # or the bar totals (review 2026-11-09: C8's line read as C15's, C7's "Eh" sat under a total).
  nm_full <- cluster_label(clusters, with_tag = TRUE)
  if (any(nm_full == clusters)) stop("cluster morphology: no approved name for ", paste(clusters[nm_full == clusters], collapse = ", "))
  names(nm_full) <- clusters
  str_pt <- function(s, pt = CIG_NUM_PT) {                                        # drawn width in pt, on a null device
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    vapply(s, function(x) grid::convertWidth(grid::grobWidth(grid::textGrob(
      x, gp = grid::gpar(fontsize = pt, fontfamily = "Helvetica"))), "pt", TRUE), 0)
  }
  room_pt <- (cell_w - 0.035) * 0.625 * 72                                         # a clear gap before the next cell's title
  wrap_name <- function(s) {
    if (str_pt(s, CIG_TXT_PT) <= room_pt) return(s)
    w <- strsplit(s, " ")[[1]]
    fits <- vapply(seq_len(length(w) - 1), function(k) str_pt(paste(w[1:k], collapse = " "), CIG_TXT_PT) <= room_pt, TRUE)
    k <- max(which(fits))
    # A line 1 that fills its cell and ends on a short joining word reads on into the next title ("C17 ventrolateral brain
    # to" against "C18", 2026-11-29): carry the word to line 2 when line 2 still fits.
    if (k > 1 && w[k] %in% c("to", "and", "of") && str_pt(paste(w[1:k], collapse = " "), CIG_TXT_PT) > room_pt - CIG_TXT_PT &&
        str_pt(paste(w[-(1:(k - 1))], collapse = " "), CIG_TXT_PT) <= room_pt - CIG_TXT_PT) k <- k - 1
    if (str_pt(paste(w[-(1:k)], collapse = " "), CIG_TXT_PT) > room_pt) stop("cluster morphology: the title of ", s, " needs three lines.")
    l1 <- paste(w[1:k], collapse = " "); l2 <- paste(w[-(1:k)], collapse = " ")
    # A SECOND LINE THAT FILLS ITS CELL READS ON INTO THE NEXT CELL'S TITLE (C11 "protocerebral association", 67 of 68 pt,
    # ran into "superior brain" of C12; verifier 2026-11-09). Such a line hyphenates its first word at a point listed in
    # CIG_HYPHEN when the prefix fits line 1; a third line would cost the row height the page does not have.
    if (str_pt(l2, CIG_TXT_PT) > room_pt - CIG_TXT_PT) {
      w2 <- w[-(1:k)]; hy <- CIG_HYPHEN[w2[1]]
      if (!is.na(hy) && str_pt(paste0(l1, " ", hy, "-"), CIG_TXT_PT) <= room_pt) {
        l1 <- paste0(l1, " ", hy, "-"); l2 <- paste(c(substring(w2[1], nchar(hy) + 1), w2[-1]), collapse = " ")
      } else warning("cluster morphology: the second title line of ", s, " fills its cell and has no hyphenation point ",
                     "in CIG_HYPHEN -- it may read on into the next title.", call. = FALSE)
    }
    paste(l1, l2, sep = "\n")
  }
  nm_lab <- vapply(nm_full, wrap_name, "")
  # Known neuropeptides: each cluster's protein-level known types and the peptides they carry (umap_cluster_peptides(),
  # panels_dcv_connectivity_umap.R), written out in alphabetical order (twelve glyphs in three greys could not keep some
  # 30 neuropeptides apart; review 2026-11-09). "natalisin" stays lower case (Meet Zandawala's spelling, 2026-11-09).
  if (!exists("umap_cluster_peptides")) source("R/figures/panels_dcv_connectivity_umap.R")
  cp <- umap_cluster_peptides()
  lost <- setdiff(unique(cp$cluster), clusters)
  if (length(lost)) warning("cluster morphology: known-neuropeptide types sit in clusters with no tile (",
                            paste(lost, collapse = ", "), ") -- not drawn.", call. = FALSE)
  pep_room <- (CIG_TILE_W - 0.02) * 0.625 * 72
  wrap_pep <- function(v) {
    out <- character(0); cur <- ""
    for (p in v) {
      t <- if (nzchar(cur)) paste(cur, p) else p
      if (!nzchar(cur) || str_pt(t) <= pep_room) cur <- t else { out <- c(out, cur); cur <- p }
    }
    c(out, cur)
  }
  pep_lines <- lapply(clusters, function(cl) {
    v <- sort(unique(cp$pep[cp$cluster == cl])); v <- v[order(tolower(v))]
    if (length(v)) wrap_pep(v) else character(0)
  })
  names(pep_lines) <- clusters
  ttl_h <- CIG_TXT_PT * 0.95 / 72 / 0.625                                         # one title line at lineheight 1.0, authored in
  pep_h <- CIG_NUM_PT * 0.95 / 72 / 0.625                                         # one neuropeptide line

  # ---- positions: y runs down from 0 ------------------------------------------------------------------------
  brain <- clusters[!is_cord]; cord <- clusters[is_cord]
  # Every cluster on one CIG_NCOL-column grid, so all bars are one length and line up down the page; the narrow upright
  # cord is centered over its bars. The cord tiles take the free cells of the last brain row when they fit: that row is
  # as tall as a cord tile, and its neuropeptides and bars sit at the row's foot.
  n_last <- length(brain) %% CIG_NCOL
  mixed <- n_last > 0 && (CIG_NCOL - n_last) >= length(cord)
  k_brain <- seq_along(brain)
  k_cord <- if (mixed) length(brain) + seq_along(cord) else ceiling(length(brain) / CIG_NCOL) * CIG_NCOL + seq_along(cord)
  cells <- data.frame(cl = c(brain, cord), k = c(k_brain, k_cord), block = rep(c("brain", "cord"), c(length(brain), length(cord))))
  cells$row <- (cells$k - 1) %/% CIG_NCOL + 1
  cells$cell <- ((cells$k - 1) %% CIG_NCOL) * cell_w
  rows <- sort(unique(cells$row))
  row_tile_h <- vapply(rows, function(r) if (any(cells$block[cells$row == r] == "cord")) cord_h else th, 0)
  row_ttl <- vapply(rows, function(r) max(lengths(strsplit(nm_lab[cells$cl[cells$row == r]], "\n"))), 0)
  row_pep <- vapply(rows, function(r) max(lengths(pep_lines[cells$cl[cells$row == r]])), 0)
  ttl_band <- row_ttl * ttl_h + 0.012                                              # title lines, then a gap to the anatomy
  pep_band <- ifelse(row_pep > 0, row_pep * pep_h + 0.024, 0)                      # neuropeptide lines, then a gap to the bars
  row_top <- numeric(length(rows)); y <- 0
  for (i in seq_along(rows)) { row_top[i] <- y; y <- y - ttl_band[i] - row_tile_h[i] - pep_band[i] - bars_h - CIG_ROW_GAP }
  y_grid_end <- y + CIG_ROW_GAP
  ri <- match(cells$row, rows)
  cells$ytitle <- row_top[ri]
  cells$yt <- row_top[ri] - ttl_band[ri]                                           # the anatomy's top
  cells$hrow <- row_tile_h[ri]
  cells$ypep <- cells$yt - cells$hrow - 0.008                                      # neuropeptides start under the row's tallest tile
  cells$ybar <- cells$yt - cells$hrow - pep_band[ri]                               # bars start under the neuropeptides
  pos <- data.frame(cl = cells$cl, cell = cells$cell, yt = cells$yt, block = cells$block, hrow = cells$hrow,
                    ytitle = cells$ytitle, ypep = cells$ypep, ybar = cells$ybar,
                    x0 = ifelse(cells$block == "cord", cells$cell + (CIG_TILE_W - cord_w) / 2, cells$cell),
                    w = ifelse(cells$block == "cord", cord_w, CIG_TILE_W), h = ifelse(cells$block == "cord", cord_h, th))
  pos$bar_w <- CIG_TILE_W
  key_pitch <- 0.13; n_key_row <- 3L
  y_key <- y_grid_end - 0.05 - key_pitch / 2                                       # the body-part key's first row, below the grid
  h_main <- -(y_key - (n_key_row - 1) * key_pitch) + 0.01 + key_pitch / 2
  sil <- lapply(c(brain = "brain", cord = "cord"), function(n) readRDS(file.path(tile_dir, paste0("silhouette_", n, ".rds"))))

  g <- ggplot() + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
  for (i in seq_len(nrow(pos))) {
    ink <- png::readPNG(file.path(tile_dir, paste0(pos$cl[i], ".png")))
    # black ink over one flat tone, so the silhouette is a ground and not a shape to read
    im <- (1 - (1 - CIG_SIL_TONE) * sil[[pos$block[i]]]) * (1 - ink^CIG_DARKEN)
    # NERVE CORD TURNED 180 DEGREES AT COMPOSITION (ASB 2026-11-09: "the VNC are the wrong way round, we want to show
    # their long axis, but rotate 180 from current position"). The cached tiles keep the old view; the turn is here.
    if (pos$block[i] == "cord") im <- im[rev(seq_len(nrow(im))), rev(seq_len(ncol(im)))]
    g <- g + annotation_raster(im, pos$x0[i], pos$x0[i] + pos$w[i], pos$yt[i] - pos$h[i], pos$yt[i], interpolate = TRUE)
  }
  # ---- bars and totals: under the neuropeptides, so a row's bars line up ------------------------------------
  seg <- do.call(rbind, lapply(seq_len(nrow(pos)), function(i) {
    do.call(rbind, lapply(c("sensory", "effector"), function(b) {
      q <- inf[inf$cluster == pos$cl[i] & inf$block == b, ]
      q <- q[order(match(q$key, names(CIG_KEYS))), ]
      if (!nrow(q)) return(NULL)   # no bar for a block the cluster has no rows in (warned above; e.g. < 8 types for the effector block)
      e <- cumsum(q$share); w <- pos$bar_w[i] - CIG_NUM_W
      yt <- pos$ybar[i] - 0.02 - (b == "effector") * (CIG_BAR_H + CIG_BAR_GAP)
      data.frame(xmin = pos$cell[i] + w * c(0, utils::head(e, -1)), xmax = pos$cell[i] + w * e, ymax = yt,
                 ymin = yt - CIG_BAR_H, key = q$key, total = q$block_total[1], xn = pos$cell[i] + pos$bar_w[i])
    }))
  }))
  nums <- seg %>% distinct(xn, ymin, ymax, total)
  cols <- paper.cols[names(CIG_KEYS)]
  if (anyNA(cols)) stop("cluster influence: no palette key for ", paste(names(CIG_KEYS)[is.na(cols)], collapse = ", "))
  name_df <- data.frame(x = pos$cell, y = pos$ytitle, label = unname(nm_lab[pos$cl]))
  pep_df <- data.frame(x = pos$cell, y = pos$ypep,
                       label = vapply(pos$cl, function(cl) paste(pep_lines[[cl]], collapse = "\n"), ""))
  pep_df <- pep_df[nzchar(pep_df$label), ]
  # the panel's one scale bar, label centred above (style spec 2026-11-09): bottom-right of the SECOND tile's anatomy,
  # because C1's optic lobe fills the first tile's bottom-right corner and the label sat on it.
  sb_len <- CIG_BAR_UM * in_per_um
  sb <- data.frame(x1 = pos$x0[2] + pos$w[2] - 0.03, y = pos$yt[2] - pos$h[2] + 0.03)
  sb$x0 <- sb$x1 - sb_len
  # GREEK MU (U+03BC), NOT THE MICRO SIGN (U+00B5): Helvetica draws the micro sign slanted, so "µm" read as italic
  # (style spec 2026-11-09, tested in ragg and cairo_pdf).
  g <- g + geom_rect(data = seg, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = key)) +
    geom_text(data = nums, aes(x = xn, y = (ymin + ymax) / 2, label = sprintf("%.0f", total)), hjust = 1, vjust = 0.5,
              size = pt_size(CIG_NUM_PT), colour = "black", family = "Helvetica") +
    geom_text(data = name_df, aes(x = x, y = y, label = label), hjust = 0, vjust = 1, size = pt_size(CIG_TXT_PT),
              colour = "black", lineheight = 0.95, family = "Helvetica") +
    geom_text(data = pep_df, aes(x = x, y = y, label = label), hjust = 0, vjust = 1, size = pt_size(CIG_NUM_PT),
              colour = house_col("mark_dark"), lineheight = 0.95, family = "Helvetica") +
    geom_segment(data = sb, aes(x = x0, xend = x1, y = y, yend = y), linewidth = 0.75, colour = "black",
                 lineend = "butt") +
    geom_text(data = sb, aes(x = (x0 + x1) / 2, y = y + 0.025), label = paste0(CIG_BAR_UM, " \u03bcm"), hjust = 0.5,
              vjust = 0, size = pt_size(CIG_NUM_PT), colour = "black", family = "Helvetica") +
    scale_fill_manual(values = cols, guide = "none")
  # ---- efferent markers: top-right corner of each marked tile's cell, glyph at the edge and its tag to the left; motor
  # above VC. The corner is clear on every marked tile (brain tiles: above the right optic lobe; cord tiles: beside the
  # narrow cord), checked on the PNG 2026-11-19.
  mk <- do.call(rbind, lapply(seq_len(nrow(pos)), function(i) {
    e <- effs[effs$cluster == pos$cl[i], ]; k <- CIG_MARK$key[c(e$motor, e$vc)]
    if (!length(k)) return(NULL)
    data.frame(key = k, x = pos$cell[i] + CIG_TILE_W - 0.05, y = pos$yt[i] - 0.05 - (seq_along(k) - 1) * 0.1)
  }))
  mk <- merge(mk, CIG_MARK, by = "key")
  mcols <- paper.cols[CIG_MARK$col_key]
  if (anyNA(mcols)) stop("cluster morphology: no palette key for ", paste(CIG_MARK$col_key[is.na(mcols)], collapse = ", "))
  for (j in seq_len(nrow(CIG_MARK))) {                         # one layer per marker, so shape and fill are fixed values
    d <- mk[mk$key == CIG_MARK$key[j], , drop = FALSE]
    if (!nrow(d)) next
    g <- g + geom_point(data = d, aes(x = x, y = y), shape = CIG_MARK$shape[j], fill = mcols[[j]], colour = "black",
                        size = 1.9, stroke = 0.35) +
      geom_text(data = d, aes(x = x - 0.06, y = y, label = tag), hjust = 1, vjust = 0.5, size = pt_size(CIG_NUM_PT),
                colour = "black", family = "Helvetica")
  }
  # ---- the body-part key, under the grid. The sentence that explained the bars and the dataset line ("brain, FAFB /
  # nerve cord, BANC / influence, BANC") are in the figure_6() legend (review 2026-11-09: no explanatory text on panels).
  # 0.3 in (authored) held back at the right, so the last column's text ends clear of the page edge.
  n_key_col <- ceiling(length(CIG_KEYS) / n_key_row); key_w <- (CIG_W - 0.3) / n_key_col
  kdf <- data.frame(key = names(CIG_KEYS), lab = unname(CIG_KEYS),
                    x = ((seq_along(CIG_KEYS) - 1) %/% n_key_row) * key_w,
                    y = y_key - ((seq_along(CIG_KEYS) - 1) %% n_key_row) * key_pitch)
  # The two efferent-marker entries take the free cells of the key's last column, under "other", so the panel keeps
  # its height on a full page.
  n_free <- n_key_col * n_key_row - length(CIG_KEYS)
  if (n_free < nrow(CIG_MARK)) stop("cluster morphology: the key grid has ", n_free, " free cells for ", nrow(CIG_MARK), " marker entries.")
  mkk <- data.frame(CIG_MARK, x = (n_key_col - 1) * key_w,
                    y = y_key - (n_key_row - n_free + seq_len(nrow(CIG_MARK)) - 1) * key_pitch)
  over <- str_pt(mkk$key_lab, CIG_TXT_PT) - (CIG_W - mkk$x - 0.15) * 0.625 * 72
  if (any(over > 0)) warning("cluster morphology: marker key text runs ", round(max(over), 1), " pt past the panel edge.", call. = FALSE)
  for (j in seq_len(nrow(mkk)))
    g <- g + geom_point(data = mkk[j, ], aes(x = x + 0.055, y = y), shape = mkk$shape[j], fill = mcols[[j]],
                        colour = "black", size = 2.3, stroke = 0.35)
  g <- g + geom_rect(data = kdf, aes(xmin = x, xmax = x + 0.11, ymin = y - 0.055, ymax = y + 0.055, fill = key)) +
    geom_text(data = kdf, aes(x = x + 0.15, y = y, label = lab), hjust = 0, vjust = 0.5, size = pt_size(CIG_TXT_PT),
              colour = "black", family = "Helvetica") +
    geom_text(data = mkk, aes(x = x + 0.15, y = y, label = key_lab), hjust = 0, vjust = 0.5, size = pt_size(CIG_TXT_PT),
              colour = "black", family = "Helvetica") +
    coord_equal(xlim = c(0, CIG_W), ylim = c(-h_main, 0), expand = FALSE)

  fig <- g + labs(
    title = "Every DCV-rich connectivity cluster: its morphology, known neuropeptides and influence",
    subtitle = paste0("Black: intrinsic neurons of each cluster, one per side per paired cell type, FAFB front view for brain ",
                      "clusters and BANC nerve cord (long axis upright), over the region's silhouette; one scale throughout. ",
                      "Above each tile, the cluster's tag and name; under it, in gray, each neuropeptide carried by a protein-level known type in the cluster. ",
                      "Upper bar: share of total influence on the cluster from each sensory body part (other sensory channels ",
                      "silenced). Lower bar: share of the cluster's total influence on effectors, seeded from the cluster's non-efferent members ",
                      "(efferent neurons are excluded: their axons leave the dataset, so their own presynapses are incomplete). ",
                      "Numbers: each bar's total (a.u.). Circle 'motor' / triangle 'VC': the cluster includes motor / ",
                      "visceral/circulatory (VC) cell types in either dataset; the markers tag member types and do not mark ",
                      "where efferent seeds were dropped. BANC."))
  save_panel(fig, "soma_dcv_cluster_morphology_influence_combined", w = CIG_W, h = h_main + 0.9, fig = "figure_6",
             h_main = h_main)

  chan <- attr(inf, "channels")
  top <- chan %>% group_by(cluster, block) %>% slice_max(total_influence, n = 5, with_ties = FALSE) %>% ungroup() %>%
    mutate(cluster = factor(cluster, clusters)) %>% arrange(cluster, desc(block), desc(total_influence))
  write_stat_sidecar(
    "figures/figure_6/links/soma_dcv_cluster_morphology_influence_combined",
    "DCV-rich connectivity clusters: morphology with influence shares by body part",
    c(sprintf("Tiles: %d clusters (%d brain, %d nerve cord); one scale, %.3f authored in per 100 um (%.3f drawn).",
              length(clusters), length(brain), length(cord), 100 * in_per_um, 100 * in_per_um * 0.625),
      sprintf("Render: %d faces per neuron, %.1f px/um downsampled %dx, coverage^%.2f.", CIG_FACES, CIG_RENDER_PX_UM, CIG_DOWN, CIG_STORE_GAMMA * CIG_DARKEN),
      "Morphology: INTRINSIC members only (flow == 'intrinsic'), one neuron per side per paired cell type; FAFB front view for brain clusters, BANC upright for nerve-cord clusters (.cag_cluster_tissue). On cord tiles a member wholly on the brain side of the neck is dropped (C18 1, C19 4, C22 14 at this build; the same types the retired gallery dropped). Neurons drawn of wanted, and non-intrinsic members left out:",
      vapply(res, function(r) sprintf("  %s (%s): drew %d of %d; %d non-intrinsic left out", r$cl, r$dataset, r$drawn, r$want, r$nonint), ""),
      sprintf("Efferent markers: %d clusters include motor neurons (%s); %d include VC neurons (%s); %d carry either. Per cluster, class and dataset (cluster, class, dataset, neurons):",
              sum(effs$motor), paste(effs$cluster[effs$motor], collapse = " "), sum(effs$vc), paste(effs$cluster[effs$vc], collapse = " "),
              sum(effs$motor | effs$vc)),
      sprintf("  %s %s %s %d", effm$cluster, effm$cls, effm$dataset, effm$n_neurons),
      paste0("Sensory source: ", IFH_SENSORY, " column total_influence (SILENCED: every other sensory channel zeroed; raw influence summed over the channel's seed combos and the cluster's neurons). Effector source: ", CEI_CACHE, " (cluster seed = its NON-EFFERENT members; no sensory channel stimulated; raw influence summed over the effector group's neurons)."),
      sprintf("Names: data/derived/clusters/cluster_names.csv via cluster_label() (stamped below). Layout: %d columns; cord tiles %s; nerve-cord tiles turned 180 degrees at composition (ASB 2026-11-09).",
              CIG_NCOL, if (mixed) "share the last brain row" else "on their own row"),
      "Known neuropeptides per cluster (umap_cluster_peptides(): protein-level known type, KCs out, placed once at its copy nearest the pooled type's centroid in the joint embedding; cluster, type, neuropeptide):",
      sprintf("  %s %s %s", cp$cluster, cp$ct_pool, cp$pep),
      "Shares by key, per cluster and block (cluster, block, key, total, share):",
      sprintf("  %s %s %s %.3f %.3f", inf$cluster, inf$block, inf$key, inf$total, inf$share),
      "Top channels by raw total, per cluster and block (cluster, block, group, total):",
      sprintf("  %s %s %s %.3f", top$cluster, top$block, top$group, top$total_influence)),
    cluster_names = TRUE)
  invisible(fig)
}
