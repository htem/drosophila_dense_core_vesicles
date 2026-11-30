# Decimate segmentation meshes for small gallery tiles. Sourced by the gallery panels and the batch
# pre-pass; depends only on Rvcg (batch workers run without the project metadata).
# Two stages: random face subsampling to a cap (O(n)), then Rvcg quality decimation, whose cost is
# superlinear in faces (a 4.4M-face FAFB mesh took ~53 s uncapped).
# The random stage leaves a holey surface; invisible at tile size, but do not use this for a figure
# that draws one neuron large -- use Rvcg alone there.
MESH_DECIM_STAGE1 <- 60000L   # faces handed to Rvcg; above this, subsample first

#' Subsample a mesh's faces, keeping only the vertices still referenced.
.mesh_subsample_faces <- function(m, n) {
  if (!inherits(m, "mesh3d") || is.null(m$it) || ncol(m$it) <= n) return(m)
  set.seed(42)                                   # seeded: the same mesh decimates the same way
  k  <- sort(sample.int(ncol(m$it), n))
  it <- m$it[, k, drop = FALSE]
  u  <- sort(unique(as.vector(it)))
  map <- integer(max(u)); map[u] <- seq_along(u)
  structure(list(vb = m$vb[, u, drop = FALSE], it = matrix(map[it], nrow = 3)),
            class = "mesh3d")
}

#' Decimate one mesh3d to `tarface` faces. Returns the input unchanged if it is already small
#' enough, and WARNS and returns the input if decimation fails -- dropping the neuron would thin
#' a panel silently, and drawing it uncut is correct but costs the memory this exists to save.
dcv_decimate_mesh <- function(m, tarface = 3000L, what = "",
                              stage1 = MESH_DECIM_STAGE1) {
  if (!inherits(m, "mesh3d") || is.null(m$it) || ncol(m$it) <= tarface) return(m)
  n_in <- ncol(m$it)
  # Stage 1 never cuts below 1.5x the target, so a large `tarface` is not capped at `stage1`.
  m <- .mesh_subsample_faces(m, max(stage1, ceiling(tarface * 1.5)))
  o <- tryCatch(Rvcg::vcgQEdecim(m, tarface = tarface, silent = TRUE), error = function(e) NULL)
  if (is.null(o) || is.null(o$it) || !ncol(o$it)) {
    warning("dcv_decimate_mesh: decimation FAILED for ", what, " (", n_in, " faces) -- returning ",
            "it undecimated, which is what the face cap exists to avoid.", call. = FALSE)
    return(m)
  }
  o
}

#' Apply to a mesh3d or to every element of a neuronlist/list of meshes.
#' `frac`, when given, makes the budget PROPORTIONAL: each mesh is decimated to
#' `max(tarface, frac * its own face count)` rather than to a flat `tarface`.
#' A flat cap suits tiles with hundreds of neurons (bounds page memory); for one-neuron tiles it
#' keeps very different fractions of big and small arbours, so big cells render faintest.
dcv_decimate_any <- function(v, tarface = 3000L, what = "", frac = NULL,
                             stage1 = MESH_DECIM_STAGE1) {
  .tf <- function(m) if (is.null(frac) || !inherits(m, "mesh3d") || is.null(m$it)) tarface
                     else max(tarface, as.integer(round(frac * ncol(m$it))))
  if (inherits(v, "mesh3d")) return(dcv_decimate_mesh(v, .tf(v), what, stage1))
  for (i in seq_along(v)) v[[i]] <- dcv_decimate_mesh(v[[i]], .tf(v[[i]]), what, stage1)
  v
}
