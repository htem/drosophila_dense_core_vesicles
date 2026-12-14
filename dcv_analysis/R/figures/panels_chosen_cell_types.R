#!/usr/bin/env Rscript
########################################################################
#### Exemplar cell-type renderings (FAFB + BANC), from meshes        ####
########################################################################
# One anatomy panel per exemplar cell type: every member neuron (capped, balanced by side)
# drawn from its segmentation mesh over a translucent neuropil surface, with the neuron's
# predicted DCV detections as dots on top. Figure S3 galleries.
#
#   Rscript R/figures/panels_chosen_cell_types.R            # both datasets
#   Rscript R/figures/panels_chosen_cell_types.R fafb        # one dataset
#
# Outputs: figures/figure_1/links/chosen_cts_{fafb,banc}/ and data/derived/dcv_appearance/chosen_exemplars_<ds>.csv.
# Also defines build_schematic_render_asset() (figure 1a schematic neuron), run from
# build_paper.sh.
#
# Two render modes, chosen by what the dataset has, never faked:
#   "dots"    neuron plain + per-detection DCV coordinates as points (FAFB and BANC both
#             have per-vesicle coordinate tables).
#   "density" neuron coloured by its own soma DCV density (magma, bright = high); used when
#             no coordinate table exists, or when a caller forces it.
# Meshes, not skeletons (meshes show soma and calibre). Each mesh is drawn as a sample of
# MESH_PTS vertices rather than as polygons: a FAFB neuron mesh is ~1.8M vertices.

suppressMessages({
  library(dplyr); library(ggplot2); library(nat); library(nat.ggplot); library(arrow)
  library(bit64); library(png)
})

source("R/startup/load_light.R")

SAVE_FIG   <- "figure_1"   # the exemplar galleries are Figure S3, related to figure 2
MESH_PTS   <- 20000   # mesh vertices kept per neuron (cache + plot)
# Max DCV detections drawn per panel: the house overlay policy in R/startup/theme.R.
DCV_PTS    <- DCV_MARKER_MAX_POINTS
DCV_MIN_SZ <- 200     # cell-model detection size floor (only where a `size` column exists)
PRUNE_OBJ_MB <- 25    # delete a downloaded .obj above this size once its point cloud is cached
INSET_FRAC_SEARCH <- 0.28   # EM inset: the first diameter render_chosen_ct()'s search tries, as a share of the tile width
# ---------------------------------------------------------------------------
# Exemplars
# ---------------------------------------------------------------------------
# Curated seeds. Only the "known ..." groups are read (they seed the known section of
# chosen_exemplar_table()); BANC seeds are nerve cord, the part of the CNS FAFB lacks.
CHOSEN <- dplyr::bind_rows(
  data.frame(dataset = "fafb", group = "known peptidergic",
             cell_type = c("SEZ_NSC_Hugin", "DNc01", "AstA1", "APDN3", "EPG")),
  data.frame(dataset = "fafb", group = "unknown, high scoring",
             cell_type = c("aMe4", "MBON21", "v2LN30", "CB1008")),
  # BANC: nerve-cord exemplars. ENXXX012 is the Capa cell (the XXX is a
  # literal MANC-style placeholder name); EN27X010 is the FMRFa type. The EFFabg types are
  # current BANC names for MANC types (do not hardcode MANC names: banc_888 renamed them,
  # many-to-many); MANC synonym in the comment.
  # AN27X013 (ITP; driver-line match, ground truth) takes the second slot in place of ENXXX012 (the Capa cell,
  # whose tile showed few DCVs in the EM inset; Capa has one ground-truth type in the cord). Its evidence is
  # transgenic, not protein (legend says so).
  data.frame(dataset = "banc", group = "known peptidergic, nerve cord",
             cell_type = c("EN27X010", "AN27X013",
                           "EFFabg47",   # = MNad03, Dh44/Lk immuno (Maggio et al. 2023)
                           "EFFabg49",   # = MNad13
                           "EFFabg38")), # = MNad25
  data.frame(dataset = "banc", group = "unknown, high scoring, nerve cord",
             cell_type = c("IN13B029", "IN12B029", "IN13B017", "IN12B032"))
)

# Exemplars removed by name after review, each with its reason. A removed type frees its slot
# for the next type in the same ranked section, so the selection stays data-driven otherwise.
EXEMPLAR_EXCLUDE <- data.frame(
  dataset = "banc", cell_type = "IN12B029",
  reason = paste("its EM inset shows many dense core vesicles left unsegmented",
                 "(Doc comment on Figure S2e, 2026-11-01)"))


#' Exemplar table for one dataset: three sections.
#'   known              protein-evidence peptide types, curated seeds first, then by median density
#'   above threshold    median above the DCV-rich threshold with no known peptide (discoveries)
#'   bottom 5th pct     type median below the 5th percentile of type medians
#' BANC is restricted to the nerve cord, FAFB is the brain. KCs excluded.
chosen_exemplar_table <- function(ds, n_known = 6, n_unknown = 6, n_bottom = 3) {
  # DCV-rich = the paper's type call on soma NP-DCV density, dataset-wide, unpooled
  .rich_np <- dcv_rich_call_types(if (ds$name == "fafb") fafb.meta else banc.dcv, ds$name, pool_connectivity = FALSE)
  scope <- if (ds$name == "banc") "vnc" else "brain"
  seed <- CHOSEN$cell_type[CHOSEN$dataset == ds$name & grepl("^known", CHOSEN$group)]
  excl <- EXEMPLAR_EXCLUDE[EXEMPLAR_EXCLUDE$dataset == ds$name, , drop = FALSE]
  for (i in seq_len(nrow(excl)))
    message(sprintf("[%s] exemplar %s EXCLUDED by name: %s", ds$name, excl$cell_type[i], excl$reason[i]))
  seed <- setdiff(seed, excl$cell_type)
  tm <- ds$meta %>%
    dplyr::filter(is.finite(density), density > 0, !is.na(cell_type), cell_type != "",
                  !grepl("^KC", cell_type), region == scope) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(n = dplyr::n(), med = stats::median(density),
                     known = any(!is.na(known_peptides) & known_peptides != ""),
                     protein = any(known_evidence %in% "protein_expression"),
                     n_region = dplyr::n_distinct(region_fine), .groups = "drop")
  # Curated seeds are kept unconditionally (some, e.g. EPG, are transcript-level only);
  # the rest of the known section is protein-evidence types by density.
  missing_seed <- setdiff(seed, tm$cell_type)
  if (length(missing_seed))
    warning(ds$name, ": curated seed type(s) NOT in the scored data and dropped from ",
            "the known section: ", paste(missing_seed, collapse = ", "),
            " -- the grid will not show them.", immediate. = TRUE)
  known_pool <- tm %>% dplyr::filter(protein, !cell_type %in% excl$cell_type) %>% dplyr::arrange(dplyr::desc(med))
  known <- utils::head(unique(c(seed[seed %in% tm$cell_type], known_pool$cell_type)),
                       max(n_known, sum(seed %in% tm$cell_type)))
  unknown <- tm %>%
    dplyr::filter(!known, cell_type %in% .rich_np, n >= 2, !cell_type %in% known,
                  !cell_type %in% excl$cell_type,
                  !grepl("XXX", cell_type),       # placeholder names are not discoveries
                  # named neurosecretory cells are known-neuropeptidergic by class even with
                  # no peptide assigned (m_NSC_unknown is not a discovery)
                  !grepl("NSC", cell_type, ignore.case = FALSE)) %>%
    dplyr::arrange(dplyr::desc(med)) %>% utils::head(n_unknown) %>% dplyr::pull(cell_type)
  p5 <- stats::quantile(tm$med, 0.05)
  bottom <- tm %>%
    dplyr::filter(!known, med <= p5, n >= 4, n_region == 1, !cell_type %in% unknown,
                  !cell_type %in% excl$cell_type) %>%
    dplyr::arrange(med) %>% utils::head(n_bottom) %>% dplyr::pull(cell_type)
  if (!length(bottom)) { warning(ds$name, ": bottom-5th-percentile section is EMPTY."); }
  dplyr::bind_rows(
    data.frame(dataset = ds$name, group = "known peptidergic",
               cell_type = known),
    data.frame(dataset = ds$name, group = "above threshold, no known peptide",
               cell_type = unknown),
    data.frame(dataset = ds$name, group = "bottom 5th percentile",
               cell_type = bottom))
}

# ---------------------------------------------------------------------------
# Figure 2 (D-F): BANC exemplars, one row per class, two brain cell types and one nerve-cord cell type each
# ---------------------------------------------------------------------------
# Rows (the S3 rows, all in BANC): known = DCV-rich with a published neuropeptide (protein-level evidence); undescribed =
# DCV-rich with no published neuropeptide; poor = type median at or below the 5th percentile of the cell-type medians of
# its region (S3's rule; n >= 4 scored neurons, one region). Brain candidates are S3's FAFB brain exemplars in S3's order,
# found in BANC by fafb_cell_type (rule 19); each must meet its row's definition in BANC, else the next by
# chosen_exemplar_table()'s ranking is taken (with a message). Nerve-cord candidates are S3's BANC rows (D-F).
# Every exemplar is bilateral in BANC (ASB 2026-12-06): at least one scored neuron on each side (meta `side`, left and right),
# so the tile shows both hemispheres. The rule holds for nerve-cord types too: BANC's `side` has no midline value, and every
# scored neuron is left or right.
FIG2_EXEMPLAR_CANDIDATES <- list(
  known       = list(brain = c("SEZ_NSC_Hugin", "DNc01", "AstA1"), vnc = c("EN27X010", "AN27X013", "EFFabg47")),
  undescribed = list(brain = c("DGI", "cM08a", "SLP363"),          vnc = c("IN13B029", "IN13B017", "IN12B032")),
  poor        = list(brain = c("CB1725", "CB2712", "TuBu01a"),     vnc = c("AN07B060", "AN08B071", "IN07B080")))
FIG2_EXEMPLAR_DIR <- "exemplars_banc"   # figures/figure_2/links/exemplars_banc/
# Tile width: a third of the python assembler's usable width (6.85 x 0.955 in) less its row gap (assemble_pages.py build()).
FIG2_TILE_SLOT_IN <- 6.85 * 0.955 / 3 - 0.055 * 6.85 * 0.955 * 2 / 3
# The EM inset of a Figure 2 tile (the defaults of build_figure2_exemplars()): one diameter and one corner for all nine tiles,
# so the insets, the templates and the labels sit on a grid. S3 keeps render_chosen_ct()'s search for a clear position.
FIG2_INSET_FRAC <- 2 * INSET_FRAC_SEARCH   # diameter as a share of the tile width: twice the searched insets' (ASB 2026-12-06)
# The side of the tile the inset is flush with, and the share of the template's width it may lie over. The window is widened on
# that side until the inset covers no more than this, which draws the template smaller, at one scale per view.
# Left in both views: of the two sides it hides the least arbour (the cord's anterior end, on the right, carries the ascending
# axons and the T1 arbours; in the brain only DNc01's brain-wide arbour reaches under it, over one optic lobe). The label starts
# at the inset's right edge. At these covers no ink of the other eight types lies under an inset (the "inset ..." build lines).
FIG2_INSET_SIDE  <- c(brain = "left", vnc = "left")
FIG2_INSET_COVER <- c(brain = 0.20, vnc = 0.10)

#' The Figure 2 exemplar table: row, scope (brain / vnc), cell_type (BANC), fafb_cell_type, n scored neurons (n_left, n_right by side), med, how it was chosen.
figure2_exemplar_table <- function(ds) {
  stopifnot(ds$name == "banc")
  rich <- ds$rich_types
  excl <- EXEMPLAR_EXCLUDE$cell_type[EXEMPLAR_EXCLUDE$dataset == "banc"]
  tm <- ds$meta %>%
    dplyr::filter(is.finite(density), density > 0, !is.na(cell_type), cell_type != "", !grepl("^KC", cell_type)) %>%
    dplyr::group_by(cell_type, region) %>%
    dplyr::summarise(n = dplyr::n(), med = stats::median(density),
                     fafb = paste(sort(unique(stats::na.omit(fafb_cell_type))), collapse = ";"),
                     fafb_clean = dplyr::n_distinct(fafb_cell_type) == 1 && all(fafb_cell_type %in% cell_type),
                     known = any(!is.na(known_peptides) & known_peptides != ""),
                     protein = any(known_evidence %in% "protein_expression"),
                     n_region = dplyr::n_distinct(region_fine),
                     n_left = sum(side %in% "left"), n_right = sum(side %in% "right"), .groups = "drop") %>%
    dplyr::mutate(rich = cell_type %in% rich, bilateral = n_left >= 1 & n_right >= 1)
  p5 <- tm %>% dplyr::group_by(region) %>% dplyr::summarise(p5 = stats::quantile(med, 0.05), .groups = "drop")
  tm <- dplyr::left_join(tm, p5, by = "region")
  meets <- function(row, x) x$bilateral & switch(row,
    known       = x$protein & x$rich,
    undescribed = !x$known & x$rich & x$n >= 2 & !grepl("XXX|NSC", x$cell_type),
    poor        = !x$known & x$med <= x$p5 & x$n >= 4 & x$n_region == 1)
  # BANC type of an S3 exemplar: brain by its FAFB name, nerve cord by its own name
  banc_type <- function(nm, scope) {
    if (scope == "vnc") return(nm)
    hit <- unique(ds$meta$cell_type[ds$meta$fafb_cell_type %in% nm & ds$meta$region == "brain"])
    if (length(hit) == 1) hit else NA_character_
  }
  out <- list()
  for (row in names(FIG2_EXEMPLAR_CANDIDATES)) for (scope in c("brain", "vnc")) {
    k <- if (scope == "brain") 2 else 1
    picked <- character()
    for (nm in FIG2_EXEMPLAR_CANDIDATES[[row]][[scope]]) {
      if (length(picked) == k) break
      ct <- banc_type(nm, scope)
      x <- tm[tm$cell_type %in% ct & tm$region == scope, ]
      if (is.na(ct) || !nrow(x)) { message(sprintf("[figure 2 exemplars] %s %s: S3's %s has no scored BANC type -- skipped", row, scope, nm)); next }
      if (!isTRUE(meets(row, x))) {
        message(sprintf("[figure 2 exemplars] %s %s: %s (BANC %s) does not meet the row in BANC (median %.3g, p5 %.3g, rich %s, known %s; scored neurons %d left, %d right, both sides needed) -- skipped",
                        row, scope, nm, ct, x$med, x$p5, x$rich, x$known, x$n_left, x$n_right)); next }
      picked <- c(picked, ct)
      out[[length(out) + 1]] <- data.frame(row = row, scope = scope, cell_type = ct, fafb_cell_type = x$fafb, n = x$n,
                                           n_left = x$n_left, n_right = x$n_right, med = x$med, chosen = paste("S3 exemplar", nm))
    }
    if (length(picked) < k) {
      # chosen_exemplar_table()'s ranking for the row: protein types and the undescribed by descending median, the poor by
      # ascending median. Brain types must carry one clean FAFB name (the join of rule 19), and are not descending neurons,
      # whose axons the brain frame would clip.
      pool <- tm[tm$region == scope & !tm$cell_type %in% c(picked, excl), ]
      pool <- pool[meets(row, pool), ]
      if (scope == "brain") pool <- pool[pool$fafb_clean & !grepl("^DN", pool$cell_type), ]
      pool <- if (row == "poor") pool[order(pool$med), ] else pool[order(-pool$med), ]
      if (nrow(pool) < k - length(picked))
        stop(sprintf("figure2_exemplar_table: row %s, scope %s needs %d more cell type(s) and %d meet the row with scored neurons on both sides", row, scope, k - length(picked), nrow(pool)))
      for (j in seq_len(k - length(picked))) {
        x <- pool[j, ]
        message(sprintf("[figure 2 exemplars] %s %s: substituted %s (median %.3g), next by the builder's ranking", row, scope, x$cell_type, x$med))
        out[[length(out) + 1]] <- data.frame(row = row, scope = scope, cell_type = x$cell_type, fafb_cell_type = x$fafb, n = x$n,
                                             n_left = x$n_left, n_right = x$n_right, med = x$med, chosen = "next by ranking")
      }
    }
  }
  dplyr::bind_rows(out)
}

#' Render Figure 2's nine BANC exemplar tiles (cell_dcv_exemplar_<type>_banc) into figures/figure_2/links/exemplars_banc/ and write the selection to
#' data/derived/dcv_appearance/chosen_exemplars_fig2_banc.csv (read by the EM-inset exporter, job insets_fig2_banc).
#' select_only = TRUE writes the selection and stops (the insets are made on O2 from it).
#' @param inset_frac diameter of every EM inset, as a share of the tile width.
#' @param inset_side named by view (brain, vnc): the side of the tile ("left" or "right") the inset is flush with.
#' @param inset_cover named by view: the share of the template's width the inset may lie over.
build_figure2_exemplars <- function(select_only = FALSE, inset_frac = FIG2_INSET_FRAC, inset_side = FIG2_INSET_SIDE,
                                    inset_cover = FIG2_INSET_COVER) {
  ds <- chosen_ct_dataset("banc", out_dir = FIG2_EXEMPLAR_DIR, save_fig = "figure_2", tile_slot_in = FIG2_TILE_SLOT_IN)
  ds$inset_fixed <- list(frac = inset_frac, side = inset_side, cover = inset_cover)   # read by render_chosen_ct()
  ds$em_coords <- "data/derived/dcv_appearance/banc_fig2_em_coords.csv"   # written on O2 (insets_fig2_banc)
  ds$stub_tag <- "exemplar_"   # cell_dcv_exemplar_<type>_banc: S3 draws some of the same types as cell_dcv_<type>_banc
  todo <- figure2_exemplar_table(ds)
  readr::write_csv(todo, "data/derived/dcv_appearance/chosen_exemplars_fig2_banc.csv")
  print(todo)
  if (select_only) return(invisible(todo))
  if (ds$mode != "dots") stop("build_figure2_exemplars: no BANC NP-DCV extract (", NP_FINAL_EXTRACT[["banc"]], ") -- the tiles need it")
  # one 100 um bar per view: the first brain tile and the first nerve-cord tile (the two views have different scales)
  first_of_view <- !duplicated(todo$scope)
  res <- lapply(seq_len(nrow(todo)), function(i) {
    drawn_sides <- type_members(todo$cell_type[i], ds)$side
    if (!all(c("left", "right") %in% drawn_sides))
      stop("figure 2 exemplar ", todo$cell_type[i], ": the tile would draw neurons of ", paste(unique(drawn_sides), collapse = "/"),
           " only; every Figure 2 exemplar shows both sides (figure2_exemplar_table())")
    r <- render_chosen_ct(todo$cell_type[i], ds, group = todo$row[i], legend = FALSE, scale_bars = first_of_view[i],
                          need_inset = TRUE)
    if (!isTRUE(r$ok)) stop("figure 2 exemplar ", todo$cell_type[i], " FAILED: ", r$reason)
    r$plot <- NULL; r
  })
  invisible(res)
}

# NP-DCVs per detection: the final class call (O2 script fig3_write_flags.py). Both datasets read one per-neuron
# extract of their whole-cell detections, written on O2 because the flag files stay there
# (O2 script gallery_np_final_extract.py). Gitignored; a neuron outside the extract warns
# by id, because a tile with no dots reads as a result.
NP_FINAL_EXTRACT <- c(fafb = "data/si_gallery/np_dcv_final_fafb.parquet",
                      banc = "data/si_gallery/np_dcv_final_banc.parquet")
NP_FINAL_ROSTER  <- c(fafb = "data/si_gallery/np_final_vs_old_per_neuron_fafb.tsv",
                      banc = "data/si_gallery/np_final_vs_old_per_neuron_banc.tsv")

#' Whole-cell detections of the given neurons with their final NP call: root_id (text), x, y, z (nm), is_np.
np_final_rows <- function(ids, dataset) {
  p <- NP_FINAL_EXTRACT[[dataset]]
  if (!file.exists(p)) stop(p, " ABSENT: run O2 script gallery_np_final_extract.py on O2 and copy it here.")
  ids <- as.character(ids)
  d <- arrow::open_dataset(p) %>% dplyr::filter(root_id %in% ids) %>%
    dplyr::select(root_id, x, y, z, is_np) %>% dplyr::collect()
  # a neuron with no detection at all is in the roster table with n_det; one outside the extract is a defect
  known <- as.character(utils::read.table(NP_FINAL_ROSTER[[dataset]], header = TRUE, sep = "\t",
                                          colClasses = "character")$root_id)
  miss <- setdiff(ids, c(d$root_id, known))
  if (length(miss)) warning("np_final_rows(", dataset, "): ", length(miss), " of ", length(ids), " neurons are not in ", p,
                            " or hold no whole-cell detections, so they draw no dots: ", paste(head(miss, 5), collapse = ", "),
                            call. = FALSE, immediate. = TRUE)
  d
}

# x/y/z (nm, FlyWire space) of every NP-DCV detection of the given FAFB root ids, or NULL.
fafb_dcv_coordinates <- function(ids, model) {
  stopifnot(model == "cell")   # no final NP call exists for the FAFB soma model
  d <- np_final_rows(ids, "fafb")
  d <- d[d$is_np, c("x", "y", "z")]
  if (nrow(d)) as.data.frame(d) else NULL
}

#' x/y/z (nm, BANC space) of every whole-cell NP-DCV detection of the given BANC v888 root ids, or NULL.
banc_dcv_coordinates <- function(ids, model) {
  stopifnot(model == "cell")
  d <- np_final_rows(ids, "banc")
  d <- d[d$is_np, c("x", "y", "z")]
  if (nrow(d)) as.data.frame(d) else {
    warning("No whole-cell NP-DCVs for ", length(ids), " BANC neuron(s) ", paste(head(ids, 3), collapse = ", "), call. = FALSE)
    NULL
  }
}

# ---------------------------------------------------------------------------
# Dataset handle -- one parameterised implementation, called twice
# ---------------------------------------------------------------------------
# Dataset handle: meta (id, cell_type, side, density, peptides, region), surfaces, camera
# rotations, mesh reader, mesh cache, DCV coordinate reader and render mode. Also writes the
# shared colour-scale TSV in density mode (and deletes it in dots mode).
# save_fig: the figure folder the tiles (and their EM insets) live in; tile_slot_in: the drawn tile width on the page
# (the S3 galleries use a third of the page; Figure 2's exemplar rows a third of the python assembler's usable width).
chosen_ct_dataset <- function(dataset = c("fafb", "banc"), force_mode = NULL, out_dir = NULL,
                              save_fig = SAVE_FIG, tile_slot_in = PAGE_W / 3) {
  dataset <- match.arg(dataset)
  if (dataset == "fafb") {
    meta <- fafb.meta %>%
      dplyr::transmute(id = as.character(root_783), cell_type, side,
                       density = soma_dcv_density,
                       known_peptides = known_peptides,
                       known_evidence = known_peptides_evidence,
                       region = "brain", region_fine = "brain")
    # FAFB y increases ventrally, so negate y for a frontal view.
    rot_brain <- diag(c(1, -1, 1, 1))
    ds <- list(
      name = "fafb", label = "FAFB",
      meta = meta,
      surfaces  = list(brain = elmr::FAFB14.surf),
      rotations = list(brain = rot_brain),
      read_mesh = function(id, savedir) fafbseg::read_cloudvolume_meshes(id, savedir = savedir),
      cache_dir = dcv_mesh_cache("fafb"),   # out of the repo
      max_neurons = 4,
      # cell model: DCVs over the whole arbour, not only the soma
      dcv_model = "cell",
      dcv_coordinates = fafb_dcv_coordinates
    )
  } else {
    meta <- banc.dcv %>%
      dplyr::transmute(id = as.character(banc_root_id), cell_type, side,
                       density = banc_soma_dcv_density,
                       known_peptides = known_peptides,
                       known_evidence = known_peptides_evidence,
                       region = ifelse(banc_region %in% "ventral_nerve_cord", "vnc", "brain"),
                       region_fine = banc_region,
                       # the FAFB name, for brain types chosen by their FAFB exemplar (rule 19: never BANC cell_type alone)
                       fafb_cell_type = fafb_cell_type)
    ds <- list(
      name = "banc", label = "BANC",
      meta = meta,
      surfaces  = list(brain = bancr::banc_brain_neuropil.surf,
                       vnc   = bancr::banc_vnc_neuropil.surf),
      rotations = list(brain = bancr:::banc_rotation_matrices[["front"]],
                       vnc   = bancr:::banc_rotation_matrices[["vnc"]]),
      read_mesh = function(id, savedir) bancr::banc_read_neuron_meshes(id, savedir = savedir),
      cache_dir = dcv_mesh_cache("banc"),   # out of the repo
      max_neurons = 6,
      # whole-cell NP-DCVs, as in FAFB
      dcv_model = "cell",
      dcv_coordinates = banc_dcv_coordinates
    )
  }
  # The tile label gives the type's within-dataset soma DCV percentile, not the raw density: raw FAFB and BANC
  # densities are different measurements and must not invite a cross-dataset comparison. The domain is every
  # scored neuron of the dataset, as in dcv_pct()'s other callers: for BANC that is banc.dcv.all, not the
  # annotated banc.dcv.
  dom <- if (dataset == "banc" && exists("banc.dcv.all")) banc.dcv.all$banc_soma_dcv_density else {
    if (dataset == "banc")
      warning("chosen_ct_dataset(banc): banc.dcv.all is ABSENT, so the tile percentiles are taken over ",
              "the ANNOTATED subset banc.dcv only, not every scored BANC neuron.", call. = FALSE)
    ds$meta$density
  }
  ds$pct_domain <- dom[is.finite(dom) & dom > 0]
  # DCV-rich types (the paper's call on soma NP-DCV density): the type name is set bold.
  ds$rich_types <- dcv_rich_call_types(if (dataset == "fafb") fafb.meta else banc.dcv, dataset, pool_connectivity = FALSE)
  # Mode: "dots" if a coordinate table exists (a file test, not a query), else "density".
  # `force_mode` lets a page ask for density even where dots are possible: the two answer
  # different questions (where vesicles are vs how peptidergic the neuron is).
  # A page drawing density reads no coordinates and keeps its asset names (BANC vignette tiles, soma_dcv_*).
  ds$stub_model <- if (dataset == "banc" && identical(force_mode, "density")) "soma" else ds$dcv_model
  ds$dcv_path <- if (file.exists(NP_FINAL_EXTRACT[[dataset]])) NP_FINAL_EXTRACT[[dataset]] else NULL
  # Both datasets have per-vesicle coordinates; a NULL path means the file is not on this
  # machine (it is gitignored, so a fresh worktree lacks it), and the tile captions would then
  # tell the reader the dataset has none. Say so loudly.
  if (is.null(ds$dcv_path))
    warning(sprintf("chosen_ct_dataset(%s): no %s DCV coordinate file on this machine; tiles will be drawn in density mode and their captions will say %s has no per-vesicle coordinates, which is false for v2 -- fetch the file before rendering for the paper.",
                    ds$name, ds$dcv_model, ds$label), call. = FALSE)
  ds$mode <- if (!is.null(force_mode)) force_mode
             else if (is.null(ds$dcv_path)) "density" else "dots"
  # out_dir also names the colour-scale sidecar, so a caller drawing elsewhere (S16) must pass it
  # here, or this call rewrites the S2 gallery's scale file.
  ds$out_dir <- if (is.null(out_dir)) paste0("chosen_cts_", ds$name) else out_dir
  ds$save_fig <- save_fig
  ds$tile_slot_in <- tile_slot_in
  out <- file.path("figures", ds$save_fig, "links", ds$out_dir)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  scale_tsv <- file.path("figures", ds$save_fig, "links", paste0(ds$out_dir, "_scale.tsv"))

  if (ds$mode == "density") {
    # The message must not assume why density mode was reached.
    message("[", ds$name, "] rendering neurons colored by soma DCV density",
            if (is.null(ds$dcv_path)) " (no per-detection coordinates available)."
            else " (density mode requested; per-detection coordinates exist but are not used here).")
    # Shared colour limits: 1st-99th percentile of log10 soma DCV density over all scored
    # neurons, so one shared colour bar is valid. Written beside the panels so the
    # (data-free) assembler can draw that bar.
    all_d <- ds$meta$density
    all_d <- all_d[is.finite(all_d) & all_d > 0]
    ds$colour_limits <- as.numeric(quantile(log10(all_d), c(0.01, 0.99), na.rm = TRUE))
    utils::write.table(
      data.frame(lo = ds$colour_limits[1], hi = ds$colour_limits[2]),
      scale_tsv, sep = "\t", row.names = FALSE, quote = FALSE)
  } else {
    message("[", ds$name, "] per-detection DCV coordinates found (", ds$dcv_model,
            " model) -- rendering neurons plain with DCVs as dots.")
    # Dot panels have no colour scale: remove any outdated scale sidecar.
    if (file.exists(scale_tsv)) unlink(scale_tsv)
  }
  dir.create(ds$cache_dir, showWarnings = FALSE, recursive = TRUE)
  ds
}

# ---------------------------------------------------------------------------
# Mesh fetch, with an on-disk cache
# ---------------------------------------------------------------------------
# Mesh vertices of one neuron, sampled to n_pts, cached as <cache_dir>/<id>_pts[<n>].rds
# (checked first, so re-runs never touch CloudVolume). The file name carries n_pts so a
# different count is never served from the wrong cache.
mesh_point_cloud <- function(id, ds, n_pts = MESH_PTS) {
  rds <- file.path(ds$cache_dir,
                   if (n_pts == MESH_PTS) sprintf("%s_pts.rds", id)
                   else sprintf("%s_pts%d.rds", id, n_pts))
  if (file.exists(rds)) return(readRDS(rds))

  m <- ds$read_mesh(id, savedir = ds$cache_dir)   # writes/reuses <cache_dir>/<id>.obj
  if (is.null(m) || length(m) == 0) stop("mesh reader returned nothing for ", id)
  v <- nat::xyzmatrix(m[[1]])
  if (!nrow(v)) stop("mesh for ", id, " has no vertices")
  set.seed(42)
  if (nrow(v) > n_pts) v <- v[sample.int(nrow(v), n_pts), , drop = FALSE]
  else if (n_pts > MESH_PTS)
    message(sprintf("  mesh for %s has only %s vertices, fewer than the %s requested",
                    id, format(nrow(v), big.mark = ","), format(n_pts, big.mark = ",")))
  saveRDS(v, rds)

  obj <- file.path(ds$cache_dir, sprintf("%s.obj", id))
  if (file.exists(obj) && file.info(obj)$size > PRUNE_OBJ_MB * 1e6) unlink(obj)
  v
}

# Member neurons of a cell type: scored members preferred, capped at ds$max_neurons and
# balanced across sides. Optional ds flags: pool_connectivity (pool `_a`/`_b` connectivity
# types into the cell type) and side_right (right side only, mirroring left neurons if none).
type_members <- function(ct, ds) {
  d <- ds$meta %>%
    dplyr::filter(cell_type == ct | (isTRUE(ds$pool_connectivity) & sub("_[a-z]$", "", cell_type) == ct),
                  !is.na(id), nchar(id) > 6, id != "0")
  # Drop unscored members when scored ones exist: an unscored neuron would draw as a
  # mid-grey (density mode) or imply a DCV count it does not have (dots mode).
  scored <- d %>% dplyr::filter(is.finite(density), density > 0)
  if (nrow(scored)) d <- scored
  d <- dplyr::arrange(d, side, id)
  if (!nrow(d)) return(d)

  # Right hemisphere only, opt-in: `mirror` marks neurons render_chosen_ct() must
  # reflect because the type has no right-side member.
  d$mirror <- FALSE
  if (isTRUE(ds$side_right)) {
    r <- d %>% dplyr::filter(.data$side %in% "right")
    if (nrow(r)) {
      d <- r
    } else {
      # Only reached by a few BANC types; the FAFB mirror is not implemented (see mirror_pts_()).
      d <- d %>% dplyr::filter(!.data$side %in% "right")
      d$mirror <- TRUE
      message(sprintf("  %s: no right-side neuron -- mirroring %d left/unsided one(s)",
                      ct, nrow(d)))
    }
  }
  if (nrow(d) > ds$max_neurons) {
    d <- d %>% dplyr::group_by(side) %>%
      dplyr::mutate(rank_in_side = dplyr::row_number()) %>% dplyr::ungroup() %>%
      dplyr::arrange(rank_in_side, side) %>%
      dplyr::slice_head(n = ds$max_neurons) %>%
      dplyr::select(-rank_in_side)
  }
  d
}

# ---------------------------------------------------------------------------
# One panel
# ---------------------------------------------------------------------------
#' Reflect a BANC mesh point cloud to the other hemisphere (bancr::banc_mirror, nm units).
#' FAFB is refused with a warning: fafbseg has no mirror function, and mirroring in the wrong
#' template space (FAFB coordinates are FlyWire space) would draw the neuron in the wrong place.
mirror_pts_ <- function(v, ds, id) {
  if (identical(ds$name, "banc")) {
    out <- try(bancr::banc_mirror(as.matrix(v), banc.units = "nm"), silent = TRUE)
    if (inherits(out, "try-error")) {
      warning("banc_mirror failed for ", id, " -- drawn UNMIRRORED, so this tile is on the wrong ",
              "side: ", as.character(out)[1], call. = FALSE)
      return(v)
    }
    return(as.data.frame(out))
  }
  warning("mirror requested for ", ds$name, " neuron ", id, ", but no FAFB mirror is wired up: ",
          "fafbseg exports none, and mirror_brain() needs the template space confirmed (these ",
          "coordinates are FlyWire, not FAFB14). Drawn UNMIRRORED.",
          call. = FALSE)
  v
}

# A handle built by another caller (S16, the vignettes) may lack the two fields: S3's defaults then apply.
.ds_fig  <- function(ds) if (is.null(ds$save_fig)) SAVE_FIG else ds$save_fig
.ds_slot <- function(ds) if (is.null(ds$tile_slot_in)) PAGE_W / 3 else ds$tile_slot_in

#' Render one cell type and (if save) write it with save_panel(). Returns a summary list.
#' @param legend keep the colour bar on the `_main` asset (density mode only). Default
#'   callers group panels and draw one shared bar; the draft asset always keeps its bar.
#' @param scale_bars draw the 100 um anatomy scale bar. One tile per dataset carries it (the
#'   first; every tile shares one window), so the page is not repeating the same bar eighteen
#'   times. The EM inset's "500 nm" label is drawn on every inset.
#' @param need_inset TRUE for a panel placed on Figure S3: a missing or stale EM inset stops the build instead of warning.
#' @param neuron_colour hex for the member meshes in dots mode; NULL keeps the house grey. Set
#'   only for the tiles a page must tell apart by colour (CHOSEN_CT_COLOUR_KEYS).
render_chosen_ct <- function(ct, ds, group = NA_character_, save = TRUE, legend = TRUE,
                             scale_bars = FALSE, neuron_colour = NULL, need_inset = FALSE) {
  members <- type_members(ct, ds)
  if (!nrow(members)) {
    return(list(ok = FALSE, cell_type = ct, dataset = ds$name,
                reason = sprintf("no neurons with cell_type == '%s' in the %s meta", ct, ds$label)))
  }

  # Region decides the surface and the camera: nerve-cord types get the VNC view.
  region <- names(sort(table(members$region), decreasing = TRUE))[1]
  if (!region %in% names(ds$surfaces)) region <- "brain"
  surf <- ds$surfaces[[region]]
  rot  <- ds$rotations[[region]]
  project <- function(v) t(rot[1:3, 1:3] %*% t(as.matrix(v)))

  pts <- list(); failed <- character(0)
  for (i in seq_len(nrow(members))) {
    id <- members$id[i]
    v <- tryCatch(mesh_point_cloud(id, ds),
                  error = function(e) { failed[[length(failed) + 1]] <<- paste0(id, ": ", conditionMessage(e)); NULL })
    if (is.null(v)) next
    # Mirror before projecting, so the anatomy (not the view) is reflected.
    if (isTRUE(members$mirror[i])) v <- mirror_pts_(v, ds, id)
    xy <- project(v)
    pts[[id]] <- data.frame(X = xy[, 1], Y = xy[, 2], id = id,
                            log10_dcv = log10(members$density[i]))
  }
  if (!length(pts)) {
    return(list(ok = FALSE, cell_type = ct, dataset = ds$name,
                reason = paste0("every mesh read failed -- ", paste(failed, collapse = "; "))))
  }
  mesh_pts <- dplyr::bind_rows(pts)
  drawn <- length(pts)

  # The DCV detections of exactly the neurons drawn, in the same projection.
  dcv_pts <- NULL; n_dcv <- 0L
  if (ds$mode == "dots") {
    raw <- tryCatch(ds$dcv_coordinates(names(pts), ds$dcv_model),
                    error = function(e) { warning("DCV read failed, tile drawn WITHOUT its NP-DCVs: ", conditionMessage(e), call. = FALSE, immediate. = TRUE); NULL })
    if (!is.null(raw) && nrow(raw)) {
      n_dcv <- nrow(raw)
      if (n_dcv > DCV_PTS) { set.seed(42); raw <- raw[sample.int(n_dcv, DCV_PTS), , drop = FALSE] }
      xy <- project(raw[, c("x", "y", "z")])
      dcv_pts <- data.frame(X = xy[, 1], Y = xy[, 2])
    }
  }

  # Median soma DCV density of the whole type (pooled as in type_members()), the
  # cell-type-level number used by the DCV-rich convention.
  all_d <- ds$meta$density[ds$meta$cell_type %in% ct |
                             (isTRUE(ds$pool_connectivity) & sub("_[a-z]$", "", ds$meta$cell_type) %in% ct)]
  all_d <- all_d[is.finite(all_d) & all_d > 0]
  med <- median(all_d)
  n_type <- length(all_d)   # scored members: the population the median is taken over
  peps <- unique(members$known_peptides[!is.na(members$known_peptides) & nzchar(members$known_peptides)])

  # Frame = the neuropil surface bbox only, so every tile of a view has the same window and
  # saved aspect and tiles align on the page. A neuron extending past
  # the surface is clipped, with a warning naming the type and by how much.
  sv <- project(nat::xyzmatrix(surf))
  xlim <- range(sv[, 1]); ylim <- range(sv[, 2])
  xpad <- diff(xlim) * 0.04; ypad <- diff(ylim) * 0.04
  xlim <- xlim + c(-xpad, xpad); ylim <- ylim + c(-ypad, ypad)
  .ox <- range(c(mesh_pts$X, xlim)); .oy <- range(c(mesh_pts$Y, ylim))
  if (!isTRUE(all.equal(c(.ox, .oy), c(xlim, ylim)))) {
    .fx <- max(0, (xlim[1] - .ox[1]), (.ox[2] - xlim[2])) / diff(xlim)
    .fy <- max(0, (ylim[1] - .oy[1]), (.oy[2] - ylim[2])) / diff(ylim)
    warning(sprintf(paste("render_chosen_ct(%s): the neuron extends past the neuropil surface by",
                          "%.0f%% of the frame in x and %.0f%% in y, and is CLIPPED. The frame is",
                          "the surface bbox on purpose, so that every tile on the page shares one",
                          "window and the anatomy aligns; it is not widened to fit",
                          "an excursion. If this neuron's excursion matters, crop or replace the",
                          "exemplar rather than restoring the per-neuron frame."),
                    ct, 100 * .fx, 100 * .fy), call. = FALSE)
  }
  # The type's median within-DATASET percentile (dcv_pct() over every scored neuron of the dataset,
  # then the median over the type's members), so the number means the same in both connectomes.
  .dom <- if (!is.null(ds$pct_domain)) ds$pct_domain else ds$meta$density[is.finite(ds$meta$density) & ds$meta$density > 0]
  pct_med <- stats::median(100 * stats::ecdf(.dom)(all_d))
  pct_lab <- if (pct_med < 1) "<1st percentile" else if (pct_med >= 99.5) ">99th percentile" else {
    k <- round(pct_med)
    paste0(k, if (k %% 100 %in% 11:13) "th" else c("th", "st", "nd", "rd", rep("th", 6))[k %% 10 + 1], " percentile")
  }
  # DCV-rich (type median above the dataset's cut) -> the name line is set bold below.
  is_rich <- any(c(ct, sub("_[a-z]$", "", ct)) %in% ds$rich_types)
  # In-plot label: type name, then the within-dataset percentile. A compact label
  # (ds$compact_label, the vignette pages) keeps its bare median and spaces descriptive
  # lower-case names for tightly tiled pages.
  lab <- if (isTRUE(ds$compact_label)) sprintf("%s\n%s", if (grepl("^[a-z]+(_[a-z]+)+$", ct)) gsub("_", " ", ct) else ct,
                                               signif(med, 2)) else
    sprintf("%s\n%s", ct, pct_lab)
  # Known peptides go in the visible label too, in FlyBase case via np_symbol(); split first
  # because one member can carry "dh44, lk" as one string.
  if (length(peps)) lab <- paste0(lab, "\n", paste(sort(unique(np_symbol(trimws(
    unlist(strsplit(peps, "[,;]")))))), collapse = ", "))

  # Label band above the anatomy so the label never sits on a neuron. Constant height for
  # the longest label (3 lines), so all tiles have the same aspect; 0.086 per line keeps
  # figure_S14 inside the page budget, 0.12 for compact tiles.
  .LAB_LINES <- 3L
  band <- diff(ylim) * (if (isTRUE(ds$compact_label)) 0.12 else 0.086) * .LAB_LINES
  # A fixed inset (ds$inset_fixed, Figure 2 only): the window is widened on the inset's side to tile width `tw`, of which the
  # inset takes `frac` and lies over `cover` of the template's width; the tile is exactly one inset tall, with the template
  # centred in the height under the label band. Every tile of a view then has one window, template scale and inset position.
  fx <- ds$inset_fixed
  if (!is.null(fx)) {
    fx$side <- fx$side[[region]]; fx$cover <- fx$cover[[region]]
    stopifnot(fx$side %in% c("left", "right"), fx$frac > 0, fx$frac < 1, fx$cover >= 0)
    tw <- (diff(xlim) - xpad - fx$cover * (diff(xlim) - 2 * xpad)) / (1 - fx$frac)
    if (fx$side == "right") xlim[2] <- xlim[1] + tw else xlim[1] <- xlim[2] - tw
    fx$w <- fx$frac * tw
    band <- (.LAB_LINES + 0.4) * 1.1 * HOUSE_PT$text * tw / (.ds_slot(ds) * 72)   # the label's lines at their drawn size
    spare <- fx$w - band - diff(ylim)
    if (spare < 0) stop(sprintf("render_chosen_ct(%s): an inset of %.2f of the tile width is shorter than the label band plus the %s template; raise inset_cover or inset_frac",
                                ct, fx$frac, region))
    ylim <- ylim + c(-spare / 2, spare / 2)
  }
  ylim[2] <- ylim[2] + band
  # Tiles are always saved for a third of the page (row alignment depends on it); a caller
  # placing them in a narrower slot (ds$slot_in) gets the label scaled up to compensate.
  .lab_scale <- if (!is.null(ds$slot_in)) (PAGE_W / 3) / ds$slot_in else 1
  # Tile text at the house 6 pt drawn size (tiles are placed at 0.625).
  # Compact (vignette) tiles keep their own size.
  .lab_size <- (if (isTRUE(ds$compact_label)) 3 else pt_size(HOUSE_PT$text)) * .lab_scale

  inset_corner <- NA_character_   # set where an EM inset is placed; the scale bar avoids it
  # the label starts at the window's left edge, or right of a fixed inset that holds that edge
  lab_x <- xlim[1] + if (!is.null(fx) && fx$side == "left") fx$w + 3 * diff(xlim) / (.ds_slot(ds) * 72) else 0
  g <- ggplot2::ggplot() +
    # show.legend = FALSE: otherwise geom_neuron adds a meaningless depth colour bar.
    nat.ggplot::geom_neuron(x = surf, cols = "grey78", rotation_matrix = rot, alpha = 0.3,
                            show.legend = FALSE)

  if (ds$mode == "dots") {
    # Grey arbour behind the detections, drawn in `dcv_em` amber (the colour the EM inset
    # uses). Marker size/alpha are house policy in theme.R (anatomy_points/dcv_points);
    # only the magnification-dependent size is set here.
    anat_size <- 0.18
    g <- g + anatomy_points(mesh_pts, anat_size,
                            colour = if (is.null(neuron_colour)) house_col("mark") else neuron_colour)
    if (!is.null(dcv_pts)) g <- g + dcv_points(dcv_pts, anat_size, colour = paper_col("dcv_em"))
    # Circular EM inset at one soma, made by python/em_panels/build_exemplar_em_insets.py. A panel on the page stops when
    # its inset is missing (the supplement legend says every tile has one); an off-page panel warns.
    inset_png <- file.path("figures", .ds_fig(ds), "links", ds$out_dir,
                           paste0("em_inset_", gsub("[^0-9A-Za-z_.-]", "_", ct), ".png"))
    # An inset is current only if its type is in the coordinate export the inset builder
    # reads. The page's PNGs are tracked and the rest are never deleted, so a type that drops out of the
    # export and comes back finds an inset from an older export, which would otherwise be composited silently.
    em_coords <- if (!is.null(ds$em_coords)) ds$em_coords else sprintf("data/derived/dcv_appearance/%s_exemplar_em_coords.csv", ds$name)
    in_export <- file.exists(em_coords) &&
      ct %in% utils::read.csv(em_coords, stringsAsFactors = FALSE)$cell_type
    absent <- if (need_inset) stop else function(...) warning(..., immediate. = TRUE)
    redo <- paste0("re-run on O2: DCV_EM_NP_ONLY=1 python3 O2 script export_em_coords_v6.py insets_",
                   ds$name, " (the flag keeps the NP-only draw; the exporter draws every kind by ",
                   "default since 2026-10-28), then python3 python/em_panels/build_exemplar_em_insets.py ", ds$name, ".")
    if (file.exists(inset_png) && !in_export) {
      absent("EM inset for ", ct, " is STALE: ", inset_png, " exists but ", ct, " is not in ",
              em_coords, ", so it came from an older export. Not drawn; ", redo, call. = FALSE)
    } else if (file.exists(inset_png)) {
      rast <- png::readPNG(inset_png, native = TRUE)
      # Position and size chosen by an overlap test against the neuron's own ink (mesh points and
      # drawn DCVs). Sizes from 28% of the width down in 1% steps; at each size the four corners are tried
      # (bottom-right, top-right under the label band, top-right in the band, bottom-left), then every position on a
      # grid over the window, band included but clear of the label text, taking the clear one farthest from the ink.
      # The first size with a clear position wins, so an inset is as large as the anatomy allows and is never shrunk
      # while a clear spot exists anywhere in the tile.
      # Overlap with the pale neuropil surface is allowed (it is not in `ink`).
      # A fixed 28% minimum is not used: on the short cord tiles and DNc01's brain-wide arbour no 28% disc anywhere in
      # the window misses the neuron's own ink (IN13B017: >= 2,700 mesh points under the best 28% position), so those
      # tiles keep the largest clear disc instead.
      # Top-left corner is not a candidate: there it sits beside the left neighbour's top-right
      # inset and the two read as one pair.
      ink <- rbind(mesh_pts[, c("X", "Y")], if (!is.null(dcv_pts)) dcv_pts[, c("X", "Y")])
      clear_max <- 10L   # points under the disc (plus a 6% rim) still counted as clear
      y_top <- ylim[2] - band
      pt <- diff(xlim) / (.ds_slot(ds) * 72)            # one drawn point in data units
      # label text box (left-aligned from the top-left): longest line at ~0.55 em, 3 lines
      lab_box <- c(xlim[1], xlim[1] + max(nchar(strsplit(lab, "\n")[[1]])) * 0.55 * HOUSE_PT$text * pt +
                     4 * pt, ylim[2] - 3.4 * 1.1 * HOUSE_PT$text * pt)
      .hidden <- function(o, w_in) {
        cx <- o[1] + w_in / 2; cy <- o[2] + w_in / 2
        sum((ink$X - cx)^2 + (ink$Y - cy)^2 < (1.06 * w_in / 2)^2)
      }
      .on_label <- function(o, w_in) o[1] < lab_box[2] && o[2] + w_in > lab_box[3]
      pick <- NULL
      for (frac in if (is.null(fx)) seq(INSET_FRAC_SEARCH, 0.20, by = -0.01)) {
        w_in <- diff(xlim) * frac
        corners <- list(br = c(xlim[2] - w_in, ylim[1]),
                        tr = c(xlim[2] - w_in, y_top - w_in),
                        tr_band = c(xlim[2] - w_in, ylim[2] - w_in),
                        bl = c(xlim[1], ylim[1]))
        h <- vapply(corners, .hidden, numeric(1), w_in = w_in)
        if (any(h <= clear_max)) {
          k <- which(h <= clear_max)[1]
          pick <- list(o = corners[[k]], w = w_in, corner = names(corners)[k], hidden = h[[k]])
          break
        }
        grid <- expand.grid(x = seq(xlim[1], xlim[2] - w_in, length.out = 30),
                            y = seq(ylim[1], ylim[2] - w_in, length.out = 20))
        grid <- grid[!apply(grid, 1, .on_label, w_in = w_in), , drop = FALSE]
        gh <- apply(grid, 1, .hidden, w_in = w_in)
        cand <- which(gh <= clear_max)
        if (length(cand)) {
          # clearance = distance from the disc centre to the nearest ink point
          clr <- vapply(cand, function(j) min(sqrt((ink$X - grid$x[j] - w_in / 2)^2 +
                                                     (ink$Y - grid$y[j] - w_in / 2)^2)), numeric(1))
          j <- cand[which.max(clr)]
          pick <- list(o = c(grid$x[j], grid$y[j]), w = w_in, corner = "free", hidden = gh[j])
          break
        }
      }
      if (!is.null(fx)) {
        # fixed: flush with the side and the bottom of the window ("br"/"bl", which also sends the scale bar to the other side)
        o <- c(if (fx$side == "right") xlim[2] - fx$w else xlim[1], ylim[1])
        pick <- list(o = o, w = fx$w, corner = if (fx$side == "right") "br" else "bl", hidden = .hidden(o, fx$w))
      } else if (is.null(pick)) {
        j <- which.min(gh)
        pick <- list(o = c(grid$x[j], grid$y[j]), w = w_in, corner = "free", hidden = gh[j])
        warning(sprintf("EM inset for %s: NO clear position even at 20%% of the width; drawn over %d ink points.",
                        ct, as.integer(pick$hidden)), call. = FALSE, immediate. = TRUE)
      }
      message(sprintf("  inset %s: %s at %.0f%% of the width, %d ink points under it", ct, pick$corner,
                      100 * pick$w / diff(xlim), as.integer(pick$hidden)))
      o <- pick$o; w_in <- pick$w; inset_corner <- pick$corner; inset_box <- c(o, o + w_in)
      g <- g + ggplot2::annotation_raster(
        rast, xmin = o[1], xmax = o[1] + w_in, ymin = o[2], ymax = o[2] + w_in)
      {
        # A legible "500 nm" just above the inset's own bar, inside the circle, on a white plaque, on every inset
        # (beside the circle it can land on the arbour). The bar is drawn by build_exemplar_em_insets.py at 0.80 of the
        # radius (r = 0.49 of the square) below the centre.
        cx <- o[1] + w_in / 2; by <- o[2] + w_in / 2 - 0.392 * w_in
        # The bar's half-thickness is ~0.011 of the square and an older inset's own label spans ~0.065 above it
        # (measured on EN27X010's tile), so the plaque starts 0.035 above the bar's centre line, and is opaque so that label leaves no ghost.
        ly <- by + 0.035 * w_in + 3.6 * pt
        g <- g +
          ggplot2::annotate("rect", xmin = cx - 12 * pt, xmax = cx + 12 * pt,
                            ymin = by + 0.035 * w_in, ymax = ly + 3.6 * pt,
                            fill = "white", colour = NA) +
          ggplot2::annotate("text", x = cx, y = ly, label = "500\u00a0nm", hjust = 0.5,
                            vjust = 0.5, size = .lab_size, colour = "black")
      }
    } else {
      absent("EM inset ABSENT for ", ct, " (", inset_png, "); the supplement legend claims every rendering carries one. ",
             "Usually the exemplar selection has changed since the coordinates were exported: ", redo, call. = FALSE)
    }
  } else {
    g <- g +
      ggrastr::rasterise(
        ggplot2::geom_point(data = mesh_pts[order(mesh_pts$log10_dcv), ],
                            mapping = ggplot2::aes(x = .data$X, y = .data$Y,
                                                   colour = .data$log10_dcv),
                            size = 0.18, alpha = 0.5, shape = 16),
        dpi = 300) +
      viridis::scale_colour_viridis(option = "magma", direction = 1, end = 0.88,
                                    limits = ds$colour_limits, oob = scales::squish,
                                    na.value = "grey60",
                                    name = expression(log[10](soma~DCV~density))) +
      ggplot2::guides(colour = ggplot2::guide_colourbar(title.position = "top"))
  }

  sub <- if (ds$mode == "dots") {
    # Say when the overlay is subsampled (uniformly), so the drawn count is not misread.
    n_shown <- if (is.null(dcv_pts)) 0L else nrow(dcv_pts)
    sprintf(paste("%s. %d of the %d cell body-DCV-scored neurons of the type, drawn plainly from",
                  "segmentation meshes, with their %s %s NP-DCV detections",
                  "as dots%s. Type median cell body DCV density %s (%s within %s)%s."),
            ifelse(is.na(group), "Exemplar cell type", group), drawn, n_type,
            format(n_dcv, big.mark = ","), c(cell = "whole-cell", soma = "cell body")[[ds$dcv_model]],
            if (n_shown < n_dcv)
              sprintf(" (a uniform random %s of them drawn, so the marks do not tile the arbor solid)",
                      format(n_shown, big.mark = ","))
            else if (n_dcv == 0 && isTRUE(med > 0))
              " -- NONE: the per-vesicle coordinate export lacks these nuclei (it covers 97% of scored nuclei), so the score stands but no dots can be drawn"
            else "",
            signif(med, 3), pct_lab, ds$label,
            if (length(peps)) paste0("; known peptide(s): ", paste(peps, collapse = ", ")) else "")
  } else {
    sprintf(paste("%s. %d of the %d cell body-DCV-scored neurons of the type, drawn from",
                  "segmentation meshes and colored by their own cell body DCV density (bright = high)%s",
                  "Type median cell body DCV density %s%s."),
            ifelse(is.na(group), "Exemplar cell type", group), drawn, n_type,
            # Density mode is reached two ways (no per-vesicle coordinate file, or a page that
            # forces density, e.g. the vignettes); say which.
            if (is.null(ds$dcv_path))
              sprintf("; %s has no per-vesicle DCV coordinates, so the detections cannot be drawn.", ds$label)
            else ", not by their detections.",
            signif(med, 3),
            if (length(peps)) paste0("; known peptide(s): ", paste(peps, collapse = ", ")) else "")
  }

  # The label. Non-compact tiles set the name line bold when the type is DCV-rich, in black, not
  # dcv_rich_label_style()'s colour; the percentile and peptide lines stay plain. Two layers at one anchor: the
  # plain one starts with an empty line, so its lines fall exactly under the name.
  if (isTRUE(ds$compact_label)) {
    g <- g + ggplot2::annotate("text", x = lab_x, y = ylim[2], label = lab,
                               hjust = 0, vjust = 1, size = .lab_size, colour = "black", lineheight = 1.1)
  } else {
    lab_lines <- strsplit(lab, "\n", fixed = TRUE)[[1]]
    g <- g +
      ggplot2::annotate("text", x = lab_x, y = ylim[2], label = lab_lines[1],
                        fontface = if (is_rich) "bold" else "plain",
                        hjust = 0, vjust = 1, size = .lab_size, colour = "black", lineheight = 1.1) +
      ggplot2::annotate("text", x = lab_x, y = ylim[2],
                        label = paste(c(" ", lab_lines[-1]), collapse = "\n"),
                        hjust = 0, vjust = 1, size = .lab_size, colour = "black", lineheight = 1.1)
  }
  if (isTRUE(scale_bars)) {
    # One anatomy scale bar per dataset, bottom-right, or bottom-left when
    # the EM inset holds the bottom-right corner; label above the bar at the house 6 pt.
    um <- 100
    bar_right <- !identical(inset_corner, "br")
    # A free-placed inset in the lower right would also sit on a right-hand bar.
    if (identical(inset_corner, "free") && inset_box[3] > xlim[2] - diff(xlim) * 0.03 - um * 1000 &&
        inset_box[2] < ylim[1] + diff(ylim) * 0.12) bar_right <- FALSE
    x1 <- if (bar_right) xlim[2] - diff(xlim) * 0.03 else xlim[1] + diff(xlim) * 0.03 + um * 1000
    # at a fixed inset's smaller template scale the bar is shorter than its label: keep the label inside the window
    if (!is.null(fx)) {
      lab_half <- 12 * diff(xlim) / (.ds_slot(ds) * 72)
      x1 <- if (bar_right) min(x1, xlim[2] - lab_half + um * 500) else max(x1, xlim[1] + lab_half + um * 500)
    }
    y0 <- ylim[1] + diff(ylim) * 0.05
    g <- g +
      ggplot2::annotate("segment", x = x1 - um * 1000, xend = x1, y = y0, yend = y0,
                        colour = "grey15", linewidth = 0.6, lineend = "butt") +
      ggplot2::annotate("text", x = x1 - um * 500, y = y0, label = paste0(um, "\u00a0\u00b5m"),
                        vjust = -0.5, size = .lab_size, colour = "grey15")
  }
  g <- g +
    ggplot2::coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) +
    ggplot2::labs(title = sprintf("%s (%s)", ct, ds$label), subtitle = sub) +
    blank_theme +
    ggplot2::theme(legend.position = if (ds$mode == "dots") "none" else "bottom",
                   legend.key.width = ggplot2::unit(0.9, "cm"),
                   legend.key.height = ggplot2::unit(0.22, "cm"),
                   legend.title = ggplot2::element_text(size = 8, colour = "grey20"),
                   legend.text = ggplot2::element_text(size = 8, colour = "grey30"),
                   legend.margin = ggplot2::margin(t = 0, b = 0),
                   # 7 pt is fine: subtitles appear only on the draft asset, not on `_main`.
                   plot.subtitle = ggplot2::element_text(size = 7, colour = "grey40",
                                                         hjust = 0, margin = ggplot2::margin(b = 6)))

  # Saved at 1.6x the slot (PANEL_SCALE 0.625). The slot is PAGE_W / 3 because the
  # supplement composites three per row across the page; height follows the view's aspect
  # plus room for the label block (and the colour bar in density mode).
  SLOT_IN <- .ds_slot(ds)
  w <- SLOT_IN / 0.625
  h <- w * diff(ylim) / diff(xlim) + if (ds$mode == "dots") 1.2 else 1.5

  if (save) {
    # ds$stub_tag ("exemplar_" for Figure 2's tiles) keeps a type drawn on two pages from sharing one asset stem
    stub <- sprintf("%s_dcv_%s%s_%s", ds$stub_model, if (is.null(ds$stub_tag)) "" else ds$stub_tag,
                    gsub("[^A-Za-z0-9]+", "_", ct), ds$name)
    # h_main identical for every panel in the grid, so drawn text size does not depend on
    # subtitle length.
    hm <- w * diff(ylim) / diff(xlim)
    save_panel(g, file.path(ds$out_dir, stub), w = w, h = h, fig = .ds_fig(ds), h_main = hm,
               p_main = if (ds$mode == "density" && !legend)
                 g + ggplot2::theme(legend.position = "none") else NULL)
  }
  list(ok = TRUE, cell_type = ct, dataset = ds$name, n_drawn = drawn, n_type = n_type,
       n_dcv = n_dcv, mode = ds$mode, median = med, region = region, failed = failed, plot = g)
}

# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------
# Build every exemplar panel for the given datasets and print a summary. legend = FALSE:
# consumers group the panels and draw one shared colour bar. Ignored in dots mode.
# Tiles drawn in their own colour instead of grey: none at present.
# Format: list(banc = c(<cell type> = "<paper_colours.csv key>")).
CHOSEN_CT_COLOUR_KEYS <- list()
chosen_ct_colour <- function(ct, dn) {
  key <- CHOSEN_CT_COLOUR_KEYS[[dn]][ct]
  if (is.null(key) || is.na(key)) NULL else paper_col(unname(key))
}

build_chosen_ct_panels <- function(datasets = c("fafb", "banc"), legend = FALSE) {
  results <- list()
  for (dn in datasets) {
    ds <- chosen_ct_dataset(dn)
    todo <- chosen_exemplar_table(ds)
    # persist the resolved sections: the assemblies and the EM-coord export read this file
    dir.create("data/derived/dcv_appearance", showWarnings = FALSE, recursive = TRUE)
    readr::write_csv(todo, sprintf("data/derived/dcv_appearance/chosen_exemplars_%s.csv", dn))
    message("[", dn, "] exemplar sections: ",
            paste(sprintf("%s (%d)", unique(todo$group),
                          tabulate(factor(todo$group, unique(todo$group)))), collapse = "; "))
    # the panels figure_2_supplement_gallery() places: the first three of each section
    on_page <- stats::ave(seq_len(nrow(todo)), todo$group, FUN = seq_along) <= 3
    for (i in seq_len(nrow(todo))) {
      ct <- todo$cell_type[i]
      t0 <- Sys.time()
      message("[", dn, "] ", ct)
      r <- render_chosen_ct(ct, ds, group = todo$group[i], legend = legend, scale_bars = i == 1,
                            neuron_colour = chosen_ct_colour(ct, dn), need_inset = on_page[i])
      r$group <- todo$group[i]
      r$secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
      if (!isTRUE(r$ok)) warning("FAILED ", dn, " ", ct, ": ", r$reason, call. = FALSE, immediate. = TRUE)
      r$plot <- NULL
      results[[length(results) + 1]] <- r
    }
  }

  cat("\n---- chosen cell type panels ----\n")
  for (r in results) {
    if (isTRUE(r$ok)) {
      cat(sprintf("OK   %-5s %-16s %2d/%-3d neurons  %-7s %9s DCVs  median %-9.3g %-6s %5.1fs%s\n",
                  r$dataset, r$cell_type, r$n_drawn, r$n_type, r$mode,
                  format(r$n_dcv, big.mark = ","), r$median, r$region, r$secs,
                  if (length(r$failed)) sprintf("  [%d mesh read(s) failed]", length(r$failed)) else ""))
    } else {
      cat(sprintf("FAIL %-5s %-16s %s\n", r$dataset, r$cell_type, r$reason))
    }
  }
  invisible(results)
}

if (!interactive() && sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  ds_args <- if (length(args)) args else c("fafb", "banc")
  build_chosen_ct_panels(ds_args)
}


# ---------------------------------------------------------------------------
# Figure 1a: the neuron rendered inside the schematic artwork. One known-peptide FAFB
# neuron (APDN3) as a mesh with every cell-model detection, its nucleus, and two
# circular zooms (soma; axonal varicosity with presynapses in red). No titles. Writes
# figures/figure_1/links/cell_dcv_schematic_render_fafb.png and a .soma.csv giving the
# soma position for python/composite_schematic.py (not in this repo).
# ---------------------------------------------------------------------------
build_schematic_render_asset <- function(ct = "APDN3") {
  ds <- chosen_ct_dataset("fafb")
  members <- type_members(ct, ds)
  if (!nrow(members)) { warning("schematic render: no ", ct, " in fafb meta -- SKIPPED"); return(invisible()) }
  # Warn only for the default: figure 1a uses a brain-intrinsic cell.
  flows <- fafb.meta$flow[fafb.meta$cell_type %in% ct]
  if (identical(ct, "APDN3") && !any(flows %in% "intrinsic", na.rm = TRUE))
    warning("schematic render: ", ct, " has no intrinsic members (flow: ",
            paste(unique(flows), collapse = ","), ") -- ASB asked for a brain-INTRINSIC cell.")
  counts <- vapply(members$id, function(i) {
    d <- tryCatch(fafb_dcv_coordinates(i, "cell"), error = function(e) { warning("panels_chosen_cell_types.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
    if (is.null(d)) 0L else nrow(d)
  }, integer(1))
  id <- members$id[which.max(counts)]
  # A narrow neuron is drawn at higher magnification (width fixed at 6 in), so resample
  # more vertices to keep their density on the page roughly constant (capped).
  v <- mesh_point_cloud(id, ds)
  .rot0 <- ds$rotations[["brain"]]
  .p0 <- t(.rot0[1:3, 1:3] %*% t(as.matrix(v)))
  .mag <- 294 / max(diff(range(.p0[, 1])) / 1000, 1)   # 294 um = AstA1's width across 6 in
  if (.mag > 1.2) {
    .want <- min(as.integer(MESH_PTS * .mag), 250000L)
    message(sprintf("  %s is %.1fx more magnified than the reference cell: resampling to %s vertices",
                    ct, .mag, format(.want, big.mark = ",")))
    v <- mesh_point_cloud(id, ds, n_pts = .want)
  }
  dcv <- fafb_dcv_coordinates(id, "cell")
  if (is.null(dcv) || !nrow(dcv)) { warning("schematic render: no detections for ", id, " -- SKIPPED"); return(invisible()) }
  rot <- ds$rotations[["brain"]]
  project <- function(m) t(rot[1:3, 1:3] %*% t(as.matrix(m)))
  # Draw the arbour as a mesh, not grey points. The mesh is rotated here with the same
  # project() used for every overlay, and geom_neuron gets an identity matrix, so the two
  # frames cannot part company.
  msh <- tryCatch(ds$read_mesh(id, savedir = ds$cache_dir), error = function(e) { warning("panels_chosen_cell_types.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(msh) || !length(msh))
    stop("schematic render: no mesh for ", id, ". NOT falling back to the vertex cloud -- that ",
         "is the point-render ASB asked to be rid of, and a silent fallback to it would look ",
         "like success.")
  msh_r <- msh
  nat::xyzmatrix(msh_r[[1]]) <- project(nat::xyzmatrix(msh_r[[1]]))
  # Full vertices (not the sample) for the zoom insets, which magnify a few microns.
  v_all <- as.data.frame(project(nat::xyzmatrix(msh[[1]]))); names(v_all) <- c("X", "Y", "Z")
  mp <- as.data.frame(project(v));                     names(mp) <- c("X", "Y", "Z")
  dp <- as.data.frame(project(dcv[, c("x", "y", "z")])); names(dp) <- c("X", "Y", "Z")
  if (nrow(dp) > DCV_MARKER_MAX_POINTS) { set.seed(42); dp <- dp[sample.int(nrow(dp), DCV_MARKER_MAX_POINTS), ] }

  # Nucleus disc, by nucleus id as in the detection render.
  nuc_poly <- NULL; nuc_c <- NULL
  nid <- fafb.meta$nucleus_id[match(id, as.character(fafb.meta$root_783))]
  if (!is.na(nid) && nzchar(as.character(nid))) {
    nuc <- tryCatch(fafbseg::flywire_nuclei(nucleus_ids = as.character(nid)),
                    error = function(e) NULL)
    if (!is.null(nuc) && nrow(nuc) && is.finite(as.numeric(nuc$volume[1]))) {
      nc <- project(matrix(as.numeric(nuc$pt_position[[1]]), ncol = 3))
      r_nm <- (3 * as.numeric(nuc$volume[1]) * 1e9 / (4 * pi))^(1 / 3)
      if (is.finite(r_nm) && r_nm > 5e2 && r_nm < 1.5e4) {
        th <- seq(0, 2 * pi, length.out = 90)
        nuc_poly <- data.frame(X = nc[1] + r_nm * cos(th), Y = nc[2] + r_nm * sin(th))
        nuc_c <- nc
      }
    }
    # Without the nucleus the soma falls back to the densest bin, a bouton cluster, which swaps the zooms and loses
    # the red dots, so keep the existing asset rather than write that.
    if (is.null(nuc_poly)) stop("schematic render: nucleus not drawable for ", id, " (flywire_nuclei unavailable?); asset NOT written")
  }

  # Presynapses for the varicosity inset, same nm frame as the mesh.
  psyn <- NULL
  .sp <- if (exists("SYN_PATH")) SYN_PATH else "data/fafb/fafb_783_synapses.parquet"
  if (file.exists(.sp)) {
    .ps <- tryCatch(
      arrow::open_dataset(pinned_input(.sp)) %>%
        dplyr::filter(pre == !!as.character(id), prepost == 0L) %>%
        dplyr::select(x, y, z) %>% dplyr::collect(),
      error = function(e) { warning("schematic render: presynapse read FAILED (",
                                    conditionMessage(e), ") -- the bouton inset is drawn ",
                                    "WITHOUT its red dots, not with something else in their ",
                                    "place.", call. = FALSE); NULL })
    if (!is.null(.ps) && nrow(.ps)) {
      psyn <- as.data.frame(project(.ps)); names(psyn) <- c("X", "Y", "Z")
      message(sprintf("  %s: %s presynapses for the bouton inset", ct,
                      format(nrow(psyn), big.mark = ",")))
    } else if (!is.null(.ps)) {
      warning("schematic render: ", id, " has NO presynapses in ", .sp,
              " -- the bouton inset is drawn without red dots.", call. = FALSE)
    }
  } else {
    warning("schematic render: ", .sp, " is absent -- the bouton inset is drawn WITHOUT its ",
            "presynapses. It is not empty because the neuron has none.", call. = FALSE)
  }

  # Soma centre = densest 2-um bin of detections (as for the soma marker below);
  # varicosity = densest 3-um bin of arbour detections at least 25 um from the soma.
  soma_bin <- dp %>% dplyr::count(gx = round(X / 2000), gy = round(Y / 2000)) %>%
    dplyr::slice_max(n, n = 1)
  sc <- c(soma_bin$gx * 2000, soma_bin$gy * 2000)
  # The soma is where the nucleus is. For APDN3 the densest bin of detections is a bouton cluster, not the
  # soma, so locating the soma by density would swap the two zooms.
  if (!is.null(nuc_c)) sc <- c(nuc_c[1], nuc_c[2])
  far <- dp[sqrt((dp$X - sc[1])^2 + (dp$Y - sc[2])^2) > 25000, ]
  vari_bin <- far %>% dplyr::count(gx = round(X / 3000), gy = round(Y / 3000)) %>%
    dplyr::slice_max(n, n = 1)
  vc <- c(vari_bin$gx * 3000, vari_bin$gy * 3000)

  xr <- range(mp$X); yr <- range(mp$Y); span <- diff(xr)
  # Circular zooms in the free lower-left with leader lines. The source region is ringed
  # too and each zoom is named, so the reader can see what was magnified and from where.
  .zoom_mesh_layer <- function(centre, r_data, disp_c, sc_f) {
    mm <- msh_r[[1]]
    vb <- mm$vb[1:3, , drop = FALSE]
    inside <- (vb[1, ] - centre[1])^2 + (vb[2, ] - centre[2])^2 < r_data^2
    keep <- colSums(matrix(inside[mm$it], nrow = 3)) == 3          # faces wholly inside the circle
    if (!any(keep)) return(NULL)
    it <- mm$it[, keep, drop = FALSE]
    used <- sort(unique(as.vector(it)))
    newid <- integer(ncol(vb)); newid[used] <- seq_along(used)
    sub <- rgl::tmesh3d(vertices = rbind(disp_c[1] + (vb[1, used] - centre[1]) * sc_f,
                                         disp_c[2] + (vb[2, used] - centre[2]) * sc_f,
                                         vb[3, used] * sc_f),
                        indices = matrix(newid[it], nrow = 3), homogeneous = FALSE)
    nl <- msh_r; nl[[1]] <- sub
    nat.ggplot::geom_neuron(x = nl, cols = c("grey60", "grey60"), rotation_matrix = diag(4), alpha = 1)
  }
  # In the zooms the DCVs are the front layer, opaque, in the amber key (gold-brown on grey vanishes).
  ZOOM_DCV_SIZE <- 0.3; ZOOM_PRESYN_SIZE <- 0.9
  # A marker's radius on the 6 in canvas, in data units: span x 1.1 (ggplot's 5% expansion each side) over 6 in.
  .marker_r <- function(size) (size * ggplot2::.pt + 0.5 * ggplot2::.stroke / 2) * 0.375 / 72 * (span * 1.1 / 6)
  .zoom_layers <- function(centre, r_data, disp_c, r_disp, show_presyn = FALSE) {
    sel <- function(d) d[(d$X - centre[1])^2 + (d$Y - centre[2])^2 < r_data^2, , drop = FALSE]
    sc_f <- r_disp / r_data
    tx <- function(d) transform(d, X = disp_c[1] + (X - centre[1]) * sc_f,
                                   Y = disp_c[2] + (Y - centre[2]) * sc_f)
    th <- seq(0, 2 * pi, length.out = 120)
    ring <- data.frame(X = disp_c[1] + r_disp * cos(th), Y = disp_c[2] + r_disp * sin(th))
    # Whole markers only: a point is kept when all of it lies inside the ring, not just its centre, or it draws past it.
    in_ring <- function(d, size) d[sqrt((d$X - disp_c[1])^2 + (d$Y - disp_c[2])^2) < r_disp - .marker_r(size), , drop = FALSE]
    zd <- in_ring(tx(sel(dp)), ZOOM_DCV_SIZE)
    zmesh <- .zoom_mesh_layer(centre, r_data, disp_c, sc_f)
    zp <- if (show_presyn && !is.null(psyn)) in_ring(tx(sel(psyn)), ZOOM_PRESYN_SIZE) else NULL
    zn <- if (!is.null(nuc_poly)) { nn <- sel(nuc_poly); if (nrow(nn) > 2) tx(nn) else NULL }
    src_ring <- data.frame(X = centre[1] + r_data * cos(th), Y = centre[2] + r_data * sin(th))
    list(
      # the source region, ringed on the neuron, so the reader can see what was magnified and from where
      ggplot2::annotate("path", x = src_ring$X, y = src_ring$Y, colour = "grey30",
                        linewidth = 0.35),
      # The magnified arbour is a mesh, drawn first (nat.ggplot mesh object, then DCVs and such on top): the faces
      # whose three vertices all fall inside the source circle, moved into the zoom circle by the same transform as
      # the points.
      zmesh,
      if (!is.null(zn)) ggplot2::geom_polygon(data = zn, ggplot2::aes(X, Y), fill = "black",
                                              colour = NA),
      if (!is.null(zp) && nrow(zp))
        ggplot2::geom_point(data = zp, ggplot2::aes(X, Y),
                            colour = unname(paper.cols[["presynapse"]]),
                            size = ZOOM_PRESYN_SIZE, shape = 16, inherit.aes = FALSE),
      ggplot2::geom_point(data = zd, ggplot2::aes(X, Y), colour = paper_col("dcv_em"),
                          size = ZOOM_DCV_SIZE, shape = 16, inherit.aes = FALSE),
      # the zoom's ring, last, on top of everything
      ggplot2::annotate("path", x = ring$X, y = ring$Y, colour = "grey30", linewidth = 0.5))
  }
  r_disp <- span * 0.13
  # The two zooms sit in their own band below the arbour, so the arbour does not show through the rings or spill
  # past them. Soma on the left, varicosity on the right.
  zoom_y <- yr[1] - r_disp * 1.25
  soma_zoom <- .zoom_layers(sc, 7000, c(xr[1] + span * 0.14, zoom_y), r_disp)
  vari_zoom <- .zoom_layers(vc, 3500, c(xr[1] + span * 0.50, zoom_y), r_disp, show_presyn = TRUE)

  # Scale the DCV marker with magnification: (page inches per um) x (vertex spacing),
  # relative to AstA1's value, so the approved AstA1 artwork is unchanged (factor 1).
  .xr_um   <- diff(range(mp$X)) / 1000
  .space   <- sqrt(.xr_um * (diff(range(mp$Y)) / 1000) / nrow(mp))   # um between vertices
  REF_PAGE_SPACING <- 0.0424                                          # AstA1's value
  .k <- max(1, (6 / .xr_um) * .space / REF_PAGE_SPACING)
  if (.k > 1.05)
    message(sprintf("  %s drawn at %.0f um across 6 in: marker scaled x%.2f so the vertex cloud still reads as a surface",
                    ct, .xr_um, .k))

  anat_size <- 0.35 * .k
  p <- ggplot() +
    # The arbour as a mesh, rasterised (vector meshes make huge PDFs).
    ggrastr::rasterise(
      nat.ggplot::geom_neuron(x = msh_r, cols = c("grey60", "grey60"),
                              rotation_matrix = diag(4), alpha = 1), dpi = 300) +
    # dcv_points() house policy; magnification enters through anat_size.
    { if (!is.null(nuc_poly)) geom_polygon(data = nuc_poly, aes(X, Y), fill = "black",
                                           colour = NA) } +
    # In front of the nucleus, in the amber key (a tile with EM or a mesh takes dcv_em, skill lesson 11).
    dcv_points(dp, anat_size, colour = paper_col("dcv_em")) +
    soma_zoom + vari_zoom +
    # Reserve room down to the zooms' lower edge, or ggsave crops them.
    ggplot2::expand_limits(y = zoom_y - r_disp * 1.05) +
    coord_equal(clip = "off") + theme_void() +
    # geom_neuron adds a depth colour scale on every call and theme_void keeps legends.
    ggplot2::theme(legend.position = "none")
  # The default exemplar keeps the unsuffixed stub that composite_schematic.R reads.
  stub <- if (identical(ct, formals(build_schematic_render_asset)$ct))
            "cell_dcv_schematic_render_fafb"
          else sprintf("cell_dcv_schematic_render_%s_fafb", gsub("[^A-Za-z0-9]+", "_", ct))
  out <- file.path("figures", "figure_1", "links", paste0(stub, ".png"))
  # pad covers the zoom band below the arbour
  asp <- (diff(range(mp$Y)) + r_disp * 2.3) / diff(range(mp$X))
  ggsave(out, p, width = 6, height = 6 * asp, dpi = 300, bg = "transparent")
  # Soma position in [0,1] of the frame, so the compositor can aim call-out lines at it.
  soma_xy <- dp %>% dplyr::count(gx = round(X / 2000), gy = round(Y / 2000)) %>% dplyr::slice_max(n, n = 1)
  sx <- (sc[1] - min(mp$X)) / diff(range(mp$X))      # sc = the nucleus when drawable (see above)
  sy <- (sc[2] - min(mp$Y)) / diff(range(mp$Y))
  writeLines(sprintf("%s,%s,%.4f,%.4f", ct, id, sx, sy),
             file.path("figures", "figure_1", "links", paste0(stub, ".soma.csv")))
  message("schematic render asset: ", ct, " neuron ", id, " (", nrow(dcv), " detections), soma at (",
          round(sx, 2), ", ", round(sy, 2), ") of frame -> ", out)
  invisible(p)
}
