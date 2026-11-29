# =============================================================================
# Assemble the manuscript figure pages from the rendered panels in figures/figure_N/links/.
# Writes figures/figure_N/figure_N.{pdf,png}, the draft legend figure_N.txt (panel titles and
# subtitles in tag order) and a <page>.manifest.json of the assets drawn.
# Slot order follows the manuscript Google Doc's figure calls. Panels we cannot make yet are
# drawn as labelled PLACEHOLDERS, so the page shows the intended layout and what is owed.
#
# Run as build_paper.sh does -- this file sources nothing itself, so a bare
# `Rscript R/figures/assemble_manuscript.R` dies on a missing helper:
#   source("R/startup/load_light.R"); source("R/figures/assemble_manuscript.R"); figure_1()
# =============================================================================
suppressMessages({ library(patchwork); library(ggplot2); library(magick); library(cowplot) })

# Page geometry (Neuron/Cell Press: 174 mm double column). The real definition is in
# R/startup/theme.R so panel builders can see it; these guards let this file be sourced alone.
# Never hardcode 7.5 or 6.85 elsewhere -- read the constants.
if (!exists('PAGE_W'))     PAGE_W <- 6.85
if (!exists('PAGE_H_MAX')) PAGE_H_MAX <- 9.0

FIGROOT <- "figures"
# Each page is written into its own figure directory, beside the panels it is built from:
#   figures/figure_2/figure_2.pdf   <- assembled from figures/figure_2/links/*

# ---- panel loader -----------------------------------------------------------
# Resolves a rendered panel by name. Prefers `<name>_main` (title/subtitle stripped, text moved
# to the legend) over `<name>`, and PNG over PDF. Panel names are not unique across figure
# dirs, so pass `dir`; otherwise the newest copy wins (a stale copy once inverted a figure).
#
# .check_stale(): a `_main` older than its `<name>` sibling means the panel was rebuilt without
# save_panel(), so the page would keep drawing the old version. Warn.
.check_stale <- function(p) {
  if (!grepl("_main\\.(png|pdf)$", p)) return(invisible(NULL))
  sib <- sub("_main\\.(png|pdf)$", ".\\1", p)
  if (file.exists(sib) && file.mtime(p) < file.mtime(sib))
    warning("STALE _main asset: ", p, " is older than ", sib,
            " -- its builder is not going through save_panel(). Rebuild or delete it.",
            call. = FALSE, immediate. = TRUE)
  invisible(NULL)
}
# .warn_pdf_fallback(): panel PNGs are gitignored and PDFs tracked, so a PDF hit means the panel
# was built on another machine and the page is drawn from the committed vintage. Warn once.
# .warn_no_main(): a script-written panel with no `_main` and no `.labs.tsv` almost always means
# the script shadowed save_panel() locally, so the page carries the panel's own title and the
# legend gets nothing. Warn, because a fallback must warn loudly.
.warn_pdf_fallback <- function(name, path) {
  warning("assemble: '", name, "' resolved to the tracked PDF (", path, ") because no PNG is on ",
          "this machine -- panel PNGs are gitignored, so this panel was built elsewhere. The page ",
          "will be CORRECT but drawn from the committed vintage, not from a local rebuild.",
          call. = FALSE, immediate. = TRUE)
  invisible(NULL)
}
.warn_no_main <- function(name, path) {
  if (grepl("(^|/)manual/", name) || grepl("/manual/", path)) return(invisible(NULL))
  if (file.exists(sub("\\.(png|pdf)$", ".labs.tsv", path))) return(invisible(NULL))
  warning(sprintf(paste("assemble: '%s' has a draft asset but NO `_main` and NO `.labs.tsv`, so it is",
                        "being assembled WITH its own title block and contributes nothing to the",
                        "figure legend. This is what a local save_panel() shadowing theme.R's looks",
                        "like -- check the script that writes it and make it delegate."), name),
          call. = FALSE)
}

# Shadow guard. Because `figures/*/links/**/*.png` is gitignored, an untracked PNG left by an old
# build would silently win over the tracked PDF that replaced it, and the page would draw a
# rejected panel invisibly to every checker. This guard fires when that
# happens; .warn_pdf_fallback() covers the opposite case.
.TRACKED <- new.env(parent = emptyenv())
.tracked_set <- function() {
  if (is.null(.TRACKED$set)) {
    # One `git ls-files` per run, not per panel.
    f <- tryCatch(suppressWarnings(system2("git", c("ls-files", FIGROOT), stdout = TRUE,
                                           stderr = FALSE)), error = function(e) character(0))
    if (!length(f))
      warning("shadow guard: `git ls-files ", FIGROOT, "` returned nothing, so the guard is ",
              "INERT for this run -- it cannot tell a tracked asset from an untracked one. ",
              "Expected if this is not a git checkout; a defect otherwise.", call. = FALSE)
    # Compare absolute normalised paths: git yields repo-relative, globs may differ in form.
    .TRACKED$set <- normalizePath(f, mustWork = FALSE)
  }
  .TRACKED$set
}
.warn_shadowed_png <- function(name, p) {
  pdf <- sub("\\.png$", ".pdf", p)
  if (!file.exists(pdf)) return(invisible(NULL))
  tr <- .tracked_set()
  png_tracked <- normalizePath(p,   mustWork = FALSE) %in% tr
  pdf_tracked <- normalizePath(pdf, mustWork = FALSE) %in% tr
  if (png_tracked || !pdf_tracked) return(invisible(NULL))
  # The age gap is the signal: save_panel() writes PNG and PDF together, so an untracked PNG
  # beside a tracked PDF is normal; a stale shadow is days older. A checkout resets a tracked
  # file's mtime, so a gap is only a CANDIDATE -- check_shadow_panels.py settles it.
  gap_h <- as.numeric(difftime(file.mtime(pdf), file.mtime(p), units = "hours"))
  if (!is.finite(gap_h) || gap_h < 12) return(invisible(NULL))
  warning("assemble: '", name, "' takes an UNTRACKED png ", round(gap_h / 24, 1),
          " day(s) OLDER than the tracked pdf it shadows -- a CANDIDATE, not a verdict.\n",
          "  taken:   ", p, "  (", format(file.mtime(p), "%d %b %H:%M"), ", not in git)\n",
          "  ignored: ", pdf, "  (", format(file.mtime(pdf), "%d %b %H:%M"), ", tracked)\n",
          "  A checkout resets a tracked file's mtime, so the gap may be nothing. SETTLE IT WITH\n",
          "    python3 python/checks/check_shadow_panels.py --verbose\n",
          "  which renders the pdf at the png's own resolution and classifies the difference by the ",
          "INK-BOX SCALE -- identical content sits at 0.99-1.01 on both axes, and the one real find ",
          "so far sat at 0.937/0.876. NEVER settle it by the gap, and never by a differing-pixel ",
          "PERCENTAGE: two rasterisers disagree by 5-16% on identical content, and the two sessions ",
          "that measured it got different numbers on the same panels, which is itself the tell that ",
          "the number describes the comparison and not the panel. If it IS stale, MOVE IT ASIDE (do ",
          "not delete -- the builders may need CloudVolume) and reassemble.",
          call. = FALSE, immediate. = TRUE)
}

.find_panel_raw <- function(name, dir = NULL) {
  # Each panel is drawn from its tracked _main.pdf even where a local PNG exists (the default for every
  # page). A local PNG is saved at 300 dpi and embeds at 300 / 0.625 = 480 ppi,
  # under Cell's 500 dpi for combination art; the PDF is rasterised at 600 dpi (960 ppi on the page),
  # which is also what a machine without the gitignored PNGs builds. DCV_ASSEMBLE_PREFER_PDF=0 restores
  # the PNG-first order (for debugging only); a panel with no PDF still falls back to its PNG.
  prefer_pdf <- !identical(Sys.getenv("DCV_ASSEMBLE_PREFER_PDF"), "0")
  take <- function(p, is_fallback) {
    .check_stale(p)
    if (grepl("\\.pdf$", p) && !prefer_pdf) .warn_pdf_fallback(name, p)
    if (grepl("\\.png$", p)) .warn_shadowed_png(name, p)
    if (is_fallback) .warn_no_main(name, p)
    p
  }
  for (nm in paste0(name, c("_main", ""))) {
    is_fallback <- !grepl("_main$", nm)
    for (e in if (prefer_pdf) c(".pdf", ".png") else c(".png", ".pdf")) {
      if (!is.null(dir)) {
        p <- file.path(FIGROOT, dir, "links", paste0(nm, e))
        if (file.exists(p)) return(take(p, is_fallback))
        # The figure-5 appearance map lives at the family ROOT, not links/ (the python
        # assembler reads it there); check it after links/.
        p <- file.path(FIGROOT, dir, paste0(nm, e))
        if (file.exists(p)) return(take(p, is_fallback))
      }
      h <- Sys.glob(file.path(FIGROOT, "*", "links", paste0(nm, e)))
      if (length(h)) return(take(h[order(file.mtime(h), decreasing = TRUE)][1], is_fallback))
    }
  }
  hits <- Sys.glob(file.path(FIGROOT, "*", "links", paste0(name, c(".png", ".pdf"))))
  if (!length(hits)) return(NA_character_)
  if (length(hits) > 1) {
    hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
    message("  NOTE: '", name, "' exists in ", length(hits), " dirs; using newest -> ", hits[1])
  }
  hits[1]
}

# Page manifest: every asset path .find_panel() resolves is recorded and written beside the page
# as a content hash (read by check_page_manifests.py). This covers panel_group() pages that the
# mtime checkers cannot parse. Reset happens in .seq_reset(), not .save(), because a builder that
# writes two pages loads all panels first: per-save reset would leave the second manifest EMPTY
# (a false all-clear); accumulating makes both over-inclusive (a false rebuild prompt, safe).
.DRAWN <- new.env(parent = emptyenv())
# Panels a page could not find, so .save() can refuse to write a page of red boxes.
.MISSING <- new.env(parent = emptyenv())
.missing_reset <- function() assign("names", character(), envir = .MISSING)
.missing_push <- function(n)
  assign("names", c(get0("names", envir = .MISSING, ifnotfound = character()), n), envir = .MISSING)
.drawn_reset <- function() { assign("paths", character(), envir = .DRAWN); .missing_reset() }
.drawn_push  <- function(p)
  assign("paths", unique(c(get0("paths", envir = .DRAWN, ifnotfound = character()), p)),
         envir = .DRAWN)

.find_panel <- function(name, dir = NULL) {
  p <- .find_panel_raw(name, dir)
  if (length(p) == 1L && !is.na(p)) .drawn_push(p)
  p
}

# The figure_*() builder on the call stack, to name in messages (the .save tag is not a function name).
.builder_fn <- function() {
  nm <- vapply(sys.calls(), function(x)
    if (length(x) && is.name(x[[1L]])) as.character(x[[1L]]) else "", character(1))
  h <- grep("^figure_", nm, value = TRUE)
  if (length(h)) h[[1L]] else NA_character_
}

.write_page_manifest <- function(stem) {
  ps <- get0("paths", envir = .DRAWN, ifnotfound = character())
  if (!length(ps)) {
    warning("no panel was resolved through .find_panel() for ", basename(stem), ", so NO manifest ",
            "is written -- one claiming this page has no inputs would read as a clean check ",
            "forever.", call. = FALSE, immediate. = TRUE)
    return(invisible(NULL))
  }
  fn <- .builder_fn()
  # Hash this page's builder FUNCTION body (not the whole file), so the manifest flags a layout
  # change in this page only.
  bh <- tryCatch(unname(tools::md5sum(local({
           tf <- tempfile(); writeLines(deparse(body(get(fn))), tf); tf }))),
         error = function(e) NA_character_)
  # FIGROOT is relative, so paths are already repo-relative; .rel() strips a cwd prefix if any.
  .rel <- function(p) sub(paste0("^", getwd(), "/"), "", p)
  # No `assembler_src` field: check_page_manifests.py would compare it as a FILE hash against this
  # FUNCTION-body hash and report every R page as changed.
  man <- list(page = .rel(stem),
              assembler = if (is.na(fn)) "assemble_manuscript.R" else
                sprintf("Rscript -e 'source(\"R/startup/load_light.R\"); source(\"R/figures/assemble_manuscript.R\"); %s()'", fn),
              builder_body_md5 = if (is.na(bh)) NULL else jsonlite::unbox(bh),
              written = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
              evidence = "assembled",
              assets = as.list(stats::setNames(unname(tools::md5sum(ps)), .rel(ps))))

  # Declared vs placed slot width: a panel saved for one width and drawn at another has its type
  # rescaled. Compared only for this page's own panels (.DRAWN), since both envs accumulate
  # across pages.
  .own <- unique(basename(sub("(_main)?\\.(pdf|png)$", "", .rel(ps))))
  nm <- intersect(intersect(ls(.DECL_SLOT), ls(.PLACED_FR)), .own)
  if (length(nm)) {
    decl <- vapply(nm, function(k) get(k, envir = .DECL_SLOT), numeric(1))
    plc  <- vapply(nm, function(k) get(k, envir = .PLACED_FR), numeric(1)) * PAGE_W
    off  <- abs(decl - plc) > 0.01                      # 0.01 in: below any real slot difference
    man$slot_check <- as.list(stats::setNames(
      sprintf("declared %.3f in, placed %.3f in", decl, plc), nm))
    if (any(off))
      warning("PAGE ", basename(stem), ": ", sum(off), " panel(s) DECLARED a slot they were not ",
              "PLACED at, so their type is rescaled by the ratio -- ",
              paste(sprintf("%s declared %.2f in / placed %.2f in", nm[off], decl[off], plc[off]),
                    collapse = "; "),
              ". Re-save at slot_in / 0.625 for the width it actually takes (the build contract).",
              call. = FALSE, immediate. = TRUE)
  }
  writeLines(jsonlite::toJSON(man, auto_unbox = TRUE, pretty = 1),
             paste0(stem, ".manifest.json"))
  message("  wrote ", basename(stem), ".manifest.json (", length(ps), " assets hashed",
          if (length(nm)) sprintf(", %d slot pairing%s", length(nm),
                                  if (length(nm) == 1) "" else "s") else "", ")")
}

# .DECL_SLOT / .PLACED_FR: panel() records the slot width it was declared for, row_h() the
# fraction of PAGE_W it is placed at; .write_page_manifest() compares the two.
# .ASPECT: each panel's aspect ratio measured AFTER trimming (file aspect includes margins).
.DECL_SLOT <- new.env(parent = emptyenv())   # panel name -> slot_in, in inches
.PLACED_FR <- new.env(parent = emptyenv())   # panel name -> fraction of PAGE_W
.ASPECT <- new.env(parent = emptyenv())
# ROW-MATES' X AXES ALIGN (mechanism in R/startup/panel_geom.R). panel()
# records how far below its ink top each panel's plot area ends (.AXIS_GEOM, drawn inches, from the asset's
# _geom.json sidecar or the raster's axis line); row_h() pads row-mates with white ABOVE their ink so those
# bottoms coincide (.ALIGN_PAD, read at draw time by .fixed_panel_content). Never a rescale. Opt out per row
# with row_h(align = FALSE), per panel with panel(align = FALSE), per build with DCV_ALIGN_AXES=0.
if (!exists(".detect_x_axis")) source("R/startup/panel_geom.R")
ALIGN_MAX_PAD_FRAC <- 0.6   # a row-mate needing more white space above it than this share of its height is left unpadded
.AXIS_GEOM <- new.env(parent = emptyenv())
.ALIGN_PAD <- new.env(parent = emptyenv())
.ALIGN_LOG <- new.env(parent = emptyenv())
.align_reset <- function() {
  for (e in list(.AXIS_GEOM, .ALIGN_PAD)) rm(list = ls(e), envir = e)
  assign("rows", list(), envir = .ALIGN_LOG)
}

# Panels are recorded in the order they load, which is tag order, so the collected legend's
# letters match the page.
.SEQ <- new.env(parent = emptyenv())
.seq_reset <- function() { assign("items", list(), envir = .SEQ); .drawn_reset(); .align_reset() }
# `lettered = FALSE` for a panel the page draws untagged (e.g. a shared key strip), so the
# collected legend does not invent a letter for it.
.seq_push  <- function(name, dir = NULL, text = NULL, lettered = TRUE)
  assign("items", c(get0("items", envir = .SEQ, ifnotfound = list()),
                    list(list(name = name, dir = dir, text = text, lettered = lettered))),
         envir = .SEQ)

# panel() arguments, in brief (full contract in the FIXED-SCALE DRAWING block below):
#   slot_in  width in inches the panel occupies; the panel is drawn at fixed scale PANEL_SCALE.
#   text     legend entry for panels with no .labs.tsv (hand-supplied microscopy, old builders).
#   border   white margin after trimming, as a fraction of width, for dark-to-the-edge
#            microscopy so the black panel tag stays readable.
# PANEL_SCALE = 0.625 (1/1.6): theme_paper's 11 pt base lands at ~7 pt on the page.
PANEL_SCALE <- 0.625
#' LEGEND -- curated legend text for the collected figure_N.txt, one entry per panel, keyed on
#' the ASSET NAME. Without an entry, .legend() falls back to the panel's .labs.tsv title and
#' subtitle, which are written for reviewing a panel alone and are far too long for a paper.
#' House style (BANC paper): say what is PLOTTED, not what it means; positional cues in
#' parentheses; one sentence for panels that share a construction.
#' Do not put counts that change with the data here -- this text never regenerates.
LEGEND <- list(

  # ---- Figure 1 -------------------------------------------------------------------------
  figure_1_schematic = paste(
    "Neuropeptides are packaged into dense core vesicles in the SOMA and transported to release",
    "sites; small clear-core vesicles are loaded at the presynapse instead. This is why the soma",
    "is the right place to look for neuropeptidergic identity. Left, APDN3 in frontal view with",
    "its cell-model detections, its soma and an axonal varicosity magnified; green boxes, exons."),
  pipeline_schematic = paste(
    # KMD's schematic (ASB 2026-11-04): 2.5D U-Net (z_context 3, the v6 inference configs), instance segmentation as one stage.
    "The detection pipeline: human-labeled ground truth in 8 nm EM sub-volumes trains a 2.5D U-Net",
    "that gives a DCV probability, followed by instance segmentation and per-vesicle metrics. One model",
    # one model per connectome since the v2 exports (Wei, Doc comment on "(b)", 2026-11-03)
    "per connectome, trained jointly on soma and whole-cell ground truth, yields both soma and",
    "whole-cell DCV density."),
  # No leading letter: .legend() prepends the panel tag itself. The three maps are (c) cell_dcv_vesicle_map_banc,
  # (d) soma_dcv_vesicle_map_fafb, (e) cell_dcv_vesicle_map_fafb; re-derive the letters if figure 1 is re-cut.
  # All three are percentile assets from build_detection_map(); counts are left to the sidecars and numbers.csv.
  cell_dcv_vesicle_map_banc = paste(
    "BANC whole-cell detections, frontal, brain above the nerve cord, maximal projection: each vesicle counted once",
    "at its widest section, in 2.8 um cubes, each pixel taking the densest cube along the viewing axis, so the map is",
    "not a thickness map. In (c-e) each bin is colored by its percentile among that map's own occupied bins (magma,",
    "bright = high), so a color ranks bins within a map and does not compare counts between the three maps. Scale bars",
    "200 um; (d) and (e) share one window and one scale. The whole-cell readout detects across the whole arbor, so it",
    "fills the neuropil."),
  soma_dcv_vesicle_map_fafb = paste(
    # what a "bin" is (Wei, Doc comment on "bin, as a percentile of occupied bins", 2026-11-03)
    "FAFB soma detections, frontal, counted in 2 um x 2 um columns that run through the whole brain along the viewing",
    "axis. The soma model detects only within somata, so it draws the soma rind."),
  cell_dcv_vesicle_map_fafb = paste(
    "FAFB whole-cell detections, as in (c), in 2.6 um cubes."),
  soma_dcv_vesicle_map_banc_side = paste(
    # Counts left to the sidecars and numbers.csv (this entry and its two neighbours carried
    # 41,542,120, 149,698,710 and 21,139,909 after the maps had moved on).
    "BANC soma model, sagittal (dorsal up, anterior right), maximal",
    "projection: each bin takes the densest slab along the viewing axis. Bins colored by their",
    "percentile among this map's occupied bins, as in (g, h)."),
  # S1(g, h). These override the panels' subtitles, which describe the `_counts` colouring
  # ("log10 detections per bin", with a clip rule) although the drawn asset is the percentile
  # one -- the subtitle string in build_fafb_vesicle_maps() is shared by both modes.
  cell_dcv_vesicle_map_fafb_side = paste(
    "FAFB cell model, dorsal view, anterior up, binned exactly (2.0 um",
    "bins, summed) over the FAFB neuropil surface. Bins colored by their percentile among this",
    "map's occupied bins (magma, bright = high). Scale bar 100 um. The cell model detects across",
    "the whole arbor, so it fills the neuropil."),
  soma_dcv_vesicle_map_fafb_side = paste(
    "FAFB soma model, dorsal view, anterior up, binned and colored as in",
    "(g). Scale bar 100 um. The soma model detects only within somata, so it draws the soma rind."),
  soma_dcv_em_exemplars_fafb = paste(
    "Somata of three cell types spanning the somatic DCV score -- DNg22 (86th percentile of the",
    "known-neuropeptide types, FMRFa), LNd (59th; ITP, NPF) and KCab (~1st",
    "percentile, sNPF) -- ordered left to right from highest to lowest density (arrow), each at",
    "the plane with the most detections on which every detection in view has its own instance.",
    "Here and in the presynaptic panel: FAFB v14 EM, one section per neuron, one",
    "cell type per column; each detection on the section is a translucent mask of its own instance in",
    "the 16 nm segmentation, and every one is drawn. Dashed outlines, the neuron's detections on the",
    "sections immediately above and below that the shown section does not cut. Scale bars 1 um."),
  cell_dcv_em_exemplars_presyn_fafb = paste(
    "The same neurons at their most detection-rich presynaptic site. Cell-model detections mass",
    "at boutons."),
  soma_dcv_fafb_vs_banc_overlay = paste(
    "Soma DCV density across the two connectomes, one point per shared cell type (its median in",
    "each). The scales differ and the slope is below 1, so agreement is in rank order. Gray dashed",
    "diagonal, y = x; black, the fit.",
    "Gold-brown dashed, each connectome's DCV-rich threshold (FAFB on x, BANC on y); dotted, the",
    "50th and 99th percentiles of that connectome's scored neurons."),
  # ---- Figure 2 ---------------------------------------------------------------------------
  np_machinery_prevalence_combined = paste(
    "Fraction of neurons with at least one read of each neuropeptidergic-machinery gene, in three",
    "single-cell datasets: adult central brain (Allen), pupal nerve cord (Cachero) and pupal",
    "optic lobe (Kurmangaliyev). Raw detection, not depth-matched, so these are the right",
    "absolute numbers within a dataset but are not comparable between the three, which differ",
    "in sequencing depth. A gene absent from an export has no bar for it."),
  cachero_dcv_vs_np_hemilineage_banc = paste(
    "Nplp1 detection against vesicle load across nerve-cord hemilineages. One point per hemilineage, the",
    "developmental unit shared by the adult connectome (BANC) and the pupal transcriptome (Cachero, mature",
    "cells). x, the percentage of a hemilineage's cells with Nplp1 detected after thinning to a common",
    "depth, with counts summed over the four pupal stages. y, the hemilineage's median soma DCV density in",
    "BANC. Point size, the hemilineage's BANC neuron count; purple, hemilineages that contain a neuron with",
    "a literature-reported neuropeptide; dashed ring, hemilineages that contain efferent neurons. Gray",
    "line, least-squares fit on log axes without 27X, a small hemilineage of undetermined identity. Gray",
    "bars, bootstrap 95% interval on each median. Dotted lines, percentiles of soma DCV density over all",
    "scored BANC neurons; gold-brown dashed line, the DCV-rich threshold. Labeled points are the",
    "known-neuropeptidergic hemilineages and the extremes of each axis.",
    "Spearman \u03c1 = 0.74 over 32 hemilineages (bootstrap 95% CI 0.52\u20130.86); 0.72 without 27X."),
  soma_dcv_motor_subclass_banc = paste(
    "Every BANC efferent neuron with a somatic DCV score, by cell sub-class -- retreating to cell",
    "class where the sub-class is absent, which is 295 of the 1,015 and includes every abdominal,",
    "proboscis, pharyngeal and spiracle motor neuron. The rule divides the two efferent types:",
    "visceral and circulatory neurons above it, motor neurons below, each ordered by median within",
    "its type. One gray point per neuron. Black is the class median and IQR. Dotted",
    "lines are the 1st, 5th, 25th, 50th, 75th, 95th and 99th",
    "percentiles of every DCV-scored BANC neuron; the gold-brown dashed line is the DCV-rich threshold."),


  # ---- SIFa supplement (figure_3_supplement_sifa) -------------------------------------------
  # Page numbers are not given in these headings: they change with every renumber. Find the
  # page from the builder's `file = "supplement-N"`.
  cell_dcv_sifa_release_ecdf_fafb = paste(
    "Distance from each of SIFa's cell-DCVs to the nearest SIFa presynapse, as a cumulative",
    "distribution."),
  cell_dcv_sifa_enrichment_landscape_fafb = paste(
    "Every cell type apposed to SIFa's vesicles: the fraction of its members apposed on both",
    "hemispheres against enrichment over a neuropil-matched expectation. Apposition alone is",
    "co-location, which is what the second axis controls for."),
  cell_dcv_sifa_core_targets_fafb = paste(
    "The cell types passing that filter on both axes."),
  sifar_vnc_receptor_map_banc = paste(
    "Percentage of each nerve-cord hemilineage's mature cells expressing the SIFa receptor",
    "(Cachero 2026). Every hemilineage contains some."),
  sifar_vnc_receptor_vs_wiring_banc = paste(
    "Receptor expression against synaptic input from SIFa, per hemilineage. DNc01/02 make few",
    "synapses on labeled nerve-cord neurons, so who can respond is not who is wired."),
  soma_dcv_volume_release_screen_combined = paste(
    "Cargo per release site, one point per cell type present in both connectomes. Dashed line",
    "y = x."),

  # ---- figure_6_supplement ------------------------------------------------------------------
  soma_dcv_cluster_meshes_banc = paste(
    "BANC meshes of every member of the four commonest cell types in each of four connectivity",
    "clusters, colored by cell type within each panel."),
  soma_dcv_cluster_characterisation_banc = paste(
    "Every DCV-rich BANC neuron assigned to a cluster, summarized by network position, region",
    "and transmitter. In the CNS network strip, a segment over 40% carries a short",
    "code for its territory (for example inf, inferior brain; dVNC, dorsal VNC; CX, central complex related)."),
  soma_dcv_connectivity_umap_datasets_combined = paste(
    "The shared connectivity space colored by connectome. FAFB and BANC types intermix rather",
    "than occupying separate territory. Reproducibility is measured in the original feature",
    "space, before embedding: for the types present in both connectomes, a BANC type's true FAFB",
    "copy is the nearest of all FAFB types by cosine distance in about two-thirds of cases",
    "(median rank 1), and the reverse direction agrees; the numbers are in the panel's sidecar."),
  soma_dcv_matched_pair_distance_combined = paste(
    "The embedding-internal version of that test, drawn: the distance in the shared space",
    "between the FAFB and BANC copies of the same cell type, against the same statistic for",
    "randomly paired types. The two distributions are orders of magnitude apart; its permutation",
    "P is the floor of 200 shuffles, so it says only that no shuffle matched."),
  soma_dcv_effector_tiling_banc = paste(
    "Pairwise cosine similarity of the clusters' effector-influence profiles. The clusters",
    "converge on the effector field rather than tiling it."),

  # ---- figure_3_supplement ------------------------------------------------------------------
  np_machinery_landscape_combined = paste(
    "Each point is a Louvain cluster of the Allen adult central brain, depth-matched. The",
    "processing genes rise together, dimm stays flat, and Cadps runs against them."),
  np_rich_stage_trajectory_singlecell_stages = paste(
    "Cells with Nplp1 detected after thinning to 2,817 UMI, the rule of (d) and (i), at every",
    "stage: embryo, pupal nerve cord and optic lobe, and adult central brain."),
  # y axis is Nplp1 detection (ASB todo 2026-11-03: the trio is no longer used in the paper).
  birthtime_peptide_score_singlecell = paste(
    "The share of mature nerve-cord cells with Nplp1 detected after thinning to 2,817 UMI, by birth",
    "order. Bars are over cells, points are the same rate per hemilineage, and the primary-versus-secondary",
    "comparison is paired across the hemilineages containing both. The difference is largest at 6 and",
    "24 h APF and small by 36-48 h."),
  birthtime_dimm_singlecell = paste(
    "Mean dimm expression by birth order, in the same cells."),
  soma_dcv_hemilineage_gene_rho_banc = paste(
    "Spearman correlation of each curated neuropeptide and machinery gene with BANC median soma DCV",
    "count -- the same y as (b) -- across the same 32 nerve-cord hemilineages. Count and not",
    "density because the transcriptome is not normalized by cell volume either. Expression is",
    "pseudobulk cp10k",
    "from the Cachero et al. 2026 atlas (mature cells only). Dotted lines mark the family-wise",
    "chance bar -- the 95th centile of the largest |rho| produced by 2,000 shuffles of the DCV",
    "vector across all 43 genes -- so a gene is colored only if it beats the best a null search",
    "of this size would find; the ranking is split into two columns and read down the left, then",
    "down the right. Cadps is drawn dark and not",
    "counted: it is among the most expressed and least variable genes measured, so on",
    "share-based values it must fall whenever anything else rises."),
  # This hand-written entry is what figure_N.txt collects, so it must be kept in step with the
  # panel's subtitle and .labs.tsv when the panel changes.
  np_gene_coexpression_combined = paste(
    "Gene-by-gene Spearman correlation over populations -- Cachero's nerve-cord hemilineages,",
    "which set the gene ordering applied to both, and Allen's brain populations, the same level",
    "in both. The 59 columns both atlases carry, in four blocks named on the color bar along the",
    "top: processing machinery, neuropeptide precursors, discovery genes, and DCV. The DCV block",
    "is the connectome measure itself -- median soma DCV density per hemilineage -- so each gene's",
    "correlation with vesicle load is read from the same matrix as its co-expression; Pal2 (+0.66),",
    "amon (+0.59) and 7B2 (+0.58) lead it. That column is nerve-cord only and blank in the brain",
    "facet, because the Allen arm is correlated over subclusters and we have no DCV per subcluster.",
    "Cadps runs negative against the processing genes in both."),
  proctolin_reporter = paste(
    "Proctolin-T2A-LexA driving RFP in the brain, with the same preparation at soma level and",
    "co-labeled cells arrowed. Both images are brain."),

  # ---- figure_2_supplement_2 (writes two pages) ---------------------------------------------
  fca_muscle_npr_expression_singlecell = paste(
    "Neuropeptide receptors across muscle populations of the Fly Cell Atlas. Color is how much",
    "more often a population detects a receptor than the whole atlas does; the printed number is",
    "the detection percentage. Framed: Proc-R, the proctolin receptor. Gray tiles: no enrichment",
    "is defined, because the gene has no whole-atlas background in that file."),
  fca_sensory_np_expression_singlecell = paste(
    "The same for sensory populations by body part, over the neuropeptide machinery and the neuropeptides",
    "themselves. Gray tiles: no enrichment is defined (no whole-atlas background, or no cell in the",
    "population detects the gene)."),
  np_gene_dcv_correlation_combined = paste(
    "One row per cell type in six dataset blocks, ordered within a block by DCV density (soma NP-DCV",
    "density in the soma blocks, axonal DCV density in the ORN block); one",
    "column per gene in family blocks -- the curated neuropeptides, the known machinery, the",
    "machinery-tracking genes and the Arc capsids -- with the columns inside a block ordered by",
    "Ward.D2 linkage on the correlation between genes' expression profiles across cell types; a",
    "block of fewer than three genes keeps the expression ordering. The bracket after each type's",
    "name gives its DCV percentile within its dataset, bold marks DCV-rich types, and an asterisk",
    "marks a label the atlas itself flags as uncertain. The gold-brown dashed rule is the NP-DCV",
    "threshold, drawn where a block has types on both sides of it. Fill is the type's mean",
    "expression as a fold change over that atlas's own mean; gray cells are genes the atlas does",
    "not measure, not a fold change of one. Nothing is drawn beneath the columns. The Spearman",
    "correlation of each gene's type-mean expression with the block's DCV measure, against the",
    "family-wise chance level from 2,000 shuffles of the whole displayed gene set, is reported per",
    "dataset in the accompanying sidecar. No neuropeptide gene clears chance in any of the six",
    "datasets; one machinery-tracking gene, ple, clears it in the mushroom-body block."),
  # conclusion sentence ("The vesicle-rich types are not ...") cut from this lead (review 2026-11-04):
  # it is a Results statement, and the test above already reports it.

  # ---- Circuit vignettes (figure 2) ----------------------------------------------------------
  # Keyed on the computed panel names (sprintf over `ids` in the vignette builder). Each names
  # the focus type(s), what reaches them and what they reach; interpretation is in the Results.
  soma_dcv_vignette_circuit_OL1_aMe4_fafb_draw = paste(
    "aMe4, a cholinergic accessory-medulla type, taking retinal input through Mi15 and aMe10 and",
    "from the extra-retinal eyelet directly, and supplying 21-28% of l-LNv input."),
  soma_dcv_vignette_circuit_OL2_MTe10_fafb_draw = paste(
    "MTe10, taking R8 input via Dm2 and interommatidial bristle input via CB0619, and reaching",
    "neck motor neurons CvN4, 6 and 7 via CB0213 and the descending neurons DNb06 and DNge070."),
  soma_dcv_vignette_circuit_OL3_cM08b_fafb_draw = paste(
    "cM08b, a visual centrifugal neuron taking antennal cold-sensing input via the clock neuron",
    "DN1a and writing back onto the medulla."),
  soma_dcv_vignette_circuit_CB1_CB0823_CB0809_banc_draw = paste(
    "CB0823 and CB0809, taking pharyngeal mechanosensory input from aPhM4/5 and enteric input from",
    "ENS1/2 onto the pharyngeal pump motor neuron MN12D."),
  soma_dcv_vignette_circuit_CB2_CB2506_CB1022_banc_draw = paste(
    "CB2506 and CB1022, receiving the enteric afferents ENS3 and ENS4 and converging with four",
    "further types onto the DH44 neurosecretory cells."),
  soma_dcv_vignette_circuit_CB3_DNg26_banc_draw = paste(
    "DNg26, taking abdominal afferents and splitting its output between the wing steering motor",
    "neurons PS1 and tp2 and, two synapses on, the hugin neurosecretory cells."),
  soma_dcv_vignette_circuit_VNC1_IN17A085_banc_draw = paste(
    "IN17A085, taking 16-30% of its input from the wing proprioceptor SNpp16 and sending 15%",
    "of its output to the tpn wing motor neuron."),
  soma_dcv_vignette_circuit_VNC2_IN09A092_IN09A057_banc_draw = paste(
    "IN09A092 and IN09A057, one synapse from leg proprioceptors and one from the tibia flexors."),
  soma_dcv_vignette_circuit_VNC3_INXXX390_banc_draw = paste(
    "INXXX390, carrying abdominal touch and taste onto the abdominal motor neurons EFFabg29/30/31."),
  soma_dcv_vignette_circuit_legend = paste(
    "Key to the vignettes: node shape gives flow (triangle sensory, circle interneuron, diamond",
    "effector), fill gives DCV density, and a black ring marks the focus type."),

  # ---- Figure 2 (continued) -----------------------------------------------------------------
  soma_dcv_known_peptides_banc = paste(
    # No count here on purpose: it lives in the sidecar and in the Doc as
    # var/known_pep_protein_types_banc, which both refresh. This text does not.
    "Every BANC cell type with protein-level evidence of neuropeptide expression, ordered by",
    "median somatic DCV density. Points are neurons colored by super class; black is median and",
    "IQR, hollow where a type rests on one neuron. Dotted lines are the 50th and 99th percentiles of",
    "all scored neurons (the 75th and 95th are left out: they would crowd their neighbors); gold-brown",
    "dashed is the DCV-rich threshold. Names in bold are DCV-rich types, called on the median over",
    "ALL of a type's scored neurons, not only the evidenced ones drawn -- so a type whose drawn",
    "median sits above the line stays plain when its other members pull the type median below it",
    # Theresa's Doc question (2026-11-01): why LNd and lLN2P are plain. Measured 2026-11-04 on banc.dcv.
    "(LNd and lLN2P: the evidence is for LNd_a and lLN2P_b only, and the pooled types fall below).",
    "Brackets give each type's neuropeptides with protein-level evidence. Right of the vertical rule,",
    "known negatives: C3 and Dm2, optic-lobe types with no neuropeptide detected in type-level",
    "single-cell RNA-seq (Kurmangaliyev et al. 2020; Ozel et al. 2021)."),
  soma_dcv_threshold_separation = paste(
    "Median somatic DCV density per cell type, either side of the DCV-rich threshold (gold-brown",
    "dashed), for types with protein-level neuropeptide evidence (violet) and for all others",
    "(gray). The two brain panels name the same six types (larger black dots) so they read against",
    "each other. BANC uses one CNS-wide threshold, so the same line is drawn on both its panels;",
    "FAFB is a brain volume and has no nerve-cord counterpart. Dotted, the 50th, 75th, 95th and 99th",
    "percentiles of each dataset's scored neurons, bottom to top, named in the nerve-cord panel only (the 75th,",
    "beside the threshold, is not named).",
    # The panel's subtitle is capped at two lines, so the colour key is explained here.
    # Colours checked against the drawn panel 2026-10-24: the above-cut fill and the cut are
    # house_col("accent") (gold-brown), review dots are house_col("ink") / house_col("mark").
    "THE RIGHT-HAND GROUP IS NOT A NEGATIVE CONTROL: it is every cell type with no published",
    "neuropeptide evidence, which for most means nobody has looked. It has no known negatives, so",
    "no ROC is drawn against this comparison; the ROC with real negatives is the human review's",
    "(Figure S1e). The part of that distribution lying ABOVE the cut is filled GOLD-BROWN because",
    "those are the types the threshold CALLS neuropeptidergic -- the prediction, not the error;",
    "read the gray below the line as unlabeled and probably not neuropeptidergic, the gold-brown",
    "above it as unlabeled and probably neuropeptidergic. Small dots, on the FAFB panel only, are",
    "the cell types examined in the human review of Figure S1d: BLACK where the reviewer saw dense",
    "core vesicles in at least half of that type's reviewed somata, Gray otherwise. They are the",
    "paper's only labeled negatives. Each dot is positioned by this panel's own median over ALL",
    "the type's neurons, not by the reviewed subset, so it sits on the distribution it annotates."),
  soma_dcv_density_by_superclass_banc = paste(
    "Somatic DCV density by super class (BANC), one kernel density estimate per class, each",
    "labeled in its own color. Dotted lines are the 1st, 50th, 95th and 99th percentiles of the",
    "whole distribution; gold-brown dashed is the DCV-rich threshold. Glia are the low-DCV control:",
    "their median is under half the neuronal median."),
  soma_dcv_metric_correlation_heatmap = paste(
    # The panel runs no significance test (at n ~ 1e5 every |rho| > 0.007 passes); outlined/bold
    # is |rho| >= 0.1. It plots PER NEURON, while the closing sentence is a cell-TYPE-level rule.
    "Spearman correlation of DCV density with each neuronal metric, PER NEURON. One detector,",
    "read out two ways in each connectome: soma DCV density, and the DCVs outside the soma",
    "(inside a neuropil, so soma, primary neurite and rind are excluded) per micrometer of cable,",
    "on the same neurons. Metrics that scale with size enter per micrometer of cable. Mitochondria",
    "are host-mapped counts per micrometer of cable, and the excess is the residual of log count on",
    "log cable, log caliber and log input and output synapses. In the output-synapse column and the",
    "excess fit, efferent neurons are excluded: their axons leave the dataset, so their own presynapses",
    "are incomplete. Outlined is",
    "|rho| >= 0.1; there is no significance test, because at this n every cell would pass one.",
    "The closing rule is measured ACROSS CELL",
    "TYPES rather than across neurons:",
    # UNDER QUERY: at type level only two shape metrics pass the reproducibility
    # rule, so do not quote numbers against this sentence until that is resolved.
    "no metric reproducing across both connectomes survives partialling out soma volume."),
  # Claim scaled to the evidence: R^2 = 0.45 over 41 aggregated FAFB neuropils supports an
  # ordering, not a per-neuron substitution of the soma model for the cell model.
  cell_dcv_neuropil_direct_vs_soma_imputed_fafb = paste(
    "Per neuropil, direct cell-DCV density against the value inferred by imputing each",
    "presynapse's parent-soma DCV density. The two track each other at the NEUROPIL level in FAFB",
    "(log-log R2 = 0.45, Spearman rho = 0.64 over 41 neuropils), which supports reading the soma",
    "model as a coarse proxy for where cell DCV density is high -- an ORDERING over territories, not an",
    "equivalence. It does not license substituting one for the other at neuron or cell-type",
    "level: this is an aggregate over 41 territories, each pooling thousands of neurons, and no",
    # The panel is FAFB-only and on the thr0.5 neuropil cache: the per-neuropil labels exist only
    # for FAFB's thr0.5 whole-cell detections.
    "per-neuron test is shown. FAFB only, and on the earlier whole-cell detections: the per-neuropil",
    "labeling has not yet been carried to the current whole-cell exports of either connectome."),
  # Figure 1(k) (ASB: "Figure 1k should include VNC neuropils, and use BANC data"). Numbers are
  # left to the sidecar and the legend, which numbers.R feeds, so this text cannot go stale on a re-run.
  cell_dcv_neuropil_direct_vs_soma_imputed_banc = paste(
    # x renamed "parent-soma DCV density" (review 2026-11-04): "estimated" beside y read as an estimate OF y, and
    # the two axes have different units. The asset stem keeps "imputed"; it is an identifier only.
    "Per neuropil, measured whole-cell DCVs per presynapse (y) against parent-soma NP-DCV density (x): the",
    "soma NP-DCV density of each presynapse's parent neuron, averaged over the neuropil's presynapses. The",
    "two axes have different units, so x does not estimate y; the panel tests whether they rank the",
    "neuropils alike. BANC, over brain AND nerve-cord neuropils",
    "(nerve cord in its region color). Neuropil labels for whole-cell detections come from a majority",
    "vote of BANC's labeled presynapses in 4 um cubes, scored on held-out synapses; detections in cubes with",
    "no vote, and every detection of a neuropil scoring below 0.90 (11 here, 9 of them drawn, mostly small",
    "nerve-cord subdivisions), take the synapse table's own mesh labels, including its nearest-mesh",
    "fallback within 5 um (O2 script banc_neuropil_direct_vs_inferred.py). The points far above the fit are",
    "those subdivisions: few presynapses, and most of their detections labeled by the fallback.",
    "Black, the log-log fit with its 95% band; gold-brown dashed, BANC's NP-DCV threshold; dotted, the",
    "50th percentile of BANC scored neurons' soma NP-DCV density (the 99th lies beyond the neuropils' range).",
    "An ORDERING over territories, not an equivalence:",
    "it does not license substituting one model for the other at neuron or cell-type level."),
  # Per cubic micrometre of axon, not per micrometre of cable (that metric carried calibre).
  cell_dcv_sensory_examples_banc = paste(
    "One neuron each of the two most DCV-rich brain afferent types (top two) and nerve-cord",
    "afferent types (bottom two), each with every neuropeptidergic whole-cell DCV detection as a gold dot",
    "on the gray neuron mesh. The neuron is the type's right-side member with the most",
    "synapses, with its presynapses as red dots. Each view has its own scale bar. Right of each: EM of one axonal",
    "bouton, NP-DCV masks on the section gold, and dashed, those on the sections immediately above and below; bar 500 nm."),
  cell_dcv_sensory_peptidergic_types_banc = paste(
    "BANC sensory cell types, brain and nerve cord, ranked by axonal DCV per CUBIC micrometre of axon, the measure sensory",
    "neurons need because their somata lie outside the volume -- per unit VOLUME rather than per",
    "unit cable, because a per-cable count also counts how thick the axon is. Dashed line,",
    "BANC's own cell-DCV threshold, set the same way as the somatic one."),

  # ---- Figure 4 -------------------------------------------------------------------------
  # The DCV overlay was removed from this panel; the density panel shows the detections.
  cell_dcv_example_neuron_fafb = paste(
    "One DCV-rich neuron with its axon and dendrite split and its presynapses and postsynapses",
    "drawn on the arbor. Presynapses fill the axon; the dendrite takes the input. The neuron's",
    "cell-DCV detections are not overlaid here -- the companion density panel shows them."),
  cell_dcv_example_neuron_density_fafb = paste(
    "The same neuron colored by local DCV density -- detections per micrometre of cable in a 2",
    "micrometre geodesic window, so the denominator is cable rather than node count."),
  cell_dcv_extrasynaptic_ecdf_fafb = paste(
    "Cumulative distribution of DCV-to-nearest-own-presynapse distance, whole cell and by",
    "compartment, over the neurons of DCV-rich FAFB cell types.",
    "Efferent neurons (motor, neurosecretory, other efferent) are excluded: their axons leave the dataset,",
    "so their own presynapses are incomplete."),
  cell_dcv_partner_load_fafb = paste(
    "One CONNECTION is one presynaptic neuron, one partner cell type and one compartment, with",
    "at least ten synapses; its statistic is the mean DCV load over those synapses, i.e. total",
    "load normalized by synapse count. Nothing is permuted and no position enters the statistic.",
    "A neuron's partners differ modestly -- a median 1.38-fold spread (p90/p10) in the axon and",
    "1.48-fold in the dendrite -- but by more than the connection's own synapse count would",
    "produce, in 88% of axons and 86% of dendrites. Referenced to each neuron's own median",
    "partner, the 566 partner types with at least twenty connections span -0.58 to +0.36 log2;",
    "the low end is ER2, ER4m, ER4d and EPG, ellipsoid-body ring and compass neurons."),

  # The LEGEND text is number-free; figure_1_supplement() appends the reviewed counts, yes-rates
  # and first-majority bins PARSED from the panel's own _stats.txt, so they cannot drift from the
  # drawn bars. This entry said "THIS REVIEW IS FAFB ONLY ... no equivalent BANC review" and
  # "teal/crimson" after the panel had gained a BANC column and the house accent/grey colours.
  soma_dcv_manual_review_fafb = paste(
    "An independent sparse review of the detector's own output, in both connectomes: one image",
    "per neuron for FAFB and BANC neurons sampled across the whole range of the somatic DCV score",
    "(the BANC sample matched to the FAFB one on cell type and side), judged by eye against a",
    "single question -- does this soma contain dense core vesicles? Bars are the SHARE of the",
    "reviewer's calls in each 5-percentile bin of the score -- each neuron's percentile among all",
    # derived for BOTH facets against the live density (all detections, 10-27 pin), so the two facets are one vintage.
    "scored somata of its own connectome on the current density -- so every bin runs to 100% and the two",
    "samples compare despite their different sizes; gold-brown, dense core vesicles seen; gray,",
    "none; dashed, the first bin in which the reviewer saw them more often than not. Unlike the",
    "ground truth, these neurons were sampled from the detector's output AFTER training and were",
    "never used to fit it, so the panel measures what the score means on the population rather",
    "than the model's fit to its labels."),
  # S1(e). Overrides the panel subtitle, whose last clause ("FAFB only -- there is no equivalent
  # BANC review") went stale when the BANC review landed in (d). n values are appended from the
  # panel's _stats.txt by figure_1_supplement().
  soma_dcv_review_roc_fafb = paste(
    "The one ROC the data supports: somatic DCV density against the reviewer's Yes/No on the FAFB",
    "review in (d). Every other separation in this paper is measured against cell types with NO",
    "published peptide evidence, which means unlabeled, not negative; this curve has real",
    "positives AND real negatives. Gray, per neuron; black, per cell type (types with at least two",
    "reviewed neurons, called positive when at least half were Yes) -- the unit the threshold is",
    "applied at. Open circles mark where the paper's DCV-rich cut falls on each curve (the",
    "larger, per cell type)."),

  soma_dcv_vs_presyn_dcv_fafb = paste(
    # Rewritten 2026-10-24 against the builder: the set is NOT figure 3's placement set and is
    # NOT DCV-rich by construction (panels_soma_vs_presyn_dcv.R header; types fall either side).
    "Somatic vesicle load against presynaptic cargo, one point per FAFB cell type with three or",
    "more neurons that carry a soma DCV score and at least 20 presynapses. x, the type's median",
    "somatic DCV density; y, its median number of whole-cell DCV detections per presynapse (the",
    "cell model's count over the presynapse count, no distance term). Black, the log-log fit;",
    "gold-brown dashed, the DCV-rich threshold; dotted, the 50th and 99th percentiles of FAFB",
    "scored neurons' soma DCV density. Kenyon cells (dark gray) sit above the fit: they",
    "carry more cargo to their presynapses than their somatic load predicts. Efferent neurons are",
    "excluded: their axons leave the dataset, so their own presynapses are incomplete.")
)

# ---- fixed-scale drawing: font size is consistent across pages -------------------------------
# Every panel is a grob of FIXED physical size -- trimmed ink x PANEL_SCALE, in inches -- anchored
# top-left in its cell, GUTTER_L_PT in from the left edge; the tag sits in that gutter, aligned
# with the ink. Cells carry no plot.margin; a row is its tallest ink plus ROW_GAP_PT (rows_in()).
# A panel that does not fit its cell is shrunk, and .save() warns "PANEL SHRUNK" naming it.
GUTTER_L_PT <-  8   # points: left gutter of every cell, which holds the panel letter (8 pt bold)
ROW_GAP_PT  <-  7   # points: blank band below the tallest ink of each row (house gap ~0.1 in)
.FIXED_H <- new.env(parent = emptyenv())       # panel name -> drawn height in inches (fixed-scale panels)
.SCALE_REPORT <- new.env(parent = emptyenv())  # panel name -> what the draw hook measured

# Pixels per inch of an asset as read: a PDF is rasterised at `dens`; a PNG's density is read
# from its header (magick reports it per centimetre). Warn if absent rather than assume 300.
.asset_dpi <- function(p, im, dens) {
  if (grepl("\\.pdf$", p, ignore.case = TRUE)) return(dens)
  d <- suppressWarnings(as.numeric(sub("x.*$", "", magick::image_info(im)$density)))
  if (!length(d) || !is.finite(d) || d <= 0) {
    warning("panel asset ", p, " carries no pixel density -- ASSUMING 300 dpi, so its drawn scale ",
            "is a guess.", call. = FALSE, immediate. = TRUE)
    return(300)
  }
  dpi <- d * 2.54
  if (abs(dpi - 300) < 3) 300 else dpi
}

# A ggplot holding one raster at a fixed size. `w_in = NA` means no type contract: fill the
# cell's width (less the gutter) keeping the aspect -- for artwork and tile groups.
# The size is resolved at draw time by the makeContent method below, which also records the
# drawn scale for .scale_report().
.fixed_plot <- function(im, name, w_in, h_in, scale = PANEL_SCALE) {
  g <- grid::gTree(r = grDevices::as.raster(im), panel_name = name, w_in = w_in, h_in = h_in,
                   scale = scale, cl = "fixed_panel")
  ggplot2::ggplot() + ggplot2::annotation_custom(g) + ggplot2::theme_void() +
    ggplot2::coord_cartesian(clip = "off")
}
.fixed_panel_content <- function(x) {
  gut <- GUTTER_L_PT / 72
  aw <- grid::convertWidth(grid::unit(1, "npc"), "in", valueOnly = TRUE) - gut
  ah <- grid::convertHeight(grid::unit(1, "npc"), "in", valueOnly = TRUE)
  asp_r <- ncol(x$r) / nrow(x$r)
  # x-axis alignment: white space above the ink, set by row_h() (drawn inches; 0 unless aligned)
  pad <- if (is.na(x$w_in)) 0 else get0(x$panel_name, envir = .ALIGN_PAD, ifnotfound = 0)
  if (is.na(x$w_in)) { w <- min(aw, ah * asp_r); h <- w / asp_r; f <- NA_real_ }
  else {
    f <- min(1, aw / x$w_in, (ah - pad) / x$h_in)
    w <- x$w_in * f; h <- x$h_in * f
  }
  assign(x$panel_name, list(want_w = x$w_in, want_h = x$h_in + pad, cell_w = aw, cell_h = ah, f = f,
                            scale = x$scale), envir = .SCALE_REPORT)
  kids <- grid::gList(grid::rasterGrob(
    x$r, x = grid::unit(gut, "in"), y = grid::unit(1, "npc") - grid::unit(pad, "in"),
    width = grid::unit(w, "in"),
    height = grid::unit(h, "in"), just = c("left", "top"), interpolate = TRUE))
  # dataset corner label (Figure 3): drawn over the panel's raster at a corner given
  # as fractions of the drawn panel from its top-left, set per panel by ds_label() in the page function
  dl <- get0(x$panel_name, envir = .DS_LABEL, ifnotfound = NULL)
  if (!is.null(dl)) kids <- grid::gList(kids, grid::textGrob(dl$lab,
    x = grid::unit(gut + w * dl$fx, "in"), y = grid::unit(1, "npc") - grid::unit(pad + h * dl$fy, "in"),
    hjust = dl$hjust, vjust = dl$vjust, gp = grid::gpar(fontsize = DS_LABEL_PT, fontfamily = "Helvetica", col = DS_LABEL_COL)))
  grid::setChildren(x, kids)
}
# dataset corner labels: ds_label(name, "FAFB", "tr") -- corner tr / tl / br / bl, or fx / fy (fractions of the drawn panel
# from its top-left) for a panel whose corners carry ink; nudges in fractions. The label is page furniture, not panel ink.
.DS_LABEL <- new.env()
DS_LABEL_PT <- 6; DS_LABEL_COL <- "grey35"
ds_label <- function(name, lab, corner = "tr", fx = NULL, fy = NULL, hjust = NULL, vjust = NULL) {
  cx <- c(tr = 1, tl = 0, br = 1, bl = 0)[[corner]]; cy <- c(tr = 0, tl = 0, br = 1, bl = 1)[[corner]]
  o <- function(a, b) if (is.null(a)) b else a
  assign(name, list(lab = lab, fx = o(fx, cx), fy = o(fy, cy), hjust = o(hjust, cx), vjust = o(vjust, 1 - cy)),
         envir = .DS_LABEL)
}
registerS3method("makeContent", "fixed_panel", .fixed_panel_content, envir = asNamespace("grid"))

# Print the drawn scale of every fixed-scale panel on the page just rendered and warn for any
# below PANEL_SCALE, or declared at another scale. Called by .save() after the PNG is written.
.scale_report <- function(page) {
  nm <- ls(.SCALE_REPORT)
  if (!length(nm)) return(invisible(NULL))
  r <- do.call(rbind, lapply(nm, function(k) {
    x <- get(k, envir = .SCALE_REPORT)
    data.frame(panel = k, want_w = x$want_w, want_h = x$want_h, cell_w = x$cell_w,
               cell_h = x$cell_h, f = x$f, scale = x$scale, stringsAsFactors = FALSE)
  }))
  printsz <- r[!is.na(r$f) & is.na(r$scale), , drop = FALSE]   # artwork drawn at its print size
  fixed <- r[!is.na(r$f) & !is.na(r$scale), , drop = FALSE]
  message(sprintf("SCALE REPORT %s: %d fixed-scale panel(s); drawn scale %s", page, nrow(fixed),
                  if (nrow(fixed)) sprintf("%.3f-%.3f (contract %.3f)", min(fixed$f * fixed$scale),
                                           max(fixed$f * fixed$scale), PANEL_SCALE) else "n/a"))
  for (i in seq_len(nrow(r))) with(r[i, ], message(
    if (is.na(f)) sprintf("  %-50s fill-width (no type contract)", panel)
    else if (is.na(scale)) sprintf("  %-50s print size x %.3f  ink %.2f x %.2f in  cell %.2f x %.2f in",
                                   panel, f, want_w * f, want_h * f, cell_w, cell_h)
    else sprintf("  %-50s scale %.3f  ink %.2f x %.2f in  cell %.2f x %.2f in", panel,
                 f * scale, want_w * f, want_h * f, cell_w, cell_h)))
  # A declared off-contract scale (panel(scale =)) warns as loudly as a shrink.
  off <- fixed[abs(fixed$scale - PANEL_SCALE) > 1e-6, , drop = FALSE]
  for (i in seq_len(nrow(off))) with(off[i, ], warning(sprintf(
    paste("OFF-CONTRACT SCALE: %s on %s is DECLARED at scale %.3f, not %.3f, so its type draws",
          "%.0f%% of the paper's size. Re-save it at its slot to retire the exception."),
    panel, page, scale, PANEL_SCALE, 100 * scale / PANEL_SCALE), call. = FALSE, immediate. = TRUE))
  short <- rbind(fixed, printsz)
  short <- short[short$f < 0.995, , drop = FALSE]
  short$scale[is.na(short$scale)] <- 1   # print-size artwork: report against 1:1
  for (i in seq_len(nrow(short))) with(short[i, ], warning(sprintf(
    paste("PANEL SHRUNK: %s on %s drew at scale %.3f, not %.3f -- its cell is %.2f x %.2f in and",
          "the panel needs %.2f x %.2f in (short by %.2f in wide, %.2f in tall). Re-save it at",
          "its slot, or give its row/column more room."),
    panel, page, f * scale, scale, cell_w, cell_h, want_w, want_h,
    max(0, want_w - cell_w), max(0, want_h - cell_h)), call. = FALSE, immediate. = TRUE))
  invisible(r)
}

# Load one panel by name and return a fixed-size plot; records its legend entry (.SEQ), aspect
# and declared slot. A missing asset returns a red PANEL MISSING placeholder.
# `contract = FALSE`: the asset has no authored type (hand microscopy), so it fills its cell's width.
panel <- function(name, trim = TRUE, dir = NULL, slot_in = NULL, scale = PANEL_SCALE,
                  text = NULL, border = 0, lettered = TRUE, pad_h_in = NULL, contract = TRUE,
                  align = TRUE) {
  if (is.null(text)) text <- LEGEND[[name]]
  if (!is.null(slot_in)) assign(name, slot_in, envir = .DECL_SLOT)
  .seq_push(name, dir, text = text, lettered = lettered)
  p <- .find_panel(name, dir)
  if (is.na(p)) { assign(name, 1.4, envir = .ASPECT); .missing_push(name)
                  return(placeholder(paste0("panel not found: ", name), kind = "missing")) }
  dens <- 600
  im <- if (grepl("\\.pdf$", p, ignore.case = TRUE))
          magick::image_read_pdf(p, density = dens) else magick::image_read(p)
  im_raw <- im
  if (trim) im <- magick::image_trim(im)
  tw <- as.numeric(magick::image_info(im)$width); th <- as.numeric(magick::image_info(im)$height)
  im <- .white_border(im, border)
  # `pad_h_in` (saved-space inches): pad the trimmed ink with white canvas to a common height so
  # row-mates align. Never a rescale. An ink taller than the target is left alone and warned.
  if (!is.null(pad_h_in)) {
    dpi_h <- .asset_dpi(p, im, dens)
    inf_h <- magick::image_info(im)
    want_h <- round(pad_h_in * dpi_h)
    if (as.numeric(inf_h$height) > want_h)
      warning("panel('", name, "'): trimmed ink is ", round(as.numeric(inf_h$height) / dpi_h, 2),
              " in tall, EXCEEDING pad_h_in = ", pad_h_in, " -- NOT padded, so its row will no ",
              "longer align. Raise pad_h_in (or shrink the panel).", call. = FALSE, immediate. = TRUE)
    else
      im <- magick::image_extent(im, magick::geometry_size_pixels(as.numeric(inf_h$width), want_h,
                                                                  preserve_aspect = FALSE),
                                 gravity = "center", color = "white")
  }
  # Draw the trimmed ink at exactly `scale` x its SAVED size, whatever cell it gets. No slot_in,
  # or contract = FALSE: no type contract, fill the cell width.
  inf <- magick::image_info(im)
  assign(name, as.numeric(inf$width) / as.numeric(inf$height), envir = .ASPECT)
  if (is.null(slot_in) || !contract) return(.fixed_plot(im, name, NA_real_, NA_real_))
  dpi <- .asset_dpi(p, im, dens)
  w_in <- as.numeric(inf$width) / dpi * scale
  h_in <- as.numeric(inf$height) / dpi * scale
  assign(name, h_in, envir = .FIXED_H)
  # where the plot area ends, for row_h()'s x-axis alignment (pad_h_in centres the ink, so it opts out)
  if (align && trim && is.null(pad_h_in))
    .record_axis_geom(name, p, im_raw, tw, th, (as.numeric(inf$width) - tw) / 2, dpi, scale, w_in)
  .fixed_plot(im, name, w_in, h_in, scale)
}

# Record in .AXIS_GEOM how far below the top of its drawn ink a panel's plot area ends (drawn inches).
# Source, in order: the asset's _geom.json sidecar (save_panel(), exact), else the house axis line found in
# the raster (.detect_x_axis). A sidecar saying the plot has no x axis (a render, a schematic) opts it out.
.record_axis_geom <- function(name, p, im_raw, tw, th, bpx, dpi, scale, w_in) {
  a <- as.integer(magick::image_data(im_raw, "rgba"))
  bb <- .ink_bbox(a)
  if (is.null(bb) || abs((bb[["bottom"]] - bb[["top"]]) - th) > 1 || abs((bb[["right"]] - bb[["left"]]) - tw) > 1) {
    message("  ALIGN: ", name, " -- its trim could not be mapped (ink box differs from image_trim) -- left unaligned")
    assign(name, list(src = "unmapped"), envir = .AXIS_GEOM); return(invisible(NULL))
  }
  W <- dim(a)[2]; H <- dim(a)[1]
  g <- .read_panel_geom(p); y <- NA_real_; src <- "none"
  if (!is.null(g)) {
    if (abs(g$w_in * dpi - W) <= 2 && abs(g$h_in * dpi - H) <= 2) {
      if (!isTRUE(g$x_axis)) { assign(name, list(src = "sidecar: no x axis"), envir = .AXIS_GEOM); return(invisible(NULL)) }
      y <- g$bottom * dpi; src <- "sidecar"
    } else
      message(sprintf("  ALIGN: %s -- STALE _geom.json (%.2f x %.2f in; the asset is %.2f x %.2f in), using the raster detector",
                      name, g$w_in, g$h_in, W / dpi, H / dpi))
  }
  if (is.na(y)) { y <- .detect_x_axis(a, dpi); if (!is.na(y)) src <- "detected" }
  assign(name, list(src = if (is.na(y)) (if (is.null(g)) "none" else "stale sidecar, none detected") else src,
                    sidecar = !is.null(g), w_in = w_in,
                    bottom = if (is.na(y)) NULL else (y - bb[["top"]] + bpx) / dpi * scale), envir = .AXIS_GEOM)
  invisible(NULL)
}
# A white margin as a fraction of image width, for tag legibility over dark imagery.
.white_border <- function(im, frac) {
  if (is.null(frac) || !is.finite(frac) || frac <= 0) return(im)
  n <- max(round(as.numeric(magick::image_info(im)$width) * frac), 1)
  magick::image_border(im, color = "white", geometry = paste0(n, "x", n))
}

#' A GROUP of small panels sharing ONE tag letter (e.g. a row of exemplar renderings). Members
#' are composited with magick into one image and drawn as one plot: nesting a patchwork would
#' re-letter the page. Each member is resized to `px` wide; a short row is padded with blank
#' cells, not stretched. Fills its cell's width (no type contract).
#' @param trim trim each member to its own ink before resizing. Set FALSE only when members are
#'   tiles drawn on one shared window AND their ink extents differ (e.g. brains mixed with cords),
#'   otherwise the trim undoes the shared window and the same anatomy draws at different sizes.
panel_group <- function(names, dir = NULL, slot_in = PAGE_W, ncol = 3, name = NULL,
                        lead = NULL, px = 1200, border = 0, trim = TRUE) {
  gname <- if (is.null(name)) paste0(names[[1]], "_group") else name
  ims <- lapply(names, function(nm) {
    p <- .find_panel(nm, dir)
    if (is.na(p)) { message("  NOTE: group member not found: ", nm); return(NULL) }
    # Read a PDF at panel()'s density; image_read() would use 72 dpi.
    im0 <- if (grepl("\\.pdf$", p, ignore.case = TRUE)) magick::image_read_pdf(p, density = 600)
           else magick::image_read(p)
    im1 <- if (trim) magick::image_trim(im0) else im0
    magick::image_resize(im1, magick::geometry_size_pixels(px, NULL, preserve_aspect = TRUE))
  })
  # legend text: the members' own titles and subtitles, in draw order
  bits <- unlist(lapply(names, function(nm) {
    f <- .find_labs(nm, dir); if (is.na(f)) return(NULL)
    d <- utils::read.delim(f, stringsAsFactors = FALSE, colClasses = "character")
    g <- function(k) { v <- d$text[d$field == k]; if (!length(v) || is.na(v) || !nzchar(v)) NULL else v }
    paste(Filter(Negate(is.null), list(g("title"), g("subtitle"))), collapse = ". ")
  }))
  # A curated LEGEND entry wins over lead + member subtitles, as in panel().
  gtext <- LEGEND[[gname]]
  if (is.null(gtext)) gtext <- paste(c(lead, bits), collapse = " ")
  .seq_push(gname, dir, text = gtext)
  ims <- Filter(Negate(is.null), ims)
  # trim = FALSE keeps one scale only if every member was SAVED at one width (the resize is
  # width-driven; differing heights are padded below, which is fine). Warn if widths differ.
  if (!trim && length(ims) > 1) {
    ws <- vapply(ims, function(i) as.numeric(magick::image_info(i)$width), numeric(1))
    if (length(unique(ws)) > 1)
      warning("panel_group('", gname, "'): trim = FALSE keeps one scale across the group only if ",
              "every member was SAVED at one width, and they were not -- ",
              paste(sprintf("%d px x%d", as.integer(names(table(ws))), as.integer(table(ws))),
                    collapse = ", "), ". Those tiles will be drawn at different scales. Re-save ",
              "them at one width; do not paper over it with trim = TRUE.", call. = FALSE)
  }
  if (!length(ims)) { assign(gname, 1.4, envir = .ASPECT)
                      return(placeholder(paste0("no group members found: ", gname), kind = "missing")) }

  rows <- split(ims, ceiling(seq_along(ims) / ncol))
  rows <- lapply(rows, function(r) {
    hs <- vapply(r, function(i) as.numeric(magick::image_info(i)$height), numeric(1))
    h  <- max(hs)
    r  <- lapply(r, function(i) magick::image_extent(
            i, magick::geometry_size_pixels(px, h, preserve_aspect = FALSE),
            gravity = "center", color = "white"))
    # pad a short row to ncol so members keep their size
    if (length(r) < ncol)
      r <- c(r, replicate(ncol - length(r), magick::image_blank(px, h, color = "white"),
                          simplify = FALSE))
    magick::image_append(do.call(c, r))
  })
  im <- .white_border(magick::image_append(do.call(c, rows), stack = TRUE), border)
  inf <- magick::image_info(im)
  assign(gname, as.numeric(inf$width) / as.numeric(inf$height), envir = .ASPECT)
  .fixed_plot(im, gname, NA_real_, NA_real_)   # a tile gallery: fill the cell's width, no type contract
}

# Vector artwork (e.g. an Illustrator export), read at 600 dpi. Fills its cell's width, unless
# `width_in` is given for artwork authored in print inches, which is then drawn at that width.
artwork <- function(path, name = basename(path), text = NULL, width_in = NULL) {
  .seq_push(name, text = text)
  if (!file.exists(path)) { assign(name, 1.4, envir = .ASPECT)
                            return(placeholder(paste0("artwork not found: ", path), kind = "missing")) }
  im <- magick::image_read_pdf(path, density = 600)
  im <- magick::image_trim(im)
  inf <- magick::image_info(im)
  assign(name, as.numeric(inf$width) / as.numeric(inf$height), envir = .ASPECT)
  if (!is.null(width_in)) {
    assign(name, width_in / get(name, envir = .ASPECT), envir = .FIXED_H)
    return(.fixed_plot(im, name, width_in, width_in / get(name, envir = .ASPECT), NA_real_))
  }
  .fixed_plot(im, name, NA_real_, NA_real_)   # vector artwork: fill the cell's width, no type contract
}

#' Aspect of a previously loaded panel. A missing one means row_h() ran BEFORE the panel was
#' created, so warn loudly rather than size the row from the 1.4 fallback.
asp <- function(name) {
  if (exists(name, envir = .ASPECT)) return(get(name, envir = .ASPECT))
  warning("asp(): no aspect recorded for '", name, "' -- falling back to 1.4, which is a ",
          "GUESS and will mis-size its row. The panel must be created with panel()/artwork() ",
          "BEFORE row_h()/rows_in() reads it. Move the panel() call above the `hs <-` line.",
          call. = FALSE, immediate. = TRUE)
  1.4
}
#' Height of a row of panels side by side, given each one's width fraction of PAGE_W.
#' Returned as a fraction of PAGE_W (rows_in() converts to inches).
row_h <- function(names, fracs, align = TRUE) {
  # Record each panel's placed fraction (recycled: callers write row_h(a, 1) too).
  fr <- rep_len(fracs, length(names))
  for (k in seq_along(names)) assign(names[k], fr[k], envir = .PLACED_FR)
  # Row-mates' x axes align: pad each above its ink so the plot-area bottoms coincide.
  .align_row(names, fr, apply = align && !identical(Sys.getenv("DCV_ALIGN_AXES"), "0"))
  # A fixed-scale panel draws at its own height (plus any alignment pad); artwork/tile groups fill the cell width.
  max(mapply(function(n, f) {
    if (exists(n, envir = .FIXED_H))
      (get(n, envir = .FIXED_H) + get0(n, envir = .ALIGN_PAD, ifnotfound = 0)) / PAGE_W
    else (f * PAGE_W - GUTTER_L_PT / 72) / asp(n) / PAGE_W
  }, names, fr))
}

#' Align the x axes of one design row's panels: the panel whose plot area ends lowest
#' below its ink top sets the line; every other measured panel gets that difference as white space above
#' its ink (.ALIGN_PAD). Only panels with a measured plot area take part (EM, renders, schematics do not).
#' Every row is logged for the ALIGN REPORT; `apply = FALSE` logs without padding (the audit's "before").
.align_row <- function(names, fracs, apply = TRUE) {
  rows <- get0("rows", envir = .ALIGN_LOG, ifnotfound = list())
  seen <- unlist(lapply(rows, `[[`, "names"))
  geo <- lapply(names, function(n) get0(n, envir = .AXIS_GEOM, ifnotfound = NULL))
  # a panel too wide for its cell is shrunk at draw time (PANEL SHRUNK), which raises its axis with it
  shrink <- mapply(function(g, f) if (is.null(g$w_in)) 1 else min(1, (f * PAGE_W - GUTTER_L_PT / 72) / g$w_in),
                   geo, rep_len(fracs, length(names)))
  b <- vapply(geo, function(g) if (is.null(g$bottom)) NA_real_ else g$bottom, 0) * shrink
  # a panel already placed in an earlier row spans rows; its axis is not this row's
  span <- names %in% seen
  if (any(span & !is.na(b))) message("  ALIGN: ", paste(names[span & !is.na(b)], collapse = ", "),
                                     " already in an earlier row (spans rows) -- not aligned here")
  ok <- !is.na(b) & !span & vapply(names, exists, TRUE, envir = .FIXED_H)
  pad <- rep(0, length(names))
  if (sum(ok) >= 2) {
    # The deepest axis sets the line. A panel that would need more than ALIGN_MAX_PAD_FRAC of its own height
    # as white space above it is a LAYOUT mismatch (a short plot beside a tall one), not an alignment: it is
    # left where it is and named, and the panels so left are aligned among themselves.
    hk <- vapply(names, function(n) get0(n, envir = .FIXED_H, ifnotfound = Inf), 0)
    grp <- ok; first <- TRUE; skipped <- rep(FALSE, length(names))
    repeat {
      pg <- ifelse(grp, max(b[grp]) - b, 0)
      big <- grp & pg > ALIGN_MAX_PAD_FRAC * hk
      pad[grp & !big] <- pg[grp & !big]
      if (first) skipped <- big
      first <- FALSE
      if (sum(big) < 2) break
      grp <- big
    }
    pad[pad < 0.25 / 72] <- 0                    # under a quarter point: leave the pixels alone
    for (k in which(skipped))
      message(sprintf(paste0("  ALIGN SKIPPED: %s would drop %.2f in (more than %.0f%% of its height) to meet its row's ",
                             "x axis -- a layout fix (re-save at a matching h_main, or re-pair the row)."),
                      names[k], max(b[ok]) - b[k], 100 * ALIGN_MAX_PAD_FRAC))
    if (apply) for (k in which(ok & pad > 0)) {
      assign(names[k], pad[k], envir = .ALIGN_PAD)
      if (pad[k] > 0.3)
        message(sprintf("  ALIGN NOTE: %s drops %.2f in to meet its row's x axis; re-saving it with a taller plot (h_main) would close the gap above it.",
                        names[k], pad[k]))
    }
  }
  # how much taller the row's tallest fixed-scale ink gets (what alignment costs the page)
  hh <- vapply(names, function(n) get0(n, envir = .FIXED_H, ifnotfound = NA_real_), 0)
  grow <- if (all(is.na(hh))) 0 else max(hh + pad, na.rm = TRUE) - max(hh, na.rm = TRUE)
  rows[[length(rows) + 1]] <- list(names = names, bottom = b, ok = ok, pad = if (apply) pad else 0 * pad, grow = grow,
                                   would_pad = pad, skipped = if (exists("skipped", inherits = FALSE)) skipped else ok & FALSE,
                                   src = vapply(geo, function(g) if (is.null(g)) "not loaded" else g$src, ""))
  assign("rows", rows, envir = .ALIGN_LOG)
  invisible(pad)
}

#' Print the ALIGN REPORT for the page just built (after the SCALE REPORT): per row with two or more
#' measured panels, each panel's plot-area bottom below its ink top (pt), its source and its pad. With
#' DCV_ALIGN_LOG=<file>, the rows are also appended there as TSV (the audit; nothing in the repo).
.align_report <- function(page) {
  rows <- get0("rows", envir = .ALIGN_LOG, ifnotfound = list())
  if (!length(rows)) return(invisible(NULL))
  lf <- Sys.getenv("DCV_ALIGN_LOG")
  if (nzchar(lf) && !file.exists(lf))
    cat("page\trow\tpanel\tsrc\tbottom_pt\tpad_pt\twould_pad_pt\tmeasured\tskipped\tgrow_in\n", file = lf)
  n_al <- sum(vapply(rows, function(r) sum(r$ok) >= 2, TRUE))
  message(sprintf("ALIGN REPORT %s: %d row(s) with two or more measured x axes", page, n_al))
  # Neither a sidecar nor an axis line, beside a measured row-mate: expected for EM, renders and schematics (their
  # sidecars, once re-saved, say "no x axis" and silence this); a heatmap or a plot without an axis line is NOT
  # aligned until it is re-saved with save_panel().
  um <- unique(unlist(lapply(rows, function(r) if (any(r$ok)) r$names[r$src %in% c("none", "stale sidecar, none detected")])))
  if (length(um))
    warning(sprintf(paste("ALIGN %s: %d panel(s) beside a measured row-mate have no plot-area geometry (no _geom.json, no",
                          "house axis line in the raster) and are NOT aligned -- fine for images; re-save any with an x",
                          "axis: %s"), page, length(um), paste(um, collapse = ", ")), call. = FALSE, immediate. = TRUE)
  for (i in seq_along(rows)) { r <- rows[[i]]
    if (sum(r$ok) >= 2) {
      sp <- 72 * (max(r$bottom[r$ok]) - min(r$bottom[r$ok]))
      sp2 <- 72 * (max((r$bottom + r$pad)[r$ok]) - min((r$bottom + r$pad)[r$ok]))
      message(sprintf("  row %d: x-axis spread %.1f pt -> %.1f pt (row %s %.2f in)  %s", i, sp, sp2,
                      if (any(r$pad > 0)) "grows" else "would grow", r$grow,
                      paste(sprintf("%s%s", r$names[r$ok], ifelse(r$pad[r$ok] > 0, sprintf(" +%.1fpt", 72 * r$pad[r$ok]),
                                                                ifelse(r$skipped[r$ok], " SKIPPED", ""))), collapse = " | ")))
    }
    if (nzchar(lf)) for (k in seq_along(r$names))
      cat(sprintf("%s\t%d\t%s\t%s\t%s\t%.2f\t%.2f\t%s\t%s\t%.3f\n", page, i, r$names[k], r$src[k],
                  if (is.na(r$bottom[k])) "NA" else sprintf("%.2f", 72 * r$bottom[k]), 72 * r$pad[k],
                  72 * r$would_pad[k], r$ok[k], r$skipped[k], r$grow), file = lf, append = TRUE)
  }
  invisible(rows)
}

# ---- layout checks -----------------------------------------------------------
#' Check a page's design string against its plot count and row heights before composing.
#' patchwork fills design areas in sorted-letter order, so a missing or duplicated plot does not
#' error -- it silently shifts every later panel into the wrong slot.
.check_design <- function(design, n_plots, what = "figure", heights = NULL) {
  areas <- sort(unique(strsplit(gsub("[^A-Za-z]", "", design), "")[[1]]))
  if (length(areas) != n_plots)
    stop(sprintf("%s: design declares %d areas (%s) but %d plots were supplied. patchwork would ",
                 what, length(areas), paste(areas, collapse = ""), n_plots),
         "assign them by sorted letter and silently put panels in the wrong slots.")

  # Also check rows against heights: patchwork takes `heights` positionally and ignores a surplus,
  # so a removed panel's leftover row_h() entry silently pads the page. `hs` is read from the
  # caller by convention; pass `heights =` explicitly on a builder that writes two pages.
  hs <- if (!is.null(heights)) heights else get0("hs", envir = parent.frame(), ifnotfound = NULL)
  n_rows <- length(Filter(nzchar, trimws(strsplit(design, "\n")[[1]])))
  if (!is.null(hs) && length(hs) != n_rows)
    stop(sprintf("%s: design has %d row(s) but %d height(s) were supplied. patchwork matches ",
                 what, n_rows, length(hs)),
         "heights to rows positionally and drops the surplus without warning -- delete the ",
         "row_h() entry for the panel you removed.")
  invisible(TRUE)
}

#' Count the plots a page ACTUALLY composes against the areas its design declares.
#' .check_design() only checks the count the author asserts, so a composition short by one plot
#' passes it and the page silently loses a panel. This counts the composed object itself
#' (patchwork keeps the first plot outside $patches$plots, hence + 1). A static regex cannot do
#' this: pages compose with `A + B`, indexed lists and Reduce(`+`, ...).
#'
#' @param fig the composed patchwork, after `+ plot_layout(...)`
#' @param design the same design string handed to plot_layout
#' @param what the figure name, for the message
.check_composition <- function(fig, design, what = "figure") {
  areas <- sort(unique(strsplit(gsub("[^A-Za-z]", "", design), "")[[1]]))
  n <- tryCatch(length(fig$patches$plots) + 1L, error = function(e) NA_integer_)
  if (is.na(n)) {
    warning(what, ": .check_composition could not count the plots in this object -- ",
            "patchwork's internals may have changed. Not failing the build on that.",
            call. = FALSE, immediate. = TRUE)
    return(invisible(NA))
  }
  if (n != length(areas))
    stop(sprintf("%s: the design declares %d area(s) (%s) but the composition supplies %d plot(s). ",
                 what, length(areas), paste(areas, collapse = ""), n),
         "patchwork fills areas in sorted-letter order, so the surplus areas stay EMPTY and ",
         "every plot after a gap lands in the wrong slot -- silently. Add the missing plot to the ",
         "composition, or delete its design row AND its row_h() entry.")
  invisible(TRUE)
}

#' Check legend letters against drawn letters. .SEQ (which letters figure_N.txt) records panel()
#' CALL order; patchwork tags in the order plots are ADDED. If they differ every legend letter
#' names the wrong panel, silently.
#' `stubs`: the panel names in the order they are handed to plot_layout().
.check_tag_order <- function(stubs, what = "figure") {
  items <- get0("items", envir = .SEQ, ifnotfound = NULL)
  # A placeholder has no name but still consumes a letter, so keep it as a sentinel.
  seq_names <- if (is.null(items)) NULL else
    vapply(items, function(x) if (is.null(x$name)) "(placeholder)" else as.character(x$name),
           character(1))
  if (is.null(seq_names) || !length(seq_names)) {
    warning(what, ": .check_tag_order could not read .SEQ, so legend-vs-drawn letter agreement ",
            "was NOT verified. Do not assume the letters are right.", call. = FALSE)
    return(invisible(FALSE))
  }
  called <- as.character(seq_names)
  drawn  <- as.character(stubs)
  n <- min(length(called), length(drawn))
  bad <- which(called[seq_len(n)] != drawn[seq_len(n)])
  if (length(bad))
    stop(sprintf("%s: LEGEND LETTERS WOULD NOT MATCH THE PAGE. panel() was called in the order [%s] ",
                 what, paste(called[seq_len(n)], collapse = ", ")),
         sprintf("but plots are drawn in the order [%s]; positions %s differ. ",
                 paste(drawn[seq_len(n)], collapse = ", "), paste(bad, collapse = ", ")),
         "figure_N.txt letters come from the CALL order and patchwork tags from the DRAW order, ",
         "so they must be identical. Reorder the panel() calls, not just the layout line.")
  invisible(TRUE)
}

# Row height fractions -> inches, plus the row gap. Uses PAGE_W, never a literal page width.
rows_in <- function(hs) pmax(PAGE_W * hs + ROW_GAP_PT / 72, 0.05)

#' An explicit, legible placeholder.
#' kind = "other_authors"  panel is out of our scope (IHC / genetics / scRNAseq)
#' kind = "todo"           we could make it but have not
#' kind = "missing"        expected panel file is absent
placeholder <- function(text, kind = c("todo","other_authors","missing"), sub = NULL, record = TRUE) {
  kind <- match.arg(kind)
  if (record && kind != "missing") .seq_push(NULL, text = text)
  cols <- c(todo = "#2a5f75", other_authors = "#7A7A7A", missing = "#FC1707")
  tag  <- c(todo = "TO BUILD", other_authors = "OTHER AUTHORS", missing = "PANEL MISSING")
  lab <- paste0(tag[[kind]], "\n\n", paste(strwrap(text, 34), collapse = "\n"))
  if (!is.null(sub)) lab <- paste0(lab, "\n\n", paste(strwrap(sub, 38), collapse = "\n"))
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
             fill = "grey97", colour = cols[[kind]], linewidth = 0.5, linetype = "dashed") +
    annotate("text", x = 0.5, y = 0.5, label = lab, size = 2.9,
             colour = cols[[kind]], lineheight = 1.15) +
    coord_cartesian(xlim = c(0,1), ylim = c(0,1), expand = FALSE) +
    theme_void()
}

# Write the draft legend figure_N.txt: a header, the lead, then one entry per panel in tag
# order -- the LEGEND entry, else the panel's .labs.tsv title + subtitle + caption.
.legend <- function(n, title, lead, dirname, basename = paste0("figure_", n),
                    panels = NULL, parent = NULL) {
  items <- get0("items", envir = .SEQ, ifnotfound = list())
  # `panels` selects and ORDERS the accumulated .SEQ items for builders that save more than one
  # page (.SEQ accumulates in call order and cannot match either page on its own).
  if (!is.null(panels)) {
    nm   <- vapply(items, function(z) if (is.null(z$name)) NA_character_ else as.character(z$name),
                   character(1))
    idx  <- match(panels, nm)
    miss <- panels[is.na(idx)]
    if (length(miss))
      warning(basename, ": .legend(panels=) names ", length(miss), " panel(s) never passed to ",
              "panel(): ", paste(miss, collapse = ", "), ". They are DROPPED from the legend, ",
              "so the page will describe fewer panels than it draws.", call. = FALSE)
    items <- items[stats::na.omit(idx)]
  }
  ls <- character()
  k <- 0L                       # letters advance only for panels the PAGE letters
  for (i in seq_along(items)) {
    it <- items[[i]]
    lettered <- is.null(it$lettered) || isTRUE(it$lettered)
    if (lettered) k <- k + 1L
    # An unlettered entry (e.g. a key strip) gets no "(x) " prefix but keeps its text.
    pre <- if (lettered) sprintf("(%s) ", letters[k]) else ""
    if (!is.null(it$text)) { ls <- c(ls, paste0(pre, it$text)); next }
    f <- .find_labs(it$name, it$dir)
    if (is.na(f)) { ls <- c(ls, sprintf("%s[%s -- no .labs.tsv; rebuild via save_panel()]", pre, it$name)); next }
    d <- utils::read.delim(f, stringsAsFactors = FALSE, colClasses = "character")
    g <- function(k) { v <- d$text[d$field == k]; if (!length(v) || is.na(v) || !nzchar(v)) NULL else v }
    # Add a full stop between title and subtitle unless the fragment already ends in punctuation.
    dot <- function(v) if (is.null(v) || grepl("[.!?:]$", trimws(v))) v else paste0(trimws(v), ".")
    ls <- c(ls, paste0(pre, paste(Filter(Negate(is.null),
                                         lapply(list(g("title"), g("subtitle"), g("caption")), dot)),
                                  collapse = " ")))
  }
  out <- file.path(dirname, paste0(basename, ".txt"))
  # Cell Press header: "Figure S5. <Title>. Related to Figure 2." for a supplement (number taken
  # from the output filename), "Figure 2. <Title>." for a main figure.
  is_supp <- grepl("^figure_S\\d+$", basename) || grepl("^supplement-\\d+$", basename)
  head_id <- if (grepl("^figure_S\\d+$", basename))
    sprintf("Figure %s", sub("^figure_", "", basename))
  else if (grepl("^supplement-\\d+$", basename))
    sprintf("Figure S%s", sub("^supplement-", "", basename))
  else sprintf("Figure %s", n)
  # Parent figure for "Related to Figure N": pass `parent` explicitly, because a supplement's
  # directory is storage and need not match its parent figure. Falls back to the directory name.
  parent <- if (!is.null(parent)) as.character(parent)
            else sub("^figure_", "", basename(dirname))
  title  <- sub("\\.\\s*$", "", title)   # one full stop, ours
  stop_  <- if (grepl("[?!]$", title)) "" else "."   # "...SIFa?" needs no second stop
  header <- if (is_supp) sprintf("%s%s %s%s Related to Figure %s.", head_id, ".", title, stop_, parent)
            else sprintf("%s. %s%s", head_id, title, stop_)
  writeLines(c(header, "", strwrap(lead, 96), "",
               unlist(lapply(ls, function(x) c(strwrap(x, 96), ""))),
               "-- draft legend, auto-collected from panel titles/subtitles by assemble_manuscript.R --"),
             out)
  message("wrote ", out)
}
.find_labs <- function(name, dir = NULL) {
  if (is.null(name)) return(NA_character_)
  if (!is.null(dir)) {
    p <- file.path(FIGROOT, dir, "links", paste0(name, ".labs.tsv"))
    if (file.exists(p)) return(p)
  }
  h <- Sys.glob(file.path(FIGROOT, "*", "links", paste0(name, ".labs.tsv")))
  if (length(h)) h[order(file.mtime(h), decreasing = TRUE)][1] else NA_character_
}

# Write a page as PNG + PDF, its scale report, its manifest and its legend .txt.
# `n` ("2", "1_supplement_rule") picks the directory: figures/figure_<n before "_supplement">/.
# `file` overrides the filename; refuses to write a page with missing panels.
.save <- function(fig, n, w, h, title = NULL, lead = NULL, file = NULL, panels = NULL,
                  parent = NULL) {
  d <- file.path(FIGROOT, paste0("figure_", sub("_supplement.*$", "", n)))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  # Neuron style (ASB, 2026-08-21): builders pass file = "supplement-6", written as figure_S6.
  .neuron_name <- function(x)
    # `\\d+[a-z]?` so a multi-page supplement (supplement-17b) is renamed too.
    if (grepl("^supplement-\\d+[a-z]?$", x)) sub("^supplement-", "figure_S", x) else x
  f <- file.path(d, if (is.null(file)) sprintf("figure_%s", n) else .neuron_name(file))
  # A page with a missing panel is NOT written (it would be a sheet of red boxes); stop and name
  # them so the last good page survives. Override for a deliberate draft: DCV_ALLOW_MISSING_PANELS=1.
  .miss <- get0("names", envir = .MISSING, ifnotfound = character())
  if (length(.miss) && !nzchar(Sys.getenv("DCV_ALLOW_MISSING_PANELS"))) {
    stop(sprintf(paste("%s NOT WRITTEN: %d panel(s) could not be found, so the page would be",
                       "a sheet of PANEL MISSING boxes -- %s.\n  Build those panels first (their",
                       "PNGs are gitignored, so a fresh checkout has only the PDFs, which",
                       ".find_panel() now reads too -- if it still cannot find them, the asset",
                       "does not exist here at all).\n  To write the page anyway, deliberately:",
                       "DCV_ALLOW_MISSING_PANELS=1"),
                 basename(f), length(.miss), paste(unique(.miss), collapse = ", ")),
         call. = FALSE)
  }
  # Atomic writes (theme.R's .ggsave_atomic) so a killed write leaves the previous page intact.
  rm(list = ls(.SCALE_REPORT), envir = .SCALE_REPORT)
  .ggsave_atomic(paste0(f, ".png"), fig, width = w, height = h, dpi = 200, bg = "white", limitsize = FALSE)
  .scale_report(basename(f))
  .align_report(basename(f))
  .ggsave_atomic(paste0(f, ".pdf"), fig, width = w, height = h, device = cairo_pdf, bg = "white", limitsize = FALSE)
  # A page can be written as zero bytes and still report success; check the sizes.
  for (.ext in c(".png", ".pdf")) .check_asset_size(paste0(f, .ext))
  .write_page_manifest(f)
  # An over-budget page is still written, but warned (0.01 in tolerance for rounding).
  if (w > PAGE_W + 0.01 || h > PAGE_H_MAX + 0.01)
    warning("PAGE OVER BUDGET: ", basename(f), " is ", round(w, 2), " x ", round(h, 2),
            " in, against the ", PAGE_W, " x ", PAGE_H_MAX, " in Cell Press page limit.",
            call. = FALSE, immediate. = TRUE)
  # Also warn when a page has under 0.05 in (about one 7 pt line) of headroom under the cap.
  if (h <= PAGE_H_MAX + 0.01 && (PAGE_H_MAX - h) < 0.05)
    warning("NO PAGE HEADROOM: ", basename(f), " is ", round(h, 3), " in against the ",
            PAGE_H_MAX, " in cap -- ", sprintf("%.3f", max(0, PAGE_H_MAX - h)),
            " in spare. It is INSIDE the budget, but the next panel that grows will push it out.",
            call. = FALSE, immediate. = TRUE)
  message("wrote ", f, ".png / .pdf   (", w, " x ", round(h, 2), " in",
          if (h <= PAGE_H_MAX + 0.01) sprintf(", %.2f in under budget", max(0, PAGE_H_MAX - h)) else "", ")")
  if (!is.null(title)) .legend(n, title, lead, d, basename(f), panels = panels, parent = parent)
  else {
    # No `title`: figure_N.txt is not rewritten, so an existing one may describe an old layout.
    .txtf <- file.path(FIGROOT, paste0("figure_", sub("_.*", "", n)),
                       paste0(if (is.null(file)) paste0("figure_", n) else file, ".txt"))
    if (file.exists(.txtf))
      warning("`", basename(.txtf), "` was NOT regenerated (no `title` passed to .save), so it ",
              "still describes whatever layout it was written for. Pass title= and lead= to ",
              "keep the legend with the figure.")
  }
}

# Lower-case panel tags only; title and legend live in figure_N.txt.
.annot <- function() plot_annotation(tag_levels = "a")   # lower case panel letters
# .tags(): style the tags, warning if the patchwork has no tag_levels (it would render unlettered).
.tags <- function(fig) {
  ann <- if (inherits(fig, "patchwork")) fig$patches$annotation else NULL
  if (is.null(ann) || is.null(ann$tag_levels))
    warning("this figure has NO tag_levels, so it will render without panel letters. ",
            "Add `+ .annot()` to the assembly expression.")
  .tags_style(fig)
}
# No plot.margin, so each cell is exactly its share of the page; the 8 pt bold tag sits at the
# cell's top-left, in the gutter .fixed_plot() leaves (8 pt matches the python-assembled pages).
.tags_style <- function(fig) fig &
  theme(plot.tag = element_text(face = "bold", size = 8, hjust = 0, vjust = 1),
        plot.tag.position = c(0, 1), plot.tag.location = "plot",
        plot.margin = margin(0, 0, 0, 0))

# =============================================================================
# FIGURE S1 -- ground truth, human review, complementary detection maps, dense-core check
figure_1_supplement <- function() {
  .seq_reset()
  # Dataset corner labels (co-author review 2026-11-25, Meet Zandawala: "add label for the dataset for the two brains"), the
  # Figure 3 convention (ds_label, page furniture): (a) FAFB, (b) BANC, and the BANC-only dense-core CDF (g) inside its empty
  # top-left, clear of the y axis.
  rm(list = ls(.DS_LABEL), envir = .DS_LABEL)
  ds_label("gt_soma_locations_fafb", "FAFB", "tr")
  ds_label("gt_soma_locations_banc", "BANC", "tr")
  ds_label("soma_dcv_dense_core_banc", "BANC", fx = 0.16, fy = 0.01, hjust = 0, vjust = 1)
  # Current letters, by asset:
  #   a gt_soma_locations_fafb (4/12) · b gt_soma_locations_banc (8/12: two facets, so each is
  #     drawn to the same scale as a) · c gt_class_breakdown · d soma_dcv_manual_review_fafb
  #   e soma_dcv_review_roc_fafb · f soma_dcv_em_overview_combined (overview EM of whole cell bodies, boxed
  #   high-power views and terminal fields) · g, h the dense-core check
  # The three detection maps (cell_dcv_vesicle_map_fafb_side, soma_dcv_vesicle_map_fafb_side,
  #   soma_dcv_vesicle_map_banc_side) are not on this page; their assets and builders stay, unplaced.
  # model_metrics is deliberately absent: its values have no surviving provenance.
  A <- panel("gt_soma_locations_fafb",            dir = "figure_1", slot_in = 4 / 12 * PAGE_W)
  B <- panel("gt_soma_locations_banc",            dir = "figure_1", slot_in = 8 / 12 * PAGE_W)
  C <- panel("gt_class_breakdown",                dir = "figure_1", slot_in = 6 / 12 * PAGE_W)
  # (d, e) numbers are PARSED from the two panels' own stats sidecars, never typed, so the
  # legend cannot disagree with the drawn bars and curves. A failed parse WARNS and leaves the
  # number-free LEGEND entry alone rather than printing a stale figure.
  .s1_stats <- function(stem) {
    f <- file.path(FIGROOT, "figure_1", "links", paste0(stem, "_stats.txt"))
    if (file.exists(f)) readLines(f, warn = FALSE) else character(0)
  }
  .s1_get <- function(lines, p) { h <- grep(p, lines, value = TRUE); if (length(h)) sub(p, "\\1", h[1]) else NA_character_ }
  .rv <- .s1_stats("soma_dcv_manual_review_fafb")
  .rv_line <- function(ds) .s1_get(.rv, sprintf("^\\s*%s: ([0-9,]+ reviewed, DCVs present in [0-9,]+ \\([0-9.]+%%\\))\\.$", ds))
  .rv_bin  <- function(ds) {
    i <- grep(sprintf("^\\s*%s: ", ds), .rv)
    if (!length(i) || i[1] + 1 > length(.rv)) return(NA_character_)
    .s1_get(.rv[i[1] + 1], "^.*exceeds 'no': ([0-9]+-[0-9]+) .*$")
  }
  .rv_vals <- c(.rv_line("FAFB"), .rv_bin("FAFB"), .rv_line("BANC"), .rv_bin("BANC"))
  d_text <- LEGEND[["soma_dcv_manual_review_fafb"]]
  if (anyNA(.rv_vals)) {
    warning("figure_1_supplement: could not parse soma_dcv_manual_review_fafb_stats.txt -- S1(d) ",
            "legend falls back FROM the parsed counts TO the number-free LEGEND entry.", call. = FALSE)
  } else {
    d_text <- paste0(d_text, sprintf(paste(" FAFB: %s; first majority-yes bin, the %s percentile.",
                                           "BANC: %s; first majority-yes bin, the %s percentile."),
                                     .rv_vals[1], .rv_vals[2], .rv_vals[3], .rv_vals[4]))
  }
  .roc <- .s1_stats("soma_dcv_review_roc_fafb")
  .roc_n <- c(.s1_get(.roc, "^Per NEURON: n = ([0-9,]+) .*$"),
              .s1_get(.roc, "^Per CELL TYPE .*: n = ([0-9,]+) .*$"))
  e_text <- LEGEND[["soma_dcv_review_roc_fafb"]]
  if (anyNA(.roc_n)) {
    warning("figure_1_supplement: could not parse soma_dcv_review_roc_fafb_stats.txt -- S1(e) ",
            "legend falls back FROM the parsed n TO the number-free LEGEND entry.", call. = FALSE)
  } else {
    e_text <- paste0(e_text, sprintf(" n = %s neurons and %s cell types.", .roc_n[1], .roc_n[2]))
  }
  D <- panel("soma_dcv_manual_review_fafb",       dir = "figure_1", slot_in = 3 / 12 * PAGE_W, text = d_text)
  E <- panel("soma_dcv_review_roc_fafb",          dir = "figure_1", slot_in = 3 / 12 * PAGE_W, text = e_text)
  H <- panel("soma_dcv_em_overview_combined",     dir = "figure_1", slot_in = PAGE_W)
  L_<- panel("soma_dcv_dense_core_banc",          dir = "figure_1", slot_in = PAGE_W / 2)
  M_<- panel("soma_dcv_dense_core_by_percentile_combined", dir = "figure_1", slot_in = PAGE_W / 2)
  design <- "
AAAAAAAABBBBBBBBBBBBBBBB
CCCCCCCCCCCCDDDDDDEEEEEE
FFFFFFFFFFFFFFFFFFFFFFFF
GGGGGGGGGGGGHHHHHHHHHHHH
"
  hs <- rows_in(c(row_h(c("gt_soma_locations_fafb", "gt_soma_locations_banc"), c(4, 8) / 12),
                  row_h(c("gt_class_breakdown", "soma_dcv_manual_review_fafb",
                          "soma_dcv_review_roc_fafb"), c(6, 3, 3) / 12), # aligned: (c) saved at h_main 2.54 so its axis meets (d)'s
                                                                          # and the pad is small
                  row_h("soma_dcv_em_overview_combined", 1),
                  row_h(c("soma_dcv_dense_core_banc",
                          "soma_dcv_dense_core_by_percentile_combined"), c(6, 6) / 12)))
  plots <- list(A, B, C, D, E, H, L_, M_)
  .check_design(design, length(plots), "figure_1_supplement", heights = hs)
  fig <- Reduce(`+`, plots) +
    plot_layout(design = design, heights = hs) +
    .annot()
  .check_composition(fig, design, "figure_1_supplement")
  .save(.tags(fig), "1_supplement", PAGE_W, sum(hs), file = "supplement-1",
        title = "Ground truth for the somatic DCV detector, its human review, DCV clusters in the EM, and the dense-core check",
        lead = paste("(a-c) Where the somatic detector's training data came from and which classes",
                     # 999 of the 1,000 sampled FAFB somata carry a
                     # score and a call (soma_dcv_manual_review_fafb_stats.txt). The BANC sample is
                     # matched on (cell type, side): R/process/build_banc_review_sample.R header.
                     "it covers. (d, e) A human reviewer's verdict on 999 FAFB somata (of 1,000 sampled)",
                     "and a BANC sample matched to them on cell type and side, by DCV percentile, and",
                     "the ROC the FAFB review implies.",
                     "(f) DCV clusters in raw EM, one section per image. Top, a whole cell body of four DCV-rich cell",
                     "types (insulin-producing cell, DGI and DH44 neurosecretory cell in FAFB; EN27X010 in BANC), 18 µm",
                     "across; white box, the region shown at high power beneath (2.4 µm across). Bottom, DCV-packed",
                     "varicosities of DGI in the neuropil, at its densest clusters of detections away from the cell body;",
                     "cards give the distance. Neurohemal release sites lie outside both volumes. Scale bars, 2 µm and",
                     "500 nm.",
                     "Soma volume in both connectomes, against somatic DCV density, is Figure S5b. (g, h) Whether",
                     "the detections are dense-cored: their lumen against the cytoplasm around",
                     "them (dotted, 0.5: no darker than cytoplasm), and the core against its surround across DCV",
                     "percentile."))
}

# =============================================================================
figure_1 <- function() {
  .seq_reset()
  # (a) is authored in print inches (composite_schematic.R, CAN_W = 2.45), so drawn at that width.
  A <- artwork(file.path(FIGROOT, "figure_1", "schematic.pdf"), "figure_1_schematic", width_in = 2.45,
               text = paste("Neuropeptides are transcribed, processed through the rough endoplasmic reticulum",
                            "and Golgi, and packaged into dense core vesicles in the SOMA, then transported",
                            "down the axon to release sites. Small clear-core vesicles, by",
                            "contrast, are loaded at the presynapse. This is why the soma is the right place",
                            "to look for evidence of neuropeptidergic identity. APDN3 shown, with soma and axon zooms: amber,",
                            "DCV detections; red, presynapses; black, nucleus."))
  # Current letters, by asset (letters are positions; the asset is the identifier):
  #   a figure_1_schematic · b pipeline_schematic · c cell_dcv_vesicle_map_banc (replaced
  #   soma_dcv_vesicle_map_banc_cns, ASB 2026-11-04; that asset is kept as (d)'s BANC twin, no page)
  #   d soma_dcv_vesicle_map_fafb · e cell_dcv_vesicle_map_fafb · f soma_dcv_em_exemplars_fafb
  #   g cell_dcv_em_exemplars_presyn_fafb · h-k the four scatters · l cell_dcv_triage_map_banc (+ unlettered
  #   cell_dcv_triage_size_banc at its right) · m cell_dcv_triage_test_banc
  # Figure 1-2 re-organisation (ASB 2026-11-28): the old (l) soma_dcv_known_peptides_banc,
  # (m) soma_dcv_threshold_separation and (n) soma_dcv_density_by_superclass_banc moved to Figure 2 (built on O2 by
  # dcv-laptop1); the old Figure 2 (a, b), the triage map and the test of its calls, follow (k) here. One page only
  # (ASB: no two-page figures).
  # Re-arrangement records: manuscript/figure_rearrange_2026-10-*.md.
  B <- panel("pipeline_schematic",              dir = "figure_1", slot_in = 60 / 144 * PAGE_W)   # its cell (was 9/24, under-filled)
  # (c-e) build_figure1_maps(). (d, e) one window at one saved width, so one scale, side by side under (b).
  # ASB 2026-11-09: (d, e) as large as the band allows (4.5/24 -> 5/24 each), (c) 6/24 -> 5/24 to pay for it, and (b) lowered
  # onto (d, e) (white space above it, set after the row heights below). ASB 2026-11-19: (c) slightly larger with nothing
  # else smaller: re-saved for its full cell (FIG1_BANC_MAP_SLOT, was 1.30 in), 1.16 x 1.88 -> 1.29 x 2.05 in drawn, still
  # inside the band (a) sets, so no row height moves.
  # (c) is saved 6 pt short of this cell (FIG1_BANC_MAP_SLOT, co-author review 2026-11-25) so its key stops inside the page edge.
  D <- panel("cell_dcv_vesicle_map_banc",       dir = "figure_1", slot_in = 30 / 144 * PAGE_W)
  E <- panel("soma_dcv_vesicle_map_fafb",       dir = "figure_1", slot_in = 5 / 24 * PAGE_W)
  F_<- panel("cell_dcv_vesicle_map_fafb",       dir = "figure_1", slot_in = 5 / 24 * PAGE_W)
  # (f, g) EM strips, still SAVED for an 8/24 slot (their producers need O2's EM volumes), so each
  # draws at PANEL_SCALE in a 12/24 cell with white space to its right.
  EMs <- panel("soma_dcv_em_exemplars_fafb",        dir = "figure_1", slot_in = 12 / 24 * PAGE_W)
  EMp <- panel("cell_dcv_em_exemplars_presyn_fafb", dir = "figure_1", slot_in = 12 / 24 * PAGE_W)
  # (h-k) saved at .hx_w() of their cells, i.e. the cell less the 8 pt letter gutter. ASB 2026-11-09: "h slightly
  # wider, m slightly thinner" -- (h) 6/24 -> 7/24 (its data box widens, panels_soma_dcv_validation.R LR_BOX_W) and
  # (i-k) 6/24 -> 17/72 each; (m) 14/24 -> 13/24 and (n) 10/24 -> 11/24. Hence the 144-column grid below.
  f1_row4 <- 17 / 72 * PAGE_W
  f1_h <- 7 / 24 * PAGE_W
  G <- panel("soma_dcv_lr_hemisphere_combined", dir = "figure_1", slot_in = f1_h)
  H <- panel("soma_dcv_fafb_vs_banc_overlay",   dir = "figure_1", slot_in = f1_row4)
  I_<- panel("soma_dcv_vs_presyn_dcv_fafb",     dir = "figure_1", slot_in = f1_row4)
  # (k) is BANC, brain and nerve cord (ASB 2026-11-02). Until O2's table lands the BANC asset does not exist,
  # so the page falls back to the FAFB twin -- LOUDLY, so the fallback cannot pass for the intended page.
  J_name <- "cell_dcv_neuropil_direct_vs_soma_imputed_banc"
  if (!file.exists(file.path("figures", "figure_1", "links", paste0(J_name, "_main.pdf")))) {
    warning("figure_1: ", J_name, " not built yet (O2 script banc_neuropil_direct_vs_inferred.py) -- (k) FALLS ",
            "BACK to the FAFB brain-only panel. The page is NOT the one ASB asked for (2026-11-02).", call. = FALSE)
    J_name <- "cell_dcv_neuropil_direct_vs_soma_imputed_fafb"
  }
  J_<- panel(J_name, dir = "figure_1", slot_in = f1_row4)
  # (l, m) the triage panels, rendered on O2 (O2 script fig2_step3/panels.py, dcv-laptop1) and read from figure_2/links.
  # Slots: (l) 102/144 of PAGE_W with the size density (unlettered) in 42/144; (m) the full width, re-saved compact
  # (10.56 x 3.25 in, top and bottom five metric classes; the full test is S2) so the page fits 9.0 in.
  TM <- panel("cell_dcv_triage_map_banc",  dir = "figure_2", slot_in = 102 / 144 * PAGE_W)
  TS <- panel("cell_dcv_triage_size_banc", dir = "figure_2", slot_in = 42 / 144 * PAGE_W, lettered = FALSE)
  TT <- panel("cell_dcv_triage_test_banc", dir = "figure_2", slot_in = PAGE_W)
  # No "." cells (patchwork misassigns plots when a design contains one). 144 columns so (d, e) split (b)'s 9/24 evenly and (h) | (i-k) can be
  # 7/24 | 3 x 17/72. The first band is two grid rows: a and c span them; b sits above the two FAFB maps d and e. (a) is
  # drawn 2.45 in wide, which a 9/24 cell holds with its gutter. Each row is written as (area, columns of 144).
  f1_row <- function(...) { a <- c(...); paste(strrep(names(a), a), collapse = "") }
  design <- paste0("\n", paste(c(
    f1_row(A = 54, B = 60, C = 30),
    f1_row(A = 54, D = 30, E = 30, C = 30),
    f1_row(F = 72, G = 72),
    f1_row(H = 42, I = 34, J = 34, K = 34),
    f1_row(L = 102, M = 42),
    f1_row(N = 144)), collapse = "\n"), "\n")
  stopifnot(all(nchar(Filter(nzchar, strsplit(design, "\n")[[1]])) == 144))
  # The band's two rows together must reach the taller of the schematic and the tall map.
  gap_fr <- ROW_GAP_PT / 72 / PAGE_W
  hBand <- max(row_h("figure_1_schematic", 9 / 24), row_h("cell_dcv_vesicle_map_banc", 30 / 144))
  hDE <- row_h(c("soma_dcv_vesicle_map_fafb", "cell_dcv_vesicle_map_fafb"), c(5, 5) / 24)
  hB <- row_h("pipeline_schematic", 60 / 144)
  hB_row <- max(hB, hBand - hDE - gap_fr)
  # (b) sits at the bottom of its cell, on top of (d, e): the spare height goes above it (drawn inches; read at draw time).
  assign("pipeline_schematic", max(0, (hB_row - hB) * PAGE_W), envir = .ALIGN_PAD)
  hs <- rows_in(c(
    hB_row,
    hDE,
    row_h(c("soma_dcv_em_exemplars_fafb", "cell_dcv_em_exemplars_presyn_fafb"), c(12, 12) / 24),
    row_h(c("soma_dcv_lr_hemisphere_combined", "soma_dcv_fafb_vs_banc_overlay",
            "soma_dcv_vs_presyn_dcv_fafb",
            J_name), c(21, 17, 17, 17) / 72),
    row_h(c("cell_dcv_triage_map_banc", "cell_dcv_triage_size_banc"), c(102, 42) / 144),
    row_h("cell_dcv_triage_test_banc", 1)))
  plots <- list(A, B, D, E, F_, EMs, EMp, G, H, I_, J_, TM, TS, TT)
  .check_design(design, length(plots), "figure 1", heights = hs)
  # List order is area order and must match panel() call order (which writes figure_1.txt).
  fig <- Reduce(`+`, plots) +
    plot_layout(design = design, heights = hs) +
    plot_annotation(tag_levels = list(c(letters[1:12], "", "m")))   # the size density at (l)'s right carries no letter
  .save(.tags(fig), 1, PAGE_W, sum(hs),
        title = "Detecting dense core vesicles in two connectomes, and which of them are neuropeptidergic",
        lead = paste(
          "How dense core vesicles are detected and where they fall across two connectomes, whether the",
          "measurement replicates, and which detected DCVs are neuropeptidergic.",
          "(l) Every whole-cell DCV of BANC brain and nerve-cord cell types on a map of its measurements, colored by the call of a",
          "network trained on cell types of known status (neuropeptidergic, NP; non-NP, from DCV-poor cell types; serotonergic;",
          "octopaminergic), with the EM across the map; lines and numbers, the metric classes (clusters of the 19 measurements);",
          "(l, right) the diameter of the DCVs given each call. (m) The test of the calls, on DCVs called by a model that never saw",
          "their cell type: the share of each call's DCVs in somata, tracts, DCV-poor neurons, reviewed neurons, near presynapses and",
          "mitochondria, with a dense core, and in serotonergic and octopaminergic neurons that are not DCV-rich, against the share of",
          "all DCVs; below, the same for the five metric classes of (l) with the highest and the five with the lowest soma",
          "enrichment (all classes in Figure S2), and the share of each class's DCVs called non-NP."))
}


# The exemplar sections of the figure-1 supplements, as the panel build resolved them.
exemplar_sections <- function(ds) {
  p <- sprintf("data/derived/dcv_appearance/chosen_exemplars_%s.csv", ds)
  if (!file.exists(p)) stop("missing ", p, " -- run panels_chosen_cell_types.R first.")
  d <- utils::read.csv(p, stringsAsFactors = FALSE)
  list(known   = d$cell_type[grepl("^known", d$group)],
       unknown = d$cell_type[grepl("^above", d$group)],
       bottom  = d$cell_type[grepl("^bottom", d$group)])
}

# FIGURE S3 -- exemplar cell types in both connectomes: known peptidergic types, candidates above
# the DCV-rich threshold with no published peptide, and the DCV-poor floor. Renderings are built by
# panels_chosen_cell_types.R into figure_1/links/chosen_cts_{fafb,banc}; three per class fit the page.
# =============================================================================
figure_2_supplement_gallery <- function() {
  .seq_reset()
  # sections come from the CSV the panel build writes, so only rendered types are named
  cxf <- exemplar_sections("fafb")
  cxb <- exemplar_sections("banc")
  # same sanitisation as save_panel's stub, or names like (PLP191,PLP192)a fail to resolve
  exf <- function(ct) file.path("chosen_cts_fafb",
                                sprintf("cell_dcv_%s_fafb", gsub("[^A-Za-z0-9]+", "_", ct)))
  exb <- function(ct) file.path("chosen_cts_banc",
                                sprintf("cell_dcv_%s_banc", gsub("[^A-Za-z0-9]+", "_", ct)))
  three <- function(x) utils::head(x, 3)
  # trim = FALSE (S2 review 2026-11-04): render_chosen_ct() draws every tile of a dataset on ONE
  # window (the neuropil bbox plus a constant label band) and saves it at one width, so untrimmed
  # tiles share a scale and their name baselines and mesh outlines sit level across a row. Trimming
  # each to its own ink let an inset or a label change the crop, and rows came out ragged by 3-4 pt.
  A <- panel_group(vapply(three(cxf$known), exf, ""),
                   dir = "figure_1", slot_in = PAGE_W, ncol = 3, name = "chosen_cts_fafb_known", trim = FALSE,
                   lead = paste("FAFB brain cell types with published evidence of neuropeptide expression",
                                "(citations in Supplemental Data 3). Each rendering shows the",
                                "type's member neurons as gray segmentation meshes behind that type's",
                                "individual cell-model NP-DCV detections (amber); the circular inset is",
                                "real EM through one soma, each NP-DCV a translucent mask of its own",
                                "instance and detections of non-NP kinds left unmasked, so some dark",
                                "vesicles carry no mask (scale bar, 500 nm)."))
  B <- panel_group(vapply(three(cxf$unknown), exf, ""),
                   dir = "figure_1", slot_in = PAGE_W, ncol = 3, name = "chosen_cts_fafb_unknown", trim = FALSE,
                   lead = paste("FAFB cell types ABOVE the DCV-rich threshold with no published neuropeptide",
                                "assignment, top three by median density: candidate neuropeptidergic",
                                "discoveries (Supplemental Data 3)."))
  C <- panel_group(vapply(three(cxf$bottom), exf, ""),
                   dir = "figure_1", slot_in = PAGE_W, ncol = 3, name = "chosen_cts_fafb_negative", trim = FALSE,
                   lead = paste("The FAFB negative end, chosen by the data: cell types whose median somatic",
                                "DCV density sits below the 5th percentile of the cell-type",
                                "distribution (n >= 4, one region), lowest first."))
  D <- panel_group(vapply(three(cxb$known), exb, ""),
                   dir = "figure_1", slot_in = PAGE_W, ncol = 3, name = "chosen_cts_banc_known", trim = FALSE,
                   lead = paste("BANC nerve-cord cell types with evidence of neuropeptide expression, protein-level",
                                # AN27X013 replaces the Capa cell ENXXX012 (code note only; the lead carries no history,
                                # ASB 2026-11-09 panel rules)
                                "except AN27X013 (ITP, driver-line match), highest median density first; gray member",
                                "meshes behind the type's whole-cell NP-DCV detections (amber), circular EM inset",
                                "through one soma. AN27X013's ascending axon leaves the frame toward the brain."))
  # Row e: the original three tiles (ASB 2026-11-10: "figure_S2 go back to our original e"); the CCHa1-M confocal
  # example moved to the lmem gallery (S4, BANC column) with AN05B100 as the matched type.
  E <- panel_group(vapply(three(cxb$unknown), exb, ""),
                   dir = "figure_1", slot_in = PAGE_W, ncol = 3, name = "chosen_cts_banc_unknown", trim = FALSE,
                   lead = paste("BANC nerve-cord cell types ABOVE the DCV-rich threshold with no published",
                                "neuropeptide assignment, top three by median density (Supplemental Data 3,",
                                "banc_vnc tier). IN12B029, which would otherwise be shown, is left out: its EM",
                                "appears to hold many dense core vesicles the detector missed."))
  F_<- panel_group(vapply(three(cxb$bottom), exb, ""),
                   dir = "figure_1", slot_in = PAGE_W, ncol = 3, name = "chosen_cts_banc_negative", trim = FALSE,
                   lead = paste("The BANC nerve-cord negative end: cell types whose median somatic DCV",
                                "density sits below the 5th percentile of the cell-type distribution",
                                "(n >= 4, one region), lowest first. Their EM insets hold few or no NP-DCVs."))
  # No "." empty cells: patchwork 1.3.2 misassigns plots when a design contains one.
  design <- "
AAAAAAAA
BBBBBBBB
CCCCCCCC
DDDDDDDD
EEEEEEEE
FFFFFFFF
"
  hs <- rows_in(c(row_h("chosen_cts_fafb_known", 1),
                  row_h("chosen_cts_fafb_unknown", 1),
                  row_h("chosen_cts_fafb_negative", 1),
                  row_h("chosen_cts_banc_known", 1),
                  row_h("chosen_cts_banc_unknown", 1),
                  row_h("chosen_cts_banc_negative", 1)))
  .check_design(design, 6, "figure_2_supplement_gallery")
  # Six panels, six areas. (C2, E0, G_, H_ belong to figure_4(); they were once pasted in here.)
  fig <- A + B + C + D + E + F_ +
    plot_layout(design = design, heights = hs) +
    .annot()
  .save(.tags(fig), "1_supplement_gallery", PAGE_W, sum(hs), file = "supplement-3",   # S3 (was S2; S2 freed for the triage supplement, 2026-11-28)
        title = "Exemplar cell types across the DCV range, in both connectomes",
        lead = paste("What the DCV-rich threshold of Figure 1 picks out, shown as neurons: three",
                     "exemplar cell types per class in each connectome. Meshes are gray with the",
                     "type's median soma DCV percentile within its own dataset under the name",
                     "(bold names: DCV-rich types); only NP-DCVs are drawn (amber); circular insets are real EM",
                     "through one soma, NP-DCVs masked. Scale bars: 100 \u00b5m for the anatomy (first tile of",
                     "each connectome), 500 nm for the EM (every inset)."))
}

# There is no R builder for figure 2 (the vesicle-appearance figure, python-built by
# O2 script figure5_assemble_v2.py). Retired builders are in git history.


#' Two pages of single-cell expression against EM measurements:
#'   supplement-8 -- the per-gene heatmap np_gene_dcv_correlation_combined, alone (it needs a page);
#'   supplement-15 -- motor sub-class strip and motor anatomy, then the FCA muscle-receptor and
#'                    sensory heatmaps (related to figure 5).
figure_2_supplement_2 <- function() {
  .seq_reset()
  # (S7) Per-gene expression against DCV, five dataset blocks. Its builder pins
  # h_main so it fills a page at legible size, which is why it is not paired with other panels.
  F_<- panel("np_gene_dcv_correlation_combined",      dir = "figure_1", slot_in = PAGE_W)
  hs2 <- rows_in(c(row_h("np_gene_dcv_correlation_combined", 1)))
  .save(.tags(F_ + plot_layout(heights = hs2) + .annot()),
        "1_supplement_genes", PAGE_W, sum(hs2), file = "supplement-8",   # S8, after the co-expression page (citation order; S4-S7 -> S5-S8 2026-11-28)
        parent = 2,   # lives in a legacy directory; see .legend()
         panels = "np_gene_dcv_correlation_combined",
        title = "Per-gene expression against DCV density, six datasets",
        # Stated as a relationship, not a page number that could go stale.
        lead = paste("The gene-level companion to Figure S6. One row per cell type in six",
                     "dataset blocks; one column per gene in four family blocks. Fill is the",
                     "type's expression as a fold change over that atlas's own mean. The",
                     "neurosecretory (NSC) block holds four clusters of the Allen et al. 2026",
                     "neuroendocrine cells (c03 DILP, c08 DMS, c06 ITP, c19 DH44), each the",
                     "cluster that best expresses the class's marker genes, as in McKim et al.",
                     "(DH44: Dh44, CG13248, CG13743, Lkr and Phm); the cell-type names are inferred."))

  # S19 starts here with an empty sequence, so its manifest and legend hold only its own panels.
  .seq_reset()
  # FCA muscle x neuropeptide receptor heatmap (ASB, 2026-08-11): where Proc-R actually is
  A <- panel("fca_muscle_npr_expression_singlecell",  dir = "figure_1", slot_in = PAGE_W)
  # FCA sensory populations x peptide potential
  B <- panel("fca_sensory_np_expression_singlecell",  dir = "figure_1", slot_in = PAGE_W)

  # (a) motor sub-class strip, full width (its producer saves at 6.85 / 0.625).
  M <- panel("soma_dcv_motor_subclass_banc", dir = "figure_1", slot_in = PAGE_W)

  # (b) the DCV-rich motor neurons as meshes, one tile per body part.
  N <- panel("soma_dcv_motor_anatomy_banc", dir = "figure_1", slot_in = PAGE_W)

  # Each takes a full row. Motor panels first (ASB, 2026-10-09): the body cites them first.
  # Design letters are alphabetical in PLOT order.
  design <- "
AAAAAAAAAAAA
BBBBBBBBBBBB
CCCCCCCCCCCC
DDDDDDDDDDDD
"
  hs <- rows_in(c(
    row_h("soma_dcv_motor_subclass_banc", 1),
    row_h("soma_dcv_motor_anatomy_banc", 1),
    row_h("fca_muscle_npr_expression_singlecell", 1),
    row_h("fca_sensory_np_expression_singlecell", 1)))
  .check_design(design, 4, "figure_2_supplement_2")
  fig <- M + N + A + B +
    plot_layout(design = design, heights = hs) +
    .annot()
  .save(.tags(fig), "4_supplement_fca", PAGE_W, sum(hs), file = "supplement-15",
        parent = 4,   # related to figure 4
        # Pick and order this page's four panels from .SEQ.
        panels = c("soma_dcv_motor_subclass_banc", "soma_dcv_motor_anatomy_banc",
                   "fca_muscle_npr_expression_singlecell", "fca_sensory_np_expression_singlecell"),
        title = "Efferent DCV density, DCV-rich motor neurons, and peptide signaling genes in muscle and sensory cells",
        # LEAD REWRITTEN 2026-11-04 (aesthetic review): it described (a) as neuropeptide transcripts in motor
        # neurons and (b) as meshes colored by binned DCV density -- both panels it no longer draws.
        lead = paste("Efferent neurons measured in EM, then the peptide signaling genes of muscle and sensory",
                     "cells measured by scRNA-seq.",
                     "(a) Soma NP-DCV density of every BANC efferent neuron by cell sub-class (gray, neurons;",
                     "black, median and interquartile range; dotted, percentiles of every scored BANC neuron;",
                     "dashed, NP-DCV threshold); visceral / circulatory sub-classes above the horizontal line,",
                     "motor below.",
                     "(b) The DCV-rich motor neurons themselves, in BANC: every neuron of every",
                     "motor cell type whose MEDIAN soma NP-DCV density exceeds the NP-DCV",
                     "threshold, drawn as meshes, one tile per body part the cell moves, colored",
                     "by BANC cell class. A neuron appears in one tile only -- the block its",
                     "SOMA is in -- and its geometry is cut at the decapitation plane. The brain",
                     "tiles are framed on the SEZ rather than the whole brain. All tiles are",
                     "drawn at one scale; scale bar 100 \u00b5m.",
                     "(c, d) The receiving half of a claim the connectome cannot see: which",
                     "muscles and which sensory populations of the Fly Cell Atlas carry",
                     "neuropeptide receptors and peptide machinery. Color, detection relative to the",
                     "whole atlas; numbers, the percentage of the population's cells detecting the gene,",
                     "printed where it is at least 10%. The per-gene test against",
                     "DCV density is Figure S8."))
}


# Figure 2 and ALL its supplements (S8-S10) are assembled on the O2 cluster by O2 script fig2_step3/assemble.py (not distributed); the pages are committed.
# soma_dcv_np_metrics_classifier_banc is built (stage 5b) but placed on no page.
# The per-vesicle chip gallery page and the pipeline that built it are retired.


.fig3_ds_labels <- function() {
  rm(list = ls(.DS_LABEL), envir = .DS_LABEL)
  L <- list(cell_dcv_example_neuron_fafb = "FAFB", cell_dcv_example_neuron_density_fafb = "FAFB",
            cell_dcv_v4_compartment_volume_banc = "BANC", cell_dcv_v4_cytoneme_score_combined = "FAFB",
            cell_dcv_v4_cytoneme_gallery_alt = "FAFB; s-LNv_b BANC", cell_dcv_v4_pn_strips_fafb = "FAFB",
            cell_dcv_v4_pn_presyn_density_banc = "BANC", cell_dcv_v4_pn_packet_features_combined = "BANC",
            cell_dcv_v3_two_pools_by_type_fafb = "FAFB", cell_dcv_v4_omega_em_fafb = "FAFB", cell_dcv_enrichment_decay_fafb = "FAFB",
            cell_dcv_v4_band_oe_by_type_fafb = "FAFB")
  for (n in names(L)) do.call(ds_label, c(list(n, L[[n]]), FIG3_DS_POS[[n]]))
}
# per-panel corner overrides, chosen on the rendered page (2026-11-20; letters as re-lettered 2026-11-29): a, b below the
# SMP168 name; d (gallery) just below its key (its top and bottom corners carry tile names and the key); e (strips) under its
# NP-DCV key (its top right carries SMP592's length since the 9/28 re-save); f (packets) top left;
# l (omega) bottom, right of the scale bar (2026-11-24: at 10/28 the locator's "s-LNv" title sits top left, EM tile 1 top right)
FIG3_DS_POS <- list(cell_dcv_example_neuron_fafb = list(fy = 0.055), cell_dcv_example_neuron_density_fafb = list(fy = 0.055),
                    cell_dcv_v4_cytoneme_gallery_alt = list(corner = "br", fy = 1.01, vjust = 1),
                    cell_dcv_v4_pn_packet_features_combined = list(corner = "tl"),
                    cell_dcv_v4_pn_strips_fafb = list(fx = 1, fy = 0.79, hjust = 1, vjust = 0.5),
                    cell_dcv_v4_omega_em_fafb = list(fx = 0.45, fy = 0.94, hjust = 0.5, vjust = 0.5))
# the cytoneme cutoff for legend prose (ASB 2026-11-29: >= 5 NP-DCVs on one soma process), read from its one home
.cyt_min_np_word <- function() {
  x <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE); k <- as.integer(x$value[x$key == "min_np"])
  if (k <= 9) c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine")[k] else as.character(k)
}
figure_3 <- function() {
  .seq_reset()
  # Rows run soma -> primary neurite -> presynapses -> extrasynaptic (ASB 2026-11-29: "Re-arrange freely, but surgically alter
  # the text"; four Results sections: soma and cytonemes; primary-neurite transit and packets; targeting to presynapses,
  # including the axon enrichment; extrasynaptic storage and release). The antennal-lobe synapse result is on S12 (h-l).
  # Letters = call order.
  # RE-LETTERED 2026-11-29 (soma-to-synapse; old -> new: c->g, d->c, e->d, f->e, g->i, h->h, i->j, j->f, k->k, l->l). Re-saved
  # for the new slots (save = slot / 0.625): c 6 -> 11 (panels_s11_cytoneme_survey.R build_census_panels), e strips 11 -> 9 and
  # f packets 7 -> 6 (panels_fig3_v4_trunk.R), j band O/E 21 -> 19 (f3r_bands_panels.R); g, h, i, k, l keep their widths.
  #   row 1 soma: a example neuron · b its NP-DCV density · c share of each type's neurons with an NP-DCV soma process, types
  #               ranked, against the expectation from soma NP-DCVs (the mesh census, build_census_panels)
  #               · d cytoneme gallery (S11b style; s-LNv_b BANC, DNc02, KCg-m, OCC02b, Dm20, DNc01: cell_dcv_v4_cytoneme_gallery_alt,
  #               ASB 2026-11-12 -- IbSpsP failed the S11 EM merge check, DNc01 is the next mesh- and EM-confirmed FAFB hit)
  #   row 2 primary neurite: e strips (5 exemplars incl. DNg26) 9/28 · f whole-cell packets at features
  #               (cell_dcv_v4_pn_packet_features_combined, BANC only) 6/28 · g BANC cell volume and NP-DCVs by compartment
  #               (cell_dcv_v4_compartment_volume_banc) 5/28 · h enrichment decay (cell_dcv_enrichment_decay_fafb) 8/28
  #   row 3 presynapses: i primary-neurite against near-synapse NP-DCV density by type, BANC with its robust fit, FAFB in the
  #               sidecar (cell_dcv_v4_pn_presyn_density_banc, R/figures/panels_fig3_pn_presyn.R) 9/28 · j three-band O/E by
  #               type (cell_dcv_v4_band_oe_by_type_fafb) 19/28
  #   row 4 extrasynaptic: k two pools by type (cell_dcv_v3_two_pools_by_type_fafb) 18/28 · l s-LNv omega (fusion) profiles
  #               (cell_dcv_v4_omega_em_fafb, build_omega_fig3: whole-neuron locator with every NP-DCV and the sites numbered,
  #               the three resolved omega sites in a 3-up column; 10/28). The zoom is on S12 beside the five-site
  #               cell_dcv_s12v3_omega_em_fafb.
  # Detector results are not on the page (ASB 2026-11-24: "we are currently still just finding GT, so in the paper we are
  # just presenting exemplars we have found ... We don't yet have a detector good enough to talk about. So omit this"); the
  # membrane panels' producers stay for the ground-truth work. Built but off the page: cell_dcv_v4_compartment_shares_combined,
  # cell_dcv_v4_pn_pile_clump_fafb, cell_dcv_v4_membrane_near_away_combined.
  # Every type panel names the one call-out list (settings/fig3_callout_types.csv via R/figures/helpers_fig3_callouts.R);
  # f, h, i, j, k leave out efferent neurons, whose axons leave the volume (R/startup/presyn_flow_rule.R).
  # No type-size floors on any type panel (ASB: "i don't think we should use a threshold for inclusion"); one size/alpha
  # key for n (R/figures/helpers_n_key.R).
  # Every panel is saved at its slot (no PANEL SHRUNK). Row 1 is a 5.5 | b 5.5 | c 11 | d 6 of 28; a and b share one
  # width so the neuron is drawn at one scale in both. The design is written on 56 columns so the half-columns are whole
  # letters.
  st1 <- c("cell_dcv_example_neuron_fafb", "cell_dcv_example_neuron_density_fafb", "cell_dcv_v4_cytoneme_score_combined",
           "cell_dcv_v4_cytoneme_gallery_alt")
  f1 <- c(5.5, 5.5, 11, 6) / 28
  st2 <- c("cell_dcv_v4_pn_strips_fafb", "cell_dcv_v4_pn_packet_features_combined", "cell_dcv_v4_compartment_volume_banc",
           "cell_dcv_enrichment_decay_fafb")
  f2 <- c(9, 6, 5, 8) / 28   # f BANC only (ASB)
  st3 <- c("cell_dcv_v4_pn_presyn_density_banc", "cell_dcv_v4_band_oe_by_type_fafb")
  f3 <- c(9, 19) / 28
  st4 <- c("cell_dcv_v3_two_pools_by_type_fafb", "cell_dcv_v4_omega_em_fafb")
  f4 <- c(18, 10) / 28
  # legend entries written to agree with the Doc's Figure 3 legend (verification pass 2026-11-29; no counts here, they
  # change with the data and live in the sidecars and numbers.csv)
  txt1 <- list(NULL, NULL,
    paste("Share of each cell type's neurons with a cytoneme, types ranked (FAFB), against the share expected from",
          "the type's soma NP-DCVs (gray curve). A cytoneme is a thin soma process, other than the primary neurite, that",
          sprintf("carries at least %s NP-DCVs (Methods). Dashed line, non-DCV-rich reference types; gray band, 95%% CI of the", .cyt_min_np_word()),
          "non-DCV-rich share. Dagger, possible segmentation merge error. Brown, clock neurons. Gold, SIFa."),
    paste("Examples from six cell types: s-LNv_b in BANC and DNc02, KCg-m (\u03b3 Kenyon cell), OCC02b, Dm20 and DNc01 in FAFB.",
          "Processes sky blue, NP-DCVs gold-brown; scale bar 2 \u00b5m per tile."))
  txt4 <- list(
    paste("NP-DCVs per \u00b5m away from the neuron's own presynapses (> 1 \u00b5m; y) against NP-DCVs per \u00b5m near them",
          "(\u2264 1 \u00b5m; x), one dot per cell type (FAFB; soma excluded). Clock and SIFa neurons are among the types with the",
          "most extrasynaptic NP-DCVs for their near-presynapse density. Line, robust fit (MM regression on log-log axes, weighted",
          "by neurons). Gold, types above the line (residual CI above 0, top decile); solid, also in BANC's top quartile. SIFa,",
          "not fitted."),
    paste("Omega (fusion) profiles on s-LNv (small ventrolateral clock neuron) boutons, FAFB. Left, the two left s-LNv_b neurons",
          "carrying sites 1\u20133: NP-DCVs magenta, omega profiles black dots and docked DCVs small open circles (CATMAID",
          "annotations); rings, sites 1\u20133; scale bar 20 \u00b5m. Right, EM of sites 1-3 (FAFB v14, 4 nm; arrows, the pore;",
          "orange, the neuron's outline; scale bar 200 nm). The terminal arbor around the sites is enlarged in Figure S12b."))
  txt2 <- list(NULL, NULL,
    paste("How BANC cell volume (left) and NP-DCVs (right) divide among compartments; ribbons join each compartment's shares.",
          "Volume: soma, the soma export's cytoplasm (nucleus excluded); neurites, the sum of truncated cones along every skeleton",
          "edge between its node radii (a skeleton volume, not a mesh volume). The same",
          "neurons in both bars (the two-pools cohort with radii); undetermined (< 1%) is unlabelled. FAFB is in source data."), NULL)
  txt3 <- list(
    paste("NP-DCVs per \u00b5m near the neuron's own presynapses (\u2264 1 \u00b5m; as in k; y) against NP-DCVs per \u00b5m of primary",
          "neurite (x), one dot per cell type (BANC; point size, neurons). Line, robust fit across brain-intrinsic cell types (MM",
          "regression on log-log axes, weighted by neurons, as in k); FAFB gives a similar line and is in source data. Rings in i",
          "and k, labeled lines in j: the call-out types (clock neurons: s-LNv and l-LNv, small and large ventrolateral neurons; DN1a and DN1pA,",
          "dorsal neuron 1 subgroups; EL, ellipsoid body ring neurons; EPG, ellipsoid body-protocerebral bridge-gall neurons; SIFa,",
          "the two SIFamide neuron types DNc01 and DNc02; and CB1026 and Lat, the types that stand out in at least two of these",
          "analyses; Lat and CB1026 are the largest departures below and above the line); grey names, the",
          "five most extreme other types on each side (cell types of >= 3 neurons; open squares, BANC types with no FAFB type of the same name). Above the line, NP-DCVs pooled at presynapses",
          "relative to primary-neurite transit; below, transit-rich and presynapse-poor. A static count is traffic times",
          "residence time (Little's law), so a type's distance above or below the line is a relative pooling index, not a release rate. Efferent neurons (motor, neurosecretory, other efferent) are excluded: their axons leave the dataset,",
          "so their own presynapses are incomplete."),
    paste("Share of a neuron's NP-DCVs in each band around its own T-bars over the band's share of the neuron's cable volume",
          "(O/E), median over the type's neurons (FAFB, whole arbor, soma excluded). Bands: within 0.2 \u00b5m of a T-bar (black),",
          "0.2\u20131 \u00b5m (perisynaptic, olive) and beyond 1 \u00b5m (extrasynaptic, gold). Types ranked by the perisynaptic value;",
          "lines, running medians. Right, the SIFa neurons, not ranked. Efferent neurons (motor, neurosecretory, other",
          "efferent) are excluded: their axons leave the dataset, so their own presynapses are incomplete."))
  # dataset named in a corner of every panel (review 870d1c77b 2.6, ASB via the coordinator 2026-11-20); corners chosen on
  # the rendered page so the label sits on white (fractions of the drawn panel from its top-left)
  .fig3_ds_labels()
  mk <- function(st, f, txt = NULL) Map(function(x, w, t) panel(x, dir = "figure_3", slot_in = w * PAGE_W, text = t), st, f,
                                        if (is.null(txt)) vector("list", length(st)) else txt)
  P1 <- mk(st1, f1, txt1); P2 <- mk(st2, f2, txt2); P3 <- mk(st3, f3, txt3); P4 <- mk(st4, f4, txt4)
  # rows 1 and 3 now align their x axes too (aesthetic pass 2026-11-11: c | d and h | j were 38 / 33 pt apart; aligning costs
  # 0.02 + 0.16 in and the page stays under PAGE_H_MAX)
  hs <- rows_in(c(row_h(st1, f1), row_h(st2, f2), row_h(st3, f3), row_h(st4, f4)))
  row_str <- function(letters, f) paste(strrep(letters, round(f * 56)), collapse = "")
  stopifnot(all(abs(c(f1, f2, f3, f4) * 56 - round(c(f1, f2, f3, f4) * 56)) < 1e-9))
  design <- paste0("\n", row_str(LETTERS[1:4], f1), "\n", row_str(LETTERS[5:8], f2), "\n",
                   row_str(LETTERS[9:10], f3), "\n", row_str(LETTERS[11:12], f4), "\n")
  plots <- c(unname(P1), unname(P2), unname(P3), unname(P4))
  .check_design(design, length(plots), "figure 3")
  message("figure 3 row heights (in): ", paste(round(hs, 2), collapse = " "), " = ", round(sum(hs), 2))
  stopifnot(sum(hs) <= PAGE_H_MAX)
  fig <- Reduce(`+`, plots) + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure 3")
  .check_tag_order(c(st1, st2, st3, st4), "figure 3")
  .save(.tags(fig), 3, PAGE_W, sum(hs),
        title = "Where neurons keep neuropeptide vesicles: soma, primary neurite, at synapses and away from synapses",
        lead = paste(
          "Some neurons carry NP-DCVs out of the soma in cytonemes, thin soma processes; nearly every DCV-rich neuron carries",
          "NP-DCVs along its primary neurite, where they cluster in packets; NP-DCVs are concentrated within 1 \u00b5m of a",
          "neuron's own presynaptic sites, and the axon holds more of them than its share of cell volume; and clock and SIFa",
          "neurons are among the types that keep the most NP-DCVs away from synapses for their near-presynapse density,",
          "with DCV fusion visible as omega profiles on s-LNv boutons."))
}

# =============================================================================
# FIGURE 4 -- the wiring of DCV-rich cell types (BANC main; FAFB counterparts in the supplement)
# Deliberately NOT here: the binary rich-vs-poor betweenness comparison (it reverses between
# FAFB and BANC), and territory innervation (a co-location effect). The intrinsic-vs-
# neuroendocrine result reaches the paper as text via numbers.R (intrinsic_vs_neuroendocrine.R).
# =============================================================================
figure_6 <- function() {
  .seq_reset()
  # Current letters, by asset:
  #   a soma_dcv_percentile_connectivity_banc (4/12, whole CNS only; the region matrices are in its sidecar)
  #   b soma_dcv_same_peptide_cosine_banc (4/12) · c soma_dcv_connectivity_umap_combined (4/12;
  #       known-neuropeptide markers are in d)
  #   d soma_dcv_cluster_morphology_influence_combined (panels_cluster_influence_gallery.R; cluster names and the
  #       known neuropeptides written out under each name, the nerve cord turned 180 degrees)
  #   e-g three circuit vignettes, one per Results paragraph (the other six are on S19), ordered nerve
  #       cord first and vision last: e VNC2, f CB1, g OL2
  # Order in row 1 is mine (ASB may overrule): the map sits above the gallery that reads its clusters.
  # soma_dcv_influence_merged_banc (the full cluster heatmap, sensory to cluster and cluster to effector) is S19g, placed by
  # figure_6_supplement_cut().
  # (a) is the neuropil-composition panel (ASB, 2026-10-25), NOT the _degree asset: the v2
  # degree null (data/derived/A4_assortativity_matrix_degree_gcs.csv) agrees cell for cell and is cited in the legend.
  r1 <- c("soma_dcv_percentile_connectivity_banc", "soma_dcv_same_peptide_cosine_banc",
          "soma_dcv_connectivity_umap_combined")
  R1 <- lapply(r1, function(n) panel(n, dir = "figure_6", slot_in = 4 / 12 * PAGE_W))
  C <- panel("soma_dcv_cluster_morphology_influence_combined", dir = "figure_6", slot_in = PAGE_W)
  vnm <- sprintf("soma_dcv_vignette_circuit_%s_draw",
                 c("VNC2_IN09A092_IN09A057_banc", "CB1_CB0823_CB0809_banc", "OL2_MTe10_fafb"))
  V <- lapply(vnm, function(n) panel(n, dir = "figure_6", slot_in = PAGE_W / 3))
  # the vignettes' one-line key, unlettered (Wei-Chung Lee, Doc comment 2026-11-03); S23 keeps the full key
  K <- panel("soma_dcv_vignette_circuit_key_figure_6", dir = "figure_6", slot_in = PAGE_W, lettered = FALSE)
  # No "." cells (patchwork 1.3.2 mis-assigns any design containing one).
  design <- "
AAAABBBBCCCC
DDDDDDDDDDDD
EEEEFFFFGGGG
HHHHHHHHHHHH
"
  hs <- rows_in(c(
    row_h(r1, rep(4, 3) / 12),
    row_h("soma_dcv_cluster_morphology_influence_combined", 1),
    row_h(vnm, rep(4, 3) / 12),
    row_h("soma_dcv_vignette_circuit_key_figure_6", 1)))
  .check_design(design, 8, "figure_6")
  fig <- R1[[1]] + R1[[2]] + R1[[3]] + C + V[[1]] + V[[2]] + V[[3]] + K + plot_layout(design = design, heights = hs) +
    plot_annotation(tag_levels = list(c(letters[1:7], "")))   # the key strip carries no tag
  .check_composition(fig, design, "figure_6")
  .save(.tags(fig), 6, PAGE_W, sum(hs),
        title = "The wiring of DCV-rich cell types, and three circuits that use it",
        lead = paste(
          "How DCV-rich cell types are wired. (a) Whether a neuron's DCV load predicts its",
          "partners' across the whole CNS, against the expectation from the neuropils its synapses occupy (a",
          "degree-preserving null gives nearly the same expectation in every cell); color, observed / expected",
          "synapses. (b) Cosine similarity of",
          "input and output profiles between pairs of BANC cell types with a protein-level neuropeptide call,",
          "for pairs that share a neuropeptide and pairs that do not, on a square-root axis; the dotted line is the",
          "0.1 floor, and the bracket gives Fisher's exact test of the share of pairs above it. In the output",
          "profiles, efferent neurons are excluded: their axons leave the dataset, so their own presynapses are incomplete. (c) The",
          "DCV-rich cell types of FAFB and BANC in one connectivity space, with its clusters.",
          "Efferent cell types are placed by their input and output",
          "connectivity; their outputs are incomplete because their axons leave the dataset.",
          "(d) Each cluster's intrinsic neurons in black at one scale (FAFB brain, BANC nerve cord; scale bar",
          "100 μm), with the cluster's number and name above and, in gray below, the neuropeptides of its",
          "protein-level known types; a circle (top right) marks a cluster that includes motor cell types in",
          "either connectome, a triangle one that includes visceral/circulatory (VC) cell types; under",
          "each tile, two bars of its total influence by body part (BANC): upper, sensory input with other",
          "sensory channels silenced; lower, output onto effectors; numbers, each bar's total (a.u.). In the",
          "lower bars, efferent neurons are excluded as seeds but kept as targets: their axons leave the dataset, so their own presynapses are incomplete.",
          "C28 has too few cell types for an effector bar, and C33 too few BANC neurons for either bar. (e-g) Three",
          "circuits from sensor to effector through DCV-rich types; the unlettered key gives transmitter colors,",
          "the edge-width scale, node shape, node fill (soma DCV percentile, bright = high; the bar's middle tick",
          "is the DCV-rich cut) and the black rings,",
          "and Figure S19 holds six more circuits.",
          "The ground-truth and super-class views of (c) are in Figure S18."))
}

figure_6_supplement <- function() {
  .seq_reset()
  # S20: the connectivity-embedding panels and the same-peptide panels on one page. Current letters (panel() call order),
  # with the earlier page letters:
  #   a soma_dcv_connectivity_umap_datasets_combined (S18a) · b soma_dcv_connectivity_umap_groundtruth_combined (S18b)
  #   c soma_dcv_connectivity_umap_superclass_combined (S18c) · d soma_dcv_matched_pair_distance_combined (S18d)
  #   e soma_dcv_cluster_characterisation_banc (S18e; five strips, output connections / flow / known neuropeptide % dropped)
  #   f soma_dcv_same_peptide_anatomy_banc (S22a; 5 x 3 tiles, S2 style: gray meshes, amber NP-DCVs)
  #   g soma_dcv_same_peptide_influence_banc (S22b, 8/24) · h soma_dcv_same_peptide_heterogeneity_banc (S22c, 16/24)
  # 2026-11-03 (ASB: "Figure S20. Drop a and b."): cell_dcv_afferent_partner_scatter_fafb and soma_dcv_effector_tiling_banc
  # left this page. soma_dcv_cluster_meshes_banc is built but on no page.
  U <- c("soma_dcv_connectivity_umap_datasets_combined",
         "soma_dcv_connectivity_umap_groundtruth_combined",
         "soma_dcv_connectivity_umap_superclass_combined",
         "soma_dcv_matched_pair_distance_combined")
  # a | b | c | d at 6/24 each (2026-11-09; a b / c d at 6/12 from 2026-11-04). Saved at this slot (S20_W).
  UP <- lapply(U, function(n) panel(n, dir = "figure_6", slot_in = 6 / 24 * PAGE_W))
  B <- panel("soma_dcv_cluster_characterisation_banc", dir = "figure_6", slot_in = PAGE_W)
  PA <- panel("soma_dcv_same_peptide_anatomy_banc",       dir = "figure_6", slot_in = PAGE_W)
  PB <- panel("soma_dcv_same_peptide_influence_banc",     dir = "figure_6", slot_in = 8 / 24 * PAGE_W)
  PC <- panel("soma_dcv_same_peptide_heterogeneity_banc", dir = "figure_6", slot_in = 16 / 24 * PAGE_W)
  # No "." cells (patchwork 1.3.2).
  design <- "
AAAAAABBBBBBCCCCCCDDDDDD
EEEEEEEEEEEEEEEEEEEEEEEE
FFFFFFFFFFFFFFFFFFFFFFFF
GGGGGGGGHHHHHHHHHHHHHHHH
"
  hs <- rows_in(c(
    row_h(U, rep(6, 4) / 24),
    row_h("soma_dcv_cluster_characterisation_banc", 1),
    row_h("soma_dcv_same_peptide_anatomy_banc", 1),
    row_h(c("soma_dcv_same_peptide_influence_banc", "soma_dcv_same_peptide_heterogeneity_banc"), c(8, 16) / 24)))
  .check_design(design, 8, "figure_6_supplement", heights = hs)
  fig <- UP[[1]] + UP[[2]] + UP[[3]] + UP[[4]] + B + PA + PB + PC +
    plot_layout(design = design, heights = hs) +
    .annot()
  .check_composition(fig, design, "figure_6_supplement")
  .save(.tags(fig), "6_supplement", PAGE_W, sum(hs), file = "supplement-18",
        title = "What distinguishes the DCV-rich connectivity clusters, and how cell types that share a neuropeptide are wired",
        lead = paste(
          "What separates the connectivity clusters of Figure 6, and whether cell types that share a neuropeptide",
          "wire alike. None of the measures in (a-e) entered the embedding, which was built on connectivity to",
          "partner cell types alone. (a-c) The embedding of Figure 6c colored by connectome (the lower-right arm is",
          "nerve cord, present in BANC only), by protein-level ground-truth neuropeptide and by super class.",
          "Efferent cell types are placed by their input and output connectivity; their outputs are incomplete",
          "because their axons leave the dataset.",
          "(d) Distance in the embedding between the FAFB and BANC copies of the same cell type, against randomly",
          "paired types (permutation test). (e) Per cluster: betweenness centrality, share of connections within",
          "the cluster, nerve-cord share, transmitter and CNS network. (f) The BANC cell types carrying each",
          "neuropeptide made by more than one type, one tile per neuropeptide: neurons in gray, their whole-cell",
          "NP-DCV detections in amber (a uniform sample of at most 2,500 per tile); scale bar 100 μm.",
          "(g) Rank similarity of sensory influence between pairs of neuropeptidergic cell types, for pairs that",
          "share a neuropeptide and pairs that do not; the dotted line is the pooled upper quartile. (h) Cosine",
          "similarity of input and output profiles within each neuropeptide group, groups ordered by their median",
          "input similarity. In the output profiles, efferent neurons are excluded: their axons leave the",
          "dataset, so their own presynapses are incomplete. The direct-partner comparison is Figure 6b."))
}

# SIFa case study: one peptidergic type followed from release to reach to receptor. Panels are
# built into figure_3/links (panels_sifa.R, panels_sifar_vnc.R).
figure_3_supplement_sifa <- function() {
  .seq_reset()
  # Current letters (letters are panel() CALL order, so the screen is called first):
  #   a soma_dcv_volume_release_screen_combined -- is SIFa special or just our example? (both
  #     connectomes; soma DCV per presynapse crosses datasets, cell DCV cannot)
  #   b cell_dcv_sifa_release_ecdf_fafb · c cell_dcv_sifa_core_targets_fafb
  #   d cell_dcv_sifa_distance_sifar_types_fafb · e sifa_axon_proximity_vnc_hemilineage_banc
  #   f sifar_vnc_receptor_vs_wiring_banc
  F_<- panel("soma_dcv_volume_release_screen_combined",   dir = "figure_3", slot_in = PAGE_W)
  A <- panel("cell_dcv_sifa_release_ecdf_fafb",           dir = "figure_3", slot_in = PAGE_W / 2)
  B <- panel("cell_dcv_sifa_core_targets_fafb",           dir = "figure_3", slot_in = PAGE_W / 2)
  C <- panel("cell_dcv_sifa_distance_sifar_types_fafb",   dir = "figure_3", slot_in = PAGE_W)
  D <- panel("sifa_axon_proximity_vnc_hemilineage_banc",  dir = "figure_3", slot_in = PAGE_W / 2)
  # The SIFaR%-vs-hemilineage-DCV plot was dropped: a near-zero rho over 34 aggregated points is a
  # low-power null, not an orthogonality finding.
  E <- panel("sifar_vnc_receptor_vs_wiring_banc",         dir = "figure_3", slot_in = PAGE_W / 2)
  # Four rows; no "." cells (patchwork 1.3.2). A slot change must be matched by re-saving
  # the panel, or its type rescales.
  design <- "
AAAAAAAAAAAA
BBBBBBCCCCCC
DDDDDDDDDDDD
EEEEEEFFFFFF
"
  hs <- rows_in(c(
    row_h("soma_dcv_volume_release_screen_combined", 1),
    row_h(c("cell_dcv_sifa_release_ecdf_fafb",
            "cell_dcv_sifa_core_targets_fafb"),        c(6, 6) / 12),
    row_h("cell_dcv_sifa_distance_sifar_types_fafb", 1),
    row_h(c("sifa_axon_proximity_vnc_hemilineage_banc",
            "sifar_vnc_receptor_vs_wiring_banc"),      c(6, 6) / 12)))
  stopifnot(length(unique(strsplit(gsub("[^A-Z]", "", design), "")[[1]])) == 6)
  .check_design(design, 6, "figure_3_supplement_sifa")
  # Six panels, six areas. (C2, E0, G_, H_ belong to figure_4(); they were once pasted in here.)
  fig <- F_ + A + B + C + D + E +
    plot_layout(design = design, heights = hs) +
    .annot()
  # PARKED: this page is out of the paper and out of ALL_FIGURES (see PARKED_PAGES). Its file number would collide
  # with the antennal-lobe page, which took S14, so give it a new number before bringing it back.
  .save(.tags(fig), "3_supplement_sifa", PAGE_W, sum(hs), file = "supplement-sifa-parked",   # named since the 2026-11-02 renumber: 14 -> 13 would hit the new S12
        title = "A case study in peptidergic action: who is in reach of SIFa?",
        lead = paste(
          # Both numbers from the panel's own sidecar (computed from sifa_dcv_release_sites.csv.gz).
          "SIFa (DNc01/DNc02, four neurons) broadcasts a neuropeptide from 661,611 dense-core",
          "vesicles. FAFB cell-DCV coordinates, proofread neurons. Only 0.35% of the vesicles sit",
          "within 200 nm of one of SIFa's own presynapses, so the neuropeptide's reach is a spatial",
          "question rather than a synaptic one -- and being near the vesicles is not being",
          "targeted, which is what the co-location null on the second axis of (c) controls for."))
}

# =========================================================================================
# figure_3_supplement_al -- DCVs in the antennal lobe, Related to Figure 3 (ASB, 2026-10-24: "create
# the AL-focused supplementary figures in support of figure 3"). Panels: R/figures/
# panels_al_dcv_questions.R, from R/analysis/al_dcv_questions.R. S13: first cited after S14, so it
# took S15 on 2026-10-25 (provisional S26 until then) and the old S15-S25 moved up one.
# =========================================================================================
#' figure_3_supplement_placement() -- supplement-11: where DCVs sit along the arbour, at antennal-lobe synapses and by
#' partner cell type. Panel re-saves: R/figures/panels_fig3_v3_s13.R.
# Assets kept on disk but not on this page:
#   cell_dcv_class_mito_presyn_combined -- figure 2b and S8b carry the per-class presynapse/mitochondrion placement.
#   cell_dcv_s13v3_kinds_er_halves_combined, ..._kinds_pair_similarity_combined, ..._kinds_twokind_shares_combined
#     -- tangential (whether appearance changes placement); pair similarity is shown on learned features by S10c (rd_distance).
#   cell_dcv_v3_al_rn_fold_partners_combined, cell_dcv_al_row_rn_cluster_combined -- tangential;
#   cell_dcv_v4_al_type_fold_combined -- figure 3m carries the compact left-right version; cell_dcv_al_row_dm6_pn_combined;
#   cell_dcv_v4_al_class_band_combined -- figure 3l carries it.
figure_3_supplement_placement <- function() {
  # The PN -> RN observation is on this page, with the transit panel, the AL schematic and the PN exemplar zoom. Letters:
  #   a primary-neurite transit (cell_dcv_v4_pn_transit_combined) · b DCV size along the neuron · c NP class x compartment ·
  #   d placement axes (cell_dcv_s13v3_placement_axes_fafb; a and d swapped 2026-11-28, Results re-arrangement, ASB) ·
  #   e AL schematic · f PN exemplar zoom · g AL class densities · h PN dendrite RN vs other T-bar fold, pooled ·
  #   i the same by distance band (0.2 um / 0.2-1 um / > 1 um) · j robustness of the within-0.2-um result ·
  #   k own NP-DCVs by distance from the T-bar point, FAFB vs BANC · l by glomerulus (>= 30 PN -> RN T-bars in both) ·
  #   m EPG partner-type loading.
  # Dropped (assets kept): transit excess, packet share by type and the two packet exemplars, Somhegyi occupancy, per-PN RN
  # ratio, PN-agreement ladder, both glomerulus heatmaps, the 17-row forest.
  # Layout on a quarter-column grid (112 units) so each panel's cell is at least its ink + the 8-pt gutter: e over f, and
  # i over j, are stacked beside panels that span both sub-rows. Slots (of 28 columns; scale 0.625):
  #   row 1  a 7 (the named types' labels overlap at 6) | b 8.75 | c 12.25; row 2  d 28 (the swap keeps every slot width)
  #   row 3  e/f 8 (a small schematic over a small exemplar) | g 13 | h 7
  #   rows 4-5  i 8 | k 20, then j under i | l 9 | m 11; j, k and l are on the house type ladder, so they need the room
  #   d 1.30 in drawn, to keep the page inside PAGE_H_MAX.
  # No cell-type inclusion floors: d every type, size = neurons; i every class pair, < 3 neurons descriptive, daggered
  #   rows < 10 neurons; m = LHPV6q1, the literal rule's pick.
  # (b) reads O16 (data/derived/O16_size_by_soma_distance.csv.gz) on the final class calls (non-NP display ids 10, 11, 12,
  #   as in c; 7,064 neurons).
  # i band labels vertical; i, m strips plain. m keeps its one-line heading "Partner cell types of LHPV6q1, axon": it is the
  #   only place the panel names whose partners these are and the compartment; a y title would cost the long partner names
  #   their width.
  .seq_reset()
  st <- c("cell_dcv_v4_pn_transit_combined", "cell_dcv_s13v3_size_distance_fafb", "cell_dcv_s13v3_class_compartments_fafb",
          "cell_dcv_s13v3_placement_axes_fafb",
          "cell_dcv_al_schematic", "cell_dcv_v4_exemplar_pn_zoom_fafb", "cell_dcv_s13v3_al_density_combined",
          "cell_dcv_v4_al_class_fold_combined", "cell_dcv_v4_al_circuit_bands_combined", "cell_dcv_al_rn_az_robustness_combined",
          "cell_dcv_al_tbar_dcv_distance_combined", "cell_dcv_al_glom_rn_enrich_combined", "cell_dcv_v3_partner_exemplar_combined")
  cols <- c(7, 8.75, 12.25, 28, 8, 8, 13, 7, 8, 8, 20, 9, 11)
  P <- Map(function(x, f) panel(x, dir = "figure_3", slot_in = f / 28 * PAGE_W), st, cols)
  L <- LETTERS[seq_along(st)]
  dr <- function(...) { a <- c(...); paste0(unlist(Map(function(l, n) strrep(l, round(n * 4)), names(a), a)), collapse = "") }
  design <- paste0("\n", paste(c(
    dr(A = 7, B = 8.75, C = 12.25),
    dr(D = 28),
    dr(E = 8, G = 13, H = 7),
    dr(F = 8, G = 13, H = 7),
    dr(I = 8, K = 20),
    dr(I = 8, L = 9, M = 11),
    dr(J = 8, L = 9, M = 11)), collapse = "\n"), "\n")
  gap <- ROW_GAP_PT / 72; fh <- function(n) get(n, envir = .FIXED_H)
  h1 <- row_h(st[1:3], cols[1:3] / 28) * PAGE_W
  h2 <- row_h(st[4], cols[4] / 28) * PAGE_W
  hgh <- row_h(st[7:8], cols[7:8] / 28) * PAGE_W                     # g and h aligned; they span e + f
  h3a <- fh(st[5]); h3b <- max(hgh, h3a + gap + fh(st[6])) - h3a - gap
  h4a <- fh(st[11])                                                   # k; i spans 4a + 4b, l and m span 4b + 4c, j sits in 4c
  h4c <- fh(st[10]); h4b <- max(fh(st[9]) - h4a - gap, max(fh(st[12]), fh(st[13])) - h4c - gap, 0.05)
  hs <- rows_in(c(h1, h2, h3a, h3b, h4a, h4b, h4c) / PAGE_W)
  message("S11 (placement page) row heights (in): ", paste(round(hs, 2), collapse = " "), " = ", round(sum(hs), 2))
  .check_design(design, length(st), "figure_3_supplement_placement")
  stopifnot(sum(hs) <= PAGE_H_MAX)
  fig <- Reduce(`+`, unname(P)) + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_3_supplement_placement"); .check_tag_order(st, "figure_3_supplement_placement")
  .save(.tags(fig), "3_supplement_placement", PAGE_W, sum(hs), file = "supplement-11",   # S11, before the fusion page (citation order)
        title = "Where DCVs sit along the arbor, at antennal-lobe synapses and by partner cell type",
        lead = paste("(a) Primary-neurite transit, every cell type. (b, c) DCV size along the neuron; where each NP-DCV class sits.",
                     "(d) DCV placement follows cable caliber. (e-g) The antennal lobe, a projection neuron, and NP-DCVs in every",
                     "antennal-lobe class. (h-l) Projection-neuron T-bars onto receptor neurons: pooled fold, by distance band, robustness,",
                     "distance profile around the T-bar point in each connectome, and by glomerulus.",
                     "(m) Partner-type loading in LHPV6q1, the exemplar the selection rule picks.",
                     "(h-m) Efferent neurons (motor, neurosecretory, other efferent) are excluded from presynapse analyses: their axons",
                     "leave the dataset, so their own presynapses are incomplete (these cohorts, antennal-lobe neurons and LHPV6q1, contain none)."))
}

figure_3_supplement_al <- function() {
  .seq_reset()
  # Figure 3j-k answer Q1 (class-level
  # enrichment, dendrite and axon) and Q2 (where the pool sits, by band and class). This page holds Somhegyi's (2018)
  # own questions and Q3 (which glomeruli, and whether that reproduces). Letters = call order:
  #   a cell_dcv_v3_al_density_combined (DCVs in every class, LNs densest) · b cell_dcv_al_row_tbar_loaded_somhegyi_combined
  #   (occupancy at her radius, her 93/39/27% as crosses) · c cell_dcv_v3_al_rn_fold_partners_combined (by partners at the
  #   T-bar) · d cell_dcv_v4_al_type_fold_combined (Q3: RN fold by glomerulus, four hemispheres, DM6 marked) ·
  #   e cell_dcv_v3_al_pn_rn_ratio_combined (per PN) · f cell_dcv_al_row_dm6_pn_combined (her DM6 PNs) ·
  #   g cell_dcv_al_row_rn_cluster_combined (her clustering test) · h cell_dcv_v4_al_type_repro_combined (Q3 reproducibility)
  # v4.1 (2026-11-09): the AL schematic moved here from figure 3i (ASB: compact glomerulus panel at the end of figure 3);
  # the glomerulus reproducibility panel left (figure 3's compact copy-vs-copy panel shows it; ceilings in the legend) and
  # the PN-only class x band panel left (figure 3k is now every class-level connection; PN rows in its table).
  # Letters: a schematic · b density · c occupancy at her radius · d RN fold by glomerulus · e per PN · f DM6 PNs ·
  # g her clustering test · h fold by partners at the T-bar.
  st <- c("cell_dcv_v3_al_density_combined", "cell_dcv_al_row_tbar_loaded_somhegyi_combined", "cell_dcv_v3_al_rn_fold_partners_combined",
          "cell_dcv_v4_al_type_fold_combined", "cell_dcv_v3_al_pn_rn_ratio_combined", "cell_dcv_al_row_dm6_pn_combined",
          "cell_dcv_al_row_rn_cluster_combined", "cell_dcv_v4_al_class_band_combined")
  fr <- c(9, 9, 10, 28, 14, 14, 14, 9) / 28
  P <- Map(function(x, f) panel(x, dir = "figure_3", slot_in = f * PAGE_W), st, fr)
  design <- paste0("\n", strrep("A", 9), strrep("B", 9), strrep("C", 10), "\n", strrep("D", 28), "\n",
                   strrep("E", 14), strrep("F", 14), "\n", strrep("G", 14), strrep("H", 9), strrep("#", 5), "\n")
  hs <- rows_in(c(row_h(st[1:3], fr[1:3]), row_h(st[4], fr[4]), row_h(st[5:6], fr[5:6]),
                  row_h(st[7:8], fr[7:8], align = FALSE)))
  message("S14 row heights (in): ", paste(round(hs, 2), collapse = " "), " = ", round(sum(hs), 2))
  .check_design(design, 8, "figure_3_supplement_al")
  stopifnot(sum(hs) <= PAGE_H_MAX)
  fig <- Reduce(`+`, unname(P)) + plot_layout(design = design, heights = hs) + .annot()
  # PARKED: out of ALL_FIGURES; a, b and e are on the S11 page (h, i, j there, re-saved by
  # R/figures/panels_fig3_v3_s13.R); c, d, f, g, h are tangential or carried by figure 3l/3m. Its file is named, not
  # numbered, so building it by hand cannot overwrite a live page.
  .save(.tags(fig), "3_supplement_al", PAGE_W, sum(hs), file = "supplement-al-parked",
        title = "Dense core vesicles at antennal-lobe projection-neuron synapses, against Somhegyi (2018)",
        lead = paste("(a, b) DCVs in every antennal-lobe class, and how often a T-bar carries one at Somhegyi's site radius.",
                     "(c) The projection-neuron to receptor-neuron excess by the number of partners at the T-bar.",
                     "(d) The excess by glomerulus in each hemisphere of both connectomes. (e, f) Per projection neuron,",
                     "and in the DM6 projection neurons she annotated. (g) Clustering of receptor-neuron T-bars along each",
                     "projection neuron. (h) Whether glomeruli agree between hemispheres and connectomes, against the",
                     "agreement the DCV counts allow."))
}
# The S13 legend body (the Doc's, without var links); kept beside the builder so the page txt and the Doc agree.
AL_S15_LEAD <- paste(
  # Classes are named on the axes, not "as in Figure 3g": 3g's key does not draw three of them.
  "Whole-cell DCVs; receptor neurons pooled. DCV-loaded presynapse: own DCV within 200 nm (FAFB). Cell classes are",
  "named on the axes of (a), (b) and (g). (a) DCVs per \u00b5m of cable; dashed, median of neurons with somata judged DCV-free",
  "(black; 0.47 BANC, 0.29 FAFB); dotted, 1st to 99th percentiles of all neurons in the connectome; all but 6 BANC and 3 FAFB",
  "neurons have detections. (b) SD of log10 density (bootstrap 95%). (c) Local neuron type medians (Spearman \u03c1 = 0.81,",
  "80 types; line, least-squares fit in log-log, R\u00b2 = 0.73); red, lLN2P, which includes the myoinhibitory-peptide-positive lLN2P_b. (d) Per",
  "projection neuron, dendritic against axonal DCV-loaded share (n = 388; paired Wilcoxon p = 9.8e-08). (e)",
  "Enrichment of DCV-loaded presynapses onto receptor neurons over a neighbor-shuffled null (Figure 3j), by",
  "glomerulus, one point per neuron; filled, enriched (BH q < 0.05); open, not; red, DM6. Rows are ordered by the",
  "glomerulus's most enriched projection neuron, and only glomeruli with an enriched one are drawn. (f) Local neurons with DCV-poor glomeruli (red; < 1/4 of the neuron's share, BH q <",
  "0.05; 15 of 123); gray, other glomeruli (10th\u201390th percentiles). Glomerulus from partner type (50%",
  "placed). (g) DCV-loaded share of antennal lobe presynapses (FAFB). (h) DCV density of uniglomerular projection",
  "neurons and receptor neurons in the five glomeruli at the top of (e) and the five least enriched (FAFB), ranked as",
  "in (e); the least enriched, not drawn in (e), are the five whose projection neurons place no DCV-loaded presynapse",
  "on a receptor neuron. Black,",
  "glomerulus median and quartiles; dotted, percentiles as in (a). Glomerulus medians do not differ (Mann-Whitney",
  "p = 0.69 projection neurons, p = 1 receptor neurons).")

# =========================================================================================
# figure_1_supplement_optic -- optic-lobe intrinsic cell types that are DCV-rich (related to
# figure 1). Panels: right optic lobe only, all member meshes, expression relative to a housekeeping gene.
# =========================================================================================
figure_1_supplement_optic <- function() {
  .seq_reset()   # start this page's own panel sequence
  A <- panel("optic_dcv_rich_types_fafb",   dir = "figure_1", slot_in = PAGE_W)
  B <- panel("optic_peptide_no_dcv_fafb",   dir = "figure_1", slot_in = PAGE_W)
  design <- "
AAAAAAAAAAAA
BBBBBBBBBBBB
"
  hs <- rows_in(c(row_h("optic_dcv_rich_types_fafb", 1),
                  row_h("optic_peptide_no_dcv_fafb", 1)))
  .check_design(design, 2, "figure_1_supplement_optic")
  fig <- A + B + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_1_supplement_optic")
  # PARKED: out of ALL_FIGURES; its file is named, not numbered, so building it by hand cannot overwrite a live page.
  .save(.tags(fig), "1_supplement_optic", PAGE_W, sum(hs), file = "supplement-optic-parked",
        title = "Optic lobe intrinsic cell types that are DCV-rich",
        lead = paste("(a) The seven optic lobe intrinsic cell types whose median somatic DCV",
                     "density clears the DCV-rich threshold in BOTH connectomes. Every",
                     "right-side member is drawn on the right optic lobe neuropils; the bars are",
                     "expression relative to RpL32, from Ozel's adult atlas where it reaches the",
                     "type and Kurmangaliyev V1.1a otherwise, each tile naming its source. Five",
                     "of the seven have no transcriptome match at all -- V1.1a carries no",
                     "serpentine-medulla or lobula-intrinsic nomenclature, so the gap is",
                     "nomenclature rather than coverage. (b) The converse case: types with a",
                     "literature neuropeptide that are DCV-POOR in both connectomes. T1 detects",
                     "corazonin in 58.7% of adult nuclei and carries the secretory machinery",
                     "while making no vesicles the detector finds, which is why its corazonin",
                     "call is excluded from our ground truth."))
}

figure_3_supplement <- function() {
  # Two Figure 3 supplement pages, EM first. This page = cytonemes (S10, file supplement-10);
  # figure_3_supplement_membrane() = fusion and multivesicular bodies (S12, supplement-12).
  # T-bar occupancy, type rankings, nulls and sensitivity runs are legend sentences / source data, not panels.
  # (a) is the mesh-based census rank panel, matching figure 3c (cell_dcv_s11_cytoneme_survey_rank_combined,
  #   panel_census_rank_s11()), 12/24 x 2.1 in; the matched-neighbour score histogram
  #   (cell_dcv_s11_cytoneme_neuron_score_combined) is not on the page, its asset kept.
  # Letters: a census rank, both connectomes · b which somata the processes run against (apposition matrix) ·
  #   c EM of each verified process (locator + 4 tiles; IbSpsP dropped: possible false merge at the junction; s-LNv_b's BANC
  #   merge history not checkable) · d CB2919 soma processes and the somata they run against (with CB2280) · e EM at those
  #   contacts and at SIFa -> IPC.
  # 24-col grid. Slot re-saves: R/figures/s11_pages_resave.R (b 12/24, d 9/24, e 9/24 as a 2-column grid); c at its producer's
  #   save (R/figures/panels_s11_cytoneme_em_proof.R, 15/24 cell).
  .seq_reset()
  st <- c("cell_dcv_s11_cytoneme_survey_rank_combined", "cell_dcv_s11_cytoneme_apposition_matrix_fafb",
          "cell_dcv_s11_cytoneme_em_proof_combined", "cell_dcv_s11_cb2919_soma_contact_fafb", "cell_dcv_s11_cytoneme_contact_em_fafb")
  cols <- c(12, 12, 15, 9, 9)
  txt <- list(
    paste("Share of each cell type's neurons with at least one cytoneme (a soma process carrying at least", .cyt_min_np_word(), "NP-DCVs), from the neuron mesh (the",
          "census of Figure 3c), in FAFB and BANC: the mesh-confirmed types, the SIFa neurons (DNc01, DNc02) and clock neurons.",
          "Dot, share; line, 95% Wilson CI; size, neurons; types with 1-2 neurons in a connectome pale, as in Figure 3c. Dashed",
          "lines, each connectome's DCV-poor reference sample. BANC meshes yield more processes than FAFB meshes, so shares compare",
          "within a connectome, not across. Dagger, IbSpsP: unresolved at EM, a possible merge (c)."),
    paste("Which somata the processes run against (FAFB): source types with the most apposition (rows) and each row's two",
          "most-apposed soma types (columns); fill, \u00b5m of process within 100 nm of that soma per source neuron; dot, the two",
          "types share synapses (filled, \u2265 5 in some neuron pair); black frame, above a local-soma permutation null (BH q < 0.1);",
          "triangle, source neurons of both hemispheres contribute."),
    paste("Each verified process in EM, continuous with its soma. Per row: locator (mesh on the EM section plane; gold-brown, the",
          "process's NP-DCVs; 1-4, tile centers) and 2.0 \u00b5m EM tiles: 1 where the process leaves the soma, 2 the next",
          "section, 3 mid-process, 4 the NP-DCV-filled part (arrowheads, NP-DCVs). Outline: the neuron's segment (FAFB",
          "vermilion, BANC blue); gray, other segments. FAFB rows: one segment over every tile in the 2020 automated",
          "segmentation; for OCC02b, a small neighboring profile beside the junction, not on the process, was joined by",
          "proofreading in 2021. s-LNv_b (BANC): merge history not checkable.",
          "IbSpsP (a) is not shown: where its process leaves the soma, the segment crosses a membrane in EM (a possible false merge)."),
    paste("CB2919 soma processes (pink) and the somata they run against: CB2280 (right) and LHAV6a3 and CB2532 (left; orange,",
          "teal). Gray, other neurons whose soma lies within 100 nm of a process; gold, NP-DCVs of the processes; dashed circle,",
          "the soma surface. FlyWire v783 meshes."),
    paste("EM at the contacts, two sections each: CB2919 and CB2280 (right), CB2919 and LHAV6a3 (left), SIFa and an IPC.",
          "Outlines: process pink, apposed neuron orange; arrows, NP-DCVs of the process on the section; 1.6 \u00b5m fields;",
          "bar, 500 nm."))
  P <- Map(function(x, f, t) panel(x, dir = "figure_3", slot_in = f / 24 * PAGE_W, text = t), st, cols, txt)
  dr <- function(...) { a <- c(...); paste0(unlist(Map(function(l, n) strrep(l, n), names(a), a)), collapse = "") }
  design <- paste0("\n", paste(c(dr(A = 12, B = 12), dr(C = 15, D = 9), dr(C = 15, E = 9)), collapse = "\n"), "\n")
  gap <- ROW_GAP_PT / 72; fh <- function(n) get(n, envir = .FIXED_H)
  h1 <- row_h(st[1:2], cols[1:2] / 24, align = FALSE) * PAGE_W     # a histogram beside a heatmap: no shared axis to align
  h2 <- fh(st[4]); h3 <- max(fh(st[3]) - h2 - gap, fh(st[5]))           # c spans d + e
  hs <- rows_in(c(h1, h2, h3) / PAGE_W)
  message("S11 cytoneme page row heights (in): ", paste(round(hs, 2), collapse = " "), " = ", round(sum(hs), 2))
  .check_design(design, length(st), "figure_3_supplement")
  stopifnot(sum(hs) <= PAGE_H_MAX)
  fig <- Reduce(`+`, unname(P)) + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_3_supplement"); .check_tag_order(st, "figure_3_supplement")
  .save(.tags(fig), "3_supplement", PAGE_W, sum(hs), file = "supplement-10",
        title = "NP-DCV-filled processes leaving the soma",
        lead = paste("(a) The share of neurons with a cytoneme, by cell type. (b) The somata the processes run against.",
                     "(c) Each verified process in EM, continuous with its soma. (d, e) CB2919's processes against the somata",
                     "of CB2280 and LHAV6a3, and SIFa against an IPC, in meshes and EM."))
}

figure_3_supplement_membrane <- function() {
  # The paper presents exemplars found by people, not detector results: the detector-based panels
  # (cell_dcv_s11_membrane_em_gallery_banc, cell_dcv_v4_membrane_density_banc, cell_dcv_v4_membrane_comp_combined,
  # cell_dcv_s11_extrasyn_apposition_combined) are not on this page; their producers stay for the ground-truth work.
  # What is shown is fusion (hand-marked) and exemplars. The page is S12 (supplement-12).
  # Letters (re-lettered 2026-11-28 to text order, Results re-arrangement, ASB; the fusion bands moved from a to d):
  # a omega profiles on s-LNv boutons, five sites (cell_dcv_s12v3_omega_em_fafb) · b the zoom on sites 1-3
  # (cell_dcv_s11_omega_zoom_fafb) · c an omega profile in a SIFa soma process (cell_dcv_sifa_cytoneme_omega_fafb) ·
  # d s-LNv_b fusion sites by distance band, FAFB (cell_dcv_s12v2_slnv_fusion_bands_fafb) · e candidate multivesicular
  # bodies, BANC (cell_dcv_s11_mvb_candidate_banc).
  # 28-col grid: row 1 a 28 (one row of locator + five EM fields); rows 2-3 b (14) spans both, c over d on the right (14 each);
  # row 4 e 28. Slot re-saves: f3_slot_resave.R "i" (a, b), s11_pages_resave.R "fusion" (d), panels_mvb_candidate.R (e).
  .seq_reset()
  st <- c("cell_dcv_s12v3_omega_em_fafb", "cell_dcv_s11_omega_zoom_fafb", "cell_dcv_sifa_cytoneme_omega_fafb",
          "cell_dcv_s12v2_slnv_fusion_bands_fafb", "cell_dcv_s11_mvb_candidate_banc")
  cols <- c(28, 14, 14, 14, 28)
  # (e) legend text for the candidate multivesicular bodies
  mvb_txt <- paste("Candidate multivesicular bodies (MVBs) that the BANC mitochondria model labels as mitochondria. Top, a dense",
    "body about 300 nm across in an m_NSC_DMS neurosecretory cell (BANC 720575941470714891; voxel 122894, 18141, 3840 at",
    "4 x 4 x 45 nm), in six consecutive 45 nm sections. It has dense, untextured content and no cristae, small clear vesicles lie",
    "beside it, and the mitochondria model labels its interior in the first four of these sections; the label ends before the",
    "body does. Arrows from the upper right mark the body; arrows from the lower left, a mitochondrion with cristae, for comparison. Bottom, six further candidates in two insulin-producing",
    "cells (m_NSC_DILP), one section each; the model labels five of them. Electron microscopy at 8 nm per pixel; amber, host cell",
    "outline; scale bar, 200 nm. We suspect these bodies are MVBs or lysosomes; their identity is not confirmed.")
  # every entry written here (US English, no internal notes): the producers' auto-collected titles carry "grey", "um" and
  # who located what
  txt <- list(
    paste("Omega profiles on s-LNv boutons (FAFB): five sites on three left s-LNv_b neurons. Locator, the neuron and the",
          "five sites; EM, FAFB v14 4 nm, 600 nm fields; faint orange, the neuron's FlyWire v783 outline; arrows, the pore.",
          "Sites 4 and 5: a vesicle at the membrane, the opening not resolved."),
    paste("The terminal arbor around sites 1-3 of (a) (the two s-LNv_b neurons of Figure 3l): NP-DCVs (magenta), omega (fusion)",
          "profiles (black dots) and docked DCVs (open circles) from CATMAID annotations; sites ringed and numbered as in (a); scale",
          "bar 5 \u00b5m."),
    paste("An omega profile in a SIFa (DNc01) soma process, 5.4 \u00b5m past the soma surface (FAFB): locator and two",
          "consecutive sections."),
    paste("s-LNv_b fusion sites, docked DCVs and NP-DCVs by distance from the presynapse, against caliber-matched cable",
          "(FAFB; 7 neurons, 59 fusion sites, 89 docked DCVs, 14,543 NP-DCVs). Observed / expected against positions on the same",
          "neuron in the same compartment x caliber-decile stratum; pooled, 95% bootstrap CI over neurons; small points, neurons.",
          "s-LNv_b neurons are not efferent, so the paper's efferent exclusion for presynapse analyses removes none here."),
    mvb_txt)
  P <- Map(function(x, f, t) panel(x, dir = "figure_3", slot_in = f / 28 * PAGE_W, text = t), st, cols, txt)
  dr <- function(...) { a <- c(...); paste0(unlist(Map(function(l, n) strrep(l, n), names(a), a)), collapse = "") }
  design <- paste0("\n", paste(c(dr(A = 28), dr(B = 14, C = 14), dr(B = 14, D = 14), dr(E = 28)), collapse = "\n"), "\n")
  gap <- ROW_GAP_PT / 72; fh <- function(n) get(n, envir = .FIXED_H)
  h2 <- fh(st[3]); h3 <- max(fh(st[4]), fh(st[2]) - h2 - gap)                          # b spans c + d
  hs <- rows_in(c(fh(st[1]), h2, h3, fh(st[5])) / PAGE_W)
  message("S12 (fusion page) row heights (in): ", paste(round(hs, 2), collapse = " "), " = ", round(sum(hs), 2))
  .check_design(design, length(P), "figure_3_supplement_membrane")
  stopifnot(sum(hs) <= PAGE_H_MAX)
  fig <- Reduce(`+`, unname(P)) + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_3_supplement_membrane")
  .check_tag_order(st, "figure_3_supplement_membrane")
  .save(.tags(fig), "3_supplement_membrane", PAGE_W, sum(hs), file = "supplement-12",   # S12, after the placement page (citation order)
        title = "DCV fusion and probable multivesicular bodies",
        lead = paste("(a-d) Fusion: omega profiles on s-LNv boutons and the arbor around them, an omega profile in a SIFa soma",
                     "process, and s-LNv_b fusion sites by distance from the presynapse. (e) Candidate multivesicular bodies."))
}
#' figure_7_supplement(n) -- supporting analyses for figure 7's network distances, written as
#' supplement-n. Rows: AL modulators (a-c), the screen (d-f), the sensitivity sweep (g-i). Panels
#' are built by R/figures/build_figure7.R.
figure_7_supplement <- function(n = NULL) {
  if (is.null(n))
    stop("figure_7_supplement(n): pass the supplement number this page takes")
  # ONE supplement for Figure 7 (ASB: "S20 and S21 should be reduced to one S figure"). Left off to fit one page: the
  # gain category profile (7c covers it), the two modulator-similarity matrices, the sNPF rank example, the model
  # equations (in the Methods) and the MIP rank heatmap (the MIP reallocation panel covers it). Letters:
  #   a f7sd_rejections · b f7al_connect · c f7al_mip_realloc · d f7al_flavour (time constant) · e f7al_knobs
  #   f f7al_departures · g f7op_offpath · h f7sens_effects · i f7scg_alignment
  # (i) ADDED 2026-11-22 (ASB approved the Figure 7 rewrite: a group moves drive toward the senses that drive it;
  # R/figures/panels_f7_scg_alignment.R). The page had 0.07 in under PAGE_H_MAX, so (i) is not a new row: it takes the
  # empty cell under (b), which is 1.5 in shorter than its row-mates (a) and (c). Row 1 is two grid rows; a and c span them.
  # The page height does not change, and the builder stops if (i) would make row 1 taller. Letters follow panel() call
  # order (the text cites it last), so (i) sits between (b) and (d) on the page.
  .seq_reset()
  A  <- panel("f7sd_rejections",  dir = "figure_7", slot_in = PAGE_W * 4 / 12)
  B  <- panel("f7al_connect",     dir = "figure_7", slot_in = PAGE_W * 4 / 12)
  C  <- panel("f7al_mip_realloc", dir = "figure_7", slot_in = PAGE_W * 4 / 12)
  D  <- panel("f7al_flavour",     dir = "figure_7", slot_in = PAGE_W * 8 / 12)
  E  <- panel("f7al_knobs",       dir = "figure_7", slot_in = PAGE_W * 4 / 12)
  FF <- panel("f7al_departures",  dir = "figure_7", slot_in = PAGE_W * 8 / 12)
  GG <- panel("f7op_offpath",     dir = "figure_7", slot_in = PAGE_W * 4 / 12)
  H  <- panel("f7sens_effects",   dir = "figure_7", slot_in = PAGE_W)
  I  <- panel("f7scg_alignment",  dir = "figure_7", slot_in = PAGE_W * 4 / 12)
  design <- "
AAAABBBBCCCC
AAAAIIIICCCC
DDDDDDDDEEEE
FFFFFFFFGGGG
HHHHHHHHHHHH
"
  # Row 1 keeps the height a, b and c give it; (b)'s ink plus the row gap is its first grid row, the rest is (i)'s cell.
  gap <- ROW_GAP_PT / 72
  fh <- function(nm) get0(nm, envir = .FIXED_H, ifnotfound = NA_real_)
  r1  <- row_h(c("f7sd_rejections", "f7al_connect", "f7al_mip_realloc"), c(4, 4, 4) / 12) * PAGE_W
  h_i <- row_h("f7scg_alignment", 4 / 12) * PAGE_W
  h_b <- fh("f7al_connect")
  if (is.na(h_b)) stop("figure_7_supplement: f7al_connect has no drawn height (asset missing?), so (i)'s cell under it cannot be sized.")
  if (h_b + gap + h_i > r1 + 1e-6)
    stop(sprintf(paste("figure_7_supplement: f7scg_alignment draws %.2f in tall but the cell under (b) has %.2f in",
                       "(row 1 %.2f in, b %.2f in, gap %.2f in). Re-save it at a smaller h_main; do not grow the page."),
                 h_i, r1 - h_b - gap, r1, h_b, gap))
  hs <- rows_in(c(
    c(h_b, r1 - h_b - gap) / PAGE_W,
    row_h(c("f7al_flavour", "f7al_knobs"), c(8, 4) / 12),
    row_h(c("f7al_departures", "f7op_offpath"), c(8, 4) / 12),
    row_h("f7sens_effects", 1)))
  .check_design(design, 9, "figure_7_supplement", heights = hs)
  stopifnot(sum(hs) <= PAGE_H_MAX)
  fig <- A + B + C + D + E + FF + GG + H + I + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_7_supplement")
  .save(.tags(fig), "7_supplement", PAGE_W, sum(hs), file = paste0("supplement-", n),
        parent = 7,
        panels = c("f7sd_rejections", "f7al_connect", "f7al_mip_realloc", "f7al_flavour", "f7al_knobs", "f7al_departures",
                   "f7op_offpath", "f7sens_effects", "f7scg_alignment"),
        title = "Stability, the time constant, and other measures of the modeled neuromodulation",
        lead = paste(
          "Conventions as in Figure 7: unsigned operator, other sensory channels silenced, pinned at 0.852, gain x1.34",
          "and time constant x3, except (a), which probes gain x1.8, and (h), which varies the largest eigenvalue",
          "(0.75-0.99) and the gain step (1.16-1.55). The time constant leaves the steady state unchanged and is read as",
          "the latency to half of each neuron's steady state. (a) Stability gate. (b) Synapses of lLN2P_b by partner",
          "class. (c) MIP example: change in the share of drive from four glomeruli. (d) Latency change by odor category",
          "under the time constant, z-scored within modulator. (e) Rank departure under gain against time constant.",
          "(f) Kenyon cells against lateral horn, per modulator. (g) Effects on and off the strongest paths. (h) Effects",
          "at the other settings, relative to the main setting. (i) BANC: for each of 35 groups of DCV-rich cell types,",
          "the Spearman correlation, across 24 senses, between a sense's share of the group's sensory input and the change",
          "in that sense's share of drive (mean of 46 target groups) when the group raises its partners' gain, each",
          "relative to the mean of all groups; gray band and dashed line, the 5th-95th percentile and median of the same",
          "correlation between different groups (1,190 pairs). In (a), (g), (h) and (i), efferent neurons are excluded as modulators:",
          "their axons leave the dataset, so their own presynapses are incomplete."))
  invisible(TRUE)
}

figure_2_supplement_coexpression <- function() {
  .seq_reset()   # start this page's own panel sequence
  # (a) exosome-biogenesis, monoamine and lysosome genes against DCV density, FIRST: the Results cite it (the Vmat
  # sentence) before the rest of S7 (re-ordered 2026-11-28 so the text cites S5..., S6a, S7a in order; it was (c));
  # then (b) autocrine pairs and (c) the four-atlas co-expression grid.
  A <- panel("exosome_gene_dcv_correlation_singlecell", dir = "figure_1", slot_in = PAGE_W)
  B <- panel("np_autocrine_pairs_singlecell", dir = "figure_1", slot_in = PAGE_W)
  C <- panel("np_gene_coexpression_combined", dir = "figure_1", slot_in = PAGE_W)
  # Three full-width rows; no "." cells (patchwork 1.3.2).
  design <- "
AAAAAAAAAAAA
BBBBBBBBBBBB
CCCCCCCCCCCC
"
  hs <- rows_in(c(row_h("exosome_gene_dcv_correlation_singlecell", 1),
                  row_h("np_autocrine_pairs_singlecell", 1),
                  row_h("np_gene_coexpression_combined", 1)))
  .check_design(design, 3, "figure_2_supplement_coexpression", heights = hs)
  fig <- A + B + C + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_2_supplement_coexpression")
  .save(.tags(fig), "1_supplement_coexpression", PAGE_W, sum(hs), file = "supplement-7",   # S7, before the gene heatmap page (citation order)
        parent = 2,
        panels = c("exosome_gene_dcv_correlation_singlecell", "np_autocrine_pairs_singlecell",
                   "np_gene_coexpression_combined"),
        title = "Co-expression of neuropeptidergic genes, and of neuropeptides with their receptors",
        lead = paste(
          # rewritten 2026-11-09 (style review): the four atlases as drawn, an entry for (a), no history wording
          "(a) Spearman correlation between each gene's expression and median soma DCV density across",
          "32 nerve-cord hemilineages (Cachero et al. 2026), for neuropeptide-processing, monoamine,",
          "exosome-biogenesis and lysosome genes; filled, BH q < 0.05.",
          "(b) Co-detection of each neuropeptide with its receptor in the Allen central-brain atlas, as",
          "observed over expected; filled points, enriched (one-sided hypergeometric test, BH q < 0.05);",
          "point size, the share of peptide-expressing cells that also express the receptor; triangles,",
          "pairs with weaker evidence for the receptor.",
          "(c) Gene-gene co-expression among the processing machinery, neuropeptide precursors and",
          "discovery genes, in four atlases: Cachero nerve cord, Allen central brain, Kurmangaliyev",
          "optic lobe and \u00d6zel adult optic lobe. Spearman correlation across each atlas's",
          "populations; the block order is fixed across atlases, so the same cell compares the same",
          "pair. The machinery block is brightest in all four: capacity is carried as a module, and",
          "it is not what differs between regions."))
  invisible(TRUE)
}


# figure_2_supplement() -- writes TWO pages:
#   supplement-5: developmental origin, the fan-shaped body, size controls, the metric survey and
#     the transcriptome across hemilineages (FAFB counterpart of the BANC hemilineage ranking).
#   supplement-6: the transcriptomic rule in full, split cell types, machinery, transmitter class
#     and other arthropods.
# Primary-vs-secondary is shown only from the transcriptome (Cachero birthtime, paired within
# hemilineages): in the connectome `putative_primary` is a brain convention and numbered
# hemilineages are VNC, so that contrast is a region confound.
figure_2_supplement <- function() {
  # ---- S3 ------------------------------------------------------------------------------------
  .seq_reset()
  # Letters follow panel() call order, which is the text's citation order (ASB, 2026-10-09):
  #   a soma_dcv_by_fb_layer_fafb · b soma_dcv_vs_soma_volume_combined (size control)
  #   c soma_dcv_metric_correlation_heatmap · d soma_dcv_hemilineage_top_combined
  #   e, f hemilineage_gene_scan_volcano_singlecell, cachero_dcv_vs_np_hemilineage_banc
  #     · g cell_dcv_sensory_peptidergic_types_banc
  #     (BANC, ASB: the brain-only FAFB version cannot hold the nerve-cord afferents)
  #   · h cell_dcv_sensory_examples_banc (ASB: an example neuron of the most DCV-rich
  #     brain and nerve-cord afferent types, in the space right of (g); (g) narrowed to 9/12)
  A <- panel("soma_dcv_by_fb_layer_fafb",               dir = "figure_1", slot_in = PAGE_W / 2)
  B <- panel("soma_dcv_vs_soma_volume_combined",        dir = "figure_1", slot_in = PAGE_W / 2)
  C <- panel("soma_dcv_metric_correlation_heatmap",     dir = "figure_1", slot_in = PAGE_W)
  D <- panel("soma_dcv_hemilineage_top_combined",       dir = "figure_1", slot_in = PAGE_W)
  E <- panel("hemilineage_gene_scan_volcano_singlecell", dir = "figure_1", slot_in = PAGE_W / 2)
  F_<- panel("cachero_dcv_vs_np_hemilineage_banc",       dir = "figure_1", slot_in = PAGE_W / 2)
  # (g, h) crossspecies_rule_consistency / s3f_pooled_pmf: on this page because S5 has no room (its legible candidate
  # labels and cell-DCV facet take the height).
  G <- panel("crossspecies_rule_consistency",           dir = "figure_1", slot_in = PAGE_W / 2)
  H <- panel("s3f_pooled_pmf",                          dir = "figure_1", slot_in = PAGE_W / 2)
  design <- "
AAAAAABBBBBB
CCCCCCCCCCCC
DDDDDDDDDDDD
EEEEEEFFFFFF
GGGGGGHHHHHH
"
  hs <- rows_in(c(
    # align = FALSE (2026-11-04): aligning (a)'s rotated family labels with (b)'s scatter axis cost 0.31 in of
    # blank under (b), the height the page needed when S5 (j, k) moved here as (g, h).
    row_h(c("soma_dcv_by_fb_layer_fafb", "soma_dcv_vs_soma_volume_combined"), c(6, 6) / 12, align = FALSE),
    row_h("soma_dcv_metric_correlation_heatmap", 1),
    row_h("soma_dcv_hemilineage_top_combined", 1),
    row_h(c("hemilineage_gene_scan_volcano_singlecell",
            "cachero_dcv_vs_np_hemilineage_banc"), c(6, 6) / 12),
    row_h(c("crossspecies_rule_consistency", "s3f_pooled_pmf"), c(6, 6) / 12)))
  plots <- list(A, B, C, D, E, F_, G, H)
  .check_design(design, length(plots), "figure_2_supplement", heights = hs)
  fig <- Reduce(`+`, plots) +
    plot_layout(design = design, heights = hs) +
    .annot()
  .check_composition(fig, design, "figure_2_supplement")
  .save(.tags(fig), "1_supplement_rule", PAGE_W, sum(hs), file = "supplement-5",
        # Lead letters re-derived 2026-10-18 from the panel() calls above.
        title = paste("Developmental origin, the fan-shaped body, the size controls, which",
                      "neuronal metrics track somatic DCV density, and the transcriptome across",
                      "hemilineages"),
        # Lead rewritten 2026-11-09 to describe the current panels only (style review: no project history).
        lead = paste("Developmental groupings of soma DCV density, the size control, the survey of neuronal",
                     "metrics, and the single-cell readout that tracks vesicle load across hemilineages.",
                     "Absolute densities differ between connectomes, so every comparison between them is",
                     "made within a connectome.",
                     "(a) Soma NP-DCV density of fan-shaped body layers and cell-type families in FAFB; color,",
                     "the neuropeptide reported for the type; filled circles, protein-level evidence; open",
                     "triangles, RNA evidence only.",
                     "(b) Soma NP-DCV density against soma volume, per neuron, in each connectome. Shade, number",
                     "of neurons per hexagon; black line, least-squares fit on log axes.",
                     "(c) Spearman \u03c1 of each neuronal metric with DCV density, per neuron, in four",
                     "readouts: soma DCV density and DCVs outside the soma per \u03bcm of cable, in FAFB and in",
                     "BANC. Outlined cells, |\u03c1| \u2265 0.1; dash, not measured. Abbreviations: axon-dend.,",
                     "axon-dendrite; 1\u00b0 dend., primary dendrite; mito., mitochondria; vol., volume.",
                     "(d) The hemilineages with the highest and lowest median soma NP-DCV density in each",
                     "region (central brain in FAFB and BANC, BANC nerve cord), and the BANC nerves ranked",
                     "by DCVs per \u03bcm of cable; fill, region.",
                     "(e) Each gene's correlation, across nerve-cord hemilineages, with median soma DCV",
                     "density; dashed lines, permutation thresholds. Gene ontology terms (3,062) ranked by",
                     "their genes' correlations: highest, V-type ATPase, glycolysis, trans-Golgi clathrin",
                     "coats; lowest, RNA splicing.",
                     "(f) Nplp1 detection against median soma NP-DCV density, one point per nerve-cord",
                     "hemilineage.",
                     "(g) Detection of each processing-machinery gene and Nplp1 in four other arthropods,",
                     "beside the Drosophila range; n.o., no ortholog mapped; \u2020, amidation enzyme.",
                     "(h) Number of neuropeptide-precursor and machinery genes detected per cell, in each",
                     "atlas, at a common sequencing depth; solid lines, Drosophila; dashed lines, other",
                     "arthropods. Each atlas's gene pool caps its count.",
                     "On the soma NP-DCV density axes of (a), (b), (d) and (f), dotted lines are percentiles",
                     "of soma NP-DCV density and the gold-brown dashed line is the NP-DCV threshold."))

  # ---- S4 ------------------------------------------------------------------------------------
  # Reset between the two pages, or page two's legend opens with page one's letters.
  .seq_reset()
  # Letters follow panel() call order = plot order = the text's citation order (ASB, 2026-10-09):
  #   a soma_dcv_vs_neurotransmitter_concordant_banc (FIRST since 2026-11-28: the Results cite it before the rest of
  #     S6, so the text cites S5..., S6a, S7a in order; it was e)
  #   b soma_dcv_split_separation_combined · c soma_dcv_split_pair_cosine_combined
  #   d cell_rule_calibration_combined · e soma_dcv_rich_by_region_combined · f rule_candidates_by_region
  #   g np_machinery_prevalence_combined · h np_rich_stage_trajectory_singlecell_stages
  #   i birthtime_peptide_score_singlecell · j np_genes_per_neuron_singlecell (2026-11-22, ASB: "S5, bottom
  #     row, as a new panel j"; the row is g, h, i, j at 8/6/5/5 of 24, (h) and (i) re-saved narrower)
  #   (j, k) crossspecies_rule_consistency / s3f_pooled_pmf moved to S4 (g, h), 2026-11-04 (page budget)
  E2 <- panel("soma_dcv_vs_neurotransmitter_concordant_banc", dir = "figure_1", slot_in = PAGE_W)
  A2 <- panel("soma_dcv_split_separation_combined", dir = "figure_1", slot_in = PAGE_W / 2)
  B2 <- panel("soma_dcv_split_pair_cosine_combined", dir = "figure_1", slot_in = PAGE_W / 2)
  C2 <- panel("cell_rule_calibration_combined",     dir = "figure_1", slot_in = PAGE_W / 2)
  D2 <- panel("soma_dcv_rich_by_region_combined",   dir = "figure_1", slot_in = PAGE_W / 2)
  F2 <- panel("rule_candidates_by_region",          dir = "figure_1", slot_in = PAGE_W)
  G2 <- panel("np_machinery_prevalence_combined",   dir = "figure_1", slot_in = 4 / 12 * PAGE_W)
  H2 <- panel("np_rich_stage_trajectory_singlecell_stages", dir = "figure_1", slot_in = 6 / 24 * PAGE_W)
  I2 <- panel("birthtime_peptide_score_singlecell", dir = "figure_1", slot_in = 5 / 24 * PAGE_W)
  # (j): the legend's counts are read from the producer's summary, the file the panel is checked against.
  np_mult <- utils::read.csv("data/derived/np_multiplicity/np_multiplicity_summary.csv")
  np_mult <- np_mult[np_mult$arm == "main", ]
  stopifnot(nrow(np_mult) == 1)
  J2 <- panel("np_genes_per_neuron_singlecell", dir = "figure_1", slot_in = 5 / 24 * PAGE_W,
              text = sprintf(paste("Number of different neuropeptide precursor genes detected per neuron in the single-cell",
                                   "transcriptome of the adult central brain (Allen et al. 2026), among the %s neurons with at",
                                   "least one of %d precursor genes (a gene counts at two or more reads): each bar is the",
                                   "percentage of those neurons with that number of genes, and the bracket marks the %.0f%%",
                                   "with two or more."),
                             format(np_mult$n_np, big.mark = ","), np_mult$n_genes_panel, 100 * np_mult$frac_multi_of_np))
  # 24 columns (rows 1-4 keep their halves and full widths). (i) and (j) take 5/24 each, under the
  # review's 3/12 floor for a data panel: three and five bars, and (g)'s ten gene groups keep their third (ASB 2026-11-22).
  # design letters are the plots2 order: A = the transmitter panel (S6a), B-E the split / rule halves
  design2 <- "
AAAAAAAAAAAAAAAAAAAAAAAA
BBBBBBBBBBBBCCCCCCCCCCCC
DDDDDDDDDDDDEEEEEEEEEEEE
FFFFFFFFFFFFFFFFFFFFFFFF
GGGGGGGGHHHHHHIIIIIJJJJJ
"
  hs2 <- rows_in(c(
    row_h("soma_dcv_vs_neurotransmitter_concordant_banc", 1),
    row_h(c("soma_dcv_split_separation_combined", "soma_dcv_split_pair_cosine_combined"), c(6, 6) / 12),
    row_h(c("cell_rule_calibration_combined", "soma_dcv_rich_by_region_combined"), c(6, 6) / 12),
    row_h("rule_candidates_by_region", 1),
    row_h(c("np_machinery_prevalence_combined", "np_rich_stage_trajectory_singlecell_stages",
            # x axes on one line: the four panels are SAVED with the axis 1.58 in below their ink top
            # (their producers' h_main), so aligning pads under a point; (h)'s key sets the row height.
            "birthtime_peptide_score_singlecell", "np_genes_per_neuron_singlecell"), c(8, 6, 5, 5) / 24)))
  plots2 <- list(E2, A2, B2, C2, D2, F2, G2, H2, I2, J2)
  .check_design(design2, length(plots2), "figure_2_supplement_b", heights = hs2)
  fig2 <- Reduce(`+`, plots2) +
    plot_layout(design = design2, heights = hs2) +
    .annot()
  .check_composition(fig2, design2, "figure_2_supplement_b")
  .save(.tags(fig2), "1_supplement_rule_b", PAGE_W, sum(hs2), file = "supplement-6",
        title = paste("Candidate subtypes, the transcriptomic rule in full, transmitter class,",
                      "and neuropeptidergic machinery"),
        # Lead re-lettered 2026-11-04 to the panel() calls above (it still carried a pre-10-09 order).
        lead = paste("The transcriptome argument behind Figure S5e, f, and three questions the main",
                     "figure has no room for. (a) Vesicle load by transmitter class, in the soma",
                     "and in the rest of the cell. (b, c) Whether a cell type's DCV counts divide it into",
                     "two groups, and whether such a division is also a wiring one. (d, e) Which",
                     "genes calibrate into a per-cell rule and where, and the regional DCV-rich",
                     "rates, connectome against transcriptome. (f) Which single-cell rule",
                     "recovers the connectome's DCV-rich rate. (g-i) How the",
                     "neuropeptide-processing machinery is expressed across three single-cell",
                     "atlases, across development, and by birth order. (j) How many neuropeptide",
                     "precursor genes one central-brain neuron expresses. Prevalences within one",
                     "dataset are raw detection; comparisons between datasets are depth-matched",
                     "by binomial thinning, and each panel says which it draws."))
}

# Command-line arguments, read explicitly (a bare `args` would resolve to base::args when sourced).
# The script auto-builds only when run directly; see the bottom of the file.
.cli_args <- commandArgs(trailingOnly = TRUE)


# =============================================================================
# figure_6_supplement_vignettes -- the anatomy of every DCV-rich type in the circuit vignettes.
# Renders come from panels_vignette_anatomy.R into figure_4/links/vignette_anatomy_{fafb,banc};
# its index CSV is the one list of what was rendered. Grouped by region (optic lobe, nerve cord,
# central brain), seven tiles per row -- the largest tile that fits the 9 in page.
# =============================================================================
figure_6_supplement_vignettes <- function() {
  .seq_reset()
  idx_path <- file.path(FIGROOT, "figure_6", "links", "vignette_anatomy_index.csv")
  if (!file.exists(idx_path)) stop("no vignette_anatomy_index.csv -- run panels_vignette_anatomy.R first")
  idx <- utils::read.csv(idx_path, stringsAsFactors = FALSE)
  cond <- function(v) ifelse(grepl("^OL", v), "ol", ifelse(grepl("^CB", v), "cb", "vnc"))
  idx$cond <- cond(idx$vignette)
  idx <- idx[order(match(idx$cond, c("ol", "cb", "vnc")), idx$vignette, idx$role != "focus"), ]
  # trim = FALSE: render_chosen_ct() frames every tile of a view class on the same surface bbox,
  # and all tiles are saved 1096 px wide, so they share one scale (see panel_group()). Rows are
  # keyed on the vignette, so a few cord-dwelling members of brain vignettes (and vice versa) sit
  # padded inside a row of the other view.
  grp <- function(cn, name, lead, ncol) {
    m <- idx[idx$cond == cn, ]
    # One tile per cell type: a type in two vignettes of one row has two index rows.
    m <- m[!duplicated(m$asset), ]
    panel_group(m$asset, dir = "figure_6", slot_in = PAGE_W, ncol = ncol, name = name,
                lead = lead, trim = FALSE)
  }
  # (a) and (c) said "grey segmentation meshes with their ... DCV detections in purple" (and (c)
  # explained tiles with "no detections"). panels_vignette_anatomy.R renders every tile with
  # force_mode = "density": neurons coloured by their own soma DCV density, no detections drawn,
  # which is what the page lead and the tiles' own subtitles say. Corrected 2026-10-23.
  # (b) also claimed tpn and MNhl87/88 lack per-vesicle coordinates; BANC has them (v2), and the
  # tiles draw no detections anyway. Cut 2026-10-24.
  A <- grp("ol", "vignette_anatomy_ol",
           paste("Optic-lobe vignettes (FAFB): every DCV-rich cell type of the aMe4, MTe10 and cM08b circuits, member",
                 "neurons drawn from segmentation meshes and colored by their own soma DCV density;",
                 "focus types first within each vignette."), ncol = 7)
  # Nerve cord (b) before central brain (c): the body cites them in that order.
  B <- grp("vnc", "vignette_anatomy_vnc",
           paste("Nerve-cord vignettes (BANC): the DCV-rich types of the IN09A092/IN09A057, IN17A085 and INXXX390 circuits,",
                 "drawn over the nerve-cord surface and colored by their own soma DCV density. Membership",
                 "is the census DCV-rich call; a node dark in a vignette but absent here (the abdominal motor neurons",
                 "of Figure S19f) is a type the census does not score."), ncol = 7)
  C <- grp("cb", "vignette_anatomy_cb",
           paste("Central-brain vignettes (BANC): the DCV-rich types of the CB0823/CB0809, CB2506/CB1022 and DNg26 circuits, member neurons",
                 "drawn from segmentation meshes and colored by their own soma DCV density."), ncol = 7)
  # One colour bar PER DATASET: FAFB and BANC soma-DCV scales differ several-fold, so each
  # dataset's renders use its own 1st-99th percentile (`<dir>_scale.tsv`, written with the renders).
  # HOUSE BARS, UNLETTERED: a key takes no panel letter; each is a short horizontal bar (1 in),
  # no frame, white ticks, title to its LEFT, the same tick set for both datasets. Drawn here at final size (these plots
  # bypass panel()), so sizes are printed points.
  .bar <- function(dir, lab) {
    f <- file.path(FIGROOT, "figure_6", "links", paste0(dir, "_scale.tsv"))
    if (!file.exists(f)) {
      warning("figure_6_supplement_vignettes: ", f, " missing -- the ", lab, " color bar is OMITTED, so ",
              "that row's colour has no key. Re-run R/figures/panels_vignette_anatomy.R.",
              call. = FALSE)
      return(placeholder(paste(lab, "color scale unavailable"), kind = "missing", record = FALSE))
    }
    lim <- utils::read.delim(f); lo <- lim$lo[1]; hi <- lim$hi[1]   # log10 density limits of the renders
    ref <- if (identical(lab, "FAFB")) fafb.meta$soma_dcv_density else banc.dcv.all$banc_soma_dcv_density
    ref <- ref[is.finite(ref) & ref > 0]
    pcts <- c(5, 50, 95, 99)                                          # one tick set for both bars
    at <- stats::quantile(log10(ref), pcts / 100, names = FALSE)
    keep <- at >= lo - 1e-6 & at <= hi + 1e-6
    if (!all(keep)) warning("figure_6_supplement_vignettes: ", lab, " percentile tick(s) ", paste(pcts[!keep], collapse = ", "),
                            " fall outside the render limits -- DROPPED from the bar.", call. = FALSE)
    x0 <- 1.62; bw <- 1.0                                             # bar start and length, inches on the page
    n <- 128; v <- seq(lo, hi, length.out = n)
    bar <- data.frame(x = x0 + (seq_len(n) - 0.5) / n * bw, v = v)
    tk <- data.frame(x = x0 + (at[keep] - lo) / (hi - lo) * bw, lab = pcts[keep])
    ggplot() +
      geom_tile(data = bar, aes(x = x, y = 0.68, fill = v), width = bw / n * 1.02, height = 5 / 72) +
      scale_fill_gradientn(colours = dcv_ramp(256), limits = c(lo, hi), guide = "none") +
      geom_segment(data = tk, aes(x = x, xend = x, y = 0.68 - 2.5 / 72, yend = 0.68 + 2.5 / 72), colour = "white",
                   linewidth = 0.3) +
      geom_text(data = tk, aes(x = x, y = 0.68 - 4 / 72, label = lab), vjust = 1, size = 6 / .pt, family = "Helvetica") +
      annotate("text", x = x0 - 0.06, y = 0.68, label = paste0(lab, " soma DCV density (percentile)"), hjust = 1,
               vjust = 0.5, size = 6 / .pt, family = "Helvetica") +
      coord_cartesian(xlim = c(0, PAGE_W / 2), ylim = c(0.68 - 0.17, 0.68 + 0.06), expand = FALSE) +
      theme_void()
  }
  D <- .bar("vignette_anatomy_fafb", "FAFB")
  E <- .bar("vignette_anatomy_banc", "BANC")

  design <- "
AAAAAAAA
BBBBBBBB
CCCCCCCC
DDDDEEEE
"
  hs <- rows_in(c(row_h("vignette_anatomy_ol", 1), row_h("vignette_anatomy_vnc", 1),
                  row_h("vignette_anatomy_cb", 1), 0.23 / PAGE_W))   # the key row, 0.23 in (rows_in() takes page-width fractions)
  .check_design(design, 5, "6_supplement_vignettes")
  fig <- A + B + C + D + E + plot_layout(design = design, heights = hs) +
    plot_annotation(tag_levels = list(c("a", "b", "c", "", "")))   # the two keys carry no letter
  # PARKED: out of ALL_FIGURES; the Methods sentence about vignette anatomy points to Supplemental Information 2.
  .save(.tags(fig), "6_supplement_vignettes", PAGE_W, sum(hs), file = "supplement-vignettes-parked",
        parent = 6,
        title = "The neurons behind the circuit vignettes",
        lead = paste("Every DCV-rich cell type drawn in the circuit vignettes, rendered from its segmentation meshes",
                     "over the neuropil surface of the connectome its vignette is drawn from. (a) Optic",
                     "lobe, FAFB. (b) Nerve cord, BANC. (c) Central brain, BANC. Each tile names the",
                     "type and its median soma DCV density (DCV volume / soma volume); known neuropeptides are printed",
                     "where the literature has one. Neurons are colored by soma DCV density (magma, bright = high, on a",
                     "log scale), and the bars are marked at the dataset's percentiles. The two unlettered color bars are separate because",
                     "the FAFB and BANC soma-DCV scales differ several-fold: each dataset's renders are",
                     "scaled to its own dataset-wide 1st-99th percentile, so the same color does not",
                     "mean the same density in (a) as in (b) and (c)."))
}

# =============================================================================
# figure_6_supplement_cut -- six further circuit vignettes (the three on figure 6 are e-g), the
# unlettered key, and the full cluster influence matrix (g). Each circuit is drawn in its own
# connectome. The cross-connectome `_other` redraws still build but are on no page.
# =============================================================================
figure_6_supplement_cut <- function() {
  # One row per territory, in Results citation order: optic lobe, central brain, nerve cord.
  .seq_reset()
  ids <- c("OL1_aMe4_fafb", "OL3_cM08b_fafb", "CB2_CB2506_CB1022_banc",
           "CB3_DNg26_banc", "VNC1_IN17A085_banc", "VNC3_INXXX390_banc")
  nm <- sprintf("soma_dcv_vignette_circuit_%s_draw", ids)
  P <- lapply(nm, function(n) panel(n, dir = "figure_6", slot_in = PAGE_W / 3))
  L <- panel("soma_dcv_vignette_circuit_legend", dir = "figure_6", slot_in = PAGE_W,
             lettered = FALSE)   # the key strip carries no tag; the txt agrees
  # The full influence heatmap, full width (ASB, 2026-10-16: keep it on a page).
  H <- panel("soma_dcv_influence_merged_banc", dir = "figure_6", slot_in = PAGE_W)
  design <- "
AAAABBBBCCCC
DDDDEEEEFFFF
GGGGGGGGGGGG
HHHHHHHHHHHH
"
  hs <- rows_in(c(row_h(nm[1:3], rep(4, 3) / 12), row_h(nm[4:6], rep(4, 3) / 12),
                  row_h("soma_dcv_vignette_circuit_legend", 1),
                  row_h("soma_dcv_influence_merged_banc", 1)))
  .check_design(design, 8, "figure_6_supplement_cut")
  fig <- P[[1]] + P[[2]] + P[[3]] + P[[4]] + P[[5]] + P[[6]] + L + H +
    plot_layout(design = design, heights = hs) +
    plot_annotation(tag_levels = list(c(letters[1:6], "", "g")))
  .save(.tags(fig), "6_supplement_cut", PAGE_W, sum(hs), file = "supplement-19",
        title = "Six further DCV-rich circuits, and the full cluster influence matrix",
        lead = paste(
          "Six DCV-rich circuits beyond the three of Figure 6e-g, drawn the same way and in the",
          "connectome each was built from: optic lobe (a, b, FAFB), central brain (c, d, BANC)",
          "and nerve cord (e, f, BANC). The unlettered key also decodes Figure 6e-g. Nodes are",
          "cell types and some pool several types under one label; edges are summed synapses over",
          "both hemispheres.",
          "Node fill is the cell type's soma DCV percentile and its ramp steps at the DCV-rich",
          "cut, so the bar is deliberately non-linear. A black ring marks a focus type and a",
          "black-ringed triangle an afferent whose axonal DCV clears the cell-model cut, a",
          "FAFB-only measurement applied to shared type names. The rows are a hand-drawn",
          "schematic rather than a computed hierarchy, so an edge may run upward. (g) Every",
          "DCV-rich cluster against every sensory group and effector group, seed-normalized adjusted",
          "influence, the matrix that Figure 6d summarizes. In the cluster-to-effector block, efferent neurons",
          "are excluded as seeds but kept as targets: their axons leave the dataset, so their own presynapses are incomplete. Color keys of (g): the two blocks carry separate",
          "scales because they measure different quantities. Left block (viridis, 'from sensory'): influence",
          "of each sensory source group on the cluster; right block (magma, 'to effectors'): influence of",
          "the cluster on each effector group; both are log(influence per source neuron), each on its own",
          "range, and pale blue cells were not measured. The upper strip marks the block (orange, sensory",
          "to cluster; pink, cluster to effector); the lower strip gives the source's body part or the",
          "effector's class, labeled beneath; the strip beside the rows gives the cluster's region (red,",
          "central brain; teal, optic lobe; green, ventral nerve cord)."))
}

# figure_4 -- identifying the neuroendocrine cells of brain and cord, the neuropeptide of motor
# neurons, and what reaches them.
figure_4 <- function() {
  .seq_reset()
  # Current letters, by asset:
  #   a np_proc_motor_enrichment_combined · b, c the two proctolin microscopy images (hand-supplied)
  #   d soma_dcv_vc_sensory_influence_summary_banc (the two brain-cord rho values with intervals)
  #   e soma_dcv_vc_andn_sharing_banc · f soma_dcv_vc_andn_render_banc (its rows and columns as anatomy)
  #   g-i the three neck-crossing vignettes (EN1-EN3)
  # Off this page: soma_dcv_efferent_identity_split_banc and cell_dcv_trio_rule_by_class_banc_rna (to S13,
  # 2026-11-09); soma_dcv_efferent_count_vs_output_banc (retired 2026-10-25); the agreement test and the
  # sensory matrix UMAP are on S16.
  # Row 1 is 48/70/46/28 of 192 (ASB 2026-11-09 evening: "4b and c can be scaled up in size to make full use of the
  # height of their row. a and d can reduce width to make space"; was 28/28/23/17 of 96). (a) and (d) went to their
  # legibility floor (narrower clipped ticks, strips, key, P label: the producers' notes); the images are width-limited,
  # so their widths are in the ratio of their aspects plus the tag gutter, and (b) and (c) draw at one
  # height (Meet, 2026-10-19). 2026-11-25: Meet's updated images (Figure_4B_C.pdf, scale bars on every image; aspects
  # 1.40 and 0.90, was 1.366 and 1.138) moved the split from 63/53 to 70/46.
  F_ <- panel("np_proc_motor_enrichment_combined",      dir = "figure_2", slot_in = 48 / 192 * PAGE_W)
  G_ <- panel(file.path("manual", "proctolin_reporter_cns_meet"), dir = "figure_2", border = 0,
              slot_in = 70 / 192 * PAGE_W, contract = FALSE,   # microscopy: no authored type
              text = paste("Proc-LexA > 13XLexAop2-GFP (green) with nc82 neuropil",
                           "counterstain (magenta): brain, the boxed subesophageal zone enlarged",
                           "below, and the nerve cord -- the reporter labels cells in both halves",
                           "of the CNS. Scale bars 50 um, 25 um in the enlargement."))
  # Scale-bar lengths are printed on the images since Meet's 2026-11-25 update (the 2026-11-04 aesthetic-review ask).
  H_ <- panel(file.path("manual", "ok6_antiproc_merge_meet"), dir = "figure_2", border = 0,
              slot_in = 46 / 192 * PAGE_W, contract = FALSE,   # microscopy: no authored type
              text = paste("OK6-GAL4 > 10XUAS-RFP brain stained with an antibody against proctolin:",
                           "anti-Proc (green) with nc82 (blue), RFP (magenta) with nc82, and the",
                           "merge, with arrows on co-labeled cells -- the protein-level",
                           "confirmation. Scale bar 50 um."))
  # (d) brain-cord agreement in sensory order, visceral / circulatory against motor (simplified 2026-11-09).
  I_ <- panel("soma_dcv_vc_sensory_influence_summary_banc", dir = "figure_4", slot_in = 28 / 192 * PAGE_W)
  # (e, f) the AN/DN sharing matrix, and its neurons rendered beside it (ASB 2026-11-09). 64/32 of 96 since the
  # 2026-11-09 style pass (was 68/28): the page had 2.35 in unused, row 2 got the height, and the render is
  # width-limited, so it needed the extra width to fill the taller row.
  J_ <- panel("soma_dcv_vc_andn_sharing_banc",                 dir = "figure_4", slot_in = 64 / 96 * PAGE_W)
  R_ <- panel("soma_dcv_vc_andn_render_banc",                  dir = "figure_4", slot_in = 32 / 96 * PAGE_W)
  L_ <- panel("soma_dcv_vignette_circuit_EN1_AN05B096_banc_draw", dir = "figure_4", slot_in = 4 / 12 * PAGE_W)
  M_ <- panel("soma_dcv_vignette_circuit_EN2_ANXXX202_banc_draw", dir = "figure_4", slot_in = 4 / 12 * PAGE_W)
  N_ <- panel("soma_dcv_vignette_circuit_EN3_DNp58_banc_draw",    dir = "figure_4", slot_in = 4 / 12 * PAGE_W)
  # The vignettes' own one-line key, unlettered (Wei-Chung Lee, Doc comment 2026-11-03: transmitter colors,
  # edge-width scale, and what the thick black rings mean). Its height came from (g), whose colorbar moved
  # beside its axis title.
  K_ <- panel("soma_dcv_vignette_circuit_key_figure_4", dir = "figure_4", slot_in = PAGE_W, lettered = FALSE)
  # No "." cells (patchwork misassigns plots when a design contains one); area letters sort into the order the plots are passed.
  # 192 columns so row 1 is whole cells (the images' aspect split needs half-columns of 96).
  design <- paste0("\n",
    strrep("A", 48), strrep("B", 70), strrep("C", 46), strrep("D", 28), "\n",
    strrep("E", 128), strrep("F", 64), "\n",
    strrep("G", 64), strrep("H", 64), strrep("I", 64), "\n",
    strrep("J", 192), "\n")
  hs <- rows_in(c(
    row_h(c("np_proc_motor_enrichment_combined", "manual/proctolin_reporter_cns_meet",
            "manual/ok6_antiproc_merge_meet", "soma_dcv_vc_sensory_influence_summary_banc"), c(48, 70, 46, 28) / 192),
    row_h(c("soma_dcv_vc_andn_sharing_banc", "soma_dcv_vc_andn_render_banc"), c(64, 32) / 96),
    row_h(c("soma_dcv_vignette_circuit_EN1_AN05B096_banc_draw",
            "soma_dcv_vignette_circuit_EN2_ANXXX202_banc_draw",
            "soma_dcv_vignette_circuit_EN3_DNp58_banc_draw"), c(4, 4, 4) / 12),
    row_h("soma_dcv_vignette_circuit_key_figure_4", 1)))
  plots <- list(F_, G_, H_, I_, J_, R_, L_, M_, N_, K_)
  .check_design(design, length(plots), "figure 4", heights = hs)
  fig <- Reduce(`+`, plots) +
    plot_layout(design = design, heights = hs) +
    plot_annotation(tag_levels = list(c(letters[1:9], "")))   # the key strip carries no tag
  .save(.tags(fig), 4, PAGE_W, sum(hs),
        title = paste("Identifying the neuroendocrine cells of the brain and nerve cord, the",
                      "neuropeptide of motor neurons, and what reaches them"),
        lead = paste(
          "Motor neurons are neuropeptidergic in their own right (a-c): proctolin is the neuropeptide",
          "most enriched in them, and a proctolin reporter and antibody mark motor neurons of the brain",
          "and cord. (d) How well the order of sensory influence agrees between the brain and nerve-cord",
          "cells of a class (Spearman rho over sensory streams, 95% bootstrap interval), visceral /",
          "circulatory cells against motor neurons. (e) The visceral / circulatory cells share the",
          "ascending and descending neurons that feed them (rows, ascending and descending cell types",
          "ordered by how many visceral / circulatory cell types they supply; bold names are DCV-rich",
          "cell types); (f) those neurons and cells drawn in BANC,",
          "frontal view: ascending green, descending pink, visceral / circulatory black. Three cell",
          "types carry that signal across the neck (g, h, i), two ascending and one descending,",
          "each reaching endocrine output in both ganglia; a node is a CELL type and some pool",
          "several under one label; edge width is the share of the target's input on a log scale,",
          "so a hairline is a weak connection and not an absent one. The unlettered key gives the",
          "transmitter colors, the edge-width scale, node shape (afferent, intrinsic, efferent), node fill",
          "(the type's soma DCV percentile, bright = high, stepping at the DCV-rich cut), and the two black",
          "rings: a focus type, and a sensory type whose axon is DCV-rich in the FAFB cell model."))
}
# Every R-built page as its .save() tag, mains then supplements. build_one() resolves each to its
# builder (via TAG_BUILDER where the function name differs). Figure 2 and the python-assembled
# figure-5 supplements are deliberately absent. Page numbers below were read off each builder's
# `file = "supplement-N"`; re-read them after any renumber.
ALL_FIGURES <- c("1", "3", "4", "5", "6", "7",
                 "1_supplement",              # S1  ground truth
                 "1_supplement_gallery",      # S3  exemplar cell types
                 "1_supplement_rule",         # S5 and S6 (one builder, two pages)
                 "1_supplement_coexpression", # S7  gene-gene co-expression
                 "1_supplement_genes",        # S8 and S15 (one builder, two pages)
                 "3_supplement",              # S10 soma cytonemes (file supplement-10)
                 "3_supplement_placement",    # S11 where DCVs sit along the arbour + antennal-lobe synapses (file supplement-11)
                 "3_supplement_membrane",     # S12 fusion and probable multivesicular bodies (file supplement-12)
                 "4_supplement",              # S13 and S16; numbers in FIGURE_ARGS
                 "6_supplement",              # S18 the DCV-rich groups + same-neuropeptide wiring (S22 merged in, 2026-11-09)
                 "6_supplement_cut",          # S19 further circuits + influence matrix
                 "5_supplement",              # S17 afferent specificity profiles + input / FAFB scatters
                 "7_supplement")              # S20 (S20 + S21 merged 2026-11-12); number in FIGURE_ARGS
# Pages taken out of the paper but kept buildable by hand (their builders stay, so they can come back).
PARKED_PAGES <- c("3_supplement_sifa",       # SIFa reach
                  "1_supplement_optic",      # optic-lobe DCV-rich types
                  "6_supplement_gallery",    # cluster anatomy (the clusters are in figure 6)
                  "6_supplement_vignettes",  # vignette-neuron anatomy
                  "3_supplement_al")         # antennal lobe
# =============================================================================
# =============================================================================
figure_7 <- function() {
  .seq_reset()
  # Figure 7, re-cut 2026-11-12 (Ramin Khajeh's comments; ASB): ONE measure in the main figure, the reallocation of a
  # readout's sensory drive among channels when a DCV-rich modulator raises its partners' gain; the time constant and
  # the other measures moved to S20 (figure_7_supplement). Panels: R/figures/panels_f7_realloc.R (a, c, d),
  # panels_al_dcv_questions.R (b, the olfactory schematic of S12, at its S12 slot width), panels_f7_screendist.R,
  # panels_f7_cluster_effector.R (d-f, the BANC screen; unchanged). The MIP example moved to S20c and (c) became
  # glomerulus level (ASB 2026-11-12). Letters:
  #   a f7_schematic · b cell_dcv_al_schematic · c f7al_realloc · d f7sd_distribution · e f7ce_realloc · f f7st_margin
  # A 168-column grid: row 1 is 20/28 + 8/28 (the schematic keeps its S12 width), rows 2-3 are twelfths.
  A  <- panel("f7_schematic",          dir = "figure_7", slot_in = PAGE_W * 20 / 28)
  B  <- panel("cell_dcv_al_schematic", dir = "figure_3", slot_in = PAGE_W * 8 / 28)
  D  <- panel("f7al_realloc",          dir = "figure_7", slot_in = PAGE_W)
  E  <- panel("f7sd_distribution",     dir = "figure_7", slot_in = PAGE_W * 3 / 12)
  FF <- panel("f7ce_realloc",          dir = "figure_7", slot_in = PAGE_W * 4.5 / 12)
  G  <- panel("f7st_margin",           dir = "figure_7", slot_in = PAGE_W * 4.5 / 12)
  row <- function(...) { a <- c(...); paste(rep(names(a), a), collapse = "") }
  design <- paste("", row(A = 120, B = 48), row(D = 168), row(E = 42, F = 63, G = 63), "", sep = "\n")
  hs <- rows_in(c(
    row_h(c("f7_schematic", "cell_dcv_al_schematic"), c(20 / 28, 8 / 28)),
    row_h("f7al_realloc", 1),
    row_h(c("f7sd_distribution", "f7ce_realloc", "f7st_margin"), c(3, 4.5, 4.5) / 12)))
  .check_design(design, 6, "figure_7", heights = hs)
  fig <- A + B + D + E + FF + G + plot_layout(design = design, heights = hs) + .annot()
  # Bare-number tag "7": a figure_N rename sweep cannot see it, so check it by hand.
  .save(.tags(fig), "7", PAGE_W, sum(hs),
        title = "A DCV-rich neuron that raises its partners' gain reallocates sensory drive",
        lead = paste(
          "Influence is the steady state of a linear model of the unsigned, input-normalized connectome (largest",
          "eigenvalue 0.852), one sensory channel driven at a time with the others silenced. A modulator raises the gain",
          "of its direct postsynaptic partners 1.34-fold. Drive reallocated: the share of a readout neuron's summed",
          "influence that changes channel. (a) Toy network solved with the same model. (b, c) FAFB olfactory subnetwork,",
          "61 channels, read out at lateral horn output neurons and Kenyon cells. (d-f) BANC. Efferent neurons are",
          "excluded as modulators: their axons leave the dataset, so their own presynapses are incomplete."))
  invisible(TRUE)
}

# The same-peptide panels are S20 f-h (figure_6_supplement()).

#' figure_4_supplement(n) -- the panels figure 5 drops, over TWO pages (they need 14.75 in of
#' ink against the 9 in cap). n = c(first, second) supplement numbers (or one number; the second
#' page then takes n + 1). No default: a guessed number would overwrite a live page.
figure_4_supplement <- function(n = NULL) {
  if (is.null(n))
    stop("figure_4_supplement(): pass the FIRST page's supplement number; the second takes n + 1. ",
         "Read the pair from FIGURE_ARGS[[\"5_supplement\"]] -- it moves at every renumber (21 and 24 since 2026-10-25). No default -- a ",
         "guess overwrites a live page with one that looks finished.")

  # ---- page one: what the efferent cells ARE -------------------------------
  .seq_reset()
  # Letters:
  #   a cell_dcv_vnc_endocrine_gallery_banc · b soma_dcv_efferent_identity_split_banc
  #   c cell_dcv_trio_rule_by_class_banc_rna · d soma_dcv_efferent_motor_vs_visceral_banc
  #   e soma_dcv_efferent_cns_output_banc · f soma_dcv_nsc_ascending_input_share_banc
  #   g cell_dcv_efferent_motor_candidates_banc
  A  <- panel("cell_dcv_vnc_endocrine_gallery_banc",      dir = "figure_4", slot_in = PAGE_W)
  IS <- panel("soma_dcv_efferent_identity_split_banc",    dir = "figure_4", slot_in = 4 / 12 * PAGE_W)
  TR <- panel("cell_dcv_trio_rule_by_class_banc_rna",     dir = "figure_2", slot_in = 4 / 12 * PAGE_W)
  C  <- panel("soma_dcv_efferent_motor_vs_visceral_banc", dir = "figure_4", slot_in = 4 / 12 * PAGE_W)
  B  <- panel("soma_dcv_efferent_cns_output_banc",     dir = "figure_4", slot_in = 5 / 12 * PAGE_W)
  D  <- panel("soma_dcv_nsc_ascending_input_share_banc",  dir = "figure_4", slot_in = 7 / 12 * PAGE_W)
  E  <- panel("cell_dcv_efferent_motor_candidates_banc",  dir = "figure_4", slot_in = PAGE_W)
  # No "." cells: the cut and the trio rule share a row with the body-part bars; the scatter with the AN/DN shares.
  d1 <- "
AAAAAAAAAAAA
BBBBCCCCDDDD
EEEEEFFFFFFF
GGGGGGGGGGGG
"
  h1 <- rows_in(c(row_h(c("cell_dcv_vnc_endocrine_gallery_banc"), 1),
                  row_h(c("soma_dcv_efferent_identity_split_banc", "cell_dcv_trio_rule_by_class_banc_rna",
                          "soma_dcv_efferent_motor_vs_visceral_banc"), c(4, 4, 4) / 12, align = TRUE),
                  row_h(c("soma_dcv_efferent_cns_output_banc",
                          "soma_dcv_nsc_ascending_input_share_banc"), c(5, 7) / 12, align = TRUE),
                  row_h(c("cell_dcv_efferent_motor_candidates_banc"), 1)))
  .check_design(d1, 7, "figure 4 supplement, page 1", heights = h1)
  f1 <- A + IS + TR + C + B + D + E + plot_layout(design = d1, heights = h1) + .annot()
  .save(.tags(f1), "4_supplement", PAGE_W, sum(h1), file = paste0("supplement-", n[1]),
        parent = 4,
        panels = c("cell_dcv_vnc_endocrine_gallery_banc", "soma_dcv_efferent_identity_split_banc",
                   "cell_dcv_trio_rule_by_class_banc_rna",
                   "soma_dcv_efferent_motor_vs_visceral_banc", "soma_dcv_efferent_cns_output_banc",
                   "soma_dcv_nsc_ascending_input_share_banc",
                   "cell_dcv_efferent_motor_candidates_banc"),
        title = "The nerve-cord efferent cells behind figure 4, and where their output goes",
        lead = paste(
          "(a) Every DCV-rich efferent neuron of the nerve cord, one tile per cell type, drawn on",
          "a shared window so the tiles can be compared directly; neurons gray, whole-cell",
          "neuropeptidergic DCVs amber. (b) Soma DCV density of the efferent cell types whose identity",
          "is attested by light microscopy, motor against visceral / circulatory, and the cut fitted on",
          "them applied to the other efferents; it flags types the nerve-cord datasets named as motor",
          "that hold endocrine-level loads. (c) Share of each class that is DCV-rich (EM) and that",
          "expresses neuropeptide machinery (RNA), central brain and nerve cord; VC*, BANC's",
          "neurosecretory cells on the EM side and dimm+ cells on the RNA side.",
          "(d) Efferent neurons per body part, motor and visceral",
          "circulatory diverging from a common axis. (e) Somatic DCV density (DCV volume / soma volume) against",
          "the number of output synapses a neuron makes inside the CNS, motor and visceral",
          "circulatory cells apart; dashed, the DCV-rich threshold; bold names are DCV-rich cell types. Only output synapses inside the CNS are",
          "counted, because efferent axons leave the dataset. (f) For central brain and cord separately, the share",
          "of each neurosecretory cell type's input synapses arriving from ascending against",
          "descending neurons; bold names are DCV-rich cell types. (g) The cell types MANC named as motor neurons that BANC still",
          "classes as motor and whose soma DCV density lies above the endocrine cut of (b),",
          "every member drawn as in (a)."))

  # ---- page two: co-control, the budgets, the full sensory matrix, the controls ----------
  .seq_reset()
  # Letters follow panel() call order = plot order = citation order (ASB, 2026-10-09):
  #   a, b soma_dcv_nsc_cocontrol_{direct,influence}_banc
  #   c soma_dcv_vc_sensory_influence_umap_banc (the sensory-influence matrix of the VC types as a UMAP)
  #   d soma_dcv_efferent_agreement_test_banc
  #   e, f soma_dcv_visceral_control_{output,input}_budget_banc
  # Retired 2026-10-25 (on no page; numbers.R computes their rows): soma_dcv_endocrine_candidates_
  # {brain,cord}_banc, soma_dcv_efferent_rich_poor_influence_banc, soma_dcv_efferent_sensory_influence_umap_banc.
  A <- panel("soma_dcv_nsc_cocontrol_direct_banc",           dir = "figure_4", slot_in = 6 / 12 * PAGE_W)
  B <- panel("soma_dcv_nsc_cocontrol_influence_banc",        dir = "figure_4", slot_in = 6 / 12 * PAGE_W)
  E <- panel("soma_dcv_vc_sensory_influence_umap_banc",   dir = "figure_4", slot_in = PAGE_W)
  AT <- panel("soma_dcv_efferent_agreement_test_banc",       dir = "figure_4", slot_in = 3 / 12 * PAGE_W)
  C <- panel("soma_dcv_visceral_control_output_budget_banc", dir = "figure_4", slot_in = 4.5 / 12 * PAGE_W)
  D <- panel("soma_dcv_visceral_control_input_budget_banc",  dir = "figure_4", slot_in = 4.5 / 12 * PAGE_W)
  # 24 columns so the 3 / 4.5 / 4.5 row is whole cells; no "." cells.
  d2 <- "
AAAAAAAAAAAABBBBBBBBBBBB
CCCCCCCCCCCCCCCCCCCCCCCC
DDDDDDEEEEEEEEEFFFFFFFFF
"
  h2 <- rows_in(c(row_h(c("soma_dcv_nsc_cocontrol_direct_banc",
                          "soma_dcv_nsc_cocontrol_influence_banc"), c(6, 6) / 12),
                  row_h("soma_dcv_vc_sensory_influence_umap_banc", 1),
                  row_h(c("soma_dcv_efferent_agreement_test_banc",
                          "soma_dcv_visceral_control_output_budget_banc",
                          "soma_dcv_visceral_control_input_budget_banc"), c(3, 4.5, 4.5) / 12))) # aligned (S18 aesthetic review 2026-11-04): the 0.47 in it was said to cost is free now the page sits well under 9.0 in
  .check_design(d2, 6, "figure 4 supplement, page 2", heights = h2)
  f2 <- A + B + E + AT + C + D + plot_layout(design = d2, heights = h2) + .annot()
  .save(.tags(f2), "4_supplement_b", PAGE_W, sum(h2), file = paste0("supplement-", if (length(n) == 2) n[2] else n + 1),
        parent = 4,
        panels = c("soma_dcv_nsc_cocontrol_direct_banc",
                   "soma_dcv_nsc_cocontrol_influence_banc",
                   "soma_dcv_vc_sensory_influence_umap_banc",
                   "soma_dcv_efferent_agreement_test_banc",
                   "soma_dcv_visceral_control_output_budget_banc",
                   "soma_dcv_visceral_control_input_budget_banc"),
        title = "Which neuroendocrine cells are co-controlled, what every sense drives on each of them, and brain-cord agreement in sensory drive",
        lead = paste(
          "(a, b) Which neuroendocrine cell types share their upstream drive. UMAP of the types'",
          "cosine similarity on their partner-type input shares (a) and on their sensory-influence",
          "profiles ranked within type, i.e. Spearman rho (b), colored by ganglion and labeled by type;",
          "bold names are DCV-rich cell types. Every edge whose SOURCE is neuroendocrine is dropped",
          "before (a) is computed, so two types embed together because the same non-endocrine input",
          "reaches both and not because they synapse onto each other. Most type pairs share no direct",
          "partner, so the layout of (a) carries the ganglion the cell sits in and not finer structure.",
          "(c) Each visceral / circulatory cell type placed by the cosine similarity of its adjusted",
          "sensory-influence profile across the retained sensory source groups (ranked within type);",
          "colored by the type's median soma DCV density as a BANC percentile and by the four most",
          "influential sensory channels (adjusted influence).",
          "(d) How far apart each sensory sub-class ranks between a class's brain and nerve-cord",
          "members (one value per sensory sub-class), visceral / circulatory cells against motor",
          "neurons; paired Wilcoxon signed-rank test.",
          "(e, f) Where the visceral-control cluster's output goes and its input comes from, by",
          "class; bold names are DCV-rich cell types."))
  invisible(list(f1, f2))
}


# figure_6_supplement_gallery -- the per-cluster anatomy gallery (one panel).
figure_6_supplement_gallery <- function() {
  .seq_reset()
  A <- panel("soma_dcv_cluster_anatomy_gallery_combined",  dir = "figure_6", slot_in = PAGE_W)
  design <- "
AAAAAAAAAAAA
"
  hs <- rows_in(row_h("soma_dcv_cluster_anatomy_gallery_combined", 1))
  .check_design(design, 1, "figure_6_supplement_gallery")
  fig <- A + plot_layout(design = design, heights = hs) + .annot()
  # PARKED: the clusters are in figure 6. Out of ALL_FIGURES; its file is named so it cannot collide with a numbered page.
  .save(.tags(fig), "6_supplement_gallery", PAGE_W, sum(hs), file = "supplement-gallery-parked",
        title = "The anatomy of every DCV-rich connectivity cluster",
        # Cut to the legends-style form at the 2026-11-09 style pass (it ran to Results-style argument in capitals);
        # the tile counts left the panel for the stats sidecar and Supplemental Data 4.
        lead = paste("(a) Each connectivity cluster of Figure 6c, headed by its number and name: brain clusters",
                     "first, then C35, the one cluster that spans brain and nerve cord (29% of its neurons in the",
                     "cord), then the nerve-cord clusters, then the DCV-rich afferent (brain) and efferent (brain;",
                     "nerve cord) types that the embedding does not contain. Each is drawn once, from FAFB for the",
                     "brain and from BANC for the nerve cord: neurons in gray, one per side of each cell type with",
                     "a left and a right copy, over the region's neuropil surface, with their detected DCVs as",
                     "amber dots (at most 2,500 per tile). Members are listed in Supplemental Data 4."))
}

# Supplement numbers for the builders that take one. Both stop() without a number on purpose (a
# default could overwrite a live page), so the number is declared here, beside the build order.
FIGURE_ARGS <- list("4_supplement"         = c(13L, 16L),   # S13 and S16 (S14 MNad gallery, S15 FCA between them)
                    "7_supplement"         = 20L)   # S20

build_figures <- function(todo = ALL_FIGURES) {
  # Coverage check on every build, against ALL_FIGURES (not `todo`). Warns, never stops.
  check_build_coverage()
  for (n in todo) build_one(n)
  invisible(todo)
}

# Page tags whose builder function has a different name (the tags moved, the function names stayed).
TAG_BUILDER <- c("1_supplement_gallery"      = "figure_2_supplement_gallery",       # S3
                 "1_supplement_rule"         = "figure_2_supplement",               # S5, S6
                 "1_supplement_genes"        = "figure_2_supplement_2",             # S8, S15
                 "1_supplement_coexpression" = "figure_2_supplement_coexpression")  # S7

#' Build one ALL_FIGURES entry: resolve its builder through TAG_BUILDER, pass its FIGURE_ARGS.
#' build_paper.sh stage 5 calls this too, so the two cannot resolve a page differently.
build_one <- function(n) {
  fn <- if (n %in% names(TAG_BUILDER)) TAG_BUILDER[[n]] else paste0("figure_", n)
  if (!exists(fn, mode = "function")) stop("build_one: no builder `", fn, "` for page tag ", n)
  message("=== building figure ", n, " (", fn, ") ===")
  a <- FIGURE_ARGS[[n]]
  if (is.null(a)) get(fn)() else do.call(get(fn), list(a))
}

#' Warn about any page tag this file can SAVE that the full build never RUNS -- a page outside the
#' build is invisible to every other check. figure_2* python-assembled pages are expected absences.
check_build_coverage <- function() {
  src <- readLines("R/figures/assemble_manuscript.R", warn = FALSE)
  tags <- unique(sub('.*\\.save\\(\\.tags\\([a-z0-9]+\\), "([a-z_0-9]+)".*', "\\1",
                     grep('\\.save\\(\\.tags\\(', src, value = TRUE)))
  tags <- tags[grepl("^[0-9]", tags)]
  # A two-page builder is one ALL_FIGURES entry; its `_b` / `2` sibling tag is covered by it.
  covered <- c(ALL_FIGURES, paste0(ALL_FIGURES, "_b"), paste0(ALL_FIGURES, "2"), PARKED_PAGES)
  gap <- setdiff(tags, covered)
  if (length(gap))
    warning("build coverage: ", length(gap), " page tag(s) this file can save are NOT in ",
            "ALL_FIGURES, so `build_figures()` never writes them -- ",
            paste(gap, collapse = ", "), ". A page outside the build is not stale, not missing a ",
            "manifest and not orphaned, so no other check here can see it.", call. = FALSE)
  else message("build coverage: all ", length(tags), " saveable page tag(s) are in ALL_FIGURES ",
               "(", length(ALL_FIGURES), " entries; figure 5's python-assembled pages are ",
               "deliberately outside this file).")
  invisible(gap)
}
# Figure 6 (afferents, 2026-10-24) and its supplement S25 live in their own builder file
source(file.path("R", "figures", "assemble_figure5.R"))
if (!interactive() && sys.nframe() == 0)
  build_figures(if (length(.cli_args)) .cli_args else ALL_FIGURES)
