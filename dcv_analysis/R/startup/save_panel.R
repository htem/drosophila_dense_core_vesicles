# R/startup/save_panel.R -- Label wrapping, the asset-size guard and save_panel(): the panel save path.
# theme.R sources this file, so source theme.R, not this.

# ---------------------------------------------------------------------------
# wrap_plot_labels() -- make titles fit the canvas they are actually saved at.
# ---------------------------------------------------------------------------
# ggplot does not wrap plot.title / plot.subtitle: it draws them at full length and
# the device clips whatever runs off the edge. That is invisible while a panel is
# saved at 10in wide and only appears once the panel is pinned to its manuscript
# slot (4-5in), where every title in Figure 2 was being sliced mid-word.
#
# Wrapping belongs here, in the save path, not in each panel function: the panel
# does not know the width it will be written at, and hard-wrapping titles by hand
# would have to be redone the moment a slot changes size.
#
# Character budgets come from the theme's own type sizes -- title is rel(1.1) bold
# and subtitle rel(0.9) of base_size. The em factors below are CALIBRATED against
# what actually rendered at 4in, not taken from nominal font metrics: the textbook
# 0.5 em per character assumes lowercase prose, and these titles carry capitals,
# digits and "FAFB"/"BANC", which run far wider. Measured, a 12.1pt bold title fits
# about 9.3 characters per inch and a 9.9pt subtitle about 12.5. The 0.9 factor is
# slack, so a title lands short of the edge rather than flush against it.
wrap_plot_labels <- function(p, width_in, base_size = 11) {
  usable <- max(width_in - 0.35, 1) * 0.9
  budget <- function(pts, em) max(floor(usable / (em * pts / 72)), 12)
  n_title <- budget(base_size * 1.1, 0.70)
  n_sub   <- budget(base_size * 0.9, 0.64)

  rewrap <- function(s, n) {
    if (is.null(s) || !is.character(s) || length(s) != 1 || is.na(s) || !nzchar(s)) return(s)
    # Re-flow across any newlines the panel author put in: those were chosen for a
    # different width and are usually what pushes a line over the edge.
    paste(strwrap(gsub("\n", " ", s), width = n), collapse = "\n")
  }

  # patchwork compositions carry their text in the annotation slot, plain ggplots in $labels
  if (inherits(p, "patchwork") && !is.null(p$patches$annotation)) {
    a <- p$patches$annotation
    p$patches$annotation$title    <- rewrap(a$title, n_title)
    p$patches$annotation$subtitle <- rewrap(a$subtitle, n_sub)
    return(p)
  }
  if (!is.null(p$labels)) {
    p$labels$title    <- rewrap(p$labels$title, n_title)
    p$labels$subtitle <- rewrap(p$labels$subtitle, n_sub)
  }
  p
}

# wrap_axis_titles() -- the same problem, one axis round.
# ---------------------------------------------------------------------------
# ggplot does not wrap axis titles either, and the y title is ROTATED, so its length
# is spent against the panel's HEIGHT rather than its width. At a large axis.title size a y title like
# "colocation enrichment (observed / null fraction)" needs ~4.3 in of run at 14.3 pt
# and the `_main` asset it lands in is ~3.0 in tall, because stripping the title
# block is exactly what reclaims that height. Unwrapped, the text runs off both ends and
# the device clips it.
#
# Wrapping belongs in the save path for the same reason plot titles do -- the panel
# does not know the canvas it will be written at, and the draft and `_main` assets
# have DIFFERENT heights, so the y budget genuinely differs between the two writes.
#
# Budgets reuse wrap_plot_labels()'s calibrated em factors: axis titles are plain
# (not bold) at rel(1.3), so they sit near the subtitle's 0.64 em rather than the
# title's 0.70. The gutters subtracted are the space the OTHER axis's labels and
# title occupy, which the wrapped text cannot use.
# Axis titles wrap to at most this many lines where the canvas allows it.
AXIS_TITLE_MAX_LINES <- 2
# ONE axis title for soma DCV density, paper-wide (ASB 2026-11-01: "make the meaning of the axis clear,
# providing units in brackets"). The Results define DCV density as total DCV volume / soma volume, so the
# bracket is that ratio. 43 characters: it breaks before the bracket onto two lines where one is too short,
# which wrap_axis_titles() now does instead of clipping.
# The unit string alone, for axes whose quantity words differ (left-/right-hemisphere, FAFB/BANC, parent-soma):
# ONE spelling of the unit on every page (review 2026-11-04: figure 1 carried three -- "DCV vol. / soma vol.",
# "DCV / soma volume" and this one).
UNIT_SOMA_DCV <- "(DCV volume / soma volume)"
AXIS_SOMA_DCV <- paste("soma DCV density", UNIT_SOMA_DCV)
# The DCV-rich threshold is fitted on soma NP-DCV density (ROADMAP §790, ASB 2026-11-28): every axis that draws the cut
# carries this metric and these titles, so the line and the axis are one metric.
# ONE TITLE, TWO LINES, EVERYWHERE (laptop1 review of Figure 2, 2026-11-29): line 1 the quantity, line 2 the unit.
# axis_soma_np_dcv("left") / ("FAFB") / ("parent-soma", soma = FALSE) keep a side, dataset or parent prefix on line 1.
# wrap_axis_titles() keeps a title whose second line is exactly this unit as written (see rewrap()).
UNIT_SOMA_NP_DCV <- "(NP-DCV / soma volume)"
axis_soma_np_dcv <- function(prefix = NULL, soma = TRUE)
  paste0(paste(c(prefix, if (soma) "soma", "NP-DCV density"), collapse = " "), "\n", UNIT_SOMA_NP_DCV)
AXIS_SOMA_NP_DCV <- axis_soma_np_dcv()

wrap_axis_titles <- function(p, width_in, height_in, base_size = 11, one_line = TRUE) {
  # A patchwork keeps its LAST plot in the object itself and the rest in
  # `$patches$plots`. Wrapping only `p$labels` therefore reaches exactly one sub-plot
  # and silently leaves the others clipped -- which is what happened on
  # cell_dcv_extrasynaptic_clusters_fafb, where the lower plot's x title wrapped and
  # the upper one's stayed sliced. Recurse, and give each sub-plot its CELL size, not
  # the composition's.
  #
  # ncol/nrow are taken from the layout when patchwork has them and otherwise
  # estimated as a near-square grid, which is patchwork's own default. The estimate
  # can be wrong for an explicit `design`, but it errs by wrapping a word early
  # rather than by leaving text clipped, so a wrong guess costs a line break and not
  # a lost label.
  if (inherits(p, "patchwork")) {
    subs <- p$patches$plots
    lay  <- p$patches$layout
    n    <- length(subs) + 1
    nc   <- if (!is.null(lay$ncol)) lay$ncol else ceiling(sqrt(n))
    nr   <- if (!is.null(lay$nrow)) lay$nrow else ceiling(n / max(nc, 1))
    w1   <- width_in  / max(nc, 1)
    h1   <- height_in / max(nr, 1)
    # THE EQUAL SPLIT IS WRONG FOR UNEQUAL-WIDTH COMPOSITES, AND FIXING IT IS HARDER THAN IT
    # LOOKS. Recorded 2026-09-03 after an attempt that was inert, so the next one starts from
    # the measured structure instead of from the same guess.
    # The symptom: `panels_cachero_metric_comparison` passes plot_layout(widths = c(1.25, 1, 1)),
    # so its columns are 6.67 / 5.34 / 5.34 in on a 17.353 in canvas while this split assumes
    # 5.78 -- and (c)'s x title is cut at "log-normalised (log axi" while the wide column's is
    # fine. Three other builders pass `widths` too (panels_optic_lobe_data_quality,
    # panels_partner_replication, panels_vnc_endocrine).
    # WHY READING `lay$widths` HERE DOES NOT WORK. For a nested composition
    # `(A|B|C) / (D|E|F)`, measured directly rather than assumed:
    #     length(p$patches$plots) == 2     # the two ROWS, not six panels
    #     lay$ncol                 == 1    # one column of two rows
    #     lay$widths               == c(1.25, 1, 1)   # length 3 against nc == 1
    #     inherits(p$patches$plots[[1]], "patchwork") == TRUE
    # So `widths` is held at the TOP level while the columns it describes live one level down,
    # inside each row's own patchwork -- which carries no `widths` of its own. Any guard of the
    # form `length(ws) == nc` fails here and falls back to this equal split, which is exactly
    # what the inert attempt did.
    # A REAL FIX has to push the top-level `widths` DOWN into the nested row patchworks when
    # nc == 1 and the sub-plots are themselves patchworks, and know that `widths` may be a unit
    # rather than a numeric. Worth doing once, not worth guessing at again.
    if (length(subs))
      p$patches$plots <- lapply(subs, wrap_axis_titles, w1, h1, base_size, one_line)
    return(.wrap_axis_titles_one(p, w1, h1, base_size, one_line))
  }
  .wrap_axis_titles_one(p, width_in, height_in, base_size, one_line)
}

#' the single-plot case: wrap `x` against the width and `y` against the HEIGHT (rotated)
#' Guard against a subtitle that sprintf() silently emptied.
#'
#' `sprintf()` with ANY zero-length argument returns character(0), not an error -- so a legend
#' built from a value that failed to load renders as a panel with no subtitle at all, which
#' looks like a panel that was never given one.
.check_labels_nonempty <- function(p, name) {
  for (k in c("title", "subtitle")) {
    v <- p$labels[[k]]
    if (!is.null(v) && length(v) == 0)
      stop("save_panel(", name, "): the ", k, " is character(0). sprintf() returns that ",
           "whenever one of its arguments has length zero, so a value used to build it is ",
           "missing -- the panel would have shipped with no ", k, " and nothing would warn.")
  }
  invisible(TRUE)
}

.wrap_axis_titles_one <- function(p, width_in, height_in, base_size = 11, one_line = FALSE) {
  if (is.null(p$labels)) return(p)
  pts <- base_size * 1.3
  chars <- function(run_in) max(floor(max(run_in, 1) / (0.64 * pts / 72)), 12)
  n_x <- chars((width_in  - 1.00) * 0.95)   # gutter: y-axis labels + y title
  n_y <- chars((height_in - 0.80) * 0.95)   # gutter: x-axis labels + x title

  # A LINE CAP, because the wrap width alone produces four-line axis titles; labels run onto two
  # lines at most. On a 2.74 in panel the width budget above comes out at ~13 characters, so
  # "left hemisphere soma DCV density" would become "left / hemisphere / soma DCV / density" -- four lines of title under a rotated tick strip,
  # which is most of a small panel's height.
  #
  # NOTE this function deliberately DESTROYS any newline the panel author wrote
  # (`gsub("\n", " ", s)`) and re-flows from scratch, so an explicit "\n" in `labs()` cannot
  # fix it -- the cap has to live here. That is also why the fix belongs in one place rather
  # than in each panel: every panel in the paper inherits it.
  #
  # The cap widens the wrap until the text fits in `max_lines`, but never past `hard`, the
  # width the canvas can actually show. So a genuinely long title still wraps to three lines
  # rather than being widened into the margin and clipped -- the cap is a preference, not a
  # promise, and it fails towards legibility.
  # ONE-LINE OPT-OUT (ASB, 2026-09-16: "axis labels should run on 1 line, not 2-3 as
  # currently"). A builder sets attr(p, "axis_one_line") <- TRUE and its axis titles are left
  # alone. This exists because on a 2.74 in canvas the budgets above come out at 13 characters
  # for x and 12 for y, so even "left soma DCV" (13) wraps -- strwrap breaks when the line
  # would REACH the width, not exceed it. Shortening the text to fit 12 characters would cost
  # the quantity ("left soma", "FAFB soma"), which is worse than the wrap it avoids.
  # It is deliberately opt-IN: the default is unchanged for every other panel in the paper,
  # and a builder that takes it is promising its titles are short enough for its own canvas.
  # The cost if that promise is broken is a CLIPPED title, which this file elsewhere calls the
  # dangerous kind -- so check the built panel, which is why these four were opened.
  # KEYED ON THE PINNED PANEL BOX, not on an attribute. save_panel() runs the plot through
  # strip_plot_labels() first, and an attribute set by a builder may not survive that; the
  # THEME does, and it is also the semantically right test. A panel that pins panel.widths /
  # panel.heights has declared its data region in inches, so the furniture is whatever is left
  # over -- which is exactly the quantity the `width_in - 1.00` gutter above is guessing at,
  # and guessing wrong. theme_fig1_scatter() is the only thing in the paper that pins both.
  # Either a builder ASKS for it (save_panel(axis_one_line = TRUE)), or the plot pins its
  # data region in inches, which makes the canvas-derived gutter guess invalid anyway.
  .one_line <- isTRUE(one_line) ||
    (!is.null(p$theme$panel.widths) && !is.null(p$theme$panel.heights))
  rewrap <- function(s, n, hard = n, max_lines = AXIS_TITLE_MAX_LINES) {
    if (is.null(s) || !is.character(s) || length(s) != 1 || is.na(s) || !nzchar(s)) return(s)
    flat <- gsub("\n", " ", s)
    # The shared soma NP-DCV title (axis_soma_np_dcv()) is already in its two-line form: keep it as written.
    if (identical(strsplit(s, "\n", fixed = TRUE)[[1]][-1], UNIT_SOMA_NP_DCV)) return(s)
    # A title stacked by hand on THREE or more lines is kept as written (2026-11-28: the NP-DCV unit line is longer than
    # some short panels, and the bracket split alone still ran past the canvas). The builder owns it: open the PNG.
    if (.one_line && length(strsplit(s, "\n", fixed = TRUE)[[1]]) >= 3) return(s)
    # TWO LINES ALLOWED SINCE 2026-11-01 (ASB: "Axis text should run in one line or at most two").
    # one_line now means "one line when it fits": a title longer than the run takes a SECOND line
    # instead of being clipped, which is the failure the clip warning below exists to catch.
    if (.one_line) {
      if (nchar(flat) <= hard) return(flat)
      # Units in brackets (criterion 16) make the bracket the natural break: "co-detection" over
      # "(observed / expected)". Otherwise the narrowest wrap that still fits in two lines.
      br <- regexpr(" \\(", flat)
      # only a bracket with substance gets its own line: a lone "(%)" under "cells meeting rule" reads as debris
      if (br > 0 && nchar(flat) - br >= 8)
        return(paste(substr(flat, 1, br - 1), substr(flat, br + 1, nchar(flat)), sep = "\n"))
      for (wd in seq(max(ceiling(nchar(flat) / 2), 12), max(hard, nchar(flat)))) {
        two <- strwrap(flat, width = wd)
        if (length(two) <= 2) return(paste(two, collapse = "\n"))
      }
      return(flat)
    }
    out <- strwrap(flat, width = n)
    if (length(out) > max_lines && hard > n) {
      n2 <- min(hard, max(n, ceiling(nchar(flat) / max_lines) + 2))
      out <- strwrap(flat, width = n2)
    }
    paste(out, collapse = "\n")
  }
  # ASSIGNING NULL TO A LIST ELEMENT REMOVES IT, and that is not a no-op here.
  # `labs(x = NULL)` stores a PRESENT-but-NULL entry, and it is the presence of that entry
  # that suppresses the title. Writing `p$labels$x <- rewrap(NULL, n)` deletes the entry, so
  # ggplot falls back to the label it derives from the mapping and draws the raw column name
  # -- figure 3's (d) carried `labs(x = NULL)` and rendered a bare "x" under its axis. It
  # looked like a stray annotation, not like a wrapper overwriting an author's intent.
  # Measured: names(p$labels) goes x,y -> y through this function and get_labs()$x becomes "x".
  # So only assign when there is actually a string to wrap.
  # `hard` is what the canvas can show along that axis: the full width for x, the full height
  # for the rotated y title. The wrap width above is the CONSERVATIVE estimate that leaves room
  # for the opposite axis's furniture; `hard` is the point past which text would be clipped.
  # COORD_FLIP SWAPS WHICH DIMENSION EACH TITLE IS SPENT AGAINST. Under a flip the y title is
  # drawn HORIZONTALLY along the bottom, so its run is the panel's WIDTH, and the x title is
  # rotated up the side against the HEIGHT. Budgeting them the unflipped way charges the y
  # title the panel's height, which on a short panel is a fraction of what it really has:
  # cell_dcv_load_structure_fafb (5.48 x 2.6 in, flipped) was allowed 13 characters when it had
  # 5.48 in of run, so "DCV-load variance, over chance" broke into THREE lines under a panel
  # whose own comment reads "TWO LINES MAXIMUM". The cap could not rescue it either, because
  # the cap only widens while `hard > n` and `hard` was the same too-small height.
  flipped <- inherits(p$coordinates, "CoordFlip")
  wx <- if (flipped) height_in else width_in
  wy <- if (flipped) width_in  else height_in
  nx <- if (flipped) n_y else n_x
  ny <- if (flipped) n_x else n_y
  if (!is.null(p$labels$x)) p$labels$x <- rewrap(p$labels$x, nx, chars(wx * 0.98))
  if (!is.null(p$labels$y)) p$labels$y <- rewrap(p$labels$y, ny, chars(wy * 0.98))
  # WARN WHEN A TITLE WRAPPED AND THE BUILDER DID NOT ASK FOR IT (ASB, 2026-09-21: axis titles
  # on ONE line, "I keep having to say this"). The criterion is in the aesthetic-review
  # skill and is checked BY EYE, which is why it survives a rebuild --
  # a wrapped title is not an error, renders cleanly, and passes every textual check.
  # This does NOT force one_line: the comment above records that an unwrappable title is
  # CLIPPED instead, which is worse. It makes the wrap audible so the builder can either pass
  # axis_one_line = TRUE or shorten the text -- the two fixes that actually work.
  # AND THE OTHER HALF, added the same day after it bit immediately. `axis_one_line = TRUE` on
  # soma_dcv_known_peptides_banc left "somatic DCV density" one line long and CLIPPED its final
  # "y" against the top of the panel -- the failure this file calls the dangerous kind, because
  # the asset still renders as a finished figure. The wrap warning above could not see it: there
  # was no wrap. So one_line gets its own check, against the same `hard` run the wrapper uses.
  if (.one_line) {
    for (ax in c("x", "y")) {
      lab <- p$labels[[ax]]
      run <- if (ax == "x") wx else wy
      # judged per LINE: a title wrapped to two lines (allowed) clips only if a
      # line, or a third line, still overruns
      lines <- if (is.character(lab) && length(lab) == 1 && !is.na(lab)) strsplit(lab, "\n", fixed = TRUE)[[1]] else character(0)
      if (length(lines) == 2 && all(nchar(lines) <= chars(run * 0.98)))
        message(sprintf("wrap_axis_titles: the %s title takes two lines (allowed) -- \"%s\"", ax,
                        paste(lines, collapse = " / ")))
      if (length(lines) && length(lines) < 3 && nzchar(lab) &&
          any(nchar(lines) > chars(run * 0.98)))
        warning(sprintf(paste0("wrap_axis_titles: axis_one_line = TRUE but the %s title is %d ",
                               "characters and only about %d fit the %.2f in run -- \"%s\" will ",
                               "be CLIPPED, not wrapped. Shorten the title, or give the panel ",
                               "more %s (h_main), rather than leaving one_line on."),
                        ax, nchar(lab), chars(run * 0.98), run, lab,
                        if (ax == "x") "width" else "height"), call. = FALSE)
    }
  }
  if (!.one_line) {
    for (ax in c("x", "y")) {
      lab <- p$labels[[ax]]
      if (is.character(lab) && length(lab) == 1 && !is.na(lab) && grepl("\n", lab))
        warning(sprintf(paste0("wrap_axis_titles: the %s title wrapped to %d lines -- \"%s\". ",
                               "House rule: one line, two at most (ASB 2026-11-01). Either pass axis_one_line = TRUE to ",
                               "save_panel() (safe when the text is shorter than the panel run, ",
                               "which the %.2f in budget here under-estimates) or shorten the ",
                               "title. Canvas %.2f x %.2f in."),
                        ax, lengths(regmatches(lab, gregexpr("\n", lab))) + 1L,
                        gsub("\n", " / ", lab), if (ax == "x") wx else wy,
                        width_in, height_in), call. = FALSE)
    }
  }
  p
}


# ---------------------------------------------------------------------------
# Size guard on written assets
# ---------------------------------------------------------------------------
# Never commit a file over 100 MB (GitHub rejects it at push); aim to stay under ~50 MB. A panel that
# renders many meshes as VECTOR breaches that silently -- 276 BANC meshes produce a 387 MB PDF --
# because a big file is still a valid file.
# This warns at write time, names the file and the fix.
.PANEL_PDF_WARN_MB <- 20
.check_asset_size <- function(path) {
  if (!file.exists(path)) return(invisible(NULL))
  bytes <- file.info(path)$size
  mb <- bytes / 1024^2
  # THE LOWER BOUND, ADDED 2026-09-02 AFTER IT COST A PAGE. This function guarded only the
  # UPPER bound, so a device that failed mid-write left a ZERO-BYTE file and save_panel() went
  # on to print "wrote ...". Two were found on disk by the aesthetic review: figure_S18.pdf
  # (0 bytes, written by a run that reported success and whose .png was fine) and
  # cell_dcv_extrasynaptic_ecdf_fafb_main.pdf -- a `_main` asset a page ASSEMBLES FROM, so the
  # failure was one rebuild away from a blank panel on figure 4. This is the graceful-fallback
  # tenet exactly: the degraded output was indistinguishable from the intended one, and the
  # only reason it surfaced is that pdftoppm refused to render the page.
  # A real panel PDF is tens of KB at minimum; 2 KB is comfortably below any of ours.
  if (isTRUE(bytes < 2048)) {
    warning(sprintf(paste0("save_panel/.save: %s is %d BYTES -- the graphics device wrote ",
                           "nothing usable. The asset is BROKEN, not small: re-run the builder ",
                           "and check the device (cairo_pdf) did not error. Do NOT assemble a ",
                           "page from this file."),
                    basename(path), as.integer(bytes)), call. = FALSE)
  }
  if (isTRUE(mb > .PANEL_PDF_WARN_MB)) {
    warning(sprintf(paste0("save_panel: %s is %.0f MB. The repo ceiling is 100 MB and the target ",
                           "is 50. If this panel draws meshes or very many points, wrap the heavy ",
                           "geoms in ggrastr::rasterise() -- vector output of mesh geometry is ",
                           "unusable in an illustrator anyway."),
                    basename(path), mb), call. = FALSE)
  }
  invisible(mb)
}

# ---------------------------------------------------------------------------
# Panel saving: a DRAFT asset and a PUBLICATION asset from one plot object
# ---------------------------------------------------------------------------
# Panels carry a title and a two-to-four line subtitle. That is exactly right while
# a panel is being reviewed on its own -- it says what the reader is looking at and
# what the caveats are -- and exactly wrong in an assembled figure, where eight of
# them turn the page into a wall of 7pt grey text. In a paper that material belongs
# in the legend.
#
# So every panel is written twice. `<name>.png/pdf` keeps the text and is the draft
# asset. `<name>_main.png/pdf` has it stripped and is what the figure assembles from.
# The text itself is written to `<name>.labs.tsv`, which the assembler collects into
# a draft legend, so removing it from the figure does not lose it.

# A patchwork carries text in TWO places: its own plot_annotation, and the labs() of every
# sub-plot inside it. `strip_plot_labels()` used to clear only the first and return early, so
# a composite's sub-panel headings survived into the `_main` asset and were drawn on the
# assembled page -- next to a legend that exists to carry exactly those words. 18 panel
# scripts build composites this way (ASB flagged it on figure 6e, 2026-08-05).
#
# The two functions below are a PAIR and must stay consistent: whatever `strip` removes,
# `collect` must have gathered first, or the words are not moved to the legend but SILENTLY
# LOST -- which is worse than leaving them drawn.
# THE EXEMPTION. Not every sub-plot in a composite is a panel: some are hand-built colour bars
# and scale keys, and their heading is a SCALE LABEL that must stay on the page. The two in this
# repo -- now just `.dcv_legend_plot()` (panels_dcv_spatial_density.R) -- happens to draw its
# heading with annotate()/geom_text() rather than labs(), so it is already immune and needs no
# marker. (`colour_bar()` in assemble_manuscript.R was an uncalled duplicate of it and was
# deleted 2026-08-13; it is in the history if ever wanted.) This hook exists for the next one, which
# may not be: mark any sub-plot whose labs(title=) is load-bearing with `keep_plot_labels()` and
# both functions below will leave it alone. Checked before writing this: every OTHER sub-panel
# title across the 18 composites is a sentence-like claim, i.e. legend material.
keep_plot_labels <- function(p) { attr(p, "dcv_keep_labels") <- TRUE; p }
.keeps_labels <- function(p) isTRUE(attr(p, "dcv_keep_labels"))

.sub_plots <- function(p) {
  if (!inherits(p, "patchwork")) return(list())
  kids <- if (!is.null(p$patches$plots)) p$patches$plots else list()
  # RECURSE INTO NESTED PATCHWORKS (2026-09-03). Without this a sub-panel inside a nested
  # composition loses its title and subtitle ENTIRELY: strip_plot_labels() removes it from the
  # `_main` (it does recurse), and this function never sees it, so it is not collected into the
  # `.labs.tsv` either. The text appears nowhere -- not on the page, not in the legend.
  # Minimal repro, before the fix: `(pA | (pB / pC))` collects A and C and drops B.
  # Found in `vnc_endocrine_landscape_banc`, composed exactly that way
  # (panels_vnc_endocrine.R:116): its middle sub-panel's "The VNC neuropeptide landscape /
  # DCV-rich VNC cell types expressing each known neuropeptide" was in neither asset nor sidecar.
  # `c(kids, list(p))` already covers the LAST plot, which patchwork stores on the object itself
  # rather than in $patches$plots; what was missing is the interior of any nested composition.
  nested <- unlist(lapply(kids, function(q)
    if (inherits(q, "patchwork")) .sub_plots(q) else list()), recursive = FALSE)
  Filter(function(q) !.keeps_labels(q), c(kids, nested, list(p)))
}

plot_label_text <- function(p) {
  one <- function(x) if (is.null(x) || !is.character(x) || length(x) != 1 || is.na(x)) NA_character_
                     else gsub("[ \t]+", " ", gsub("\n", " ", x))
  src <- if (inherits(p, "patchwork") && !is.null(p$patches$annotation)) p$patches$annotation else p$labels
  out <- list(title = one(src$title), subtitle = one(src$subtitle), caption = one(src$caption))

  subs <- unlist(lapply(.sub_plots(p), function(q) {
    if (!inherits(q, "ggplot")) return(NULL)
    txt <- c(one(q$labels$title), one(q$labels$subtitle))
    txt[!is.na(txt) & nzchar(txt)]
  }), use.names = FALSE)
  subs <- setdiff(unique(subs), stats::na.omit(c(out$title, out$subtitle)))
  if (length(subs)) {
    extra <- paste(subs, collapse = " ")
    out$subtitle <- if (is.na(out$subtitle)) extra else paste(out$subtitle, extra)
  }
  out
}

strip_plot_labels <- function(p) {
  .clear <- function(q) {
    if (inherits(q, "ggplot")) {
      q$labels$title <- NULL; q$labels$subtitle <- NULL; q$labels$caption <- NULL
    }
    q
  }
  if (.keeps_labels(p)) return(p)
  if (inherits(p, "patchwork")) {
    if (!is.null(p$patches$annotation)) {
      p$patches$annotation$title <- NULL; p$patches$annotation$subtitle <- NULL
      p$patches$annotation$caption <- NULL
    }
    # RECURSE -- without this a composite keeps every sub-panel heading in `_main`.
    if (!is.null(p$patches$plots) && length(p$patches$plots))
      p$patches$plots <- lapply(p$patches$plots, function(q)
        if (.keeps_labels(q)) q else strip_plot_labels(q))
    return(.clear(p))
  }
  .clear(p)
}

# Height the title+subtitle block occupies, so the publication panel can be saved
# that much shorter. Without this the data area simply stretches into the freed
# space and every panel in a row ends up a different shape.
label_block_height <- function(labs, width_in, base_size = 11) {
  wrapped_lines <- function(s, pts, em) {
    if (is.na(s) || !nzchar(s)) return(0)
    n <- max(floor((max(width_in - 0.35, 1) * 0.9) / (em * pts / 72)), 12)
    length(strwrap(s, width = n))
  }
  nt <- wrapped_lines(labs$title,    base_size * 1.1, 0.70)
  ns <- wrapped_lines(labs$subtitle, base_size * 0.9, 0.64)
  (nt * base_size * 1.1 * 1.2 + ns * base_size * 0.9 * 1.2) / 72 +
    (if (nt) 6/72 else 0) + (if (ns) 8/72 else 0)
}

#' @param h_main pin the height of the `_main` asset instead of deriving it from how
#'   much room the title block gave back. Panels that must share a PHYSICAL plotting
#'   area (figure 2 a/b/c) cannot have that height set by how long their titles happen
#'   to be: the freed height is what sizes the panel box, so two panels saved at the
#'   same `w`/`h` still come out different shapes if one has a three-line subtitle.
#' @param p_main the plot to write as the `_main` asset, when it differs from the draft
#'   by more than its title block. Used by the exemplar renderings, whose draft asset
#'   keeps its own colour bar (a panel reviewed alone needs its scale) while the
# ATOMIC ASSET WRITES. ggsave() writes IN PLACE, so a process killed mid-write leaves
# the TARGET at zero bytes -- and the target is usually a tracked, previously-good asset.
# Writing to a sibling temp file and renaming makes the failure mode "the old file survives"
# instead of "the good file is destroyed". rename() within a directory is atomic on any POSIX
# filesystem, and keeping the temp in the SAME directory is what guarantees it is not a cross-
# device copy. The extension is preserved because ggsave picks its device from it.
.ggsave_atomic <- function(path, ...) {
  tmp <- file.path(dirname(path),
                   sprintf(".%s.tmp%d%s", basename(tools::file_path_sans_ext(path)),
                           Sys.getpid(), paste0(".", tools::file_ext(path))))
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  ggplot2::ggsave(tmp, ...)
  # THE FLOOR IS 2 KB FOR A PDF, NOT 1 BYTE (raised 2026-09-03). `size < 1` only catches a
  # device that wrote NOTHING. cairo_pdf can also emit a structurally VALID but empty page --
  # 959 bytes, header and trailer with no content -- which sailed through this guard and was
  # renamed into place over whatever was there before. `.check_asset_size` then warned, but by
  # then the good asset was already gone, which is how a 959-byte
  # soma_dcv_cluster_meshes_banc.pdf came to be committed with its warning firing on every
  # build of that panel.
  # Refusing the RENAME is the difference between "the old file survives" and "warned after the
  # good file was destroyed" -- the same trade this function was written for, applied to the
  # failure it did not cover.
  # SAME 2048 as .check_asset_size, and PDF-ONLY on purpose: that threshold is reasoned about
  # panel PDFs ("a real panel PDF is tens of KB at minimum"), and a small PNG -- a spacer, a
  # one-glyph key -- can legitimately be under 2 KB. Applying it to every type would refuse
  # good assets.
  floor_b <- if (identical(tolower(tools::file_ext(path)), "pdf")) 2048 else 1
  sz <- if (file.exists(tmp)) file.info(tmp)$size else 0
  if (!file.exists(tmp) || sz < floor_b) {
    warning("save_panel: ", basename(path), " rendered to ", as.integer(sz), " BYTES (floor ",
            floor_b, ") -- the graphics device wrote nothing usable. The existing file is left ",
            "UNTOUCHED rather than replaced with a broken one. Re-run the builder and check the ",
            "device did not error.", call. = FALSE)
    return(invisible(FALSE))
  }
  ok <- file.rename(tmp, path)
  if (!ok) warning("save_panel: could not move ", tmp, " into place as ", path, call. = FALSE)
  invisible(ok)
}

#'   assembled asset drops it, because the figure draws one shared bar for the group.
# ---- PAGE GEOMETRY -----------------------------------------------------------
# The page size lives in ONE place. It is defined here because theme.R is sourced by
# load_light.R, which every panel builder uses; the assembler is not sourced by a builder.
#
# Neuron (Cell Press) double column is 174 mm; the artwork cap is ~240 mm.
PAGE_W <- 6.85
PAGE_H_MAX <- 9.0

# Plot-area sidecars (<asset>_geom.json) for x-axis alignment of row-mates; see that file's header.
source("R/startup/panel_geom.R")
save_panel <- function(p, name, w = 10, h = 6, fig = "figure_2", h_main = NULL, p_main = NULL,
                       axis_one_line = TRUE) {
  # THE HOUSE RULE IS THE DEFAULT (ASB: "this axis text is a paper-wide rule that keeps being
  # violated"). As an opt-in it was violated: the wrap warning drowns in build output, so the
  # default reaches every builder without editing each one.
  #
  # THE RISK THIS TAKES ON, STATED. one_line leaves a title alone, so a title too long for its
  # panel is CLIPPED rather than wrapped, and this file elsewhere calls clipping the dangerous
  # kind because the asset still renders as a finished figure. Two things make the trade
  # acceptable: the one_line branch already warns with the character count and the inch budget
  # when a title cannot fit, and that warning is now also APPENDED TO A FILE (below) so it
  # survives the build it was emitted in. Re-running all five figure-2 builders under the flipped
  # default produced zero clip and zero wrap warnings. The other 105 builders were NOT exercised
  # -- most need data not on this machine -- so the violations file is how they report themselves
  # the next time they run.
  dir <- file.path("figures", fig, "links")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  if (inherits(p, "ggplot")) .check_labels_nonempty(p, name)
  labs <- plot_label_text(p)

  # draft asset -- text kept, wrapped to the width it is actually saved at.
  # Any axis-title warning is captured WITH THE PANEL NAME and appended to
  # figures/.axis_title_violations.tsv. wrap_axis_titles() cannot do this itself: it receives a
  # plot and two dimensions, never the asset stem, so its warnings say which AXIS but not which
  # PANEL -- which is a large part of why they were ignorable.
  .axis_warn <- character()
  pd <- withCallingHandlers(
    wrap_axis_titles(wrap_plot_labels(p, w), w, h, one_line = axis_one_line),
    warning = function(cond) {
      m <- conditionMessage(cond)
      if (grepl("wrap_axis_titles", m)) {
        .axis_warn <<- c(.axis_warn, m)
        invokeRestart("muffleWarning")
      }
    })
  if (length(.axis_warn)) {
    vf <- file.path("figures", ".axis_title_violations.tsv")
    if (!file.exists(vf))
      cat("when\tfigure\tpanel\tkind\tmessage\n", file = vf)
    for (m in .axis_warn)
      cat(sprintf("%s\t%s\t%s\t%s\t%s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), fig, name,
                  if (grepl("CLIPPED", m)) "clipped" else "wrapped",
                  gsub("[\t\n]+", " ", m)), file = vf, append = TRUE)
    for (m in .axis_warn) warning(sprintf("%s [panel: %s]", m, name), call. = FALSE)
  }
  .ggsave_atomic(file.path(dir, paste0(name, ".png")), pd, width = w, height = h, dpi = 300, bg = "white")
  .ggsave_atomic(file.path(dir, paste0(name, ".pdf")), pd, width = w, height = h, device = cairo_pdf, bg = "white")
  .check_asset_size(file.path(dir, paste0(name, ".pdf")))
  .write_panel_geom(pd, file.path(dir, name), w, h)

  # publication asset -- text stripped, height reclaimed so the data is not stretched
  hm <- if (!is.null(h_main)) h_main else max(h - label_block_height(labs, w), h * 0.45)
  # `hm`, not `h`: the _main asset is SHORTER (that is the point of stripping the text),
  # so its rotated y title has less run to fit in. Wrapping it against the draft height
  # is what would leave the published asset clipped while the draft looked fine.
  pm <- wrap_axis_titles(strip_plot_labels(if (is.null(p_main)) p else p_main), w, hm,
                         one_line = axis_one_line)
  .ggsave_atomic(file.path(dir, paste0(name, "_main.png")), pm, width = w, height = hm, dpi = 300, bg = "white")
  .ggsave_atomic(file.path(dir, paste0(name, "_main.pdf")), pm, width = w, height = hm, device = cairo_pdf, bg = "white")
  .check_asset_size(file.path(dir, paste0(name, "_main.pdf")))
  .write_panel_geom(pm, file.path(dir, paste0(name, "_main")), w, hm)

  utils::write.table(
    data.frame(field = c("title", "subtitle", "caption"),
               text  = c(labs$title, labs$subtitle, labs$caption)),
    file.path(dir, paste0(name, ".labs.tsv")), sep = "\t", row.names = FALSE, quote = TRUE, na = "")

  message("  wrote ", file.path(dir, name), ".{png,pdf} + _main + .labs.tsv + _geom.json")
  invisible(p)
}
