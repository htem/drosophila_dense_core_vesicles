# =============================================================================
# Figure 7, reallocation version (Ramin Khajeh's comments, ASB 2026-11-12)
# -----------------------------------------------------------------------------
# One measure throughout the main figure: how a readout's sensory drive is reallocated among the sensory channels
# when a DCV-rich modulator raises the gain of its direct partners (the measure Figure 7 f-h already use for BANC).
# For readout neuron n and channel k, p_nk = x_nk / sum_j x_nj (x = |steady-state influence|), and
#   drive reallocated R_n = 1/2 sum_k |p'_nk - p_nk| x 100%;  a channel's share change = mean_n(p'_nk - p_nk) x 100.
# Tables: python/influence/al_neuromod_reallocation.py (from the cached solves; checked against the independent share-moved table).
#
# Builders:
#   build_f7_schematic()        (a) toy: two feedforward channels onto a readout, modulator off / on (Ramin Khajeh's
#                                   version, 2026-11-14); shares solved on the toy graph with the same model
#   build_f7al_mip_realloc()    (c) MIP (lLN2P_b partners): share change of DM1, DM4, DM2, DM5 at KC and LH
#   build_f7al_cat_realloc()    (d) 20 AL modulators x odor category: share change at LH, gain raised
#   build_f7al_realloc_bars()   (e) drive reallocated per modulator, LH and KC, rows as (d)
#   source("R/figures/panels_neuromod_realloc.R")  (after load_light.R and panels_al_neuromodulation.R)
# =============================================================================
suppressMessages({ library(ggplot2); library(dplyr) })

F7RA_DIR <- "data/derived"
F7RA_MOD <- file.path(F7RA_DIR, "influence/al_neuromod_realloc_by_modulator.csv")
F7RA_CAT <- file.path(F7RA_DIR, "influence/al_neuromod_realloc_by_category.csv")
F7RA_MIP <- file.path(F7RA_DIR, "influence/al_neuromod_realloc_mip.csv")
F7RA_READ_COLS <- function() c(`Kenyon cells` = paper_col("KCab"), `lateral horn` = paper_col("lateral_horn_output_neuron"))

.f7ra_read <- function(f) {
  if (!file.exists(f)) stop("panels_neuromod_realloc: ", f, " ABSENT -- run python3 python/influence/al_neuromod_reallocation.py")
  utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
}

# ---- (a) the toy network ----------------------------------------------------------------------------------------
# Ramin Khajeh's version (Slack 2026-11-13; ASB 2026-11-14 "build Ramin's version"): two feedforward sensory channels,
# green and blue, each through one interneuron onto one readout. A DCV-rich modulator synapses onto the green
# interneuron only. Line width = synapse count. Left, modulator off: blue carries more of the readout's drive. Right,
# modulator on: the gain of its partner rises x1.34 (as in the figure) and green carries more. Same model as the
# figure: W input-normalized (each row sums to 1 over its inputs), one channel driven at a time with the other
# silenced, x = (I - W)^-1 s. A feedforward graph has no nonzero eigenvalue, so the 0.852 rescaling does not apply.
.f7_toy <- function(gain = 1.3416) {
  nodes <- data.frame(id = c("G", "B", "Ig", "Ib", "M", "R"),
                      x = c(0, 0, 1, 1, 0.35, 2), y = c(1.6, 0.4, 1.6, 0.4, 2.35, 1),
                      role = c("green", "blue", "inter", "inter", "dcv", "readout"), stringsAsFactors = FALSE)
  e <- data.frame(pre = c("G", "B", "M", "Ig", "Ib"), post = c("Ig", "Ib", "Ig", "R", "R"),
                  syn = c(9, 10, 1, 6, 6), stringsAsFactors = FALSE)   # pre -> post synapse counts
  ids <- nodes$id; n <- length(ids)
  C <- matrix(0, n, n, dimnames = list(ids, ids)); C[cbind(match(e$post, ids), match(e$pre, ids))] <- e$syn
  W <- C / pmax(rowSums(C), 1)
  Wg <- W; Wg["Ig", ] <- Wg["Ig", ] * gain
  solve_ch <- function(M, k) {
    Mk <- M; Mk[, setdiff(c("G", "B"), k)] <- 0
    drop(solve(diag(n) - Mk, setNames(as.numeric(ids == k), ids)))
  }
  out <- lapply(list(off = W, on = Wg), function(M) {
    x <- sapply(c("G", "B"), function(k) solve_ch(M, k)["R"])
    setNames(x / sum(x), c("green", "blue"))
  })
  list(nodes = nodes, edges = e, share = out, realloc = 50 * sum(abs(out$on - out$off)))
}

build_f7_schematic <- function() {
  toy <- .f7_toy()
  ch_cols <- c(green = paper_col("gustatory"), blue = paper_col("visual_projection"))
  node_fill <- c(ch_cols, inter = "grey80", dcv = paper_col("dcv"), readout = "grey35")
  DX <- 3.2
  one <- function(state, dx) {
    nd <- toy$nodes; nd$x <- nd$x + dx
    f <- toy$edges; f$x <- nd$x[match(f$pre, nd$id)]; f$y <- nd$y[match(f$pre, nd$id)]
    f$xend <- nd$x[match(f$post, nd$id)]; f$yend <- nd$y[match(f$post, nd$id)]
    L <- sqrt((f$xend - f$x)^2 + (f$yend - f$y)^2); sh <- 0.12 / L        # stop arrows short of the discs
    x0 <- f$x; y0 <- f$y
    f$x <- x0 + (f$xend - x0) * sh; f$y <- y0 + (f$yend - y0) * sh
    f$xend <- f$xend - (f$xend - x0) * sh; f$yend <- f$yend - (f$yend - y0) * sh
    f$col <- ifelse(f$pre == "M", "dcv", ifelse(f$pre %in% c("G", "Ig"), "green", "blue"))
    f$on <- state == "on"
    s <- toy$share[[state]]; cum <- c(0, cumsum(s)); bx <- 2.3 + dx
    list(nd = nd, f = f,
         bar = data.frame(xmin = bx, xmax = bx + 0.16, ymin = 0.3 + 1.4 * cum[-3], ymax = 0.3 + 1.4 * cum[-1],
                          ch = names(s), pct = sprintf("%.0f%%", 100 * s)))
  }
  A <- one("off", 0); B <- one("on", DX)
  nodes <- rbind(A$nd, B$nd); edges <- rbind(A$f, B$f); bars <- rbind(A$bar, B$bar)
  edges$lw <- 0.3 + 0.22 * edges$syn
  syn_e <- edges[edges$col != "dcv", ]
  mod_e <- edges[edges$col == "dcv", ]
  txt <- pt_size(HOUSE_PT$text); dense <- pt_size(HOUSE_PT$dense)
  gained <- nodes[nodes$id == "Ig" & nodes$x > DX - 0.5, ]
  arrow <- grid::arrow(length = grid::unit(0.045, "in"), type = "closed")
  ggplot() +
    geom_segment(data = syn_e, aes(x, y, xend = xend, yend = yend, linewidth = lw, colour = col),
                 lineend = "butt", linejoin = "mitre", arrow = arrow) +
    # the modulator: dashed and grey when off, in the DCV colour when on
    geom_segment(data = mod_e, aes(x, y, xend = xend, yend = yend), linewidth = 0.5, linetype = "22", arrow = arrow,
                 colour = ifelse(mod_e$on, paper_col("dcv"), "grey70")) +
    scale_linewidth_identity() +
    scale_colour_manual(values = c(ch_cols, dcv = paper_col("dcv")), guide = "none") +
    geom_point(data = gained, aes(x, y), shape = 21, size = 5.8, stroke = 0.8, colour = paper_col("dcv"), fill = NA) +
    geom_point(data = nodes, aes(x, y, fill = role), shape = 21, size = 3.8, stroke = 0.3, colour = "black") +
    geom_point(data = nodes[nodes$role == "dcv" & nodes$x < DX - 0.5, ], aes(x, y), shape = 21, size = 3.8,
               stroke = 0.3, colour = "black", fill = "white") +                   # modulator off: hollow
    scale_fill_manual(values = node_fill, guide = "none") +
    geom_text(data = nodes[nodes$role %in% c("green", "blue") & nodes$x < DX - 1, ],
              aes(x - 0.14, y, label = paste(role, "channel")), hjust = 1, size = dense, family = "Helvetica") +
    geom_text(data = nodes[nodes$role == "dcv", ], aes(x - 0.14, y, label = "DCV-rich\nmodulator"), hjust = 1,
              lineheight = 0.85, size = dense, family = "Helvetica") +
    geom_text(data = nodes[nodes$role == "readout", ], aes(x, y - 0.27, label = "readout"), size = dense,
              family = "Helvetica") +
    geom_text(data = gained, aes(x + 0.17, y + 0.2, label = "gain ×1.34"), hjust = 0, colour = paper_col("dcv"),
              size = dense, family = "Helvetica") +
    geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = ch), colour = "white",
              linewidth = 0.2) +
    geom_text(data = bars, aes(xmax + 0.05, (ymin + ymax) / 2, label = pct), hjust = 0, size = dense, family = "Helvetica") +
    annotate("text", x = c(1, 1 + DX), y = 2.8, label = c("modulator off", "modulator on"),
             size = pt_size(HOUSE_PT$title), family = "Helvetica") +
    annotate("text", x = c(2.38, 2.38 + DX), y = 1.95, label = "readout's\ndrive", size = dense, lineheight = 0.85,
             family = "Helvetica") +
    coord_cartesian(xlim = c(-0.95, 2.8 + DX), ylim = c(0.1, 2.95), expand = FALSE, clip = "off") +
    theme_void()
}

f7_schematic_sidecar <- function() {
  toy <- .f7_toy()
  s <- toy$share
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7_schematic"),
    "Figure 7a: toy network, drive reallocated when a DCV-rich modulator raises its partner's gain", c(
    "Same model as the figure (input-normalized W, one channel driven at a time, the other silenced), on a 6-node",
    "feedforward graph (R/figures/panels_neuromod_realloc.R .f7_toy): green -> Ig -> readout, blue -> Ib -> readout; the",
    "modulator synapses onto Ig only; gain x1.34 on Ig's row of W. Line width, synapse count. A feedforward W has no",
    "nonzero eigenvalue, so the figure's 0.852 rescaling does not apply.",
    sprintf("Readout share, modulator off: %s", paste(sprintf("%s %.1f%%", names(s$off), 100 * s$off), collapse = ", ")),
    sprintf("Readout share, modulator on:  %s", paste(sprintf("%s %.1f%%", names(s$on), 100 * s$on), collapse = ", ")),
    sprintf("Drive reallocated: %.1f%%", toy$realloc)))
}

# ---- (c) the MIP example ----------------------------------------------------------------------------------------
F7RA_MIP_GLOM <- data.frame(channel = c("ORN_DM1", "ORN_DM4", "ORN_DM2", "ORN_DM5"),
                            glom = c("DM1", "DM4", "DM2", "DM5"),
                            mip = c("input raised by MIP", "input raised by MIP", "input lowered by MIP", "input lowered by MIP"),
                            stringsAsFactors = FALSE)

build_f7al_mip_realloc <- function() {
  d <- .f7ra_read(F7RA_MIP)
  d <- merge(d, F7RA_MIP_GLOM, by = "channel")
  d$readout <- factor(d$readout, levels = c("Kenyon cells", "lateral horn"))
  d$direction <- factor(ifelse(d$direction == "raised", "gain increase", "gain decrease"),
                        levels = c("gain increase", "gain decrease"))
  d$mip <- factor(ifelse(grepl("raised", d$mip), "MIP raises", "MIP lowers"), levels = c("MIP raises", "MIP lowers"))
  d$glom <- factor(d$glom, levels = rev(F7RA_MIP_GLOM$glom))
  d$yy <- as.numeric(d$glom) + ifelse(d$direction == "gain increase", 0.17, -0.17)
  brk <- seq_along(levels(d$glom))
  ggplot(d, aes(share_change_pts, yy, colour = direction)) +
    geom_vline(xintercept = 0, colour = house_col("ref"), linewidth = 0.3) +
    geom_segment(aes(x = 0, xend = share_change_pts, yend = yy), linewidth = 0.5) +
    geom_point(size = 1.5) +
    facet_grid(mip ~ readout, scales = "free_y", space = "free_y") +
    scale_y_continuous(breaks = brk, labels = levels(d$glom), expand = expansion(add = 0.45)) +
    scale_colour_manual(values = c(`gain increase` = paper_col("dcv"), `gain decrease` = "grey65"), name = NULL) +
    scale_x_continuous(labels = house_minus, breaks = c(-0.2, 0, 0.2, 0.4)) +
    labs(x = "change in share of drive (points)", y = NULL) +
    theme_house(legend = "bottom") +
    theme(strip.text = element_text(face = "plain"), strip.text.y = element_text(angle = 270, face = "plain"),
          panel.spacing = grid::unit(0.08, "in"),   # plain strips: ASB 2026-11-12, no bold titles on plots
          legend.direction = "vertical")
}

f7al_mip_realloc_sidecar <- function() {
  d <- .f7ra_read(F7RA_MIP)
  s <- d[d$channel %in% F7RA_MIP_GLOM$channel, ]
  R <- unique(d[, c("direction", "readout", "drive_reallocated_pct", "n_readout")])
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7al_mip_realloc"),
    "Figure S20: MIP (lLN2P_b partners' gain raised or lowered 1.34-fold), share of drive of four glomeruli", c(
    "Share of a readout neuron's drive from each channel (of 61), mean over readout neurons; change in percentage points.",
    "Sizemore et al. 2023: MIP raises input to DM1 and DM4 and lowers it to DM2 and DM5 (the 'sated' state).",
    sprintf("  %-7s %-8s %-13s %+0.3f points", s$channel, s$direction, s$readout, s$share_change_pts),
    "Drive reallocated over all 61 channels:",
    sprintf("  %-8s %-13s %.2f%% (n = %d readout neurons)", R$direction, R$readout, R$drive_reallocated_pct, R$n_readout)),
    table = s)
}

# ---- (d), (e) the 20 modulators -------------------------------------------------------------------------------
# Row order of Figure 7c: Ward's clustering (ward.D2, Euclidean) of the modulators' glomerulus share-change profiles at LH
# (ASB 2026-11-12: "allow matrix in c to cluster by Ward's"); the two dumbbell columns share it. Bottom-to-top as drawn.
.f7ra_wide <- function() {
  d <- .f7ra_read(file.path(F7RA_DIR, "influence/al_neuromod_realloc_by_channel.csv"))
  d <- d[d$readout == "lateral horn", ]
  w <- stats::xtabs(share_change_pts ~ modulator + channel, d)
  matrix(w, nrow(w), dimnames = dimnames(w))
}
.f7ra_order <- function() {
  M <- .f7ra_wide()
  rownames(M)[stats::hclust(stats::dist(M), method = "ward.D2")$order]
}
.f7ra_label <- function(m) sub("^LH_(C[0-9]+)$", "LH \\1", sub("_src$", "", m))

build_f7al_cat_realloc <- function() {
  d <- .f7ra_read(F7RA_CAT)
  d <- d[d$readout == "lateral horn", ]
  d$category <- sub("\\(therm\\)$", "(thermo)", sub("^unlabelled$", "unlabeled", d$category))
  ord <- .f7ra_order()
  d$modulator <- factor(d$modulator, levels = ord, labels = .f7ra_label(ord))
  cat_ord <- stats::aggregate(share_change_pts ~ category, d, mean)
  d$category <- factor(d$category, levels = cat_ord$category[order(-cat_ord$share_change_pts)])
  lim <- max(abs(d$share_change_pts))
  cls <- data.frame(modulator = factor(levels(d$modulator), levels(d$modulator)), category = "class",
                    cls = f7al_modulator_class(ord), stringsAsFactors = FALSE)
  ggplot(d, aes(category, modulator, fill = share_change_pts)) +
    geom_tile(colour = "white", linewidth = 0.15) +
    scale_fill_paper_div(limits = c(-lim, lim), name = "change in share of\nlateral-horn drive (points)",
                         labels = house_minus, guide = guide_house_bar()) +
    ggnewscale::new_scale_fill() +
    geom_tile(data = cls, aes(x = 0, y = modulator, fill = cls), inherit.aes = FALSE, width = 0.7) +
    scale_fill_manual(values = f7al_class_colours(), labels = F6AL_CLASS_LABELS, name = NULL,
                      guide = guide_legend(nrow = 2, override.aes = list(colour = NA))) +
    # categories along the TOP, so the bottom edge is the last modulator row and (d)'s right half shares it
    scale_x_discrete(position = "top", expand = expansion(add = c(1.2, 0))) +
    labs(x = NULL, y = NULL) +
    theme_house(legend = "bottom") +
    theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5), axis.ticks.x = element_blank(),
          panel.grid = element_blank(),
          legend.box = "vertical", legend.box.just = "left")
}

build_f7al_realloc_bars <- function() {
  m <- .f7ra_read(F7RA_MOD)
  ord <- .f7ra_order()
  m$modulator <- factor(m$modulator, levels = ord, labels = .f7ra_label(ord))
  w <- stats::reshape(m[, c("modulator", "readout", "drive_reallocated_pct")], idvar = "modulator",
                      timevar = "readout", direction = "wide")
  names(w) <- sub("drive_reallocated_pct.", "", names(w), fixed = TRUE)
  ggplot(m, aes(drive_reallocated_pct, modulator)) +
    geom_segment(data = w, aes(x = `lateral horn`, xend = `Kenyon cells`, y = modulator, yend = modulator),
                 inherit.aes = FALSE, colour = "grey75", linewidth = 0.6) +
    geom_point(aes(colour = readout), size = 1.5) +
    scale_colour_manual(values = F7RA_READ_COLS(), name = NULL) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    scale_y_discrete(limits = c(.f7ra_label(ord), "odor"), drop = FALSE) +
    labs(x = "reallocated (%)", y = NULL) +
    theme_house(legend = "bottom") +
    # key in the empty lower right (small values sit at the bottom left), so it is not clipped beside the heatmap's keys
    # key below the column (Ward rows put large values at the bottom, so an inside key would cover points)
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.direction = "vertical",
          legend.position = "bottom", legend.justification = "left")
}

f7al_realloc_sidecar <- function() {
  m <- .f7ra_read(F7RA_MOD)
  w <- stats::reshape(m[, c("modulator", "readout", "drive_reallocated_pct", "n_partners")],
                      idvar = c("modulator", "n_partners"), timevar = "readout", direction = "wide")
  names(w) <- sub("drive_reallocated_pct.", "", names(w), fixed = TRUE)
  w <- w[order(-w$`lateral horn`), ]
  ct <- suppressWarnings(stats::cor.test(log(w$n_partners), w$`lateral horn`, method = "spearman"))
  wt <- stats::wilcox.test(w$`Kenyon cells`, w$`lateral horn`, paired = TRUE)
  # The header counts are read from the table (an "LH_Cn" row is a lateral-horn SCG pooled into one modulator), never typed:
  # a typed "6" outlived the refit, which pools 7 (2026-11-29).
  n_lh <- sum(grepl("^LH_C[0-9]+$", w$modulator)); n_al <- nrow(w) - n_lh
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7al_realloc"),
    sprintf("Figure 7c: %d antennal-lobe modulators and %d pooled lateral-horn SCGs, partners' gain x1.34; share change by glomerulus (LH), drive reallocated and rank departure",
            n_al, n_lh), c(
    "Drive reallocated R = 1/2 sum_k |p'_k - p_k| x 100%, per readout neuron over 61 channels, mean over readout neurons.",
    sprintf("KC > LH in %d of %d modulators; paired Wilcoxon V = %.0f, p = %s.", sum(w$`Kenyon cells` > w$`lateral horn`), nrow(w),
            wt$statistic, format.pval(wt$p.value, digits = 2)),
    sprintf("Spearman rho(partners, LH R) = %.2f, p = %s.", ct$estimate, format.pval(ct$p.value, digits = 2)),
    sprintf("  %-12s partners %5d  LH %5.2f%%  KC %5.2f%%", w$modulator, w$n_partners, w$`lateral horn`, w$`Kenyon cells`)),
    table = w)
}

# ---- (c) glomerulus level (ASB 2026-11-12: "drop c and make d glomerulus level, with odour category in brackets") -----
F7RA_GLOM <- file.path(F7RA_DIR, "influence/al_neuromod_realloc_by_channel.csv")
.f7ra_glom_label <- function(channel, category) {
  g <- sub("^(ORN|HRN|TRN)_", "", channel)
  c <- sub("^unlabelled$", "unlabeled", category)
  c <- sub(" \\(therm\\)$", ", thermo", sub(" \\(hygro\\)$", ", hygro", c))
  sprintf("%s (%s)", g, c)
}
F7RA_CAT_KEY <- c("alcoholic fermentation" = "alcoholic_fermentation_volatile", "yeasty" = "yeasty_volatile",
                  "decaying fruit" = "decaying_fruit_volatile", "fruity" = "fruity_volatile",
                  "plant matter" = "plant_matter_volatile", "animal matter" = "animal_matter_volatile",
                  "aversive" = "aversive_volatile", "pheromone" = "pheromone_volatile",
                  "carbon dioxide" = "carbon_dioxide_volatile", "hygrosensory" = "hygrosensory",
                  "thermosensory" = "thermosensory", "unlabeled" = "mid_grey")
.f7ra_cat_group <- function(category) {
  g <- sub("^unlabelled$", "unlabeled", category)
  g[grepl("\\(hygro\\)$", g)] <- "hygrosensory"
  g[grepl("\\(therm\\)$", g)] <- "thermosensory"
  g
}
build_f7al_glom_realloc <- function() {
  d <- .f7ra_read(F7RA_GLOM)
  d <- d[d$readout == "lateral horn", ]
  M <- .f7ra_wide()
  ord <- .f7ra_order()
  col_ord <- colnames(M)[stats::hclust(stats::dist(t(M)), method = "ward.D2")$order]   # glomeruli, Ward's
  glab <- function(ch) sub("^(ORN|HRN|TRN)_", "", ch)
  d$glom <- factor(glab(d$channel), levels = glab(col_ord))
  ylev <- c(.f7ra_label(ord), "odor")
  d$modulator <- factor(.f7ra_label(d$modulator), levels = ylev)
  lim <- max(abs(d$share_change_pts))
  cls <- data.frame(modulator = factor(.f7ra_label(ord), levels = ylev), cls = f7al_modulator_class(ord), stringsAsFactors = FALSE)
  cats <- unique(d[, c("channel", "category")])
  cats$glom <- factor(glab(cats$channel), levels = glab(col_ord)); cats$grp <- .f7ra_cat_group(cats$category)
  cats$modulator <- factor("odor", levels = ylev)
  cat_cols <- vapply(F7RA_CAT_KEY, function(k) unname(paper_col(k)), "")
  cat_cols <- cat_cols[names(cat_cols) %in% cats$grp]
  ggplot(d, aes(glom, modulator, fill = share_change_pts)) +
    geom_tile(colour = "white", linewidth = 0.1) +
    scale_fill_paper_div(limits = c(-lim, lim), name = "change in share of lateral-horn\ndrive (percentage points)",
                         breaks = c(-1, 0, 1), labels = house_minus, guide = guide_house_bar(order = 2)) +
    ggnewscale::new_scale_fill() +
    geom_tile(data = cls, aes(x = 0, y = modulator, fill = cls), inherit.aes = FALSE, width = 0.9) +
    # Key order is fixed (Figure 7c legend, ASB 2026-11-28): without `order` ggplot2 sorts the three fill keys by an
    # internal hash, and a rebuild moved the cell-class key below the other two. Side bar (cell class) first, then
    # the heatmap's colour bar, then the top bar (odor category), stacked flush left under the heatmap.
    scale_fill_manual(values = f7al_class_colours(), labels = F6AL_CLASS_LABELS, name = NULL,
                      guide = guide_legend(nrow = 2, override.aes = list(colour = NA), order = 1)) +
    ggnewscale::new_scale_fill() +
    # odor category as its own column colour bar (ASB 2026-11-12), the top row
    geom_tile(data = cats, aes(x = glom, y = modulator, fill = grp), inherit.aes = FALSE, height = 0.9) +
    scale_fill_manual(values = cat_cols, breaks = names(cat_cols), name = NULL,
                      guide = guide_legend(nrow = 2, override.aes = list(colour = NA), order = 3)) +
    scale_x_discrete(position = "top", expand = expansion(add = c(1.4, 0))) +
    scale_y_discrete(limits = ylev, labels = function(x) ifelse(x == "odor", "odor category", x)) +
    labs(x = NULL, y = NULL) +
    theme_house(legend = "bottom") +
    theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, size = HOUSE_PT$dense / 0.625),
          axis.ticks.x = element_blank(), panel.grid = element_blank(),
          legend.box = "vertical", legend.box.just = "left", legend.spacing.y = grid::unit(2, "pt"))
}

# ---- (d), third column: rank departure (channel ORDER changed), same rows (ASB 2026-11-12: "show both") ------------
# 1 - Spearman rho of a readout neuron's 61-channel vector before vs after, mean over readout neurons; the independent table
# python/influence/al_neuromod_within_neuron_unsigned_sil.py writes. Weighs every channel equally, where drive reallocated weighs by share.
F7RA_RANK <- file.path(F7RA_DIR, "influence/al_neuromod_lhon_vs_kc_within_neuron_unsigned_sil.csv")
build_f7al_rank_bars <- function() {
  # rank departure per modulator and readout, computed with drive reallocated by python/influence/al_neuromod_reallocation.py (61 channels;
  # matches the independent al_neuromod_lhon_vs_kc_within_neuron table on its 62 channels), so the extra modulators are included
  m0 <- .f7ra_read(F7RA_MOD)
  ord <- .f7ra_order()
  m <- data.frame(modulator = factor(.f7ra_label(m0$modulator), levels = .f7ra_label(ord)), readout = m0$readout, v = m0$rank_departure)
  w <- stats::reshape(m, idvar = "modulator", timevar = "readout", direction = "wide")
  names(w) <- sub("^v\\.", "", names(w))
  ggplot(m, aes(v, modulator)) +
    geom_segment(data = w, aes(x = `lateral horn`, xend = `Kenyon cells`, y = modulator, yend = modulator), inherit.aes = FALSE,
                 colour = "grey75", linewidth = 0.6) +
    geom_point(aes(colour = readout), size = 1.5, show.legend = FALSE) +
    scale_colour_manual(values = F7RA_READ_COLS(), name = NULL) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08)), breaks = scales::breaks_pretty(3),
                       labels = function(x) format(x, trim = TRUE, drop0trailing = TRUE)) +
    scale_y_discrete(limits = c(.f7ra_label(ord), "odor"), drop = FALSE) +
    labs(x = "reordered (1 \u2212 \u03c1)", y = NULL) +
    theme_house(legend = "none") +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

# ---- (d) as one asset: the category heatmap and the drive-reallocated dumbbell share their rows -----------------
# Pages are assembled from rasters, so two separate assets cannot share row positions exactly; patchwork inside one
# asset aligns the modulator rows by construction.
build_f7al_realloc_pair <- function() {
  patchwork::wrap_plots(build_f7al_glom_realloc() + theme(plot.margin = margin(2, 1, 2, 2)),
                        build_f7al_realloc_bars() + theme(plot.margin = margin(2, 3, 2, 1)),
                        build_f7al_rank_bars() + theme(plot.margin = margin(2, 2, 2, 3)),
                        widths = c(8, 1.45, 1.45))
}
