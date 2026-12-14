# ==== Figure S20 (g): how much Figure 7 depends on the pin and the gain step =============
#
# A sweep, and the rationale for the settings used in the main figure.
# Figure 7 measures how network distances (influence) from sensory channels to readouts change when a
# DCV-rich neuron's direct partners have their inputs scaled. Two numbers set the measurement: the pin
# (largest eigenvalue of the unsigned, input-normalised W; 0.852 in main) and the gain step (x1.34 in main).
# This file re-reads three sweeps over pin {0.75, 0.852, 0.95, 0.99} x gain {1.16, 1.34, 1.55}
# (1.1583^k, k = 1..3, the convention's log ladder plus one step) and asks whether what the main figure
# claims survives. No null model.
#
# Producers (python, influence solves only; each imports the production code and changes only pin and gain):
#   python/influence/neuromod_sensitivity_screen.py  -> data/derived/influence/neuromod_sensitivity_screen_unsigned_sil.csv  (Figure 7h, all 1,084 types)
#   python/influence/neuromod_sensitivity_banc.py    -> data/derived/influence/neuromod_sensitivity_banc_unsigned_sil.csv.gz (Figure 7i/j, the current clusters)
#   python/influence/neuromod_sensitivity_al_mip.py  -> data/derived/influence/neuromod_sensitivity_al_mip_unsigned_sil.csv  (Figure 7d, MIP / lLN2P_b)
# Every setting was gated (largest eigenvalue < 1 on every channel network) before any solve; a gated-out
# setting is drawn as missing, never imputed.
#
# This file writes two derived tables the panels and the numbers block both read:
#   data/derived/influence/neuromod_sensitivity_summary.csv  (arm x metric x pin x gain)
#   data/derived/influence/neuromod_sensitivity_claims.csv   (named text claim x pin x gain; value, value at main, ratio)

F6SENS_SCREEN <- "data/derived/influence/neuromod_sensitivity_screen_unsigned_sil.csv"
F6SENS_BANC   <- "data/derived/influence/neuromod_sensitivity_banc_unsigned_sil.csv.gz"
F6SENS_AL     <- "data/derived/influence/neuromod_sensitivity_al_mip_unsigned_sil.csv"
F6SENS_SUMMARY <- "data/derived/influence/neuromod_sensitivity_summary.csv"
F6SENS_CLAIMS  <- "data/derived/influence/neuromod_sensitivity_claims.csv"
F6SENS_PIN_MAIN <- 0.851677
F6SENS_GAIN_MAIN <- 1.3416
F6SENS_PINS <- c(0.75, 0.851677, 0.95, 0.99)
F6SENS_GAINS <- c(1.1583, 1.3416, 1.554)

.f7sens_is_main <- function(p, g) abs(p - F6SENS_PIN_MAIN) < 1e-6 & abs(g - F6SENS_GAIN_MAIN) < 1e-3
.f7sens_step <- function(g) round(ifelse(g < 1, 1 / g, g), 4)          # 0.7454 -> 1.3416
.f7sens_alln <- function(x) grepl("^(l|v)[0-9]?LN", x)

# ---- the screen (Figure 7h) -------------------------------------------------------------------
.f7sens_screen <- function() {
  d <- utils::read.csv(F6SENS_SCREEN, stringsAsFactors = FALSE)
  stopifnot(all(c("cell_type", "pin", "gain_used", "status", "sum_abs_pp", "n_part") %in% names(d)))
  # one row per DCV-rich type per grid cell; the type count follows the current list
  nt <- length(unique(d$cell_type))
  stopifnot(nrow(d) == nt * length(F6SENS_PINS) * length(F6SENS_GAINS), !anyDuplicated(d[, c("cell_type", "pin", "gain_used")]))
  bad <- d$status == "residual"; if (any(bad)) stop("screen sweep: ", sum(bad), " solves with residual > 1e-6")
  d$realloc <- d$sum_abs_pp / 2                                       # "drive reallocated", %, as f7sd_distribution
  d
}

f7sens_screen_summary <- function(d = .f7sens_screen()) {
  m <- d[.f7sens_is_main(d$pin, d$gain_used) & d$status == "ok", ]
  m <- m[order(-m$realloc), ]; top <- function(x, n) x$cell_type[order(-x$realloc)][seq_len(n)]
  out <- list()
  for (p in F6SENS_PINS) for (g in F6SENS_GAINS) {
    s <- d[abs(d$pin - p) < 1e-6 & abs(d$gain_used - g) < 1e-3, ]
    o <- s[s$status == "ok", ]
    j <- merge(o[, c("cell_type", "realloc")], m[, c("cell_type", "realloc")], by = "cell_type", suffixes = c("", "_main"))
    rk <- rank(-o$realloc, ties.method = "first"); names(rk) <- o$cell_type
    v <- c(spearman_vs_main = stats::cor(j$realloc, j$realloc_main, method = "spearman"),
           top20_shared = length(intersect(top(o, 20), top(m, 20))),
           top50_shared = length(intersect(top(o, 50), top(m, 50))),
           alln_in_top10 = sum(.f7sens_alln(top(o, 10))),
           best_alln_rank = min(rk[.f7sens_alln(names(rk))]),
           spearman_vs_partners = stats::cor(o$realloc, o$n_part, method = "spearman"),
           max_realloc_pct = max(o$realloc), median_realloc_pct = stats::median(o$realloc),
           n_solved = nrow(o), n_unstable = sum(s$status == "unstable"),
           n_main_top20_unstable = sum(top(m, 20) %in% s$cell_type[s$status == "unstable"]))
    out[[length(out) + 1]] <- data.frame(arm = "screen", metric = names(v), pin = p, gain = g, value = unname(v),
                                         n = nrow(j))
  }
  do.call(rbind, out)
}

# ---- the BANC clusters (Figure 7i, j) ------------------------------------------------------------
.f7sens_banc <- function() {
  f <- utils::read.csv(F6SENS_BANC, stringsAsFactors = FALSE)
  stopifnot(all(c("cluster", "status", "pin", "gain_used", "sensory", "effector", "readout_kind", "flow_base", "flow_mod") %in% names(f)))
  f <- f[f$status == "ok" & is.finite(f$flow_base) & is.finite(f$flow_mod), ]
  key <- paste(f$pin, f$gain_used, f$cluster, f$effector)
  f$share_base <- f$flow_base / stats::ave(f$flow_base, key, FUN = sum)
  f$share_mod <- f$flow_mod / stats::ave(f$flow_mod, key, FUN = sum)
  f$share_change_pp <- 100 * (f$share_mod - f$share_base)
  f
}
# Figure 7i's statistic, exactly as .f7ce_realloc() computes it (neuromere rows dropped): per cluster x
# readout, half the summed |change| in the sensory body parts' shares of that readout's drive, %.
.f7sens_banc_realloc <- function(f) {
  f <- f[f$readout_kind != "neuromere", ]
  a <- stats::aggregate(abs(share_change_pp) ~ pin + gain_used + cluster + effector, f, sum)
  names(a)[5] <- "realloc"; a$realloc <- a$realloc / 2
  a
}

f7sens_banc_summary <- function(f = .f7sens_banc()) {
  a <- .f7sens_banc_realloc(f)
  m <- a[.f7sens_is_main(a$pin, a$gain_used), ]
  stab <- utils::read.csv(sub("_unsigned_sil.csv.gz$", "_stability_unsigned_sil.csv", F6SENS_BANC), stringsAsFactors = FALSE)
  out <- list()
  for (p in F6SENS_PINS) for (g in F6SENS_GAINS) {
    s <- a[abs(a$pin - p) < 1e-6 & abs(a$gain_used - g) < 1e-3, ]
    j <- merge(s, m, by = c("cluster", "effector"), suffixes = c("", "_main"))
    tops <- function(x, n) paste(x$cluster, x$effector)[order(-x$realloc)][seq_len(n)]
    st <- stab[abs(stab$pin - p) < 1e-6 & abs(stab$gain_used - g) < 1e-3, ]
    v <- c(spearman_vs_main = stats::cor(j$realloc, j$realloc_main, method = "spearman"),
           pearson_vs_main = stats::cor(j$realloc, j$realloc_main),
           top10_cells_shared = length(intersect(tops(s, 10), tops(m, 10))),
           max_realloc_pct = max(s$realloc), median_realloc_pct = stats::median(s$realloc),
           n_channel_solves = nrow(st), n_channel_unstable = sum(!as.logical(st$stable)),
           n_clusters_any_unstable = length(unique(st$cluster[!as.logical(st$stable)])))
    out[[length(out) + 1]] <- data.frame(arm = "banc", metric = names(v), pin = p, gain = g, value = unname(v), n = nrow(j))
  }
  do.call(rbind, out)
}

# The cluster-target effects the text names (Results: the antennal lobe local group raises the antenna's share at the central complex and
# the corpus allatum; Figure 7 legend: the abdominal groups move the reproductive tract's drive from the abdominal wall towards the abdomen):
# each is a share change (pp) of one sensory body part in one target's drive. Ids are those of the current clustering
# (C32 antennal lobe local, C4 abdominal motor, C5 abdominal neuroendocrine); ids from any other clustering do not carry over.
F6SENS_BANC_CLAIMS <- data.frame(
  claim = c("C32 CX input: antenna share up", "C32 CX output: antenna share up",
            "C32 corpus allatum: antenna share up",
            "C4 reproductive tract: abdominal wall down", "C4 reproductive tract: abdomen up",
            "C5 reproductive tract: abdominal wall down", "C5 reproductive tract: abdomen up"),
  cluster = c("C32", "C32", "C32", "C4", "C4", "C5", "C5"),
  effector = c("CX input", "CX output", "corpus_allatum (visceral)", rep("reproductive_tract (visceral)", 4)),
  sensory = c("antenna", "antenna", "antenna", "abdominal_wall", "abdomen", "abdominal_wall", "abdomen"),
  stringsAsFactors = FALSE)

# The MIP example (Figure 7d): "at the lateral horn, lowering the gain of the MIP partners moves fruity and
# decaying-fruit channels farther away" -- the median rank change of those categories with the gain lowered.
F6SENS_AL_CLAIMS <- data.frame(claim = c("MIP lowered, LH: fruity channels farther", "MIP lowered, LH: decaying-fruit channels farther"),
                               category = c("fruity_volatile", "decaying_fruit_volatile"), stringsAsFactors = FALSE)

.f7sens_al <- function() {
  a <- utils::read.csv(F6SENS_AL, stringsAsFactors = FALSE)
  stopifnot(all(c("pin", "gain", "status", "readout", "channel", "category", "delta_rank") %in% names(a)))
  a$step <- .f7sens_step(a$gain); a$direction <- ifelse(a$gain > 1, "raised", "lowered")
  a
}

f7sens_al_summary <- function(a = .f7sens_al()) {
  ok <- a[a$status == "ok", ]
  m <- ok[abs(ok$pin - F6SENS_PIN_MAIN) < 1e-6 & abs(ok$step - F6SENS_GAIN_MAIN) < 1e-3, ]
  out <- list()
  for (p in F6SENS_PINS) for (g in F6SENS_GAINS) for (dir in c("lowered", "raised")) for (r in c("lateral horn", "Kenyon cells")) {
    s <- ok[abs(ok$pin - p) < 1e-6 & abs(ok$step - g) < 1e-3 & ok$direction == dir & ok$readout == r, ]
    st <- a[abs(a$pin - p) < 1e-6 & abs(a$step - g) < 1e-3 & a$direction == dir, ]
    if (!nrow(s)) {
      out[[length(out) + 1]] <- data.frame(arm = "al_mip", metric = paste("spearman_vs_main", dir, r, sep = "|"),
                                           pin = p, gain = g, value = NA_real_, n = 0); next
    }
    mm <- m[m$direction == dir & m$readout == r, ]
    j <- merge(s[, c("channel", "delta_rank")], mm[, c("channel", "delta_rank")], by = "channel", suffixes = c("", "_main"))
    out[[length(out) + 1]] <- data.frame(arm = "al_mip", metric = c(paste("spearman_vs_main", dir, r, sep = "|"),
                                                                       paste("max_abs_rank_change", dir, r, sep = "|")),
                                         pin = p, gain = g,
                                         value = c(stats::cor(j$delta_rank, j$delta_rank_main, method = "spearman"),
                                                   max(abs(s$delta_rank))), n = nrow(j))
  }
  do.call(rbind, out)
}

f7sens_claims <- function(f = .f7sens_banc(), a = .f7sens_al()) {
  out <- list()
  for (i in seq_len(nrow(F6SENS_BANC_CLAIMS))) {
    cl <- F6SENS_BANC_CLAIMS[i, ]
    h <- f[f$cluster == cl$cluster & f$effector == cl$effector & f$sensory == cl$sensory, ]
    for (p in F6SENS_PINS) for (g in F6SENS_GAINS) {
      x <- h$share_change_pp[abs(h$pin - p) < 1e-6 & abs(h$gain_used - g) < 1e-3]
      stopifnot(length(x) <= 1)
      out[[length(out) + 1]] <- data.frame(arm = "banc", claim = cl$claim, pin = p, gain = g,
                                           value = if (length(x)) x else NA_real_, unit = "share change, pp",
                                           status = if (length(x)) "ok" else "not solved (unstable)")
    }
  }
  ok <- a[a$status == "ok" & a$readout == "lateral horn" & a$direction == "lowered", ]
  for (i in seq_len(nrow(F6SENS_AL_CLAIMS))) for (p in F6SENS_PINS) for (g in F6SENS_GAINS) {
    s <- ok[ok$category == F6SENS_AL_CLAIMS$category[i] & abs(ok$pin - p) < 1e-6 & abs(ok$step - g) < 1e-3, ]
    out[[length(out) + 1]] <- data.frame(arm = "al_mip", claim = F6SENS_AL_CLAIMS$claim[i], pin = p, gain = g,
                                         value = if (nrow(s)) stats::median(s$delta_rank) else NA_real_,
                                         unit = "median rank change, of 61",
                                         status = if (nrow(s)) "ok" else "not solved (unstable)")
  }
  d <- do.call(rbind, out)
  mv <- d[.f7sens_is_main(d$pin, d$gain), c("claim", "value")]; names(mv)[2] <- "value_main"
  d <- merge(d, mv, by = "claim")
  d$ratio_to_main <- d$value / d$value_main
  d$same_sign <- sign(d$value) == sign(d$value_main) & d$value != 0
  d[order(d$arm, d$claim, d$pin, d$gain), ]
}

f7sens_write_tables <- function() {
  s <- rbind(f7sens_screen_summary(), f7sens_banc_summary(), f7sens_al_summary())
  utils::write.csv(s, F6SENS_SUMMARY, row.names = FALSE)
  utils::write.csv(f7sens_claims(), F6SENS_CLAIMS, row.names = FALSE)
  invisible(s)
}

# ---- panels --------------------------------------------------------------------------------------
.f7sens_pin_cols <- function() c(`0.75` = house_col("mark"), `0.852` = house_col("accent"),
                                 `0.95` = house_col("mark_dark"), `0.99` = house_col("ink"))
.f7sens_pin_lab <- function(p) ifelse(abs(p - F6SENS_PIN_MAIN) < 1e-6, "0.852", sub("0+$", "", sprintf("%.3f", p)))
.f7sens_gain_lab <- function(g) sprintf("%.2f", g)
# House style: theme_house() sets the ladder (7 pt strips / titles, 6 pt ticks and keys).
# `legend` lets (h) drop the eigenvalue key that (g) already draws.
.f7sens_theme <- function(legend = "bottom")
  theme_house(legend = legend) +
  ggplot2::theme(strip.text = ggplot2::element_text(margin = ggplot2::margin(1, 1, 1, 1)),
                 panel.spacing = grid::unit(5, "pt"))


# The one sweep panel. Each row is
# one effect the Results name; each dot is one of the other sweep settings (largest eigenvalue x gain step),
# placed at that effect's size relative to its size at the main setting, so 1 means "unchanged". The grey bar
# spans the settings' range. Settings past the stability limit are not solved and are counted in the label,
# never imputed. The rank-agreement summaries (Spearman with main per arm) stay in the sidecar.
build_f7sens_effects <- function() {
  d <- utils::read.csv(F6SENS_CLAIMS, stringsAsFactors = FALSE)
  d <- d[!.f7sens_is_main(d$pin, d$gain), ]
  d$pin_f <- factor(.f7sens_pin_lab(d$pin), levels = names(.f7sens_pin_cols()))
  # No counts on the panel: the settings solved per effect ("9/11") are in the stats sidecar and the S20 legend.
  ord <- rev(c(F6SENS_BANC_CLAIMS$claim, F6SENS_AL_CLAIMS$claim))
  d$claim <- factor(d$claim, levels = ord)
  rng <- do.call(rbind, lapply(split(d, d$claim), function(x)
    data.frame(claim = x$claim[1], lo = min(x$ratio_to_main, na.rm = TRUE), hi = max(x$ratio_to_main, na.rm = TRUE))))
  ggplot2::ggplot(d, ggplot2::aes(ratio_to_main, claim)) +
    # reference: 1 = the size at the main setting
    ggplot2::geom_vline(xintercept = 1, colour = house_col("ink"), linewidth = 0.4, linetype = "22") +
    ggplot2::geom_segment(data = rng, ggplot2::aes(x = lo, xend = hi, y = claim, yend = claim),
                          colour = house_col("context"), linewidth = 1.4, lineend = "round", inherit.aes = FALSE) +
    ggplot2::geom_point(ggplot2::aes(colour = pin_f), size = 1.5, na.rm = TRUE,
                        position = ggplot2::position_jitter(width = 0, height = 0.12, seed = 1L)) +
    ggplot2::scale_colour_manual(values = .f7sens_pin_cols(), name = "largest eigenvalue", drop = FALSE,
                                 guide = guide_house_keys()) +
    ggplot2::scale_x_continuous(limits = c(0, 3), breaks = 0:3, expand = ggplot2::expansion(mult = c(0.01, 0.02))) +
    # the title states the finding (kept in the labs sidecar and the legend; the page asset carries no title)
    # drawn row names say "fraction"; the claim key in the tracked tables keeps its wording, so no table is rewritten
    ggplot2::scale_y_discrete(labels = function(x) sub("antenna share up", "antenna fraction up", x, fixed = TRUE)) +
    ggplot2::labs(x = "effect relative to the values used in Figure 6", y = NULL,
                  title = sprintf("Named effects keep their direction at %d of %d other settings solved",
                                  sum(d$same_sign %in% TRUE & !is.na(d$ratio_to_main)), sum(!is.na(d$ratio_to_main)))) +
    theme_house(legend = "bottom")
}

f7sens_sidecar <- function() {
  s <- utils::read.csv(F6SENS_SUMMARY, stringsAsFactors = FALSE)
  c_ <- utils::read.csv(F6SENS_CLAIMS, stringsAsFactors = FALSE)
  g <- function(arm, met) { x <- s[s$arm == arm & s$metric == met, ]; x[order(x$pin, x$gain), ] }
  fmt <- function(x, f = "%.2f") paste(sprintf("%s x%.2f: %s", .f7sens_pin_lab(x$pin), x$gain,
                                               ifelse(is.na(x$value), "unstable", sprintf(f, x$value))), collapse = "; ")
  cl <- stats::aggregate(cbind(same = same_sign, solved = !is.na(value)) ~ claim, transform(c_, same_sign = same_sign %in% TRUE), sum)
  oth <- c_[!.f7sens_is_main(c_$pin, c_$gain), ]
  n_solved <- tapply(!is.na(oth$ratio_to_main), oth$claim, sum); n_other <- tapply(rep(1L, nrow(oth)), oth$claim, sum)
  lines <- c(
    "Producers python/neuromod_sensitivity_{screen,banc,al_mip}.py (production code imported; only pin and gain changed). Tables data/derived/neuromod_sensitivity_*.csv.",
    "Grid: largest eigenvalue {0.75, 0.852, 0.95, 0.99} x gain {1.1583, 1.3416, 1.554}; main = 0.852 x1.3416 (ringed / outlined).",
    "Every setting gated before solving: largest eigenvalue < 1 on every channel network; gated-out settings are missing, not imputed.",
    { d <- utils::read.csv(F6SENS_SCREEN, stringsAsFactors = FALSE)
      sprintf("Efferent rule: screen arm, %d wholly efferent FAFB types excluded at every setting.",
              length(unique(d$cell_type[d$status == "efferent excluded"]))) },
    f7_efferent_line("data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv"),
    "", "(i) Spearman with main:",
    paste("  screen ranking:", fmt(g("screen", "spearman_vs_main"), "%.3f")),
    paste("  BANC map:", fmt(g("banc", "spearman_vs_main"), "%.3f")),
    paste("  MIP lowered LH:", fmt(g("al_mip", "spearman_vs_main|lowered|lateral horn"), "%.3f")),
    paste("  MIP raised LH:", fmt(g("al_mip", "spearman_vs_main|raised|lateral horn"), "%.3f")),
    paste("  MIP lowered KC:", fmt(g("al_mip", "spearman_vs_main|lowered|Kenyon cells"), "%.3f")),
    paste("  MIP raised KC:", fmt(g("al_mip", "spearman_vs_main|raised|Kenyon cells"), "%.3f")),
    "", "(j) screen:",
    paste("  main top 20 in top 20:", fmt(g("screen", "top20_shared"), "%.0f")),
    paste("  main top 50 in top 50:", fmt(g("screen", "top50_shared"), "%.0f")),
    paste("  AL local neurons in top 10:", fmt(g("screen", "alln_in_top10"), "%.0f")),
    paste("  largest drive reallocated, %:", fmt(g("screen", "max_realloc_pct"), "%.1f")),
    paste("  types gated out:", fmt(g("screen", "n_unstable"), "%.0f")),
    paste("  Spearman(effect, partner count):", fmt(g("screen", "spearman_vs_partners"), "%.3f")),
    paste0("  BANC channel solves gated out (of ", max(g("banc", "n_channel_solves")$value), "): ", fmt(g("banc", "n_channel_unstable"), "%.0f")),
    "", "(k) named effects, settings with the main setting's sign / settings solved:",
    sprintf("  %-50s %d / %d", cl$claim, cl$same, cl$solved),
    "", "(g) named effects, settings solved / other settings (the rest are past the stability limit):",
    sprintf("  %-50s %d / %d", names(n_solved), n_solved, n_other[names(n_solved)]))
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7sens_effects"),
                     "Sensitivity of the modeled neuromodulation to the largest eigenvalue and the gain step", lines)
}
