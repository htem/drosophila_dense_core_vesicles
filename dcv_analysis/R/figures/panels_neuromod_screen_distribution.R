# ---- ROW 5: the screen as a screen -- effect size over all DCV-rich cell types -----------------
#
# ASB 2026-10-05: "for the screen, I think another plot that shows the size of the effect over the
# distribution of all DCV-rich neurons and reveals the most efficacious cell types would be
# useful." It is, and it fixes what I had flagged as row 5's weakness: the BANC cluster-by-effector
# panel is a REACHABILITY map with no knob turned, so it could not say which types are efficacious.
#
# WHAT THIS IS. Every one of the 1,084 DCV-rich cell types present in the FAFB graph, perturbed on
# its own at gain x1.8, 13 modality-representative sensory channels in, all 32,369 central-brain
# intrinsic neurons out. Effect size is the relative change in the influence field,
# sum|x - x_baseline| / sum|x_baseline| -- unit-free, so it is comparable across types. 1,075
# stable, 5 rejected for taking the spectral radius above baseline, 4 with no partners at the
# three-synapse threshold. Stability was checked PER TYPE before each solve, because the pooled
# SIFa arm taught us that a partner set can carry an unstable mode and BiCGSTAB will return a
# least-squares artefact on a divergent operator without raising an error.
#
# THE RESULT IS AN INDEPENDENT VALIDATION OF ROWS 1-3, WHICH WAS NOT THE INTENTION. Rows 1-3 chose
# antennal lobe local neurons as modulators by hypothesis -- they are DCV-rich and sit where they
# could gate olfactory input. This screen ranks them 1st, 2nd, 3rd, 4th, 5th, 6th and 7th out of
# 1,075 without being told anything about the antennal lobe. The top type is 469x the median.
#
# AND IT IS NOT PARTNER COUNT, which is the control to run before claiming "most efficacious"
# means anything. Spearman(effect, partners) = +0.471 and a log-log fit gives R2 = 0.294, so
# partner count explains 29% of the variance and 71% is something else. After residualising on
# partner count, 7 of the top 10 are still antennal lobe local neurons -- and the counter-example
# is direct (in the 2026-10 screen; the sidecar names the current pair from the data).
#
# ONE TYPE WORTH NAMING SEPARATELY. m_NSC_DILP, the insulin-producing neurosecretory cells, rank
# 2nd on the size-residualised measure with THREE partners. For a paper about peptidergic state
# signalling that is the kind of hit a size-driven screen would have buried.

# SILENCING RULE (ASB 2026-10-07, paper-wide): every sensory neuron outside the stimulated channel
# is deleted for that channel's solve. Both tables below are produced under the rule (suffix _sil).
# The unsilenced signed table data/derived/neuromod_screen_celltypes.csv is a reference only; no panel reads it.
#
# THE BASIS (ASB 2026-10-09: "Let's go to unsigned then, and rebuild the main figure and
# supplemental analyses around unsigned (with un-used sensory channels silenced)"). The main-figure
# screen is the UNSIGNED operator under the paper-wide convention in settings/influence_convention.csv
# (AL track, 2026-10-09): rho(|W|) pinned to 0.851677, gain x1.3416 (the convention's gain_top), gate
# rho(W_k') < 1 on every channel operator before any solve. Produced by python/influence/neuromod_screen_final_sil.py.
# At the convention's gain NO type is rejected (a relative gate rho <= rho0 + 1e-3 would reject 5),
# and the AL local neurons' critical gains are 1.64-1.71 -- they fail only the x1.8 probe, which the
# supplement panel below shows. The ranking is partner-count dominated either way; the sidecar
# states the log-log R2 and the size-residualised top ten so the reader is not left to infer it.
#
# THE SWITCH. F6_INFLUENCE (default now "unsigned") picks the table and the output directory:
#   unsigned (default)  data/derived/influence/neuromod_screen_final_unsigned_sil.csv  -> figures/figure_7/links/
#   signed              data/derived/influence/neuromod_screen_celltypes_sil.csv       -> figures/figure_7_sil/links/
# The signed table is the screen on the signed operator at ITS pin (0.99, the signed screen's own)
# and is read by the basis-comparison supplement (panels_f7_supp_basis.R), not by the main figure.
# F6_SCREEN_GAIN picks a gain in a table that holds several; the default is the convention's
# gain_top for unsigned and the smallest gain in the table for signed.
F7SD_SIGNED   <- "data/derived/influence/neuromod_screen_celltypes_sil.csv"
F7SD_UNSIGNED <- "data/derived/influence/neuromod_screen_final_unsigned_sil.csv"
# FIGURE 7h IS BANC SINCE 2026-10-21 (ASB: "change ... to using BANC"). python/influence/neuromod_screen_banc_sil.py runs the
# same screen on the BANC operator of panels (i), (j), with THEIR channels (sensory body parts) and the
# central-brain intrinsic readout. F6_SCREEN_DATASET=fafb draws the FAFB screen, which the S22 rejection
# panel still reads. The table carries its own channel and readout counts, so the sidecar types neither.
F7SD_UNSIGNED_BANC <- "data/derived/influence/neuromod_screen_final_unsigned_sil_banc.csv"
f7sd_dataset <- function() {
  v <- Sys.getenv("F6_SCREEN_DATASET", "banc")
  if (!v %in% c("banc", "fafb")) stop("F6_SCREEN_DATASET must be 'banc' or 'fafb', got: ", v)
  v
}
# the BANC screen is (h) itself; the FAFB screen is kept as a variant asset so placement stays an editorial call
f7sd_stem <- function() if (f7sd_dataset() == "banc") "f7sd_distribution" else "f7sd_distribution_fafb"
f7sd_known_table <- function() if (f7sd_dataset() == "banc") "data/derived/influence/neuromod_screen_known_peptide_types_banc.csv" else
  "data/derived/influence/neuromod_screen_known_peptide_types.csv"
F7SD_REJECT   <- "data/derived/influence/neuromod_screen_rejections_unsigned_sil.csv"
F7SD_CONVENTION <- "settings/influence_convention.csv"
F7SD_SUPP_FIG <- "figure_7"   # S22 panels beside the page (was figure_7_supplement/, 2026-10-16)

f7sd_influence <- function() {
  v <- Sys.getenv("F6_INFLUENCE", "unsigned")
  if (!v %in% c("signed", "unsigned")) stop("F6_INFLUENCE must be 'signed' or 'unsigned', got: ", v)
  v
}
f7sd_fig <- function() if (f7sd_influence() == "unsigned") "figure_7" else "figure_7_sil"
f7sd_table <- function() if (f7sd_influence() == "signed") F7SD_SIGNED else
  if (f7sd_dataset() == "banc") F7SD_UNSIGNED_BANC else F7SD_UNSIGNED
f7sd_convention <- function(key) {
  cv <- utils::read.csv(F7SD_CONVENTION, stringsAsFactors = FALSE)
  v <- cv$value[cv$key == key]
  if (length(v) != 1) stop("f7sd_convention: no key '", key, "' in ", F7SD_CONVENTION)
  v
}
f7sd_gain <- function(d) {
  g <- Sys.getenv("F6_SCREEN_GAIN", "")
  if (nzchar(g)) return(as.numeric(g))
  if (f7sd_influence() == "unsigned") as.numeric(f7sd_convention("gain_top")) else min(d$gain_used, na.rm = TRUE)
}
f7sd_read <- function() {
  d <- read.csv(f7sd_table(), stringsAsFactors = FALSE)
  stopifnot(all(c("cell_type", "status", "rel_change", "n_part", "gain_used") %in% names(d)))
  g <- f7sd_gain(d)
  d <- d[abs(d$gain_used - g) < 1e-9, ]
  if (!nrow(d)) stop("no rows at gain_used = ", g, " in ", f7sd_table())
  if (f7sd_influence() == "unsigned") {
    stopifnot("pin" %in% names(d), length(unique(d$pin)) == 1,
              abs(unique(d$pin) - as.numeric(f7sd_convention("pin"))) < 1e-6)
  }
  d
}
f7sd_is_alln <- function(x) grepl("^(l|v)[0-9]?LN", x)
F6SD_LABEL_PITCH <- 0.14   # decades between label slots on (d) (log10 axis)
F6SD_KNOWN_RANK <- 300   # known-peptide types ranked within this are labelled on (h) (ASB: "more labels for known peptide cell types can be added to h")

build_f7sd_distribution <- function(slot_in = 6.85 * 7 / 12) {
  d <- f7sd_read()
  d <- d[d$status == "ok", ]
  # Y = % OF SENSORY DRIVE REALLOCATED (ASB 2026-10-12: "The y axis is hard to interpret in h, can we
  # use % shifts in share or something?"). sum_abs_pp is the summed |change| in each of the 13 modality
  # channels' percentage share of the central brain's sensory drive (neuromod_screen_final_sil.py), so half of
  # it is the percentage of drive that moved from one modality to another. Spearman with the old
  # relative-change axis is 0.95; the ranking barely moves, the axis now has a unit a reader can use.
  d$realloc <- d$sum_abs_pp / 2
  d <- d[order(-d$realloc), ]
  d$rank <- seq_len(nrow(d))
  # TWO TYPES HAVE rel_change EXACTLY 0 -- both have a single partner, and the perturbation moved
  # the field by less than double precision resolves at this scale. A log axis DROPS them silently
  # with only a warning, which makes the distribution look shorter-tailed than it is, so they are
  # floored at the smallest non-zero value and flagged in the `floored` column of the CSV.
  # Under the silencing rule those two come out at 1e-14 rather than exactly 0 -- solver noise
  # (explicit residual ~5e-8), not a measurement -- and a floor at the smallest non-zero value
  # would stretch the axis to 1e-13 and flatten the whole distribution. The floor is therefore
  # the solve resolution, 1e-6 (the same floor the size-residualisation already applies), or the
  # smallest non-zero value if that is larger; values below it are drawn AT the floor.
  flr <- max(min(d$realloc[d$realloc > 0]), 1e-4)
  d$realloc <- pmax(d$realloc, flr)
  # KNOWN-PEPTIDE CALL-OUTS (ASB 2026-10-12: "for i, more named cell types in the known peptides set
  # could be called out"). data/derived/influence/neuromod_screen_known_peptide_types.csv = screen types whose peptide is
  # known at protein level (gt_np_data confidence >= 3), with the peptide(s). Those ranked within
  # F6SD_KNOWN_RANK are drawn in a third colour and labelled "type (peptide)".
  kp <- read.csv(f7sd_known_table(), stringsAsFactors = FALSE)
  d$peptides <- kp$peptides[match(d$cell_type, kp$cell_type)]
  d$class <- ifelse(grepl("^(l|v)[0-9]?LN", d$cell_type), "antennal lobe local neuron",
             ifelse(!is.na(d$peptides), "known neuropeptide (protein evidence)", "other DCV-rich type"))
  d$class <- factor(d$class, levels = c("antennal lobe local neuron", "known neuropeptide (protein evidence)", "other DCV-rich type"))
  # EVERY peptide of the type, not the first (Doc audit F-08, 2026-11-11: DNp32 is ccap/ms and the Results name
  # myosuppressin from this panel, but the label read "(CCAP)" only)
  pep_lab <- vapply(strsplit(ifelse(is.na(d$peptides), "", d$peptides), "/", fixed = TRUE),
                    function(p) paste(np_symbol(p), collapse = ", "), character(1))
  d$lab <- ifelse(!is.na(d$peptides), sprintf("%s (%s)", d$cell_type, pep_lab), d$cell_type)
  lab <- d[d$rank <= 7 | d$cell_type == "m_NSC_DILP" | (!is.na(d$peptides) & d$rank <= F6SD_KNOWN_RANK), ]
  # HOUSE STYLE (2026-10-21): the names at the 6 pt label size (were 5 pt) in a column right of the curve. The
  # dashed median and the curve's own tail are seeded into the label layer as unlabelled points, so ggrepel keeps
  # the names off both (the aesthetic review saw the curve run through two names and the line strike a third).
  med <- stats::median(d$realloc)
  xs <- seq(0.28 * max(d$rank), max(d$rank), length.out = 30)
  seeds <- rbind(data.frame(rank = xs, realloc = med, lab = ""),
                 data.frame(rank = d$rank[d$rank >= 0.28 * max(d$rank)], realloc = d$realloc[d$rank >= 0.28 * max(d$rank)], lab = "")[
                   seq(1, sum(d$rank >= 0.28 * max(d$rank)), by = 10), ])
  lab_ <- rbind(lab[, c("rank", "realloc", "lab")], seeds)
  # ONE ALIGNED COLUMN (2026-11-02): every name is nudged to the same x, so labels stack only in y and each leader
  # runs right to its own name. With xlim alone the names landed at different x and three leaders (AstA1, LHPV6q1,
  # DNg68) struck through neighbouring names once O2 re-solved the screen on the 1,931-type list.
  lab_$nx <- ifelse(lab_$lab != "", 0.30 * max(d$rank) - lab_$rank, 0)
  # EVENLY PITCHED COLUMN (2026-11-29): with 18 names (the NP-DCV screen) repel alone packed three of them on top of one
  # another in the PDF. Each name is nudged to its own slot, F6SD_LABEL_PITCH decades apart in rank order from the top
  # point down (force 0: the slots are the positions). "median" sits under its line so the column can reach it.
  is_lab <- lab_$lab != ""
  o <- order(lab_$rank[is_lab], -lab_$realloc[is_lab])
  slot <- log10(max(lab_$realloc[is_lab])) + 0.22 - (seq_along(o) - 1) * F6SD_LABEL_PITCH
  ny <- numeric(sum(is_lab)); ny[o] <- slot - log10(lab_$realloc[is_lab])[o]
  lab_$ny <- 0; lab_$ny[is_lab] <- ny
  ggplot2::ggplot(d, ggplot2::aes(rank, realloc)) +
    ggplot2::geom_hline(yintercept = stats::median(d$realloc), linetype = "dashed",
                        linewidth = 0.25, colour = paper_col("mid_grey")) +
    # the dashed line named on the panel (aesthetic review 2026-11-04: nothing said what it was)
    house_text(data = data.frame(rank = max(d$rank), realloc = med), ggplot2::aes(label = "median"),
               hjust = 1, vjust = 1.4, colour = paper_col("ink")) +
    ggplot2::geom_point(ggplot2::aes(colour = class, size = class), stroke = 0) +
    # LABELS IN A COLUMN in the empty upper right (xlim), stacked in y only, with leader lines back to
    # the points: free 2-D repel left the 17 labels tangled over the steep top of the curve.
    # bold: every point here is a DCV-rich type, and DCV-rich names are bold paper-wide (ink, not the red style colour)
    house_labels(data = lab_, ggplot2::aes(label = lab), colour = paper_col("ink"), fontface = "bold",
                 xlim = c(0.28 * max(d$rank), NA), direction = "y", hjust = 0, nudge_x = lab_$nx, nudge_y = lab_$ny,
                 segment.size = 0.15, segment.colour = paper_col("mid_grey"), segment.curvature = -0.05,
                 min.segment.length = 0, box.padding = 0.11, point.padding = 0.05, force = 0, seed = 7,
                 max.iter = 50000, max.time = 5) +
    # 4 ticks overprinted at 3/12 (2026-10-21). Breaks stop at the last ranked type: on the 1,858-type list of
    # 2026-11-02 pretty() put a "2000" in the right expansion, where its label ran off the panel and was clipped.
    ggplot2::scale_x_continuous(breaks = function(l) { b <- pretty(l, n = 3); b[b <= max(d$rank)] }, labels = scales::label_comma(),   # 1,000
                                # right 0.18: the bold names are wide, and at 0.12 the widest
                                # ("LHPV6q1 (FMRFa)") met the edge and ggrepel pulled it out of the column
                                expand = ggplot2::expansion(mult = c(0.02, 0.18))) +
    ggplot2::scale_y_log10(breaks = c(1e-4, 1e-3, 0.01, 0.1, 1, 10),   # BANC tail reaches the 1e-4 floor (2026-10-21)
                          labels = function(x) paste0(format(x, drop0trailing = TRUE, trim = TRUE, scientific = FALSE), "%")) +
    logticks_paper("l") +   # every log axis carries log ticks
    # AL local neurons in their CLASS hue (`antennal_lobe_local_neuron`, as 6(e-g) and S22(a-c) draw the
    # class), known peptide dark grey, the rest pale grey.
    ggplot2::scale_colour_manual(values = c(`antennal lobe local neuron` = paper_col("alln"),
                                            `known neuropeptide (protein evidence)` = house_col("mark_dark"),
                                            `other DCV-rich type` = house_col("context")), name = NULL,
                                 labels = c("AL local", "known peptide", "other")) +   # one line at 6 pt in 3/12
    ggplot2::scale_size_manual(values = c(`antennal lobe local neuron` = 0.9,
                                          `known neuropeptide (protein evidence)` = 0.9,
                                          `other DCV-rich type` = 0.35), guide = "none") +
    ggplot2::guides(colour = guide_house_keys(nrow = 2, override.aes = list(size = 1.4))) +   # two lines at the gutter-corrected 3/12 width
    # "cell type, ranked": a 26-character title clipped at 3/12 (wrap_axis_titles); "DCV-rich" is in the legend
    ggplot2::labs(x = "cell type, ranked", y = "drive reallocated") +   # % on the log ticks, so not in the title too (house number format)
    ggplot2::coord_cartesian(clip = "off") +
    # the key starts at the plot's left edge (under the y axis) so its two lines fit the 3/12 width
    theme_house(legend = "bottom") + ggplot2::theme(legend.location = "plot")
}

f7sd_sidecar <- function() {
  d <- f7sd_read()
  ok <- d[d$status == "ok", ]
  fit <- stats::lm(log10(pmax(ok$rel_change, 1e-6)) ~ log10(pmax(ok$n_part, 1)))
  ok <- ok[order(-ok$rel_change), ]; ok$rank <- seq_len(nrow(ok))
  ok$resid <- stats::residuals(stats::lm(log10(pmax(ok$rel_change, 1e-6)) ~ log10(pmax(ok$n_part, 1))))
  ok$rank_resid <- rank(-ok$resid)
  is_alln <- f7sd_is_alln(ok$cell_type)
  top <- ok[1:7, ]
  n_alln_top7 <- sum(is_alln[1:7]); n_alln_top10 <- sum(is_alln[1:10])
  n_alln_resid10 <- sum(is_alln[ok$rank_resid <= 10])
  resid10 <- ok$cell_type[order(ok$rank_resid)][1:10]
  gain <- unique(d$gain_used)
  unsigned <- f7sd_influence() == "unsigned"
  pin <- if ("pin" %in% names(d)) unique(d$pin) else 0.99
  # efferent rule (ASB 2026-11-19): wholly efferent types are not perturbed (their own postsynaptic partners are incomplete)
  if (!"n_src_efferent_excluded" %in% names(d)) stop("f7sd_sidecar: screen table predates the efferent rule; re-run its producer")
  eff_txt <- sprintf("Efferent rule: %d wholly efferent types (%d neurons, flow == \"efferent\") are not perturbed and not drawn.",
                     sum(d$status == "efferent excluded"), sum(d$n_src_efferent_excluded))
  gate_txt <- if (unsigned)
    c(sprintf("%d stable, %d rejected by the per-channel gate (a channel operator's spectral radius", sum(d$status == "ok"), sum(d$status == "unstable")),
      sprintf("reaching 1 at this gain; operator pinned to rho = %.4f), %d with no partners at three", pin, sum(d$status == "no partners")),
      "synapses.")
  else
    c(sprintf("%d stable, %d rejected for taking the spectral radius above the unmanipulated", sum(d$status == "ok"), sum(d$status == "unstable")),
      sprintf("%.4f, %d with no partners at three synapses.", pin, sum(d$status == "no partners")))
  # channels and readout from the table where it records them (the BANC screen), else FAFB's design
  io_txt <- if (all(c("n_channels", "n_readout", "channels") %in% names(d)))
    sprintf("%d %s channels in, all %s central-brain intrinsic neurons out. Effect size is the relative",
            unique(d$n_channels), unique(d$channels), format(unique(d$n_readout), big.mark = ","))
  else "13 modality-representative sensory channels in, all 32,369 central-brain intrinsic neurons out. Effect size is the relative"
  at <- function(t, col) { v <- ok[[col]][ok$cell_type == t]; if (length(v) == 1) as.integer(round(v)) else NA_integer_ }
  write_stat_sidecar(
    file.path("figures", f7sd_fig(), "links", f7sd_stem()),
    sprintf("Every DCV-rich cell type, perturbed on its own (%s influence)", f7sd_influence()),
    c(sprintf("%d DCV-rich cell types in the %s graph, each perturbed alone at gain x%s on the %s operator.",
              nrow(d), toupper(f7sd_dataset()), paste(format(gain), collapse = "/"), f7sd_influence()),
      gate_txt,
      eff_txt,
      io_txt,
      "change in the influence field, sum|x - x0| / sum|x0|, which is unit-free.",
      "",
      sprintf("DISTRIBUTION: median %.5f, 90th %.4f, 99th %.4f, max %.4f -- the top type is %.0fx",
              stats::median(ok$rel_change), stats::quantile(ok$rel_change, .9),
              stats::quantile(ok$rel_change, .99), max(ok$rel_change),
              max(ok$rel_change) / stats::median(ok$rel_change)),
      "the median, so the tail is where the biology is.",
      "",
      sprintf("%d OF THE TOP SEVEN (%d of the top ten) ARE ANTENNAL LOBE LOCAL NEURONS. Top seven: %s.",
              n_alln_top7, n_alln_top10, paste(top$cell_type, collapse = ", ")),
      "Rows 1-3 chose that family by hypothesis; this screen is run without being told anything",
      "about the antennal lobe.",
      "",
      sprintf("IS IT PARTNER COUNT? Spearman(effect, partners) = %+.3f; log-log R2 = %.3f, so",
              stats::cor(ok$rel_change, ok$n_part, method = "spearman"), summary(fit)$r.squared),
      sprintf("partner count explains %.0f%% of the variance in log effect and %.0f%% is something else.",
              100 * summary(fit)$r.squared, 100 * (1 - summary(fit)$r.squared)),
      if (unsigned) c("ON THE UNSIGNED OPERATOR THE RANKING IS PARTNER-COUNT DOMINATED: a non-negative operator",
                      "cannot cancel, so a type's reach grows with the number of partners it scales. The",
                      "size-residualised ranking below is the one to read for efficacy per partner.")
      else character(),
      sprintf("After residualising on partner count, %d of the top 10 are antennal lobe local neurons.",
              n_alln_resid10),
      sprintf("SIZE-RESIDUALISED TOP TEN: %s.", paste(resid10, collapse = ", ")),
      # Partner-count contrast, named from the data (was hard-coded to LHPV12a1 / lLN2X03, which left the screen when
      # lLN2X03 stopped being DCV-rich): the top-ten type with the most partners against the top-ten type with the fewest.
      local({ t10 <- ok[ok$rank <= 10, ]; hi <- t10$cell_type[which.max(t10$n_part)]; lo <- t10$cell_type[which.min(t10$n_part)]
        sprintf("Among the top ten, %s has the most partners (%d) and ranks %d; %s has the fewest (%d) and ranks %d.",
                hi, at(hi, "n_part"), at(hi, "rank"), lo, at(lo, "n_part"), at(lo, "rank")) }),
      "",
      sprintf("m_NSC_DILP, the insulin-producing neurosecretory cells, rank %d on the",
              at("m_NSC_DILP", "rank_resid")),
      sprintf("size-residualised measure with %d partners.", at("m_NSC_DILP", "n_part")),
      "",
      "This is a perturbation screen. The BANC cluster-by-effector panel beside it is a",
      "reachability map with no knob turned; the two answer different questions."))
  invisible(TRUE)
}

# ---- SUPPLEMENT: which types the x1.8 probe rejects on the unsigned operator, and at what gain ----
#
# The screen's gain is the convention's x1.3416, at which every type passes the per-channel gate.
# The x1.8 probe (the signed screen's gain) is where the unsigned operator starts to fail, and the
# types it fails on are informative: five of the nine are the antennal lobe local neurons that the
# signed screen ranked first. On a non-negative operator a gain on a large partner set (on their INPUTS
# since ASB decision D1, 2026-10-15; D W and W D are similar, so every radius is the same as under the
# column gain used before)
# raises the Perron root until it reaches 1, and these are the types with the largest reach, so
# they go unstable soonest rather than being out-ranked. Each is drawn at its largest per-channel
# radius at x1.8 (the binding channel, python/influence/neuromod_screen_final_sil.py), with its critical gain --
# the gain at which that channel operator's radius reaches 1 -- in the label. Only the 130 types
# whose radius had to be measured are drawn; the other 950 are bounded below the pin by the Perron
# argument (their full-operator radius at x1.8 did not move) and have nothing to show.
# python writes True/False, which read.csv leaves as character
f7sd_read_reject <- function() {
  r <- read.csv(F7SD_REJECT, stringsAsFactors = FALSE)
  for (k in c("is_alln", "rejected_gain_top", "rejected_x18")) r[[k]] <- r[[k]] %in% c("True", "TRUE", TRUE)
  r
}

build_f7sd_rejections <- function(slot_in = 6.85 * 5 / 12) {
  r <- f7sd_read_reject()
  stopifnot(all(c("cell_type", "rho_max_x18", "rejected_x18", "critical_gain_abs", "pin", "gain_top", "n_part") %in% names(r)))
  pin <- unique(r$pin); gtop <- unique(r$gain_top); stopifnot(length(pin) == 1, length(gtop) == 1)
  r <- r[order(-r$rho_max_x18), ]; r$rank <- seq_len(nrow(r))
  r$class <- ifelse(f7sd_is_alln(r$cell_type), "antennal lobe local neuron", "other DCV-rich type")
  lab <- r[r$rejected_x18, ]
  lab$txt <- sprintf("%s (\u00d7%.2f)", lab$cell_type, lab$critical_gain_abs)   # true x sign (house notation)
  ggplot2::ggplot(r, ggplot2::aes(rank, rho_max_x18)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = paper_col("ink")) +
    ggplot2::geom_hline(yintercept = pin, linetype = "dotted", linewidth = 0.3, colour = paper_col("mid_grey")) +
    # lines NAMED, values in the legend (review 2026-11-09): "rho" here meant the spectral radius, while S25(b, c) use rho for
    # Spearman and Figure 7a writes lambda_max(W); the pin (0.852) is in the legend and Figure 7a
    ggplot2::annotate("text", x = nrow(r), y = 1, label = "stability limit", hjust = 1, vjust = -0.4,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = paper_col("ink")) +
    ggplot2::annotate("text", x = nrow(r), y = pin, label = "unmanipulated",
                      hjust = 1, vjust = -0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = paper_col("mid_grey")) +
    ggplot2::geom_point(ggplot2::aes(colour = class, size = class), stroke = 0) +
    house_labels(data = lab, ggplot2::aes(label = txt), segment.size = 0.2,
                             segment.colour = paper_col("mid_grey"), min.segment.length = 0,
                             box.padding = 0.2, nudge_x = 18, direction = "y", hjust = 0,
                             # kept above the gate line (every labelled type is above it); the last label sat on the dashes
                             ylim = c(1.012, NA), colour = paper_col("ink"), seed = 1) +
    ggplot2::scale_colour_manual(values = c(`antennal lobe local neuron` = paper_col("alln"),
                                            `other DCV-rich type` = house_col("context")), name = NULL,
                                 labels = c("AL local neuron", "other DCV-rich type")) +   # full name clipped at the panel edge
    # "other" at 0.8 (was 0.5): the leaders of the top two labels ended on near-invisible points (aesthetic review)
    ggplot2::scale_size_manual(values = c(`antennal lobe local neuron` = 1.1,
                                          `other DCV-rich type` = 0.8), guide = "none") +
    # shortened 2026-10-16: both titles clipped (wrap_axis_titles); the measured count is in the legend
    ggplot2::labs(x = "cell type, ranked",
                  y = "spectral radius at gain \u00d71.8") +   # the gain is a condition, not a unit (spectral radius is unitless)
    ggplot2::guides(colour = guide_house_keys()) +
    theme_house(legend = "bottom")   # keys at the bottom
}

f7sd_rejections_sidecar <- function() {
  r <- f7sd_read_reject()
  pin <- unique(r$pin); gtop <- unique(r$gain_top)
  rej <- r[r$rejected_x18, ]; rej <- rej[order(rej$critical_gain_abs), ]
  alln <- f7sd_is_alln(rej$cell_type)
  rel5 <- r[r$status_relative_gate == "unstable", ]
  write_stat_sidecar(
    file.path("figures", F7SD_SUPP_FIG, "links", "f7sd_rejections"),
    "The x1.8 probe on the unsigned operator: which types go unstable, and at what gain",
    c(sprintf("Unsigned influence, silenced, rho(|W|) pinned to %.6f (settings/influence_convention.csv).", pin),
      "Gain acts on the inputs of the type's partners (row gain, D W; ASB D1 2026-10-15). D W and W D are similar",
      "matrices, so every radius here is identical to the column-gain measurements it was first made with.",
      sprintf("Gate: every channel operator's spectral radius < 1 before any solve. At the screen's gain x%.4f", gtop),
      sprintf("every type with partners passes (%d rejected). At x1.8, %d of the %d measured types fail:", sum(r$rejected_gain_top), nrow(rej), nrow(r)),
      paste0("  ", sprintf("%s: rho %.3f at x1.8 on %s, critical gain x%.3f%s", rej$cell_type, rej$rho_max_x18,
                           rej$binding_channel, rej$critical_gain_abs, ifelse(alln, " [AL local neuron]", ""))),
      sprintf("%d of the %d are antennal lobe local neurons (critical gains x%.2f-%.2f); the signed screen ranked",
              sum(alln), nrow(rej), min(rej$critical_gain_abs[alln]), max(rej$critical_gain_abs[alln])),
      "them first. On a non-negative operator the largest-reach types push the Perron root to 1 soonest,",
      "so they are rejected, not out-ranked.",
      "",
      { .m <- utils::read.csv(F7SD_UNSIGNED, stringsAsFactors = FALSE)
        if (!"n_src_efferent_excluded" %in% names(.m)) stop("f7sd_rejections_sidecar: screen table predates the efferent rule")
        sprintf("The other %d of %s types are not drawn: %d have no partners at three synapses; %d are wholly efferent (%d neurons) and are excluded (their own postsynaptic partners are incomplete); the rest had a",
                nrow(.m) - nrow(r), format(nrow(.m), big.mark = ","), sum(.m$status == "no partners"),
                sum(.m$status == "efferent excluded"), sum(.m$n_src_efferent_excluded)) },
      "full-operator radius at x1.8 that did not move at pin 0.99 (handoff/screen_unsigned_rho.csv), and on a",
      "non-negative operator every channel operator is a",
      "principal submatrix, so their radius is bounded by the pin on every channel (Perron-Frobenius).",
      "",
      sprintf("A RELATIVE gate instead (rho <= rho0 + 1e-3, at pin 0.99): at x%.4f it would", gtop),
      sprintf("reject %d types (%s), and the AL local neurons' critical gains under it were x1.36-1.40.", nrow(rel5),
              paste(rel5$cell_type, collapse = ", ")),
      "Rescaling the pin does not change a relative-gate verdict (rho scales with the pin; max |difference| of",
      sprintf("the rescaled x1.8 radii against the pin-0.99 measurements %.1e); the absolute gate is the convention's.", max(r$rescale_check_maxabs))))
  invisible(TRUE)
}
