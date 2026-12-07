########################################################################
#### What figure 2(k)'s appearance communities are (cluster identity) ####
########################################################################
# Draws three panels describing the communities of figure 2(k) from tables banked by
# O2 script figure5_cluster_identity.py (which does all the clustering, permutation nulls and
# CMH tests). Here only shares, quantiles and sorts are computed, plus .s12_vc_tests().
#   data/derived/dcv_appearance/cluster_identity_types.csv                  one row per drawn cell type
#   data/derived/dcv_appearance/cluster_identity_superclass_enrichment.csv  super class x community
#   data/derived/dcv_appearance/cluster_identity_stats.csv                  every scalar a panel prints (key, value)
# Output: figures/figure_2/links/cluster_identity_<panel>_banc.* + _stats.txt. Figure S9 (g)-(i)
# draws density, super_class and nt_predicted; numbers.R reads the density / super_class sidecars.
# Panels are saved at 1.6x their drawn width (the 0.625 PANEL_SCALE contract).
#
#   source("R/startup/load_light.R"); source("R/figures/panels_appearance_cluster_identity.R")
#   build_figure5_s12()            # all three; or one of the build_figure5_s12_*() below
#
# Communities use figure 2(k)'s hues (appearance_cluster_<k>).

suppressMessages({ library(dplyr); library(ggplot2); library(readr) })
if (!exists("save_panel")) {
  source("R/startup/get_colours.R"); source("R/startup/theme.R"); source("R/startup/stats_sidecar.R")
}

# Drawn widths (in) on the original S8 grid: design columns x PAGE_W. Rows: [a b] 5:7,
# [c d] 6:6, [e f] 6:6, [g h] 6:6, [i] 12.
S11_SLOT_IN <- c(a = 5 / 12, b = 7 / 12, c = 6 / 12, d = 6 / 12, e = 6 / 12, f = 6 / 12,
                 g = 6 / 12, h = 6 / 12, i = 12 / 12) * PAGE_W
# Drawn widths (in) and h_main / width fractions of the three panels figure S9 draws (compact so the page
# fits 9.0 in). The _fafbcell twin keeps S12_SLOT_IN.
S11_S9_SLOT_IN <- c(density = 2.30, super_class = 3.60, nt_predicted = 2.85)
S11_S9_HFRAC   <- c(density = 0.70, super_class = 0.52, nt_predicted = 0.75)   # nt 0.75 keeps S10 under the 9 in budget; (i) sets its row
S11_FIG   <- "figure_2"
S11_LINKS <- file.path("figures", S11_FIG, "links")
S11_BANK  <- "data/derived/dcv_appearance"
S11_PRODUCER <- "O2 script figure5_cluster_identity.py"
# super classes shown in (b), in row order (the producer's SC_SHOW)
S11_SC_ORDER <- c("visceral_circulatory", "motor", "sensory", "optic_lobe_intrinsic", "visual_projection",
                  "central_brain_intrinsic", "ventral_nerve_cord_intrinsic", "ascending", "descending")

# palette lookup; stops if the key is missing from settings/paper_colours.csv
.s12_col <- function(key) {
  if (!key %in% names(paper.cols)) stop("palette key '", key, "' missing from settings/paper_colours.csv -- add it there, never a hex here")
  unname(paper.cols[[key]])
}
# returns path, or stops naming the producer if the banked table is absent
.s12_need <- function(path) {
  if (!file.exists(path)) stop(path, " is ABSENT -- run ", S11_PRODUCER, " (it banks the table; this only draws). No fallback.")
  path
}
# Family: "" = production (BANC soma); "_fafbcell" reads the producer's --suffix _fafbcell banks.
# Set by build_figure5_s12(); the helpers below switch file names, text and sizes on it.
.S11 <- list(suffix = "")
.s12_fam   <- function() .S11$suffix == "_fafbcell"
.s12_fig   <- function() S12_FIG   # both families write figure_2
.s12_links <- function() file.path("figures", .s12_fig(), "links")
.s12_txt   <- function(x) if (.s12_fam()) gsub("figure [26]\\(", "figure_2_fafbcell(", gsub("BANC", "FAFB", x)) else x
# production takes the S9 sizes; the twin keeps the default it was called with
.s12_slot  <- function(key, dflt) if (.s12_fam()) dflt else S11_S9_SLOT_IN[[key]]
.s12_hfrac <- function(key, dflt) if (.s12_fam()) dflt else S11_S9_HFRAC[[key]]
.s12_txtp  <- function(p) {   # a ggplot's title/subtitle in the family's words
  for (f in c("title", "subtitle")) if (!is.null(p$labels[[f]])) p$labels[[f]] <- .s12_txt(p$labels[[f]])
  p
}
.s12_bank <- function(name, col_types = NULL) {
  readr::read_csv(.s12_need(file.path(S11_BANK, sprintf("cluster_identity_%s%s.csv", name, .S11$suffix))),
                  show_col_types = FALSE, col_types = col_types)
}
.s12_stats <- function(name, title, lines) write_stat_sidecar(file.path(.s12_links(), name), title = .s12_txt(title), lines = .s12_txt(lines))
.s12_asset <- function(letter_name) sprintf("cluster_identity_%s%s", letter_name, if (.s12_fam()) .S11$suffix else "_banc")

#' Every banked scalar as a named list (numeric where it parses), plus .s12_vc_tests();
#' stops if a required key is missing.
s12_scalars <- function() {
  st <- .s12_bank("stats", col_types = readr::cols(.default = "c"))
  out <- as.list(st$value); names(out) <- st$key
  for (k in names(out)) { v <- suppressWarnings(as.numeric(out[[k]])); if (!is.na(v) && k != "date") out[[k]] <- v }
  # python writes untestable statistics as "nan": keep them numeric NA so sprintf() prints NA
  for (k in names(out)) if (is.character(out[[k]]) && tolower(out[[k]]) %in% c("nan", "none")) out[[k]] <- NA_real_
  need <- c("focal_community", "n_types", "n_neurons", "rich_threshold", "motor_total", "motor_null_median_share", "motor_p",
            "vc_total", "vc_null_median_share", "vc_p", "vnp_rate_all", "vnp_p", "lr_n_types", "lr_null_mean", "lr_p",
            "gt_n_types", "sensory_types_in_cohort", "n_communities", "motor_community", "vc_community")
  miss <- setdiff(need, names(out))
  if (length(miss)) stop("cluster_identity_stats.csv lacks ", paste(miss, collapse = ", "), " -- re-run ", S11_PRODUCER)
  c(out, .s12_vc_tests(out))
}

#' Tests on the neuroendocrine community (vc_community), where the aminergic types sit; the
#' producer tests only the motor (focal) community. Computed here from the banked per-type
#' table because the producer's faithfulness guard fails on the current threshold, so it cannot be re-run on
#' this partition. Binomial test of verified-aminergic types in the
#' community vs its share, and a CMH within soma-DCV-density quintiles (continuity-corrected,
#' as the producer's cmh()). Returns a named list; NA when no verified aminergic type exists.
.s12_vc_tests <- function(S) {
  d <- s12_types(); vc <- S$vc_community
  in_vc <- as.integer(as.character(d$community)) == vc
  sub <- d[!is.na(d$nt_verified), ]; sub_in <- as.integer(as.character(sub$community)) == vc
  n_am <- sum(sub$aminergic_verified); n_in <- sum(sub_in & sub$aminergic_verified); share <- mean(sub_in)
  e <- .s12_bank("superclass_enrichment", col_types = readr::cols(super_class = "c", community = "i", .default = "d"))
  fold <- e$fold[e$super_class == "visceral_circulatory" & e$community == vc]
  if (n_am == 0) {
    # no verified aminergic type (the FAFB family): the tests are not computable, so NA
    warning(".s12_vc_tests: 0 verified aminergic types -- the aminergic tests are NOT COMPUTABLE", call. = FALSE)
    return(list(vc_fold_vc_comm = if (length(fold) == 1) fold else NA_real_, amin_n_vc_comm = 0L,
                vc_comm_share_of_nt_verified = NA_real_, amin_vc_binomial_p = NA_real_,
                cmh_amin_vc_chi2 = NA_real_, cmh_amin_vc_p = NA_real_, cmh_amin_vc_strata = 0L,
                amin_n_vc_comm_excl_vc = 0L, amin_total_excl_vc = 0L, amin_vc_binomial_p_excl_vc = NA_real_))
  }
  bt <- binom.test(n_in, n_am, share, alternative = "greater")
  f <- sub[!is.na(sub$density), ]; f_in <- as.integer(as.character(f$community)) == vc
  band <- cut(rank(f$density, ties.method = "first"), 5, labels = FALSE)
  tab <- table(factor(f_in, c(TRUE, FALSE)), factor(f$aminergic_verified, c(TRUE, FALSE)), band)
  mh <- mantelhaen.test(tab, correct = TRUE)
  nv <- sub$super_class != "visceral_circulatory"
  bt_nv <- binom.test(sum(sub_in[nv] & sub$aminergic_verified[nv]), sum(sub$aminergic_verified[nv]), mean(sub_in[nv]),
                      alternative = "greater")
  if (length(fold) != 1) stop(".s12_vc_tests: no visceral_circulatory fold for community ", vc, " in superclass_enrichment.csv")
  list(vc_fold_vc_comm = fold, amin_n_vc_comm = n_in, vc_comm_share_of_nt_verified = share, amin_vc_binomial_p = bt$p.value,
       cmh_amin_vc_chi2 = unname(mh$statistic), cmh_amin_vc_p = mh$p.value, cmh_amin_vc_strata = length(unique(band)),
       amin_n_vc_comm_excl_vc = unname(bt_nv$statistic), amin_total_excl_vc = unname(bt_nv$parameter),
       amin_vc_binomial_p_excl_vc = bt_nv$p.value)
}

#' the per-type bank, with community as a factor
s12_types <- function() {
  d <- .s12_bank("types", col_types = readr::cols(cell_type = "c", community = "i", n_neurons = "i", density = "d",
                                                    super_class = "c", region = "c", nt_verified = "c", nt_predicted = "c",
                                                    aminergic_verified = "l", aminergic_predicted = "l", motor = "l",
                                                    neuroendocrine = "l", verified_neuropeptide = "l", gt_peptides = "c"))
  d %>% mutate(community = factor(community, levels = sort(unique(community))))
}
s12_comm_levels <- function(d) levels(d$community)
#' Each community in its figure 2(k) hue, appearance_cluster_<k> (settings/paper_colours.csv).
s12_comm_cols <- function(lv) {
  n_ramp <- sum(grepl("^appearance_cluster_[0-9]+$", names(paper.cols)))
  if (length(lv) > n_ramp) stop(length(lv), " communities against ", n_ramp, " appearance_cluster_ keys in settings/paper_colours.csv -- add keys there")
  setNames(vapply(lv, function(k) .s12_col(sprintf("appearance_cluster_%d", as.integer(k))), character(1)), lv)
}
#' y-axis labels "community k" in each community's hue. Uses vectorised element_text():
#' ggtext's element_markdown is not honoured by ggplot2 4.0 here. Colours are in break order
#' (bottom to top = rev(lv)). Add after theme_paper(), which sets axis.text.y explicitly.
s12_comm_axis <- function(lv, prefix = "community ") {
  cols <- s12_comm_cols(lv)
  list(scale_y_discrete(limits = rev(lv), labels = setNames(paste0(prefix, lv), lv)),
       theme(axis.text.y = suppressWarnings(element_text(colour = unname(cols[rev(lv)]), face = "bold")),
             axis.ticks.y = element_blank()))
}
# Format a p value. For a permutation p at its resolution floor (1 / n_perm), print
# "p < floor", never a point value.
.s12_p <- function(p, n_perm = NULL) {
  if (is.na(p)) return("NA")
  if (!is.null(n_perm) && is.finite(n_perm) && p <= 1 / n_perm + 1e-12) return(sprintf("p < %.0e", 1 / n_perm))
  if (p <= 0) "p < 1e-300" else if (p >= 1e-3) sprintf("p = %.2g", p) else sprintf("p = %.0e", p)
}

# =====================================================================================
# (a) soma DCV density per community -- cell-type median and IQR
# =====================================================================================
build_figure5_s12_density <- function(slot_in = S11_SLOT_IN[["a"]]) {
  d <- s12_types(); S <- s12_scalars(); lv <- s12_comm_levels(d)
  q <- d %>% filter(is.finite(density), density > 0) %>% group_by(community) %>%
    summarise(n = n(), lo = quantile(density, 0.25), med = median(density), hi = quantile(density, 0.75), .groups = "drop")
  if (nrow(q) < length(lv)) warning("build_figure5_s12_density: ", length(lv) - nrow(q), " community(ies) have NO scored density and are omitted", call. = FALSE)
  cols <- s12_comm_cols(lv)
  thr <- S$rich_threshold
  # whether one community is clearly densest is derived, not asserted (near-ties occur)
  qo <- q[order(-q$med), ]
  dens_tx <- if (nrow(qo) >= 2 && abs(qo$med[1] - qo$med[2]) / qo$med[1] < 0.02)
    sprintf("communities %s and %s share the highest median (community %s has the widest spread)",
            qo$community[1], qo$community[2], q$community[which.max(q$hi - q$lo)])
  else sprintf("community %s is nonetheless the densest", qo$community[1])
  p <- ggplot(q, aes(y = community)) +
    threshold_vline(thr) +   # the house DCV-rich threshold: dashed gold-brown
    # label sits above community 0's row (production); the twin keeps its own placement
    annotate("text", x = thr, y = length(lv) + if (.s12_fam()) 0.95 else 1.55, label = " DCV-rich threshold", hjust = 0, vjust = 1, size = pt_size(6.5)) +
    geom_segment(aes(x = lo, xend = hi, yend = community, colour = community), linewidth = 2.2, lineend = "butt", alpha = 0.85) +
    geom_point(aes(x = med, fill = community), shape = 21, size = 2.6, stroke = 0.5, colour = "black") +
    scale_colour_manual(values = cols, guide = "none") + scale_fill_manual(values = cols, guide = "none") +
    scale_x_log10(expand = expansion(mult = c(0.08, 0.06))) + annotation_logticks(sides = "b", colour = .s12_col("reference_grey")) +
    coord_cartesian(ylim = c(0.5, length(lv) + if (.s12_fam()) 1.0 else 1.6), clip = "off") +
    labs(x = AXIS_SOMA_DCV, y = NULL,
         title = "Cell body DCV density per community",
         subtitle = sprintf(paste(
           "Cell-type median cell body DCV density (dot) and interquartile range (bar) within each of the %d communities of",
           "the community partition (%s DCV-rich cell types). Every drawn type is DCV-rich by construction, so all %d sit above the",
           "threshold (dotted); %s, which is why the efferent claims on this page",
           "carry a density-stratified control (Cochran-Mantel-Haenszel within cell body-DCV-density quintiles: motor",
           "types in community %d, chi2(1) = %.0f, %s; aminergic types in community %d, chi2(1) = %.0f, %s)."),
           length(lv), format(S$n_types, big.mark = ","), length(lv), dens_tx, S$motor_community, S$cmh_motor_chi2,
           .s12_p(S$cmh_motor_p), S$vc_community, S$cmh_amin_vc_chi2, .s12_p(S$cmh_amin_vc_p))) +
    theme_paper() + s12_comm_axis(lv) + theme(panel.grid.major.y = element_blank(), plot.margin = margin(4, 8, 2, 2))
  w <- .s12_slot("density", slot_in) * 1.6; hf <- .s12_hfrac("density", 0.58)
  save_panel(.s12_txtp(p), .s12_asset("density"), w = w, h = w * hf + label_block_height(plot_label_text(p), w), fig = .s12_fig(), h_main = w * hf)
  .s12_stats(.s12_asset("density"), "S21(a) cell body DCV density per (k) community", c(
    sprintf("cell types drawn: %d in %d communities; focal (most motor) community: %d", S$n_types, length(lv), S$focal_community),
    sprintf("DCV-rich threshold: %s (data/thresholds/peptidergic_threshold.rds via panel_utils.dcv_rich_threshold)", format(thr, digits = 4)),
    paste0("per community (types, q25, median, q75): ", paste(sprintf("c%s (%d, %.5f, %.5f, %.5f)", q$community, q$n, q$lo, q$med, q$hi), collapse = "; ")),
    sprintf("CMH within density quintiles: motor in community %d chi2(1) = %.1f, p = %.2g (%d strata); aminergic in community %d chi2(1) = %.1f, p = %.2g (%d strata)",
            S$motor_community, S$cmh_motor_chi2, S$cmh_motor_p, S$cmh_motor_strata, S$vc_community, S$cmh_amin_vc_chi2, S$cmh_amin_vc_p, S$cmh_amin_vc_strata),
    # the aminergic test on the motor community (null) is recorded, not drawn
    sprintf("(aminergic in the motor community %d, for the record: chi2(1) = %.1f, p = %.2g -- the amines are not there)",
            S$focal_community, S$cmh_amin_chi2, S$cmh_amin_p),
    "colours: appearance_cluster_<community>, the community hues; gold-brown dashed threshold",
    sprintf("source: data/derived/dcv_appearance/cluster_identity_types.csv + cluster_identity_stats.csv (%s)", S11_PRODUCER)))
  invisible(p)
}

# =====================================================================================
# (b) what each community is made of: super-class enrichment against community size
# =====================================================================================
build_figure5_s12_superclass <- function(slot_in = S11_SLOT_IN[["b"]]) {
  e <- .s12_bank("superclass_enrichment", col_types = readr::cols(super_class = "c", community = "i", .default = "d"))
  S <- s12_scalars(); lv <- as.character(sort(unique(e$community))); cols <- s12_comm_cols(lv)
  sc <- intersect(S11_SC_ORDER, unique(e$super_class))
  if (!setequal(sc, unique(e$super_class))) stop("superclass_enrichment.csv carries classes outside S11_SC_ORDER: ", paste(setdiff(unique(e$super_class), sc), collapse = ", "))
  e <- e %>% mutate(n_in_class = as.integer(n_types_in_class),
                    row_lab = sprintf("%s (%d)", gsub("_", " ", super_class), n_in_class),
                    community = factor(community, levels = lv))
  row_lv <- e %>% distinct(super_class, row_lab) %>% arrange(match(super_class, sc)) %>% pull(row_lab)
  vmax <- max(abs(e$log2_enrichment))
  e <- e %>% mutate(row_lab = factor(row_lab, levels = rev(row_lv)),
                    txt = sprintf("%.1fx", fold), txt_col = ifelse(abs(log2_enrichment) > 0.6 * vmax, "white", "black"))
  sens <- strsplit(S$sensory_types_in_cohort, ";")[[1]]
  x_labs <- setNames(paste0("c", lv), lv)
  p <- ggplot(e, aes(x = community, y = row_lab, fill = log2_enrichment)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = txt), colour = e$txt_col, size = pt_size(6)) +
    scale_fill_gradient2(low = house_col("div_low"), mid = house_col("div_mid"), high = house_col("div_high"), midpoint = 0,
                         limits = c(-vmax, vmax), name = "log2 enrichment", breaks = pretty(c(-vmax, vmax), 4)) +
    scale_x_discrete(labels = x_labs, expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    guides(fill = guide_colourbar(direction = "horizontal",
                                  theme = theme(legend.key.height = unit(0.12, "in"), legend.key.width = unit(1.1, "in")))) +
    labs(x = "enrichment vs community size", y = NULL,
         title = "What each community is made of",
         subtitle = sprintf(paste(
           "Enrichment of each super class in each community, against the community's share of all drawn types",
           "(observed / expected, pseudocount 0.5; rows carry the class's count of drawn types). This is the panel that",
           "names the communities: the two classes of efferent neuron %s, motor community %d at",
           "%.1f-fold and neuroendocrine (visceral_circulatory) community %d at %.1f-fold. The sensory row is %d cell types (%s) the cohort of",
           "the partition carries although the paper's loaders exclude sensory neurons from every cell body-DCV analysis; it",
           "records their placement and is not a class result. %s"),
           # read, not asserted: in the FAFB-cell twin both efferent classes share one community
           if (S$motor_community != S$vc_community) "take DIFFERENT communities" else "share ONE community",
           S$motor_community, S$motor_fold_focal, S$vc_community, S$vc_fold_vc_comm, sum(grepl("\\(sensory\\)$", sens)),
           paste(sub(" \\(sensory\\)$", "", sens[grepl("\\(sensory\\)$", sens)]), collapse = ", "),
           if (any(!grepl("\\(sensory\\)$", sens))) sprintf("The cohort's other sensory-class type%s, %s, sit%s outside every row.",
                                                             ifelse(sum(!grepl("\\(sensory\\)$", sens)) > 1, "s", ""),
                                                             paste(sens[!grepl("\\(sensory\\)$", sens)], collapse = ", "),
                                                             ifelse(sum(!grepl("\\(sensory\\)$", sens)) > 1, "", "s")) else "")) +
    theme_paper() +
    theme(axis.text.x = suppressWarnings(element_text(colour = unname(cols[lv]), face = "bold")),
          axis.ticks = element_blank(), panel.grid.major = element_blank(),
          # key at the bottom, like every other key on the page
          legend.position = "bottom", legend.direction = "horizontal", legend.title.position = "top",
          legend.title = element_text(hjust = 0.5),
          legend.margin = margin(0, 0, 0, 0), plot.margin = margin(4, 2, 2, 2))
  w <- .s12_slot("super_class", slot_in) * 1.6; hf <- .s12_hfrac("super_class", 0.47)
  # h_main 0.47 w: the bottom key needs its own band, but the row must fit the page budget
  save_panel(.s12_txtp(p), .s12_asset("super_class"), w = w, h = w * hf + label_block_height(plot_label_text(p), w), fig = .s12_fig(), h_main = w * hf)
  top <- e %>% group_by(community) %>% slice_max(fold, n = 2) %>% summarise(s = paste(sprintf("%s %.1fx", super_class, fold), collapse = "; "), .groups = "drop")
  .s12_stats(.s12_asset("super_class"), "S21(b) super-class enrichment per (k) community", c(
    sprintf("super classes shown: %d (%s); communities: %d", length(sc), paste(sc, collapse = ", "), length(lv)),
    sprintf("enrichment = (n + 0.5) / (expected + 0.5), expected = class total x community share of the %d drawn types", S$n_types),
    paste0("top enrichments: ", paste(sprintf("c%s: %s", top$community, top$s), collapse = " | ")),
    sprintf("motor community %d: motor %.2fx (visceral_circulatory %.2fx there); neuroendocrine community %d: visceral_circulatory %.2fx",
            S$motor_community, S$motor_fold_focal, S$vc_fold_focal, S$vc_community, S$vc_fold_vc_comm),
    sprintf("SENSORY TYPES IN THE COHORT (%d): %s -- the loaders exclude sensory from every cell body-DCV analysis; the (b) sensory row counts only super_class == sensory (%d types), SNxx29's banked neurons carry sensory_ascending and sit outside every row",
            length(sens), paste(sens, collapse = ", "), sum(grepl("\\(sensory\\)$", sens))),
    "colours: house_div_low / _mid / _high (settings/paper_colours.csv) on a symmetric log2 scale; column labels in the community hues",
    sprintf("source: data/derived/dcv_appearance/cluster_identity_superclass_enrichment.csv + cluster_identity_stats.csv (%s)", S11_PRODUCER)))
  invisible(p)
}

# =====================================================================================
# (c)/(d) transmitter composition -- verified (ground truth) and predicted (synister), never averaged
# =====================================================================================
.s12_nt_panel <- function(which = c("verified", "predicted"), slot_in, h_frac = 0.50) {
  which <- match.arg(which)
  d <- s12_types(); S <- s12_scalars(); lv <- s12_comm_levels(d)
  ntcol <- if (which == "verified") "nt_verified" else "nt_predicted"
  amcol <- if (which == "verified") "aminergic_verified" else "aminergic_predicted"
  # one bar per amine, in a fixed order (amine types are not bundled), so
  # position is a second encoding beside the transmitter colour
  fast <- c(acetylcholine = "ACh", gaba = "GABA", glutamate = "Glu",
            dopamine = "DA", serotonin = "5-HT", octopamine = "OA", tyramine = "TA", histamine = "HA")
  lab_lv <- unname(fast)
  s <- d %>% filter(!is.na(.data[[ntcol]]), nzchar(.data[[ntcol]]))
  comp <- bind_rows(lapply(names(fast), function(k) s %>% group_by(community) %>% summarise(nt = fast[[k]], share = mean(.data[[ntcol]] == k), .groups = "drop"))) %>%
    mutate(nt = factor(nt, levels = lab_lv)) %>% arrange(community, nt) %>%
    group_by(community) %>% mutate(right = cumsum(share), left = right - share, mid = (left + right) / 2) %>% ungroup() %>%
    mutate(lab = ifelse(share > 0.11, sprintf("%s\n%.0f%%", nt, 100 * share), ""))
  ns <- s %>% count(community, name = "n")
  fills <- c(ACh = .s12_col("acetylcholine"), GABA = .s12_col("gaba"), Glu = .s12_col("glutamate"),
             DA = .s12_col("dopamine"), `5-HT` = .s12_col("serotonin"), OA = .s12_col("octopamine"),
             TA = .s12_col("tyramine"), HA = .s12_col("histamine"))
  p <- ggplot(comp, aes(y = community)) +
    # half-height 0.45 so the two-line white label ("ACh\n19%") fits inside its bar; text that
    # overflows onto the white page looks absent rather than clipped
    geom_rect(aes(xmin = left, xmax = right, ymin = as.integer(factor(community, levels = rev(lv))) - 0.45,
                  ymax = as.integer(factor(community, levels = rev(lv))) + 0.45, fill = nt), colour = "white", linewidth = 0.4) +
    geom_text(aes(x = mid, label = lab), colour = "white", fontface = "bold", size = pt_size(5.2), lineheight = 0.78) +
    geom_text(data = ns, aes(x = 1.015, label = sprintf("n = %s", format(n, big.mark = ","))), hjust = 0, size = pt_size(6.5)) +
    scale_fill_manual(values = fills, name = NULL, breaks = lab_lv, drop = FALSE) +
    scale_x_continuous(limits = c(0, 1.2), breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.5", "0.75", "1"), expand = c(0, 0)) +
    labs(x = sprintf("share, %s transmitter", toupper(which)), y = NULL,
         title = if (which == "verified") "Transmitter composition, verified labels" else "Transmitter composition, predicted labels",
         subtitle = if (which == "verified") sprintf(paste(
           "Of the %s drawn types carrying a transmitter VERIFIED in BANC's annotation, the share per community that is",
           "cholinergic, GABAergic, glutamatergic, dopaminergic, serotonergic, octopaminergic, tyraminergic or histaminergic (each amine its own bar; types with two labels or nitric oxide / glycine are not drawn, so bars need not reach 1). %d of the %d",
           "verified-aminergic types sit in community %d, the neuroendocrine one, which holds %.1f%% of transmitter-verified types (binomial %s;",
           "it survives stratifying by cell body DCV density, %s), and %d of %d do with the visceral_circulatory types removed."),
           format(S$n_nt_verified, big.mark = ","), S$amin_n_vc_comm, S$amin_total, S$vc_community, 100 * S$vc_comm_share_of_nt_verified,
           .s12_p(S$amin_vc_binomial_p), .s12_p(S$cmh_amin_vc_p), S$amin_n_vc_comm_excl_vc, S$amin_total_excl_vc)
         else sprintf(paste(
           "Transmitter composition of each community on the synister PREDICTION, which covers %s of the %s drawn types.",
           "Never averaged with the verified labels: the prediction is made from EM texture, and the representation these",
           "communities come from is built from EM-derived vesicle measurements, so it is the weaker evidence."),
           format(S$n_nt_predicted, big.mark = ","), format(S$n_types, big.mark = ","))) +
    theme_paper() + s12_comm_axis(lv) +
    theme(legend.position = "bottom", legend.key.size = unit(7, "pt"), legend.margin = margin(0, 0, 0, 0),
          # eight keys on one row only fit with tight key spacing; the text is already near the
          # 5 pt floor, so spacing (not text size) is the lever
          legend.key.spacing.x = unit(1.5, "pt"),
          legend.box.spacing = unit(2, "pt"), panel.grid.major = element_blank(), plot.margin = margin(4, 4, 2, 2)) +
    guides(fill = guide_legend(nrow = 1))
  if (which == "predicted") { slot_in <- .s12_slot("nt_predicted", slot_in); h_frac <- .s12_hfrac("nt_predicted", h_frac) }
  w <- slot_in * 1.6
  nm <- .s12_asset(sprintf("nt_%s", which))
  save_panel(.s12_txtp(p), nm, w = w, h = w * h_frac + label_block_height(plot_label_text(p), w), fig = .s12_fig(), h_main = w * h_frac)
  tab <- comp %>% mutate(v = sprintf("%s %.1f%%", nt, 100 * share)) %>% group_by(community) %>% summarise(s = paste(v, collapse = ", "), .groups = "drop") %>%
    left_join(ns, by = "community")
  .s12_stats(nm, sprintf("S21(%s) transmitter composition per (k) community, %s labels", if (which == "verified") "c" else "d", which), c(
    sprintf("label column: %s (aminergic = %s); types with a label: %d of %d", ntcol, amcol, nrow(s), nrow(d)),
    paste0("per community: ", paste(sprintf("c%s (n = %d): %s", tab$community, tab$n, tab$s), collapse = " | ")),
    if (which == "verified") sprintf(paste("verified-aminergic in neuroendocrine community %d: %d of %d; its share of NT-verified types %.1f%%; binomial p = %.2g;",
                                           "density-matched CMH p = %.2g; excluding visceral_circulatory types %d of %d, binomial p = %.2g.",
                                           "(In the motor community %d: %d of %d, binomial p = %.2g.)"),
                                     S$vc_community, S$amin_n_vc_comm, S$amin_total, 100 * S$vc_comm_share_of_nt_verified, S$amin_vc_binomial_p,
                                     S$cmh_amin_vc_p, S$amin_n_vc_comm_excl_vc, S$amin_total_excl_vc, S$amin_vc_binomial_p_excl_vc,
                                     S$focal_community, S$amin_n_focal, S$amin_total, S$amin_binomial_p)
    else "never averaged with the verified labels: the prediction reads the same EM the representation is built from",
    "colours: acetylcholine / gaba / glutamate / dopamine / serotonin / octopamine / tyramine / histamine (settings/paper_colours.csv); bars in a fixed order; every bar above 11% carries its own label, the key names the rest",
    sprintf("source: data/derived/dcv_appearance/cluster_identity_types.csv + cluster_identity_stats.csv (%s)", S11_PRODUCER)))
  invisible(p)
}
# predicted panel h_frac 0.72: at 0.50 the two-line labels overflowed their bars
build_figure5_s12_nt_predicted <- function(slot_in = S11_SLOT_IN[["d"]]) .s12_nt_panel("predicted", slot_in, h_frac = 0.72)

# The motor and neuroendocrine per-community counts (cluster_identity_{motor,neuroendocrine}_banc)
# are on no page. numbers.R computes their two rows itself (.cluster_identity_counts in R/text/numbers_orphan_panels.R) from the same banks.


# Build all panels for one family (suffix "" = production; reset on exit).
build_figure5_s12 <- function(suffix = "") {
  # Only the two families this file knows. .s12_asset() names every
  # family other than "_fafbcell" as "_banc", so any other suffix (e.g. "_banccelldark3") would read that
  # family's banks and overwrite the production cluster_identity_*_banc assets with them.
  if (!suffix %in% c("", "_fafbcell"))
    stop("build_figure5_s12: suffix '", suffix, "' is not supported (only '' and '_fafbcell'); ",
         ".s12_asset() would write it under the production _banc names. Port .s12_fam()/.s12_asset() first.",
         call. = FALSE)
  .S11 <<- list(suffix = suffix); on.exit(.S11 <<- list(suffix = ""), add = TRUE)
  build_figure5_s12_density()
  build_figure5_s12_superclass()
  build_figure5_s12_nt_predicted()
  invisible(NULL)
}
