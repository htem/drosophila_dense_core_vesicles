#!/usr/bin/env Rscript
########################################################################
# Splittable cell types:
#  1. SCREEN: per type, within-side spread of log soma DCV COUNT (pooled sd) vs left-right
#     difference of medians. Candidates sit in the high-spread, low-L/R corner (thresholds are
#     within-dataset quantiles, printed). A type that reads differently L vs R is a measurement
#     problem, not two subtypes. Comma-named types are a positive control (flagged, kept).
#  2. Per candidate: DCV+/DCV- partition by a two-component mixture; separation in sd units;
#     pairwise neuron-neuron cosine of partner-type profiles within vs between pools; hemilineage
#     composition of the two pools.
# Descriptive screen, deliberately lenient; the connectivity comparison is where the evidence is.
# DCV COUNT throughout, as the question is posed.
# Columnar optic-lobe intrinsic types are omitted (detection varies across columns); the
# excluded classes are named in the output. Wide-field optic intrinsics are kept.
# FAFB for brain types, BANC for nerve-cord types (FAFB has no cord), each on its own edgelist;
# never pooled, since DCV counts are not comparable between connectomes.
#
# Outputs: data/derived/dcv_split/dcv_split_screen.csv        -- every screened type, both axes, candidate flag
#          data/derived/dcv_split/dcv_split_candidate_sd.csv  -- DCV+ vs DCV- separation per candidate
#          data/derived/dcv_split/dcv_split_pair_cosine.csv   -- pairwise neuron-neuron cosines, within and between
#          data/dcv_split_hemilineage.csv   -- hemilineage composition of the two pools
#          data/derived/dcv_split/dcv_split_partition.csv, data/derived/dcv_split/dcv_split_pair_cosine_summary.csv
#   Rscript R/analysis/dcv_split_candidates.R
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr); library(arrow); library(mclust) })
source("R/startup/load_light.R")

MIN_PER_SIDE <- 8
MIN_GROUP    <- 4
MIN_WEIGHT   <- 3
Q_WITHIN     <- 0.80   # within-side spread must be in the top quintile (a generous screen; the
                       # connectivity test downstream is where the evidence is)

# Retinotopic, one-or-few-per-column classes. Wide-field and tangential optic classes are not here.
COLUMNAR <- c("transverse_neuron", "transmedullary", "medulla_intrinsic", "lamina_monopolar",
              "distal_medulla", "transmedullary_y", "y_neuron", "lamina_intrinsic",
              "lamina_wide_field", "distal_medulla_dorsal_rim_area",
              "optic_lobe_intrinsic_centrifugal", "serpentine_medulla")

#' Inputs for one connectome: scored neurons, partner-type lookup and edgelist (pre/post/count).
.sc_handle <- function(name) {
  if (identical(name, "FAFB")) {
    list(name = "FAFB",
         neurons = fafb.meta %>%
           dplyr::filter(!is.na(soma_dcv_count), soma_dcv_count > 0, side %in% c("left", "right"),
                         !is.na(cell_type), cell_type != "") %>%
           dplyr::transmute(id = as.character(root_783), cell_type, side, cell_class, super_class,
                            hemilineage, cnt = log10(soma_dcv_count)),
         lut = fafb.meta %>%
           dplyr::transmute(id = as.character(root_783),
                            pt = sub("_(L|R)$", "", as.character(cell_type))),
         edges = fafb.edgelist)
  } else if (identical(name, "BANC nerve cord")) {
    # Cord only: brain types are screened in FAFB, the better brain connectome.
    list(name = "BANC nerve cord",
         neurons = banc.dcv %>%
           dplyr::filter(banc_region == "ventral_nerve_cord",
                         !is.na(banc_soma_dcv_count), banc_soma_dcv_count > 0,
                         side %in% c("left", "right"), !is.na(cell_type), cell_type != "",
                         !is.na(banc_root_id), banc_root_id != "") %>%
           # In the cord the unit is hemilineage_neuromere: a hemilineage repeats
           # down the segments, and the segment is a likely axis of a split.
           dplyr::transmute(id = as.character(banc_root_id), cell_type, side,
                            cell_class = NA_character_, super_class,
                            hemilineage = ifelse(is.na(hemilineage) | hemilineage == "" |
                                                 is.na(neuromere) | neuromere == "",
                                                 hemilineage, paste0(hemilineage, "_", neuromere)),
                            cnt = log10(banc_soma_dcv_count)),
         # banc.meta keys on `root_id`; `banc_root_id` exists only on banc.dcv.
         lut = banc.meta %>%
           dplyr::transmute(id = as.character(root_id),
                            pt = sub("_(L|R)$", "", as.character(cell_type))),
         edges = arrow::read_feather(pinned_input("data/banc/banc_888_edgelist_simple_v3.feather"),
                                     col_select = c("pre", "post", "count")))
  } else stop("split screen: unknown dataset '", name, "'")
}

# Screen one connectome: per-type within-side sd and L/R difference, candidate flag.
.screen_one <- function(h) {
  d0 <- h$neurons
  # PFNp and PFNm are hard to tell apart, so they are screened as one population.
  d0 <- d0 %>% dplyr::mutate(cell_type = ifelse(cell_type %in% c("PFNp", "PFNm"), "PFNp/m", cell_type))
  if (identical(h$name, "FAFB")) {
    drop <- d0 %>% dplyr::filter(super_class == "optic_lobe_intrinsic", cell_class %in% COLUMNAR)
    message(sprintf("[%s] omitting %d columnar optic-lobe intrinsic neurons in %d types (%s)",
                    h$name, nrow(drop), dplyr::n_distinct(drop$cell_type),
                    paste(sort(unique(drop$cell_class)), collapse = ", ")))
    d0 <- dplyr::anti_join(d0, drop, by = "id")
  }
  ok <- d0 %>% dplyr::count(cell_type, side) %>%
    tidyr::pivot_wider(names_from = side, values_from = n, values_fill = 0) %>%
    dplyr::filter(left >= MIN_PER_SIDE, right >= MIN_PER_SIDE)
  d0 <- d0 %>% dplyr::filter(cell_type %in% ok$cell_type)
  message(sprintf("[%s] screened: %d cell types, %d neurons", h$name,
                  dplyr::n_distinct(d0$cell_type), nrow(d0)))
  scr <- d0 %>% dplyr::group_by(cell_type) %>%
    dplyr::summarise(
      n = dplyr::n(),
      # within-side spread, pooled over hemispheres (whole-type spread would absorb any L/R offset)
      within_sd = sqrt(sum((cnt - ave(cnt, side, FUN = mean))^2) / (dplyr::n() - 2)),
      lr_diff   = abs(diff(tapply(cnt, side, stats::median))),
      super_class = names(sort(table(super_class), decreasing = TRUE))[1],
      cell_class  = if (all(is.na(cell_class))) NA_character_
                    else names(sort(table(cell_class), decreasing = TRUE))[1],
      n_hemilineage = dplyr::n_distinct(hemilineage[!is.na(hemilineage) & hemilineage != ""]),
      .groups = "drop") %>%
    dplyr::filter(is.finite(within_sd), is.finite(lr_diff))
  # within-dataset quantiles: DCV counts are not comparable between connectomes
  tw <- stats::quantile(scr$within_sd, Q_WITHIN, na.rm = TRUE)
  tl <- stats::quantile(scr$lr_diff, 0.50, na.rm = TRUE)
  # Comma-named types (annotator could not separate them) are a positive control: flagged, kept.
  scr <- scr %>% dplyr::mutate(dataset = h$name, t_within = tw, t_lr = tl,
                               candidate = within_sd >= tw & lr_diff <= tl,
                               pooled_label = grepl(",", cell_type, fixed = TRUE))
  message(sprintf("[%s] candidates: %d (within-side sd >= %.3f, |left-right| <= %.3f): %s",
                  h$name, sum(scr$candidate), tw, tl,
                  paste(scr$cell_type[scr$candidate], collapse = ", ")))
  list(scr = scr, neurons = d0)
}

#' DCV+/DCV- partition, pool separation, pairwise cosine and hemilineage composition, for one
#' connectome's candidates.
.test_one <- function(h, scr, d0) {
  cands <- scr$cell_type[scr$candidate]
  if (!length(cands)) {
    message(sprintf("[%s] no candidates -- nothing to test", h$name))
    return(list(sd = NULL, pairs = NULL, hl = NULL))
  }
  part <- dplyr::bind_rows(lapply(cands, function(ct) {
    g <- d0 %>% dplyr::filter(cell_type == ct)
    # Model "V": the two components may have different variances.
    f <- tryCatch(mclust::Mclust(g$cnt, G = 2, modelNames = "V", verbose = FALSE),
                  error = function(e) NULL)
    if (is.null(f)) {
      warning(h$name, " ", ct, ": the two-component mixture did not fit -- FALLING BACK to the ",
              "median, a WEAKER partition; rows are flagged fallback = TRUE.", call. = FALSE)
      g$hi <- g$cnt > stats::median(g$cnt); g$fallback <- TRUE
    } else {
      g$hi <- f$classification == which.max(f$parameters$mean); g$fallback <- FALSE
    }
    g
  }))
  sdd <- part %>% dplyr::group_by(cell_type) %>%
    dplyr::summarise(n = dplyr::n(), n_hi = sum(hi), n_lo = sum(!hi), fallback = fallback[1],
                     mean_hi = mean(cnt[hi]), mean_lo = mean(cnt[!hi]),
                     sd_pooled = sqrt(((sum(hi) - 1) * stats::var(cnt[hi]) +
                                       (sum(!hi) - 1) * stats::var(cnt[!hi])) / (dplyr::n() - 2)),
                     .groups = "drop") %>%
    dplyr::mutate(dataset = h$name, sd_diff = (mean_hi - mean_lo) / sd_pooled,
                  fold = 10 ^ (mean_hi - mean_lo))
  # Drop candidates whose mixture leaves a pool under MIN_GROUP, and NAME them: they stay flagged
  # on the screen panel but appear in no later panel.
  .before <- sdd$cell_type
  sdd <- sdd %>% dplyr::filter(n_hi >= MIN_GROUP, n_lo >= MIN_GROUP)
  .lost <- setdiff(.before, sdd$cell_type)
  if (length(.lost))
    message(sprintf(paste("[%s] %d of %d candidate(s) DROPPED before the downstream analyses:",
                          "%s -- the mixture fit leaves one pool below MIN_GROUP (%d). They stay",
                          "flagged on the screen panel, which reports them, and appear in no",
                          "panel after it."),
                    h$name, length(.lost), length(.before),
                    paste(.lost, collapse = ", "), MIN_GROUP))

  part <- part %>% dplyr::filter(cell_type %in% sdd$cell_type)
  ids <- part$id
  lut <- h$lut %>% dplyr::filter(!is.na(pt), pt != "")
  e <- h$edges %>% dplyr::mutate(pre = as.character(pre), post = as.character(post))
  long <- dplyr::bind_rows(
    e %>% dplyr::filter(pre %in% ids) %>% dplyr::transmute(id = pre, p = post, dir = "out", w = count),
    e %>% dplyr::filter(post %in% ids) %>% dplyr::transmute(id = post, p = pre, dir = "in", w = count)) %>%
    dplyr::inner_join(lut, by = c("p" = "id")) %>%
    dplyr::group_by(id, dir, pt) %>% dplyr::summarise(w = sum(w), .groups = "drop") %>%
    dplyr::filter(w >= MIN_WEIGHT) %>% dplyr::mutate(f = paste(dir, pt, sep = ":"))

  pairs <- dplyr::bind_rows(lapply(sdd$cell_type, function(ct) {
    g <- part %>% dplyr::filter(cell_type == ct)
    m <- long %>% dplyr::filter(id %in% g$id) %>% dplyr::select(id, f, w) %>%
      tidyr::pivot_wider(names_from = f, values_from = w, values_fill = 0)
    if (nrow(m) < 2 * MIN_GROUP || ncol(m) < 3) {
      warning(h$name, " ", ct, ": too few neurons with typed partners -- NO cosine reported",
              call. = FALSE); return(NULL)
    }
    x <- as.matrix(m[, -1, drop = FALSE]); rownames(x) <- m$id
    x <- sqrt(x); nz <- sqrt(rowSums(x^2)); x <- x[nz > 0, , drop = FALSE] / nz[nz > 0]
    g <- g[match(rownames(x), g$id), ]
    if (min(sum(g$hi), sum(!g$hi)) < MIN_GROUP) {
      warning(h$name, " ", ct, ": a pool fell below ", MIN_GROUP, " after the partner filter -- ",
              "NO cosine", call. = FALSE); return(NULL)
    }
    S <- x %*% t(x); iu <- which(upper.tri(S), arr.ind = TRUE)
    cls <- ifelse(g$hi[iu[, 1]] == g$hi[iu[, 2]],
                  ifelse(g$hi[iu[, 1]], "within DCV+", "within DCV\u2212"), "between")
    data.frame(dataset = h$name, cell_type = ct, comparison = cls, cosine = S[upper.tri(S)],
               stringsAsFactors = FALSE)
  }))
  hl <- part %>% dplyr::filter(!is.na(hemilineage), hemilineage != "") %>%
    dplyr::group_by(cell_type) %>% dplyr::filter(dplyr::n_distinct(hemilineage) > 1) %>%
    dplyr::count(cell_type, hemilineage, hi, name = "n") %>% dplyr::ungroup() %>%
    dplyr::mutate(dataset = h$name)
  list(sd = sdd, pairs = pairs, hl = hl, part = part)
}

DATASETS <- c("FAFB", "BANC nerve cord")
S <- lapply(DATASETS, function(nm) {
  h <- .sc_handle(nm); s1 <- .screen_one(h); c(list(h = h), s1, .test_one(h, s1$scr, s1$neurons))
})
scr   <- dplyr::bind_rows(lapply(S, `[[`, "scr"))
sdd   <- dplyr::bind_rows(lapply(S, `[[`, "sd"))
pairs <- dplyr::bind_rows(lapply(S, `[[`, "pairs"))
hl    <- dplyr::bind_rows(lapply(S, `[[`, "hl"))
part  <- dplyr::bind_rows(lapply(S, function(z) if (is.null(z$part)) NULL else
                                 dplyr::mutate(z$part, dataset = z$h$name)))

readr::write_csv(scr, "data/derived/dcv_split/dcv_split_screen.csv")
readr::write_csv(sdd %>% dplyr::arrange(dplyr::desc(sd_diff)), "data/derived/dcv_split/dcv_split_candidate_sd.csv")
readr::write_csv(pairs, "data/derived/dcv_split/dcv_split_pair_cosine.csv")
readr::write_csv(hl, "data/dcv_split_hemilineage.csv")
readr::write_csv(part %>% dplyr::select(dataset, cell_type, id, side, hi, cnt),
                 "data/derived/dcv_split/dcv_split_partition.csv")
summ <- pairs %>% dplyr::group_by(dataset, cell_type) %>%
  dplyr::summarise(
    med_within  = stats::median(cosine[comparison != "between"]),
    med_between = stats::median(cosine[comparison == "between"]),
    p = tryCatch(stats::wilcox.test(cosine[comparison == "between"],
                                    cosine[comparison != "between"],
                                    alternative = "less")$p.value,
                 error = function(e) NA_real_), .groups = "drop") %>%
  dplyr::mutate(drop = med_within - med_between, q = stats::p.adjust(p, "BH")) %>%
  dplyr::arrange(dplyr::desc(drop))
readr::write_csv(summ, "data/derived/dcv_split/dcv_split_pair_cosine_summary.csv")
message(sprintf("screen %d types | candidates tested %d | cosine in %d types",
                nrow(scr), nrow(sdd), dplyr::n_distinct(pairs$cell_type)))
print(as.data.frame(summ %>% dplyr::mutate(dplyr::across(where(is.numeric), ~signif(., 3)))),
      row.names = FALSE)
