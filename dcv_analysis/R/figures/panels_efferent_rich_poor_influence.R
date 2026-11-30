###########################################################################
####  Sensory drive onto the 20 most and 20 least DCV-rich efferents   ####
###########################################################################
# COMPUTE HELPERS ONLY, kept for R/text/numbers.R (s21_rich_poor_* rows), which sys.sources this file
# and calls .erpi_stats(.erpi_influence(), .erpi_density()) and reads ERPI_ALPHA. The panel it drew,
# `soma_dcv_efferent_rich_poor_influence_banc`, is on no page.
# Mean sensory influence, by modality, onto the 20 most and 20 least soma-DCV-dense efferent
# neurons in each of four cells: (motor | neuroendocrine) x (central brain | nerve cord).
# Input: data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_silenced.csv
# (adjusted influence per sensory sub-class), the BANC annotation cache, banc.dcv.
#
# Caveat: a 20-vs-20 per-NEURON rank is not the paper's DCV-rich call (a cell-type median vs the
# stored threshold), and binary rich/poor splits have not been robust in this project. The only
# quotable result is the CONTINUOUS one: Spearman rho of density vs influence over every scored
# neuron, reported per row with whether the 20-vs-20 difference agrees in sign.
#
# The 107 sensory sub-classes are mapped to modalities by majority `cell_function` of their
# own members, with the same recode as python/influence/endocrine_sensory_modality.py.
# Orphan / unknown sub-classes (members disagree on modality) and sub-classes with no modality
# are dropped; kept and dropped counts are reported.
#
# No log1p is applied: the input is adjusted influence, already log-scaled
# (.assert_adjusted_influence checks it).
#
# select() is always qualified: startup.R attaches MASS after dplyr, which masks it.
suppressMessages({ library(dplyr) })


ERPI_SRC <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_silenced.csv"
ERPI_ANN <- "data/banc/banc_888_annotations_cache.feather"
ERPI_N    <- 20      # the manuscript's group size, on both ends
ERPI_ALPHA <- 0.05   # after Benjamini-Hochberg over every modality x cell test

# cell_function -> modality recode, copied from python/influence/endocrine_sensory_modality.py
ERPI_ENTERIC_CLASSES <- c("internal_taste_sensillum_gustatory_neuron", "nutrient_sensory_neuron")
ERPI_ENTERIC_PARTS   <- c("pharynx", "anterior_digestive_tract", "hemolymph", "crop")

#' Vectorised cell_function -> modality; NA where the annotation gives no modality
#' (aorta / oxygenation / unknown_*), which is then dropped.
.erpi_modality <- function(cell_function, cell_class, body_part_sensory) {
  cf <- ifelse(is.na(cell_function), "", cell_function)
  cc <- ifelse(is.na(cell_class), "", cell_class)
  bp <- ifelse(is.na(body_part_sensory), "", body_part_sensory)
  enteric <- cc %in% ERPI_ENTERIC_CLASSES |
    Reduce(`|`, lapply(ERPI_ENTERIC_PARTS, function(p) grepl(p, bp, fixed = TRUE)))
  out <- rep(NA_character_, length(cf))
  chem <- cf %in% c("gustatory", "visceral_chemosensation", "interoceptive", "gustatory_tactile")
  out[chem] <- ifelse(enteric[chem], "enteric", "gustatory")
  out[cf %in% c("nociception", "putative_nociception")] <- "nociceptive"
  out[cf == "proprioception"]            <- "proprioceptive"
  out[cf == "tactile"]                   <- "tactile"
  out[cf == "olfactory"]                 <- "olfactory"
  out[cf == "auditory"]                  <- "auditory"
  out[cf == "visual_chromatic"]          <- "visual"
  out[cf == "hygrosensory"]              <- "hygrosensory"
  out[cf == "thermosensory"]             <- "thermosensory"
  out[cf == "visceral_mechanosensation"] <- "visceral mechanosensory"
  out
}

#' Sub-class -> modality by majority vote among that sub-class's own sensory members.
#' Returns a tibble (cell_sub_class, modality, n, purity) with attr "dropped". Orphan/unknown
#' sub-classes are removed before the vote; warns if any kept sub-class is < 90% pure.
.erpi_subclass_map <- function(sub_classes, ann_path = ERPI_ANN) {
  if (!file.exists(ann_path))
    stop("panels_efferent_rich_poor_influence: ", ann_path, " ABSENT. There is NO fallback ",
         "modality map -- a hand-typed one would drift from ",
         "python/influence/endocrine_modality_specificity.py and the two panels would name different ",
         "senses. Fetch the annotation cache and rerun.")
  ann <- arrow::read_feather(ann_path)
  vague <- grepl("orphan|^unknown", sub_classes)
  s <- ann %>%
    dplyr::filter(grepl("sensory", .data$super_class),
                  .data$cell_sub_class %in% sub_classes[!vague]) %>%
    dplyr::mutate(modality = .erpi_modality(.data$cell_function, .data$cell_class,
                                            .data$body_part_sensory)) %>%
    dplyr::filter(!is.na(.data$modality))
  m <- s %>% dplyr::count(.data$cell_sub_class, .data$modality, name = "n") %>%
    dplyr::group_by(.data$cell_sub_class) %>%
    dplyr::mutate(purity = .data$n / sum(.data$n)) %>%
    dplyr::arrange(dplyr::desc(.data$n), .by_group = TRUE) %>%
    dplyr::slice_head(n = 1) %>% dplyr::ungroup()
  dropped <- setdiff(sub_classes, m$cell_sub_class)
  message(sprintf("  modality map: %d of %d sensory sub-classes placed into %d modalities; %d dropped (%s)",
                  nrow(m), length(sub_classes), dplyr::n_distinct(m$modality), length(dropped),
                  paste(dropped, collapse = ", ")))
  if (min(m$purity) < 0.9)
    warning("panels_efferent_rich_poor_influence: a non-orphan sub-class votes only ",
            sprintf("%.0f%%", 100 * min(m$purity)), " for its modality (",
            m$cell_sub_class[which.min(m$purity)], ") -- the annotation has changed since this ",
            "panel was written and the majority vote is no longer safe. Read the map before ",
            "quoting the panel.", call. = FALSE)
  attr(m, "dropped") <- dropped
  m
}

#' Per-neuron modality influence: mean influence over the sub-classes of each modality.
#' Returns long (root_id, klass, region, cell_type, modality, inf) with attributes
#' map / n_inf / n_neuron.
.erpi_influence <- function(src = ERPI_SRC) {
  if (!file.exists(src)) stop("panels_efferent_rich_poor_influence: missing ", src)
  # root ids as character: 18-digit ids read as doubles lose precision and joins miss silently
  d <- read_csv_robust(src, col_types = readr::cols(root_id = readr::col_character(),
                                                   .default = readr::col_guess()))
  ic <- grep("^inf_", names(d), value = TRUE)
  .assert_adjusted_influence(d[ic], ERPI_SRC)
  if (!length(ic)) stop("no `inf_` columns in ", src)
  map <- .erpi_subclass_map(sub("^inf_", "", ic))
  long <- d %>%
    dplyr::select(dplyr::all_of(c("root_id", "klass", "region", "cell_type", ic))) %>%
    tidyr::pivot_longer(dplyr::all_of(ic), names_to = "cell_sub_class", values_to = "inf") %>%
    dplyr::mutate(cell_sub_class = sub("^inf_", "", .data$cell_sub_class)) %>%
    dplyr::inner_join(map %>% dplyr::select("cell_sub_class", "modality"), by = "cell_sub_class") %>%
    dplyr::group_by(.data$root_id, .data$klass, .data$region, .data$cell_type, .data$modality) %>%
    dplyr::summarise(inf = mean(.data$inf, na.rm = TRUE), .groups = "drop")
  attr(long, "map")     <- map
  attr(long, "n_inf")   <- length(ic)
  attr(long, "n_neuron") <- nrow(d)
  long
}

#' Soma DCV density per efferent root id from banc.dcv (highest value if duplicated).
.erpi_density <- function() {
  if (!exists("banc.dcv"))
    stop("panels_efferent_rich_poor_influence: `banc.dcv` not loaded. Run ",
         'source("R/startup/startup.R"); source("R/startup/load_meta.R") first.')
  banc.dcv %>%
    dplyr::mutate(root_id = as.character(.data$root_id)) %>%
    dplyr::filter(!is.na(.data$banc_soma_dcv_density)) %>%
    dplyr::arrange(dplyr::desc(.data$banc_soma_dcv_density)) %>%
    dplyr::distinct(.data$root_id, .keep_all = TRUE) %>%
    dplyr::select(root_id, dens = "banc_soma_dcv_density")
}

#' Rank neurons within each klass x region cell, take the top and bottom n_each, and compute
#' per-modality group means, Mann-Whitney tests and the continuous Spearman rho.
.erpi_stats <- function(long, dens, n_each = ERPI_N) {
  d <- long %>% dplyr::inner_join(dens, by = "root_id")
  # neurons with no soma DCV score cannot be ranked; report how many
  n_in  <- dplyr::n_distinct(long$root_id)
  n_out <- dplyr::n_distinct(d$root_id)
  if (n_out < n_in)
    message(sprintf("  %d of %d efferent neurons have no soma DCV density and are not rankable",
                    n_in - n_out, n_in))

  per_neuron <- d %>% dplyr::distinct(.data$root_id, .data$klass, .data$region, .data$dens)
  cells <- per_neuron %>% dplyr::count(.data$klass, .data$region, name = "n_avail")
  short <- cells %>% dplyr::filter(.data$n_avail < 2 * n_each)
  if (nrow(short))
    warning("panels_efferent_rich_poor_influence: ", nrow(short), " of ", nrow(cells),
            " klass x region cells hold fewer than ", 2 * n_each, " rankable neurons (",
            paste(sprintf("%s/%s n=%d", short$klass, short$region, short$n_avail),
                  collapse = "; "), ") -- the two extreme groups there OVERLAP, so the ",
            "comparison is not between disjoint sets. Stated on the panel and in the sidecar.",
            call. = FALSE)

  grp <- per_neuron %>% dplyr::group_by(.data$klass, .data$region) %>%
    dplyr::mutate(r_hi = rank(-.data$dens, ties.method = "first"),
                  r_lo = rank(.data$dens,  ties.method = "first"),
                  n_avail = dplyr::n()) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(group = dplyr::case_when(.data$r_hi <= n_each ~ "DCV-rich",
                                           .data$r_lo <= n_each ~ "DCV-poor",
                                           TRUE ~ NA_character_))

  ext <- d %>% dplyr::inner_join(grp %>% dplyr::select("root_id", "group", "n_avail"),
                                 by = "root_id") %>%
    dplyr::filter(!is.na(.data$group))

  # Group means, which are what the panel draws.
  means <- ext %>% dplyr::group_by(.data$klass, .data$region, .data$modality, .data$group) %>%
    dplyr::summarise(m = mean(.data$inf, na.rm = TRUE), n = dplyr::n(), .groups = "drop")

  # 20-vs-20 Mann-Whitney test, and the continuous Spearman rho over every scored neuron
  tests <- ext %>% dplyr::group_by(.data$klass, .data$region, .data$modality) %>%
    dplyr::summarise(
      p_value = tryCatch(suppressWarnings(stats::wilcox.test(
        .data$inf[.data$group == "DCV-rich"], .data$inf[.data$group == "DCV-poor"])$p.value),
        error = function(e) NA_real_),
      .groups = "drop")
  cont <- d %>% dplyr::group_by(.data$klass, .data$region, .data$modality) %>%
    dplyr::summarise(
      rho = suppressWarnings(stats::cor(.data$dens, .data$inf, method = "spearman",
                                       use = "complete.obs")),
      n_cont = dplyr::n(), .groups = "drop")

  # Display x = each modality's SHARE of that group's total sensory influence (ASB, 2026-09-28),
  # normalised within klass x region x group. Absolute influence differs by orders of magnitude
  # between modalities, which hid the rich/poor gap. Applied after the tests, which use the
  # unnormalised values, so it changes readability only.
  means <- means %>%
    dplyr::group_by(.data$klass, .data$region, .data$group) %>%
    dplyr::mutate(tot = sum(.data$m, na.rm = TRUE),
                  m = ifelse(is.finite(.data$tot) & .data$tot > 0,
                             .data$m / .data$tot, NA_real_)) %>%
    dplyr::ungroup() %>%
    dplyr::select(-"tot")

  tab <- means %>%
    tidyr::pivot_wider(names_from = "group", values_from = c("m", "n")) %>%
    dplyr::left_join(tests, by = c("klass", "region", "modality")) %>%
    dplyr::left_join(cont,  by = c("klass", "region", "modality")) %>%
    dplyr::mutate(
      q_value = stats::p.adjust(.data$p_value, method = "BH"),
      delta   = .data$`m_DCV-rich` - .data$`m_DCV-poor`,
      # does the 20-vs-20 difference point the same way as the continuous trend?
      agrees  = !is.na(.data$rho) & !is.na(.data$delta) & sign(.data$delta) == sign(.data$rho))

  attr(means, "n_rankable") <- n_out
  list(means = means, table = tab, cells = cells,
       n_rankable = n_out, n_unrankable = n_in - n_out,
       short = short, groups = grp %>% dplyr::filter(!is.na(.data$group)))
}
