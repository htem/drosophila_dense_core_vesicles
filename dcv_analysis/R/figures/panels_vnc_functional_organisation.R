# =============================================================================
# VNC soma-DCV density by functional organisation (BANC): the summary tables.
# -----------------------------------------------------------------------------
#   (a) by super class (neurosecretory/visceral-circulatory > motor > intrinsic ~ ascending)
#   (b) by cell class, with % of neurons above the DCV-rich threshold
#   (c) motor neurons by innervated organ/appendage
#   (d) by projection pattern (laterality x one vs several neuromeres)
# Inputs: banc.dcv, data/thresholds/peptidergic_threshold.rds.
# Outputs: data/derived/vnc/vnc_dcv_by_cell_class.csv (read by numbers.R),
#          data/banc/vnc_dcv_by_projection_pattern.csv. The four-panel composite drawn from
#          them (vnc_functional_organisation_banc) was on no page and was retired 2026-10-24.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_vnc_functional_organisation.R")
#   build_vnc_functional_organisation()
# =============================================================================
source("R/startup/load_light.R")
suppressMessages({ library(ggplot2); library(dplyr); library(forcats); library(patchwork) })

# VNC neurons with a measured soma DCV density: VNC region or a VNC super_class, excluding
# sensory/glia/trachea (no soma score). Returns list(d = data, thr = BANC DCV-rich threshold).
vnc_dcv_set <- function() {
  .rc <- dcv_rich_cut("banc"); thr <- .rc$cut   # per-neuron shares above the cut read soma NP-DCV density
  VNC_SC <- c("ascending", "ventral_nerve_cord_intrinsic", "motor",
              "visceral_circulatory", "ascending_visceral_circulatory")
  bc <- banc.dcv %>%
    mutate(super_class = ifelse(super_class == "ascending_visceral_circulatory",
                                "visceral_circulatory", super_class))
  is_vnc <- grepl("nerve_cord|vnc|ventral", bc$banc_region, ignore.case = TRUE) |
    bc$super_class %in% VNC_SC
  stopifnot(.rc$col == "banc_soma_np_dcv_density", .rc$col %in% names(bc))
  list(d = bc %>% filter(is_vnc, !grepl("sensory|glia|trachea", super_class),
                         !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0),
       thr = thr)
}

# Writes the per-class and per-projection summary CSVs and returns all four summaries.
build_vnc_functional_organisation <- function(min_n = 40) {
  s <- vnc_dcv_set(); v <- s$d; thr <- s$thr

  # --- (a) functional class gradient ---
  sc_lab <- v %>% filter(!is.na(super_class), super_class != "") %>%
    add_count(super_class, name = "n_sc") %>% filter(n_sc >= 20) %>%
    mutate(super_class = fct_reorder(super_class, banc_soma_dcv_density, median)) %>%
    group_by(super_class) %>%
    summarise(n = dplyr::n(), pct = 100 * mean(banc_soma_np_dcv_density > thr, na.rm = TRUE), .groups = "drop")

  # --- (b) cell-class ranking ---
  cc <- v %>% filter(!is.na(cell_class), cell_class != "") %>%
    group_by(cell_class) %>%
    summarise(n = dplyr::n(), med = median(banc_soma_dcv_density),
              pct_rich = 100 * mean(banc_soma_np_dcv_density > thr, na.rm = TRUE), .groups = "drop") %>%
    filter(n >= min_n) %>% mutate(cell_class = fct_reorder(cell_class, med))

  # --- (c) motor neurons by target ---
  mt_lab <- v %>% filter(grepl("motor", cell_class)) %>%
    mutate(target = sub("_motor_neuron$", "", cell_class),
           target = gsub("_", " ", target)) %>%
    add_count(target, name = "n_t") %>% filter(n_t >= 15) %>%
    mutate(target = fct_reorder(target, banc_soma_dcv_density, median)) %>%
    group_by(target) %>%
    summarise(n = dplyr::n(), pct = 100 * mean(banc_soma_np_dcv_density > thr, na.rm = TRUE), .groups = "drop")

  # --- (d) projection reach ---
  pr_lab <- v %>% filter(grepl("^ventral_nerve_cord_(ipsilateral|contralateral|bilateral)_", cell_sub_class)) %>%
    mutate(laterality = sub("^ventral_nerve_cord_([a-z]+)_.*$", "\\1", cell_sub_class),
           reach = ifelse(grepl("interconnecting", cell_sub_class), "interconnecting\n(spans neuromeres)", "restricted\n(one neuromere)")) %>%
    group_by(laterality, reach) %>%
    summarise(n = dplyr::n(), med = median(banc_soma_dcv_density),
              pct = 100 * mean(banc_soma_np_dcv_density > thr, na.rm = TRUE), .groups = "drop")

  readr::write_csv(cc, "data/derived/vnc/vnc_dcv_by_cell_class.csv")
  readr::write_csv(pr_lab, "data/banc/vnc_dcv_by_projection_pattern.csv")
  message("wrote data/banc/vnc_dcv_by_{cell_class,projection_pattern}.csv")
  print(sc_lab); print(as.data.frame(pr_lab))
  invisible(list(super_class = sc_lab, cell_class = cc, motor = mt_lab, projection = pr_lab))
}

if (identical(environment(), globalenv()) && !interactive()) build_vnc_functional_organisation()
