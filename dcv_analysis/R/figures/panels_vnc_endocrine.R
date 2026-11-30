# VNC endocrine cells (BANC): neurons with HIGH soma DCV density and LOW synaptic output, i.e.
# candidates for hormonal rather than synaptic release. Writes data/derived/vnc/vnc_endocrine_candidates.csv
# (read by numbers.R) and returns the per-peptide count of DCV-rich VNC types. The three-panel
# asset it used to draw (vnc_endocrine_landscape_banc) was on no page and was retired on 2026-10-24.
#   source("R/startup/load_light.R"); source("R/figures/panels_vnc_endocrine.R"); build_vnc_endocrine()
source("R/startup/load_light.R")
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr); library(arrow); library(patchwork); library(forcats) })

build_vnc_endocrine <- function() {
  .rc <- dcv_rich_cut("banc"); banc_threshold <- .rc$cut   # cut on soma NP-DCV density
  VNC_SC <- c("ascending", "ventral_nerve_cord_intrinsic", "intrinsic", "motor",
              "visceral_circulatory", "ascending_visceral_circulatory")

  bc <- banc.dcv %>%
    mutate(super_class = ifelse(super_class == "ascending_visceral_circulatory", "visceral_circulatory", super_class),
           id = as.character(banc_root_id))
  is_vnc <- (if ("banc_region" %in% names(bc)) grepl("nerve_cord|vnc|ventral", bc$banc_region, ignore.case = TRUE) else FALSE) |
    bc$super_class %in% VNC_SC
  vnc <- bc %>% filter(is_vnc, !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0,
                       !grepl("sensory", super_class), !is.na(cell_type), cell_type != "")

  # cell-type-level DCV-rich (median > threshold)
  ct <- vnc %>% group_by(cell_type) %>%
    summarise(ct_med = median(banc_soma_dcv_density), ct_med_np = median(.data[[.rc$col]], na.rm = TRUE),
              ct_n = dplyr::n(), .groups = "drop") %>%
    mutate(dcv_rich = !is.na(ct_med_np) & ct_med_np > banc_threshold)
  vnc <- vnc %>% left_join(ct %>% dplyr::select(cell_type, ct_med, dcv_rich), by = "cell_type")

  # total synaptic output per neuron (from the edgelist)
  el <- read_feather("data/banc/banc_888_edgelist_simple_v3.feather") %>%
    mutate(pre = as.character(pre))
  out <- el %>% group_by(pre) %>% summarise(total_out = sum(count), .groups = "drop")
  vnc <- vnc %>% left_join(out, by = c("id" = "pre")) %>% mutate(total_out = tidyr::replace_na(total_out, 0))

  # known-peptide carrier + primary peptide (first listed)
  vnc <- vnc %>% mutate(
    has_pep = !is.na(known_peptides) & known_peptides != "",
    peptide1 = ifelse(has_pep, toupper(trimws(sub(",.*$", "", known_peptides))), NA_character_))

  # endocrine set: DCV-rich AND low output (bottom third of VNC output). Hormonal, not synaptic.
  out_cut <- quantile(vnc$total_out[vnc$total_out > 0], 0.33, na.rm = TRUE)
  vnc$endocrine <- vnc$dcv_rich & vnc$total_out <= out_cut
  rich <- vnc %>% filter(dcv_rich)
  endo <- vnc %>% filter(endocrine)
  message(sprintf("VNC: %d neurons / %d types; DCV-rich %d neurons; endocrine (DCV-rich + output<=%.0f) %d neurons / %d types.",
                  nrow(vnc), nrow(ct), nrow(rich), out_cut, nrow(endo), dplyr::n_distinct(endo$cell_type)))

  # --- VNC neuropeptide landscape (DCV-rich types per known peptide) ---
  # Normalise full-name / abbreviation synonyms so a peptide is not split across rows
  # (e.g. LEUCOKININ and LK are the same peptide).
  canon_peptide <- function(x) {
    x <- toupper(trimws(x))
    dplyr::recode(x,
      "LEUCOKININ" = "LK", "TACHYKININ" = "TK", "CORAZONIN" = "CRZ",
      "HUGIN" = "HUG", "FMRFAMIDE" = "FMRFA", .default = x)
  }
  pepB <- rich %>% filter(has_pep) %>%
    tidyr::separate_rows(known_peptides, sep = ",\\s*") %>%
    mutate(pep = canon_peptide(known_peptides)) %>% filter(pep != "") %>%
    group_by(pep) %>% summarise(n_types = dplyr::n_distinct(cell_type), n_neurons = dplyr::n(), .groups = "drop") %>%
    arrange(desc(n_types)) %>% slice_head(n = 18) %>% mutate(pep = fct_reorder(pep, n_types))
  readr::write_csv(endo %>% dplyr::select(cell_type, super_class, cell_class, banc_soma_dcv_density, total_out, known_peptides, side),
                   file.path("data/derived/vnc", "vnc_endocrine_candidates.csv"))
  message("wrote data/derived/vnc/vnc_endocrine_candidates.csv")
  invisible(list(vnc = vnc, endo = endo, peptides = pepB))
}

if (identical(environment(), globalenv()) && !interactive()) build_vnc_endocrine()
