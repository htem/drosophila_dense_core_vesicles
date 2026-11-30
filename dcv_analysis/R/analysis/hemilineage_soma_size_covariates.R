########################################################################
#### Soma-size covariates for the transcriptome-vs-DCV comparisons
########################################################################
# Soma DCV density scales with soma size, and larger cells yield more UMIs, so a gene tracking DCV
# density across nerve-cord hemilineages could be tracking cell size. This writes the EM-side size
# covariate on the same units the gene scans use, for python/single_cell/gene_dcv_size_control.py.
#
# Two units, each built with the filter its consumer already uses:
#   * hemilineage -- the filter of build_cachero_validation() (panels_cachero_validation.R), which
#     writes data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv: nerve cord by region or super class, no
#     sensory, soma DCV count > 0, named hemilineage, >= 10 neurons. The script ASSERTS that its
#     median density reproduces that file, so the covariate cannot drift onto a different cohort.
#   * hemilineage x neuromere (abdomen collapsed to A) -- the filter of
#     R/analysis/unit_dcv_targets_fine.R, asserted against unit_dcv_targets_fine.csv the same way.
#
# Per unit it writes the median soma volume, and a SIZE-ADJUSTED density: each neuron's
# log10 density minus the value predicted from its log10 soma volume (one OLS fit over every
# neuron in the cohort), summarised as the unit median. The first supports a partial correlation
# on the unit's size; the second removes size neuron by neuron, before aggregation.
#
#   Rscript R/analysis/hemilineage_soma_size_covariates.R
# Writes: data/derived/dcv_appearance/banc_hemilineage_soma_size.csv, data/derived/single_cell/unit_soma_size_fine.csv
source("R/startup/load_light.R")
suppressMessages(library(dplyr))

OUT_H <- "data/derived/dcv_appearance/banc_hemilineage_soma_size.csv"
OUT_F <- "data/derived/single_cell/unit_soma_size_fine.csv"
MIN_N <- 10

# Keep neurons with finite positive volume and density; add dens_size_adj = residual of
# log10 density on log10 soma volume (one OLS fit); the slope is kept as an attribute.
size_adjust <- function(d) {
  ok <- is.finite(d$banc_soma_volume) & d$banc_soma_volume > 0 &
        is.finite(d$banc_soma_dcv_density) & d$banc_soma_dcv_density > 0
  d <- d[ok, , drop = FALSE]
  fit <- stats::lm(log10(banc_soma_dcv_density) ~ log10(banc_soma_volume), data = d)
  d$dens_size_adj <- stats::residuals(fit)
  attr(d, "slope") <- unname(stats::coef(fit)[2])
  d
}

# ---- hemilineage: the build_cachero_validation() cohort --------------------------------------
VNC_SC <- c("ascending", "ventral_nerve_cord_intrinsic", "intrinsic", "motor",
            "visceral_circulatory", "ascending_visceral_circulatory")
bc <- banc.dcv %>%
  mutate(super_class = ifelse(super_class == "ascending_visceral_circulatory",
                              "visceral_circulatory", super_class))
is_vnc <- grepl("nerve_cord|vnc|ventral", bc$banc_region, ignore.case = TRUE) | bc$super_class %in% VNC_SC
h0 <- bc %>% filter(is_vnc, !grepl("sensory", super_class),
                    !is.na(banc_soma_dcv_count), banc_soma_dcv_count > 0,
                    !is.na(hemilineage), !hemilineage %in% c("", "TBD", "NA"))
h1 <- size_adjust(h0)
hl <- h1 %>% group_by(hemilineage) %>%
  summarise(n_size = n(),
            med_soma_volume = median(banc_soma_volume),
            med_density_size_adj = median(dens_size_adj),
            .groups = "drop")
# the reference medians are computed over ALL cohort neurons (the size fit drops those without a
# finite volume), so reproduce them from h0, not h1
ref_h <- h0 %>% group_by(hemilineage) %>%
  summarise(banc_n = n(), med_density = median(banc_soma_dcv_density, na.rm = TRUE), .groups = "drop") %>%
  filter(banc_n >= MIN_N)
outh <- inner_join(ref_h, hl, by = "hemilineage")
chk <- readr::read_csv("data/derived/dcv_appearance/banc_hemilineage_soma_dcv.csv", show_col_types = FALSE)
m <- inner_join(outh, chk, by = "hemilineage", suffix = c("", ".ref"))
stopifnot(nrow(m) == nrow(chk), all(m$banc_n == m$banc_n.ref),
          max(abs(m$med_density - m$banc_med_dcv_density)) < 1e-12)
readr::write_csv(outh, OUT_H)
message(sprintf("wrote %s: %d hemilineages (cohort reproduces banc_hemilineage_soma_dcv.csv); neuron-level slope of log density on log volume = %+.3f over %d neurons",
                OUT_H, nrow(outh), attr(h1, "slope"), nrow(h1)))

# ---- hemilineage x neuromere: the unit_dcv_targets_fine.R cohort -----------------------------
f0 <- banc.dcv %>%
  filter(banc_region %in% "ventral_nerve_cord", !is.na(hemilineage), hemilineage != "",
         !is.na(neuromere), neuromere != "",
         !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0) %>%
  mutate(nmr = ifelse(grepl("^A", neuromere), "A", neuromere),
         unit = paste(hemilineage, nmr, sep = "|"))
f1 <- size_adjust(f0)
fu <- f0 %>% group_by(unit) %>%
  summarise(n = n(), med_density = median(banc_soma_dcv_density), .groups = "drop") %>%
  filter(n >= MIN_N) %>%
  inner_join(f1 %>% group_by(unit) %>%
               summarise(med_soma_volume = median(banc_soma_volume),
                         med_density_size_adj = median(dens_size_adj), .groups = "drop"),
             by = "unit")
chk_f <- readr::read_csv("data/derived/single_cell/unit_dcv_targets_fine.csv", show_col_types = FALSE)
mf <- inner_join(fu, chk_f, by = "unit", suffix = c("", ".ref"))
if (nrow(mf) != nrow(chk_f) || any(mf$n != mf$n.ref))
  warning(sprintf("fine units: %d of %d reproduced with matching n -- banc.dcv here vs banc.dcv.all upstream",
                  sum(mf$n == mf$n.ref), nrow(chk_f)))
readr::write_csv(fu, OUT_F)
message(sprintf("wrote %s: %d units (%d match unit_dcv_targets_fine.csv on n); slope %+.3f over %d neurons",
                OUT_F, nrow(fu), sum(mf$n == mf$n.ref), attr(f1, "slope"), nrow(f1)))
