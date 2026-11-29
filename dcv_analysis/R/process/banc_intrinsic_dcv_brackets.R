# DCV percentile brackets (and regions) for BANC intrinsic neurons: the neuron-side input to the
# percentile x percentile connectivity analysis (figure 4a). The edge counting runs in Python.
# Intrinsic = the three *_intrinsic super classes (projection classes excluded by definition).
# Uses banc.dcv.all, not banc.dcv: only a score and an id are needed, and the annotated subset
# drops many scored neurons (a false hole in the left optic lobe).
# Out: data/derived/dcv_appearance/banc_intrinsic_dcv_brackets.csv, data/derived/dcv_appearance/banc_intrinsic_dcv_regions.csv
#
#   source("R/startup/startup.R"); source("R/startup/load_meta.R")
#   source("R/process/banc_intrinsic_dcv_brackets.R"); build_banc_intrinsic_dcv_brackets()

suppressMessages({ library(dplyr) })

BIB_OUT <- "data/derived/dcv_appearance/banc_intrinsic_dcv_brackets.csv"
BIB_INTRINSIC <- c("central_brain_intrinsic", "optic_lobe_intrinsic",
                   "ventral_nerve_cord_intrinsic")
# The paper's own percentile brackets.
BIB_BREAKS <- c(0, 1, 5, 25, 50, 75, 95, 99, 100)
BIB_LABELS <- c("<1st", "1-5", "5-25", "25-50", "50-75", "75-95", "95-99", ">99")

build_banc_intrinsic_dcv_brackets <- function() {
  if (!exists("banc.dcv.all")) stop("needs banc.dcv.all: source R/startup/load_meta.R")
  d <- banc.dcv.all %>%
    dplyr::filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0,
                  !is.na(banc_root_id), banc_root_id != "",
                  super_class %in% BIB_INTRINSIC)
  if (!nrow(d)) stop("no intrinsic DCV-scored neurons -- check super_class values.")

  q <- stats::quantile(d$banc_soma_dcv_density, BIB_BREAKS / 100)
  if (anyDuplicated(q))
    warning("banc_intrinsic_dcv_brackets: duplicated bracket edges -- ",
            sum(duplicated(q)), " bracket(s) collapse because the density distribution is ",
            "flat there. The affected brackets are MERGED, not silently dropped.")
  qq <- unique(q)
  d$bracket <- cut(d$banc_soma_dcv_density, breaks = qq, include.lowest = TRUE,
                   labels = BIB_LABELS[seq_len(length(qq) - 1)])

  message(sprintf("  intrinsic, DCV-scored: %s neurons", format(nrow(d), big.mark = ",")))
  print(table(d$bracket))
  readr::write_csv(
    d %>% dplyr::transmute(root_id = as.character(banc_root_id),
                           bracket = as.character(bracket)), BIB_OUT)
  message("  wrote ", BIB_OUT)
  invisible(d)
}

# ---- Region of each bracketed neuron (figure 4a region facets, ASB 2026-10-16) ----
# Region = the neuron's intrinsic super class. Written as a separate file keyed on the brackets
# file's ids, so the brackets themselves are not regenerated.
BIB_REGION_OUT <- "data/derived/dcv_appearance/banc_intrinsic_dcv_regions.csv"
build_banc_intrinsic_dcv_regions <- function() {
  if (!exists("banc.dcv.all")) stop("needs banc.dcv.all: source R/startup/load_light.R")
  br <- readr::read_csv(BIB_OUT, col_types = readr::cols(.default = "c"))
  reg <- banc.dcv.all %>%
    dplyr::transmute(root_id = as.character(banc_root_id), super_class) %>%
    dplyr::filter(super_class %in% BIB_INTRINSIC) %>%
    dplyr::distinct(root_id, .keep_all = TRUE)
  out <- br %>% dplyr::select(root_id) %>% dplyr::left_join(reg, by = "root_id") %>%
    dplyr::mutate(region = dplyr::recode(super_class,
                                         central_brain_intrinsic = "central brain",
                                         optic_lobe_intrinsic = "optic lobe",
                                         ventral_nerve_cord_intrinsic = "ventral nerve cord"))
  miss <- sum(is.na(out$region))
  if (miss) warning("banc_intrinsic_dcv_regions: ", miss, " of ", nrow(out), " bracketed ",
                    "neurons no longer carry an intrinsic super_class -- written with region NA ",
                    "and excluded from every region facet (they stay in the whole-CNS one).",
                    call. = FALSE)
  print(table(out$region, useNA = "ifany"))
  readr::write_csv(out %>% dplyr::select(root_id, region), BIB_REGION_OUT)
  message("  wrote ", BIB_REGION_OUT)
  invisible(out)
}
