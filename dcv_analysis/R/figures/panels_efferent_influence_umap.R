###########################################################################
####  Efferent neurons embedded by the SENSES that drive them          ####
###########################################################################
# COMPUTE HELPER ONLY, kept for R/text/numbers.R (efferent_efferent_umap_neurons), which sys.sources this
# file and counts the rows .eiu_read() keeps. The UMAP panel it drew,
# `soma_dcv_efferent_sensory_influence_umap_banc`, is on no page.
# Input: data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_silenced.csv (full-graph
#   calculator, adjusted influence, other sensory channels silenced;
#   R/process/efferent_sensory_influence_calculator.R). Root ids are read as character.
suppressMessages({ library(dplyr) })

EIU_CSV <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_silenced.csv"

#' Read the calculator table; return the influence matrix and the per-neuron annotation.
.eiu_read <- function(path = EIU_CSV) {
  # Neurons with zero influence from every sub-class are dropped (no direction on a cosine layout).
  if (!file.exists(path))
    stop("panels_efferent_influence_umap: ", path, " ABSENT -- build it with ",
         "R/process/efferent_sensory_influence_calculator.R")
  d <- readr::read_csv(path, show_col_types = FALSE, progress = FALSE,
                       col_types = readr::cols(root_id = readr::col_character(),
                                               .default = readr::col_guess()))
  infc <- grep("^inf_", names(d), value = TRUE)
  if (!length(infc)) stop("panels_efferent_influence_umap: no inf_* columns in ", path)
  M <- as.matrix(d[, infc, drop = FALSE]); rownames(M) <- d$root_id
  .assert_adjusted_influence(M, path)
  colnames(M) <- sub("^inf_", "", infc)
  keep <- rowSums(M, na.rm = TRUE) > 0
  if (!all(keep)) warning(sprintf(
    "panels_efferent_influence_umap: DROPPING %d of %d efferent neuron(s) with zero influence from every sensory sub-class -- a zero vector has no direction and cannot be placed on a cosine layout",
    sum(!keep), length(keep)), call. = FALSE)
  M[is.na(M)] <- 0
  list(M = M[keep, , drop = FALSE], ann = d[keep, setdiff(names(d), infc), drop = FALSE])
}
