# Shared constants for the DCV segregation / within-neuron panels. Source this from any script
# that reads SEG_* / SYN_PATH / DCV_PATH, rather than relying on another panel file being sourced.
#   source("R/figures/segregation_constants.R")

# --- what counts as a DCV+ presynapse -----------------------------------------------
# Radius within which a DCV marks a presynapse as DCV+. Calibrated: DCVs are ~100 nm across, and at
# 200 nm median coverage of a neuron's axonal presynapses is ~0.5-0.6 (v1 ~0.6, v2 0.53), with
# discriminating spread peaking at 150-250 nm (panels_dcv_occupancy_sensitivity.R). Relative
# results are stable over 125-300 nm. NB the segregation cache's `f_dcv` (all outputs, all
# neurons) is a different quantity from this calibration target; do not compare the two.
SEG_R_NM     <- 200

# --- which neurons and partners are analysable --------------------------------------
SEG_K        <- 10   # a "strong" downstream TARGET CELL TYPE receives >= this many synapses,
                     # summed across that type's neurons -- partners are aggregated to cell
                     # type, not to individual neurons.
SEG_MIN_PART <- 4    # need >= this many strong target cell types for the index to be estimable
SEG_MIN_SYN  <- 30   # neuron needs >= this many typed output synapses in total
SEG_MIN_N_CT <- 8    # cell type needs >= this many analysable neurons to be ranked

# --- the null ------------------------------------------------------------------------
# The shuffle must be the WINDOWED spatial one, not a global label shuffle: DCV+ is spatial and
# partners are contacted in patches, so a global shuffle gives V > 0 from geometry alone
# (validated: targeting V ~ 0.86, pure spatial gradient V = 0, random V = 0).
SEG_SHUFFLES <- 200

# --- paths ---------------------------------------------------------------------------
SEG_CACHE    <- "data/derived/presynapse/fafb_783_dcv_synapse_segregation.csv"
SYN_PATH     <- "data/fafb/fafb_783_synapses.parquet"
# DCV_PATH resolves to whichever cell-DCV model is in force (R/startup/cell_dcv_source.R).
if (!exists("cell_dcv_path")) source("R/startup/cell_dcv_source.R")
DCV_PATH     <- cell_dcv_path()
