# --- Numbers for the 2026-10-19 text: sensorimotor loops reported as participation counts, not as an
# enrichment test (ASB, 2026-10-19), and the Figure 6 setting rationale. Sourced by R/text/numbers.R
# (local = TRUE; appends rows to `df`); linked as var/<name>. A missing table skips its rows with a warning.

local({
  put <- function(name, val, desc) df <<- add_row(df, name, val, "auto", desc)
  p <- "data/derived/influence/sensor_intrinsic_effector_paths.csv"
  if (!file.exists(p)) { warning("numbers_sensorimotor_loops: missing ", p, " -- rows skipped"); return(invisible()) }
  d <- utils::read.csv(p, stringsAsFactors = FALSE, colClasses = "character")
  r <- d[d$rich == "True", ]
  stopifnot(nrow(r) > 0)
  put("sie_paths_dcv_rich_n_banc", format(nrow(r), big.mark = ","), "Number of BANC sensory-to-intrinsic-to-effector cell-type paths (at least 5 synapses per step) whose intrinsic cell type is DCV-rich. Results.")
  put("sie_dcv_rich_intrinsic_types_banc", format(length(unique(r$intrinsic)), big.mark = ","),
      "Number of distinct DCV-rich intrinsic cell types in BANC sensory-to-intrinsic-to-effector cell-type paths (at least 5 synapses per step). Results.")
})

# --- Figure 6 settings rationale (ASB 2026-10-19: "a rationalisation for why we use certain figures in main") ------------
local({
  put <- function(name, val, desc) df <<- add_row(df, name, val, "auto", desc)
  # main-setting radii of the Figure 6h screen (python/influence/neuromod_screen_final_sil.py --rho; current DCV-rich list since
  # 2026-10-20). Read from the screen itself, not the sensitivity sweep, which ran on the older list.
  p <- "handoff/screen_final_unsigned_sil_rho.csv"
  if (file.exists(p)) {
    m <- utils::read.csv(p, stringsAsFactors = FALSE, colClasses = c(cell_type = "character"))
    stopifnot(nrow(m) > 1000, !anyDuplicated(m$cell_type), all(abs(m$pin - 0.851677) < 1e-6))   # 1,676 types since the 2026-10-20 threshold
    # the radius scales linearly with the pin, so the largest stable pin is the pin / the largest radius reached
  } else warning("numbers_sensorimotor_loops: missing ", p)
  q <- "data/derived/influence/neuromod_screen_rejections_unsigned_sil.csv"
  if (file.exists(q)) {
    r <- utils::read.csv(q, stringsAsFactors = FALSE)
  } else warning("numbers_sensorimotor_loops: missing ", q)
})
