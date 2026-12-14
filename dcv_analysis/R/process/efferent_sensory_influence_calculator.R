###########################################################################
####  The efferent x sensory influence table, on the CALCULATOR         ####
###########################################################################
# Rewrites the efferent x sensory-sub-class influence tables (figure 5) with the full linear
# influence solve instead of the 3-hop truncated series used by python/influence/efferent_sensory_influence.py.
# Rows and metadata columns are copied from the existing hop tables, so only the influence values
# differ. Inputs: a cached `influencer` calculator (.rds), the two hop tables, the BANC annotation
# cache. Outputs: `*_calculator<SUFFIX>.csv` beside each hop table.
#
#   DCV_INFLUENCE_SOLVER=neumann Rscript R/process/efferent_sensory_influence_calculator.R
#
# Read root_id AS CHARACTER: readr guesses 18-digit ids as doubles, which lose precision and make
# every join miss.
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr); library(arrow) })

# Calculator and output suffix are parameters, so another synaptic threshold writes beside this
# one. The threshold is baked into the calculator when its graph is built (the committed one is
# count >= 5).
CALC   <- Sys.getenv("DCV_INFLUENCE_CALC", "data/banc/banc_influence_calculator.rds")
SUFFIX <- Sys.getenv("DCV_INFLUENCE_SUFFIX", "")
ANN  <- "data/banc/banc_888_annotations_cache.feather"

# Two target tables share one pass of solves: the solves depend only on the sensory seed groups,
# and each returns a score for every neuron, so both tables are filled from the same vectors.
# The second (peptidergic targets) feeds panels_same_peptide_connectivity.R.
TARGETS <- list(
  list(src = "data/derived/influence/efferent_sensory_influence_cell_sub_class.csv",
       out = paste0("data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator", SUFFIX, ".csv")),
  list(src = "data/derived/influence/efferent_sensory_influence_cell_sub_class_targets_peptidergic.csv",
       out = paste0("data/derived/influence/efferent_sensory_influence_cell_sub_class_targets_peptidergic_calculator", SUFFIX, ".csv"))
)
SRC  <- TARGETS[[1]]$src      # the efferent table, used for the coverage guard
AXIS <- "cell_sub_class"
MIN_SEED_N <- 2        # minimum neurons per seed group; matches the hop table's build

main <- function() {
  for (p in c(CALC, SRC, ANN)) if (!file.exists(p)) stop("missing ", p)
  cc <- readRDS(pinned_input(CALC))
  ids <- cc$index_to_id
  src <- readr::read_csv(SRC, col_types = readr::cols(root_id = "c", .default = readr::col_guess()),
                         progress = FALSE)
  cov <- sum(src$root_id %in% ids)
  message("calculator covers ", cov, " of ", nrow(src), " efferent neurons")
  if (cov < 0.9 * nrow(src))
    stop("only ", cov, " of ", nrow(src), " efferent neurons are in the calculator's graph. ",
         "REFUSING to write a table built on a tenth of the population. Check that root_id was ",
         "read as CHARACTER on both sides before concluding the graphs differ.")

  # Seed groups: sensory neurons in the graph, grouped by sub-class.
  ann <- arrow::read_feather(ANN) %>% mutate(root_id = as.character(root_id))
  sens <- ann %>%
    filter(grepl("sensory", .data$super_class), !is.na(.data[[AXIS]]),
           .data[[AXIS]] != "", .data[[AXIS]] != "unknown", .data$root_id %in% ids)
  grp <- split(sens$root_id, sens[[AXIS]])
  kept <- grp[lengths(grp) >= MIN_SEED_N]
  # Silencing: when one sensory channel is stimulated, every OTHER sensory
  # neuron is silenced. The universe is all sensory neurons in the graph, including groups too
  # small to be seeds.
  SILENCE_UNIVERSE <- unique(sens$root_id)
  message("silencing universe: ", length(SILENCE_UNIVERSE), " sensory neurons; each seed set is ",
          "solved with every OTHER sensory neuron's outgoing edges zeroed")
  message("seed axis ", AXIS, ": ", length(kept), " group(s) of ", length(grp),
          " kept at MIN_SEED_N = ", MIN_SEED_N)
  # The seed columns must match the hop table's, or the agreement test compares different senses.
  want <- sub("^inf_", "", grep("^inf_", names(src), value = TRUE))
  miss <- setdiff(want, names(kept)); extra <- setdiff(names(kept), want)
  if (length(miss) || length(extra))
    warning("sensory group set differs from the hop table: ", length(miss), " missing (",
            paste(head(miss, 4), collapse = ", "), "), ", length(extra), " extra (",
            paste(head(extra, 4), collapse = ", "), "). The agreement test pairs on sub-class, so ",
            "only the intersection is comparable.", call. = FALSE, immediate. = TRUE)

  # Read and check every target table before any (long) solve runs; drop existing inf_ columns.
  outs <- lapply(TARGETS, function(tg) {
    if (!file.exists(tg$src)) stop("missing ", tg$src)
    d <- readr::read_csv(tg$src, col_types = readr::cols(root_id = "c", .default = readr::col_guess()),
                         progress = FALSE)
    cv <- sum(d$root_id %in% ids)
    message("  ", basename(tg$src), ": calculator covers ", cv, " of ", nrow(d), " target neuron(s)")
    if (cv < 0.9 * nrow(d))
      stop("only ", cv, " of ", nrow(d), " rows of ", tg$src, " are in the calculator's graph. ",
           "REFUSING -- check root_id was read as CHARACTER on both sides.")
    d %>% select(-starts_with("inf_"))
  })

  .todo <- intersect(want, names(kept))
  .t0 <- Sys.time()
  # Neumann solver (influence_multi_rhs.R): solves (I - alpha W) r = s by sparse mat-vecs for many
  # seed sets at once, with no LU factorisation, applies per-seed silencing as a mask, checks its
  # residual and stops if unconverged. Writes the ADJUSTED influence (every
  # influence analysis uses adjusted influence, as in BANC-project). Progress is printed per chunk.
  if (identical(Sys.getenv("DCV_INFLUENCE_SOLVER", "calculator"), "neumann")) {
    source("R/process/influence_multi_rhs.R")
    message("solver: Neumann series (no LU), ", length(.todo), " seed sets")
    sets <- lapply(kept[.todo], function(z) unname(cc$id_to_index[as.character(z)]))
    # silenced indices per seed set, in the same order as `sets`
    sil_sets <- lapply(kept[.todo], function(z)
      unname(cc$id_to_index[as.character(setdiff(SILENCE_UNIVERSE, z))]))
    CH <- 40L
    for (.st in seq(1L, length(.todo), by = CH)) {
      ix  <- .st:min(.st + CH - 1L, length(.todo))
      sol <- influence_neumann(cc$W, sets[ix], const = cc$const,
                               max_eigenvalue = cc$max_eigenvalue,
                               silenced_sets = sil_sets[ix])
      if (is.null(cc$max_eigenvalue)) cc$max_eigenvalue <- sol$max_eigenvalue
      for (.j in seq_along(ix)) {
        sc <- setNames(sol$adjusted[, .j], cc$index_to_id)
        for (.i in seq_along(outs))
          outs[[.i]][[paste0("inf_", .todo[[ix[.j]]])]] <- unname(sc[outs[[.i]]$root_id])
      }
      message(sprintf("  [%3d/%3d] seed sets solved, %5.1f min elapsed (alpha %.4g, residual %.3g)",
                      max(ix), length(.todo), as.numeric(difftime(Sys.time(), .t0, units = "mins")),
                      sol$alpha, sol$residual))
    }
    .todo <- character(0)
  }
  # The default `calculator` solver cannot apply per-channel silencing: each seed set has a
  # different W, so its cached LU never hits (~190 h on this graph). Refuse rather than run.
  if (length(.todo))
    stop("efferent_sensory_influence_calculator: the `calculator` solver cannot apply the ",
         "per-channel sensory silencing required since 2026-10-07 -- it re-factorises per seed ",
         "set (~190 h). Use DCV_INFLUENCE_SOLVER=neumann, which masks the iterate instead and ",
         "is validated against influencer's own silenced result by validate_influence_neumann().")
  for (.i in seq_along(TARGETS)) {
    readr::write_csv(outs[[.i]], TARGETS[[.i]]$out)
    message("wrote ", TARGETS[[.i]]$out, " -- ", nrow(outs[[.i]]), " target neuron(s) x ",
            sum(grepl("^inf_", names(outs[[.i]]))), " sensory sub-class(es), CALCULATOR estimator")
  }
  invisible(outs)
}

if (!interactive()) main()
