########################################################################
#### placement_callout_types.R -- ONE shared call-out list for Figure 3   ####
#### (ASB 2026-11-19: "we need a shared pool of outlier types over   ####
#### our main analyses to call out in our main plots")               ####
########################################################################
# Every Figure 3 main type panel (d, g, i, k, m) and S11 / S12 where they name types read data/derived/kind_placement/placement_callout_types.csv
# and name exactly the listed types present in their data (rings, ink); outliers not in the list are not named -- EXCEPT 3k and
# 3g, which also name their own extreme types in dark grey (ASB 2026-11-20; rules in the csv header and in their producers).
#
# PER-ANALYSIS OUTLIERS (each by its panel's own rule; "reproduced" = same direction in the other connectome)
#   3d  cytoneme census (FAFB; census_types_fafb.csv): types with >= 3 neurons whose Wilson lower bound of the share with an
#       NP-DCV-carrying soma process exceeds 2x the DCV-poor reference share, AND mesh / EM verified (the survey mesh check
#       passed, cytoneme_mesh_check_{ds}.csv, or the S11 EM proof, em_proof_scores.csv); above only. Reproduced: BANC share above the
#       BANC reference's upper CI. A type failing the S11 EM-proof check (em_proof_scores.csv junction STOPPED) is named only
#       with its dagger.
#   3g  primary-neurite vs near-synapse density (BANC; pn_presyn_density_types.csv): core types with >= 3 neurons, the 6 most
#       extreme standardised residuals from the robust fit on each side. Reproduced: FAFB residual of the same sign.
#   3i  extrasynaptic vs near-synapse load (FAFB; presyn_pools_by_type.csv pre_um core, column candidate); above only.
#       Reproduced: presyn_pools_cross_dataset.csv reproducible_candidate.
#   3k  membrane apposition (BANC; membrane_density_types.csv): q < 0.05 against the density trend (either side).
#       Reproduced: FAFB log2 observed / trend of the same sign.
#   3m  band O/E (FAFB; tbar_bands_by_type.csv arbour, site, vol, perisynaptic): core types with >= 3 neurons at the top or
#       bottom 2.5% of perisynaptic O/E. Reproduced: BANC perisynaptic O/E on the same side of the BANC median.
# FAMILIES (ASB 2026-11-19, approved "independent families"): placement = 3i + 3m (ONE family: both measure where NP-DCVs sit
#   relative to the neuron's own synapses), transit = 3g, membrane = 3k, cytoneme = 3d.
# ANCHORS (independent evidence): s-LNv (s-LNv_a + s-LNv_b ringed under one label where types are split), l-LNv, DN1a, DN1pA
#   (clock), EL, EPG, SIFa (DNc01 + DNc02, one label); neurosecretory types as one group label (never named one by one).
# INCLUSION (scope "all", every Figure 3 main type panel and S11 / S12 where they name types): the anchors + every
#   non-neurosecretory type that is an outlier in >= 2 FAMILIES. Reproduction in the other connectome is recorded, not required.
# CYTONEME TILES (scope "3d,3e", named on those two panels only): the mesh / EM-verified tiles OCC02b, Dm20, KCg-m, DNc01,
#   and IbSpsP with its dagger (S11 EM-proof check failed).
# OUTPUTS data/derived/kind_placement/placement_callout_types.csv (cell_type, label, reason, analyses_flagged, families_flagged, datasets, include,
#   scope + ranking columns; one row per type considered: every outlier of any analysis, the anchors and the tiles);
#   data/derived/placement_callout_outliers.csv (one row per analysis x outlier type, with its measure).
#   Rscript R/analysis/placement_callout_types.R      (repo root; ~10 s)
suppressPackageStartupMessages(library(dplyr))
CO_OUT <- "data/derived/kind_placement/placement_callout_types.csv"; CO_LONG <- "data/derived/placement_callout_outliers.csv"
CO_CAP <- 15                                         # a guard: over it the build warns (the list is ASB-approved, not trimmed)
CO_FAMILY <- c("3d census" = "cytoneme", "3g PN vs presynapse" = "transit", "3i extrasynaptic pool" = "placement",
               "3m band O/E" = "placement", "3k membrane apposition" = "membrane")
CO_TILES <- c("OCC02b", "Dm20", "KCg-m", "DNc01", "IbSpsP")
CO_ANCHOR <- c("s-LNv", "l-LNv", "DN1a", "DN1pA", "EL", "EPG", "DNc01", "DNc02")
CO_SIFA <- c("DNc01", "DNc02")
.pct <- function(v) (rank(v, na.last = "keep") - 0.5) / sum(!is.na(v))
.ext <- function(p) abs(p - 0.5) * 2

.co_census <- function() {
  S <- jsonlite::fromJSON("data/derived/cytoneme_census/census_summary.json")
  f <- utils::read.csv("data/derived/cytoneme_census/census_types_fafb.csv", stringsAsFactors = FALSE)
  b <- utils::read.csv("data/derived/cytoneme_census/census_types_banc.csv", stringsAsFactors = FALSE)
  f3 <- f[f$n >= 3, ]; f3$p <- .pct(f3$share)
  # mesh / EM verified: the survey's mesh check passed (>= half of a type's checked positive neurons have a process the mesh
  # confirms, either dataset; panels_cytoneme_survey.R .cyt_rank_table rule) or the S11 EM proof shows the junction
  ver <- unlist(lapply(c("fafb", "banc"), function(ds) {
    fm <- sprintf("data/derived/cytoneme_survey/cytoneme_mesh_check_%s.csv", ds); if (!file.exists(fm)) return(character())
    m <- utils::read.csv(fm, colClasses = c(id = "character")); m <- m[m$group != "random", ]
    per <- stats::aggregate(verdict ~ group + id, m, function(v) any(v == "confirmed"))
    a <- stats::aggregate(verdict ~ group, per, function(v) sum(v) >= length(v) / 2); a$group[a$verdict] }))
  em <- utils::read.csv("data/derived/cytoneme_em_proof/em_proof_scores.csv", stringsAsFactors = FALSE)
  ver <- unique(c(ver, em$row[em$junction %in% c("continuous", "neck out of plane")], em$row[grepl("STOPPED", em$junction)]))
  o <- f3[f3$lo > 2 * S$fafb$ref_share[1] & f3$cell_type %in% ver, ]
  bb <- b[match(o$cell_type, b$cell_type), ]
  data.frame(analysis = "3d census", cell_type = o$cell_type, dataset = "fafb", direction = "+", measure = o$share,
             extremity = .ext(o$p), reproduced = !is.na(bb$share) & bb$share > S$banc$ref_share[3])
}
.co_pnp <- function() {
  D <- utils::read.csv("data/derived/neurite_trunk/pn_presyn_density_types.csv", stringsAsFactors = FALSE)
  b <- D[D$dataset == "banc" & D$group == "core" & D$n >= 3, ]; f <- D[D$dataset == "fafb", ]
  b$p <- .pct(b$resid_std)
  o <- bind_rows(b |> arrange(desc(resid_std)) |> head(6), b |> arrange(resid_std) |> head(6))
  ff <- f[match(o$cell_type, f$cell_type), ]
  data.frame(analysis = "3g PN vs presynapse", cell_type = o$cell_type, dataset = "banc", direction = ifelse(o$resid_std > 0, "+", "-"),
             measure = o$resid_std, extremity = .ext(o$p), reproduced = !is.na(ff$resid) & sign(ff$resid) == sign(o$resid))
}
.co_pools <- function() {
  P <- utils::read.csv("data/derived/presynapse/presyn_pools_by_type.csv", stringsAsFactors = FALSE) |> filter(dataset == "fafb", x_metric == "pre_um", group == "core")
  X <- utils::read.csv("data/derived/presynapse/presyn_pools_cross_dataset.csv", stringsAsFactors = FALSE) |> filter(x_metric == "pre_um")
  o <- P[P$candidate %in% TRUE, ]
  data.frame(analysis = "3i extrasynaptic pool", cell_type = o$cell_type, dataset = "fafb", direction = "+", measure = o$resid,
             extremity = .ext(o$resid_pct / 100), reproduced = o$cell_type %in% X$cell_type[X$reproducible_candidate %in% TRUE])
}
.co_membrane <- function() {
  T <- utils::read.csv("data/derived/dcv_membrane/membrane_density_types.csv", stringsAsFactors = FALSE)
  b <- T[T$dataset == "banc", ]; f <- T[T$dataset == "fafb", ]; b$p <- .pct(b$z_od)
  o <- b[b$q < 0.05, ]; ff <- f[match(o$cell_type, f$cell_type), ]
  data.frame(analysis = "3k membrane apposition", cell_type = o$cell_type, dataset = "banc", direction = ifelse(o$z_od > 0, "+", "-"),
             measure = o$z_od, extremity = .ext(o$p), reproduced = !is.na(ff$log2_oe) & sign(ff$log2_oe) == sign(o$z_od))
}
.co_bands <- function() {
  B <- utils::read.csv("data/derived/tbar_bands/tbar_bands_by_type.csv", stringsAsFactors = FALSE) |>
    filter(comp == "arbour", ref == "site", null == "vol", band == "peri")
  f <- B[B$dataset == "fafb" & B$core_ge3 %in% TRUE, ]; f$p <- .pct(f$oe)
  b <- B[B$dataset == "banc" & B$core %in% TRUE, ]; mb <- stats::median(b$oe, na.rm = TRUE)
  o <- f[f$p >= 0.975 | f$p <= 0.025, ]; bb <- b[match(o$cell_type, b$cell_type), ]
  data.frame(analysis = "3m band O/E", cell_type = o$cell_type, dataset = "fafb", direction = ifelse(o$p > 0.5, "+", "-"),
             measure = o$oe, extremity = .ext(o$p), reproduced = !is.na(bb$oe) & sign(bb$oe - mb) == ifelse(o$p > 0.5, 1, -1))
}

build_placement_callouts <- function(write = TRUE) {
  L <- bind_rows(.co_census(), .co_pnp(), .co_pools(), .co_membrane(), .co_bands()) |> mutate(family = unname(CO_FAMILY[analysis]))
  stopifnot(!anyNA(L$family))
  nsc <- unique(c(utils::read.csv("data/derived/presynapse/presyn_pools_by_type.csv", stringsAsFactors = FALSE) |> filter(group == "neurosecretory") |> pull(cell_type),
                  utils::read.csv("data/derived/dcv_membrane/membrane_density_types.csv", stringsAsFactors = FALSE) |> filter(nsc %in% TRUE) |> pull(cell_type)))
  em <- utils::read.csv("data/derived/cytoneme_em_proof/em_proof_scores.csv", stringsAsFactors = FALSE)
  em_fail <- unique(em$row[grepl("STOPPED", em$junction)])
  A <- L |> group_by(cell_type) |>
    summarise(n_flagged = n_distinct(analysis), n_families = n_distinct(family), n_reproduced = n_distinct(analysis[reproduced]),
              extremity = max(extremity),
              analyses_flagged = paste(sprintf("%s (%s%s%s)", analysis, direction, toupper(dataset), ifelse(reproduced, ", reproduced", "")), collapse = "; "),
              families_flagged = paste(sort(unique(family)), collapse = "+"),
              datasets = paste(sort(unique(c(dataset, ifelse(reproduced, ifelse(dataset == "fafb", "banc", "fafb"), NA)))), collapse = "+"),
              .groups = "drop")
  A <- full_join(A, data.frame(cell_type = unique(c(CO_ANCHOR, CO_TILES))), by = "cell_type") |>
    mutate(n_flagged = coalesce(n_flagged, 0L), n_families = coalesce(n_families, 0L), n_reproduced = coalesce(n_reproduced, 0L),
           extremity = coalesce(extremity, 0), analyses_flagged = coalesce(analyses_flagged, ""), families_flagged = coalesce(families_flagged, ""),
           datasets = coalesce(datasets, ""), anchor = cell_type %in% CO_ANCHOR, tile = cell_type %in% CO_TILES,
           nsc = cell_type %in% nsc, em_fail = cell_type %in% em_fail,
           multi = n_families >= 2 & !nsc,
           include = anchor | multi | tile,
           scope = ifelse(anchor | multi, "all", ifelse(tile, "3d,3e", "")),
           reason = case_when(anchor & cell_type %in% CO_SIFA ~ "anchor (SIFa, one label)", anchor ~ "anchor (independent evidence)",
                              multi ~ sprintf("outlier in %d families (%s)", n_families, families_flagged),
                              tile ~ "cytoneme tile (mesh / EM verified), named on 3d and 3e only",
                              nsc ~ "neurosecretory: group label only", n_families == 1 ~ sprintf("outlier in 1 family (%s): not named", families_flagged),
                              TRUE ~ ""),
           reason = ifelse(include & em_fail, paste0(reason, "; S11 EM-proof check failed: named with the dagger"), reason),
           label = case_when(cell_type %in% CO_SIFA ~ "SIFa", cell_type %in% c("s-LNv_a", "s-LNv_b") ~ "s-LNv",
                             em_fail ~ paste0(cell_type, "\u2020"), TRUE ~ cell_type)) |>
    arrange(desc(include), desc(anchor), desc(n_families), desc(n_reproduced), desc(extremity), cell_type) |>
    select(cell_type, label, reason, analyses_flagged, families_flagged, datasets, include, scope, anchor, tile, n_families, n_flagged,
           n_reproduced, extremity, nsc, em_fail)
  n_all <- length(unique(A$label[A$include & A$scope == "all"]))
  if (n_all > CO_CAP) warning(sprintf("placement_callout_types: %d labels in scope 'all', above the %d cap -- check the page for crowding", n_all, CO_CAP), call. = FALSE)
  if (write) {
    hdr <- c("# data/derived/kind_placement/placement_callout_types.csv -- the ONE Figure 3 call-out list (R/analysis/placement_callout_types.R; ASB 2026-11-19, 'independent families').",
             "# Families: placement = 3i + 3m (one family), transit = 3g, membrane = 3k, cytoneme = 3d; each analysis' outliers by its own panel rule.",
             "# scope 'all' (every Figure 3 main type panel, S11 / S12 where they name types): the anchors (s-LNv [s-LNv_a + s-LNv_b, one label],",
             "# l-LNv, DN1a, DN1pA, EL, EPG, SIFa = DNc01 + DNc02 one label) + non-neurosecretory types that are outliers in >= 2 FAMILIES.",
             "# scope '3d,3e': the mesh / EM-verified cytoneme tiles OCC02b, Dm20, KCg-m, DNc01, IbSpsP (dagger: S11 EM-proof check failed).",
             "# Neurosecretory types: one group label, never named. include = TRUE rows are the names; panels read include + scope.",
             "# EXCEPTIONS (ASB 2026-11-20: 'Outliers in k need to be identified'; 'Same with some of the more extreme outliers in g'): 3k and 3g ALSO",
             "# name their own extreme types in neutral dark grey beside the list (list types keep the call-out style). 3k: every BANC type above the",
             "# trend at BH q < 0.05, every other type with >= 3 neurons above 22% apposed, and the 2 lowest by z (>= 3 neurons); dagger = split",
             "# soma (SEZ_NSC_CAPA named without it, dagger beside its point). 3g: the 5 largest standardised residuals on each side, core types",
             "# with >= 3 neurons. Producers: R/figures/panels_membrane_density.R (.mdp_extra), R/figures/panels_primary_neurite_vs_presyn.R (.pnp_extra).")
    con <- file(CO_OUT, "w"); writeLines(hdr, con); utils::write.csv(A |> mutate(extremity = round(extremity, 3)), con, row.names = FALSE); close(con)
    utils::write.csv(L |> mutate(across(where(is.double), ~ signif(.x, 5))), CO_LONG, row.names = FALSE)
    message("placement_callout_types: ", sum(A$include), " included of ", nrow(A), " considered (", n_all, " labels in scope all) -> ", CO_OUT)
  }
  invisible(list(types = A, long = L))
}

#' Reader for the panels: the included rows (comment header skipped).
#' Reader for the panels: the included rows (comment header skipped) for a panel ("all" panels get scope "all" only; "3d" / "3e"
#' also get the cytoneme tiles).
placement_callouts <- function(panel = "all") {
  x <- utils::read.csv(CO_OUT, comment.char = "#", stringsAsFactors = FALSE)
  x[x$include %in% TRUE & (x$scope == "all" | (panel %in% c("3d", "3e") & grepl(panel, x$scope))), ]
}

if (sys.nframe() == 0) { r <- build_placement_callouts(); print(as.data.frame(r$types[r$types$include, c("cell_type", "label", "scope", "families_flagged", "n_reproduced")])) }
