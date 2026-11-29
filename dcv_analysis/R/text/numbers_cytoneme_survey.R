# --- S11 (was S12) cytoneme survey ---------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row).
# Inputs: data/derived/cytoneme_survey/cytoneme_survey_{types,run}_{fafb,banc}.{csv,json} (python/cytonemes/cytoneme_survey.py on the
# final-chain NP tables, O2), cytoneme_mesh_check_fafb.csv (python/cytonemes/cytoneme_mesh_check.py). Skips with a warning when the
# FAFB tables are absent. The 2026-11-10 laptop pilot (`fafb_pilot`) is never read here.
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  big <- function(v) format(v, big.mark = ",", trim = TRUE)
  pct <- function(x) paste0(trimws(formatC(signif(100 * x, 2), format = "fg", digits = 2)), "%")
  f2 <- function(x) trimws(formatC(x, format = "f", digits = 2))
  dir <- "data/derived/cytoneme_survey"
  ff <- file.path(dir, c("cytoneme_survey_types_fafb.csv", "cytoneme_survey_run_fafb.json"))
  if (!all(file.exists(ff))) {
    warning("numbers_cytoneme_survey: ", paste(ff, collapse = ", "), " ABSENT -- cytoneme survey rows SKIPPED", call. = FALSE)
    return(invisible(NULL))
  }
  rd <- function(ds) list(T = utils::read.csv(file.path(dir, sprintf("cytoneme_survey_types_%s.csv", ds)), stringsAsFactors = FALSE),
                          r = jsonlite::fromJSON(file.path(dir, sprintf("cytoneme_survey_run_%s.json", ds))))
  src <- function(ds) sprintf("%s/cytoneme_survey_types_%s.csv (python/cytonemes/cytoneme_survey.py --cfg %s, final-chain NP-DCVs).", dir, ds, ds)
  F <- rd("fafb"); hasB <- file.exists(file.path(dir, "cytoneme_survey_types_banc.csv")); if (hasB) B <- rd("banc")
  for (ds in c("fafb", if (hasB) "banc")) {
    X <- if (ds == "fafb") F else B; ty <- X$r$types; D <- toupper(ds); k <- function(n) sprintf("cyt_survey_%s_%s", n, ds)
    put(k("neurons"), big(ty$n_neurons_typed), paste(D, "neurons in the soma-process survey (typed, afferents dropped, with a soma volume and a skeleton). Legend; Methods.", src(ds)))
    put(k("types"), big(ty$n_types), paste(D, "cell types with >= 4 neurons in the survey. Methods.", src(ds)))
    put(k("prev_all"), pct(ty$prev_k2_all), paste(D, ": share of surveyed neurons with >= 1 soma process carrying >= 2 NP-DCVs 2-3 um past the soma surface (DCV screen, before the mesh check). Results.", src(ds)))
    put(k("prev_low_load"), pct(ty$prev_k2_by_soma_density_decile[1]), paste(D, ": the same share in the lowest decile of soma NP-DCV density. Results.", src(ds)))
    put(k("prev_high_load"), pct(utils::tail(ty$prev_k2_by_soma_density_decile, 1)), paste(D, ": the same share in the highest decile of soma NP-DCV density. Results.", src(ds)))
    put(k("types_above_null"), big(ty$n_types_q05), paste(D, ": cell types whose share exceeds the soma-load- and size-matched null (exact Poisson-binomial, BH q < 0.05). Results.", src(ds)))
    put(k("types_above_null_reg"), big(ty$top_also_q05_reg), paste(D, ": of those, types that stay above the null when it is drawn within region class (optic lobe vs the rest). Methods.", src(ds)))
    put(k("lr_rho_resid"), f2(ty$lr_rho_resid), sprintf("%s: Spearman rho, left vs right copy, of each type's excess over the matched null (%d types with >= 2 neurons per side). Results. %s", D, ty$lr_n_types, src(ds)))
  }
  if (hasB) {
    m <- merge(F$T, B$T, by = "cell_type", suffixes = c("_f", "_b")); m <- m[m$n_f >= 4 & m$n_b >= 4, ]
  }
  mf <- file.path(dir, "cytoneme_mesh_check_fafb.csv")
  if (file.exists(mf)) {
    M <- utils::read.csv(mf, colClasses = c(id = "character"), stringsAsFactors = FALSE)
    per <- stats::aggregate(verdict ~ group + id, M, function(v) any(v == "confirmed"))
    clock <- c("s-LNv_b", "s-LNv_a", "l-LNv", "DN1pA")                   # checked as references, counted apart
    ty <- stats::aggregate(verdict ~ group, per[!per$group %in% c("random", clock), ], function(v) mean(v) >= 0.5)
    ck <- stats::aggregate(verdict ~ group, per[per$group %in% clock, ], function(v) sprintf("%d of %d", sum(v), length(v)))
    msrc <- paste(mf, "(python/cytonemes/cytoneme_mesh_check.py on FlyWire v783 meshes).")
    for (i in seq_len(nrow(ck))) put(sprintf("cyt_survey_mesh_%s", gsub("[^A-Za-z0-9]", "", ck$group[i])), ck$verdict[i],
        sprintf("%s (clock reference): checked FAFB neurons with a mesh-confirmed soma process. Results. %s", ck$group[i], msrc))
    if (hasB) {
      good <- ty$group[ty$verdict]
      keep <- m[m$cell_type %in% good & m$pos_k2_q_f < 0.05 & m$pos_k2_q_b < 0.05, ]
      keep <- keep[order(keep$pos_k2_q_f), ]
      for (i in seq_len(nrow(keep))) {
        x <- keep[i, ]; t <- gsub("[^A-Za-z0-9]", "", x$cell_type)
        for (d in c("f", "b")) {
          D <- c(f = "FAFB", b = "BANC")[[d]]; dd <- c(f = "fafb", b = "banc")[[d]]
          put(sprintf("cyt_survey_%s_prev_%s", t, dd), pct(x[[paste0("pos_k2_prev_", d)]]), sprintf("%s, %s: share of neurons with a soma process (%d of %d). Results.", x$cell_type, D, x[[paste0("pos_k2_n_", d)]], x[[paste0("n_", d)]]))
          put(sprintf("cyt_survey_%s_exp_%s", t, dd), pct(x[[paste0("pos_k2_exp_", d)]]), sprintf("%s, %s: share expected from the matched null. Results.", x$cell_type, D))
        }
      }
    }
  }
})
