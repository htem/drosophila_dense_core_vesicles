#!/usr/bin/env Rscript
########################################################################
#### Is PN receptor-synapse DCV enrichment selective for food odours? ####
########################################################################
# ASB 2026-11-02 (review of Wei-Chung Lee's figure 3 mockup): "Pathway enrichment by odour valence channel could be
# given in the legends. Looks like we need to change Wei's sentence." Wei's sentence: the enrichment is "selective for
# certain sensory channels, mainly appetitive, food related pathways". Tested here PER GLOMERULUS, not per neuron.
#
# UNIT. A glomerulus with >= 1 uniglomerular PN tested against the windowed null (al_pn_tests(), q_hi defined) is
#   TESTED; it is ENRICHED if any of its tested uniglomerular PNs has BH q_hi < 0.05 (the count S14(e) and figure 3(j)
#   quote: 17 PNs in 14 glomeruli, of 71 PNs in 34 glomeruli).
# LABELS, from a published, glomerulus-keyed table: hemibrainr::odour_scenes (Bates, Schlegel et al. 2020 Curr Biol,
#   which assigned each glomerulus the odour scene(s) of Mansourian & Stensmyr 2015 Curr Opin Neurobiol, and a
#   presumed valence from Badel et al. 2016 Neuron). A glomerulus may carry several rows (one per key ligand).
#   Scene classes: food = fruity, decaying_fruit, yeasty, alcoholic_fermentation; pheromone = pheromones;
#   aversive = dangerous; other = plant_matter, animal_matter, thermo_hygro, unknown.
#   PRIMARY: a glomerulus is "food" if ANY of its rows is a food scene (inclusive -- the reading most favourable to
#   the claim). Sensitivities: "food" only if EVERY row is food (strict); the S14(e) page label (modal
#   cell_function_detailed of the glomerulus's FAFB receptor neurons, al_odour_scene()'s rule); and valence
#   "appetitive" (any row) from Badel et al. 2016.
#   VP1l+ (FAFB name) is matched to VP1l.
# TESTS, per glomerulus: Fisher's exact (enriched x food, one-sided "greater" and two-sided) and a label permutation
#   (100,000 shuffles of the class labels over the tested glomeruli; statistic = enriched glomeruli that are food;
#   one-sided P = share of shuffles >= observed, with +1 correction).
# BANC: the same on data/derived/al/al_pn_rn_dcv_synapse_banc.csv (O2 port, 10-27 pin) where it has enriched PNs.
#
#   Rscript R/analysis/al_pn_valence.R
# Writes data/derived/al/al_pn_valence_glomerulus.csv (one row per tested glomerulus x dataset) and
#        data/derived/al/al_pn_valence_tests.csv (one row per dataset x label rule).
suppressMessages({ library(dplyr) })
OUT_DIR <- "data/derived/al"
FOOD <- c("fruity", "decaying_fruit", "yeasty", "alcoholic_fermentation")
CLASS_OF <- c(fruity = "food", decaying_fruit = "food", yeasty = "food", alcoholic_fermentation = "food",
              pheromones = "pheromone", dangerous = "aversive", plant_matter = "other", animal_matter = "other",
              thermo_hygro = "other", unknown = "other")
N_PERM <- 100000L

os <- as.data.frame(hemibrainr::odour_scenes)
stopifnot(all(os$odour_scene %in% names(CLASS_OF)))
lab <- os %>% dplyr::group_by(glomerulus) %>%
  dplyr::summarise(scenes = paste(sort(unique(odour_scene)), collapse = "/"),
                   classes = paste(sort(unique(CLASS_OF[odour_scene])), collapse = "/"),
                   food_any = any(odour_scene %in% FOOD), food_all = all(odour_scene %in% FOOD),
                   appetitive_any = any(valence %in% "appetitive"),
                   valence = paste(sort(unique(valence)), collapse = "/"), .groups = "drop")

# the S14(e) page label: modal cell_function_detailed of the FAFB receptor neurons of each glomerulus
m <- arrow::read_feather("data/fafb/fafb_783_meta.feather", col_select = c("cell_class", "cell_type", "cell_function_detailed"))
m <- m[m$cell_class %in% c("olfactory_receptor_neuron", "hygrosensory_receptor_neuron", "thermosensory_receptor_neuron") &
         grepl("^[A-Z]RN_", m$cell_type) & !is.na(m$cell_function_detailed), ]
pg <- tapply(m$cell_function_detailed, sub("^[A-Z]RN_", "", m$cell_type), function(x) names(sort(table(x), decreasing = TRUE))[1])
page_scene <- stats::setNames(sub(",.*$", "", sub("_volatile$", "", as.vector(pg))), names(pg))

tested_gloms <- function(f) {
  r <- utils::read.csv(f, colClasses = c(id = "character"))
  t <- r[!is.na(r$E) & !is.na(r$q_hi) & !is.na(r$glomerulus) & r$glomerulus != "", ]
  t$glom_key <- sub("\\+$", "", t$glomerulus)
  t %>% dplyr::group_by(glomerulus, glom_key) %>%
    dplyr::summarise(n_pn = dplyr::n(), n_enriched = sum(q_hi < 0.05),
                     max_fold = max((1 + E) / (1 + E_null)), .groups = "drop") %>%
    dplyr::mutate(enriched = n_enriched > 0)
}

one_test <- function(g, rule) {
  x <- g[[rule]]; ok <- !is.na(x); e <- g$enriched[ok]; x <- x[ok]
  tab <- table(factor(e, c(TRUE, FALSE)), factor(x, c(TRUE, FALSE)))
  obs <- sum(e & x)
  set.seed(1)
  perm <- vapply(seq_len(N_PERM), function(i) sum(e & sample(x)), integer(1))
  data.frame(rule = rule, n_glom = length(e), n_enriched = sum(e), n_class = sum(x),
             enriched_in_class = obs, tested_in_class = sum(x),
             enriched_out_class = sum(e & !x), tested_out_class = sum(!x),
             frac_in = obs / sum(x), frac_out = sum(e & !x) / sum(!x),
             fisher_or = unname(stats::fisher.test(tab)$estimate),
             fisher_p_greater = stats::fisher.test(tab, alternative = "greater")$p.value,
             fisher_p_two = stats::fisher.test(tab)$p.value,
             perm_p_greater = (1 + sum(perm >= obs)) / (N_PERM + 1),
             perm_expected = mean(perm))
}

src <- c(FAFB = file.path(OUT_DIR, "al_pn_rn_dcv_synapse.csv"), BANC = file.path(OUT_DIR, "al_pn_rn_dcv_synapse_banc.csv"))
G <- list(); TT <- list()
for (ds in names(src)) {
  g <- tested_gloms(src[[ds]]) %>% dplyr::left_join(lab, by = c(glom_key = "glomerulus")) %>%
    dplyr::mutate(page_scene = unname(page_scene[glom_key]), food_page = ifelse(is.na(page_scene), NA, page_scene %in% FOOD),
                  dataset = ds)
  miss <- g$glomerulus[is.na(g$food_any)]
  if (length(miss)) warning(ds, ": ", length(miss), " tested glomeruli have no hemibrainr::odour_scenes row and drop out: ",
                            paste(miss, collapse = ", "), call. = FALSE)
  G[[ds]] <- g
  if (sum(g$enriched) == 0) { message(ds, ": no enriched glomerulus; tests skipped"); next }
  TT[[ds]] <- dplyr::bind_rows(lapply(c("food_any", "food_all", "food_page", "appetitive_any"), function(r) one_test(g, r))) %>%
    dplyr::mutate(dataset = ds, .before = 1)
}
G <- dplyr::bind_rows(G); TT <- dplyr::bind_rows(TT)
# per-class enriched counts (primary classes), FAFB, for the legend
cls <- G %>% dplyr::filter(!is.na(classes)) %>%
  dplyr::mutate(primary = ifelse(food_any, "food", ifelse(grepl("pheromone", classes), "pheromone",
                                                          ifelse(grepl("aversive", classes), "aversive", "other"))))
G$primary_class <- cls$primary[match(paste(G$dataset, G$glomerulus), paste(cls$dataset, cls$glomerulus))]
readr::write_csv(G, file.path(OUT_DIR, "al_pn_valence_glomerulus.csv"))
readr::write_csv(TT, file.path(OUT_DIR, "al_pn_valence_tests.csv"))
print(as.data.frame(TT), digits = 3)
print(as.data.frame(G %>% dplyr::group_by(dataset, primary_class) %>%
                      dplyr::summarise(tested = dplyr::n(), enriched = sum(enriched), .groups = "drop")))
