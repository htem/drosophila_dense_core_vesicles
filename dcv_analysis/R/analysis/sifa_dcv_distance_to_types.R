#!/usr/bin/env Rscript
########################################################################
#### Producer: data/derived/sifa/sifa_dcv_distance_to_types_fafb.csv        ####
########################################################################
# Figure S13 distance analysis. For each neuron of a cell type whose SIFa-receptor
# (SIFaR) expression is known from RNA-seq: Euclidean distance from each arbour point to the nearest
# DNc01/02 (SIFa) DCV (FAFB cell-DCV detections, data/derived/sifa/sifa_dcv_release_sites.csv.gz, FlyWire nm),
# summarised as the median nearest distance and the fraction of points within 2 um. Arbour points
# are the neuron's pre- and postsynapse positions (fafb_783_synapses.parquet, same frame).
#
# Background: neurons of the same super-classes, not SIFaR-typed, subsampled to BG_N, so a type's
# median reads as a percentile of the brain's. A reference for the eye, not a co-location control.
#
# SIFaR sources: data/reference/sifar_known_types.csv (central brain, split-GAL4 bulk/single-cell
# RNA-seq; Wolff 2024, Aso 2019, Turner-Evans 2020); optic lobe from
# data/derived/optic_lobe/kurmangaliyev_sifar_by_type.csv (96 h APF pseudobulk, written by
# R/analysis/kurmangaliyev_sifar_by_type.R) -- that arm is skipped with a warning if the file is absent.
#
#   Rscript R/analysis/sifa_dcv_distance_to_types.R
########################################################################
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr); library(readr); library(arrow); library(nabor) })
if (!exists("read_csv_robust")) suppressMessages(source("R/startup/load_light.R"))   # read_csv_robust (O2 readr hazard)
set.seed(1)
OUT  <- "data/derived/sifa/sifa_dcv_distance_to_types_fafb.csv"
BG_N <- 1500L
NEAR_UM <- 2
MAX_PTS <- 3000L   # arbour points per neuron (uniform subsample)
KC_MAX  <- 150L    # KCs are 5,177 neurons; this many is plenty for a type median

meta <- read_feather("data/fafb/fafb_783_meta.feather") |> mutate(id = as.character(fafb_783_id))
known <- read_csv("data/reference/sifar_known_types.csv", show_col_types = FALSE)
ct <- ifelse(is.na(meta$cell_type), "", meta$cell_type)
# map each neuron to its SIFaR-typed family (exact type, or a family prefix such as PAM/KC)
fam <- case_when(ct %in% known$cell_type ~ ct,
                 startsWith(ct, "PPL1") ~ "PPL1",
                 startsWith(ct, "PAM") ~ "PAM",
                 startsWith(ct, "KC") ~ "KC",
                 startsWith(ct, "PEN_b") ~ "PEN2",
                 TRUE ~ NA_character_)
meta$sifar_type <- fam
tgt_cb <- meta |> filter(!is.na(sifar_type)) |> group_by(sifar_type) |>
  group_modify(~ if (nrow(.x) > KC_MAX) slice_sample(.x, n = KC_MAX) else .x) |> ungroup() |>
  mutate(arm = "central brain (split-GAL4 RNA-seq)") |>
  left_join(known |> select(sifar_type = cell_type, sifar_level = sifaR_log1p, level), by = "sifar_type")

OL <- "data/derived/optic_lobe/kurmangaliyev_sifar_by_type.csv"
tgt_ol <- NULL
if (file.exists(OL)) {
  # drop atlas rows with no connectome name, or `%in%` matches every unnamed neuron (NA %in% NA)
  ol <- read_csv(OL, show_col_types = FALSE) |> filter(!is.na(cell_type), cell_type != "")
  tgt_ol <- meta |> filter(cell_type %in% ol$cell_type, super_class %in% c("optic_lobe_intrinsic","visual_projection","visual_centrifugal")) |>
    group_by(cell_type) |> group_modify(~ if (nrow(.x) > 60) slice_sample(.x, n = 60) else .x) |> ungroup() |>
    mutate(sifar_type = cell_type, arm = "optic lobe (Kurmangaliyev 2020)") |>
    left_join(ol |> transmute(sifar_type = cell_type, sifar_level = sifar_expr_96h, level = NA_character_), by = "sifar_type")
} else warning("optic-lobe arm SKIPPED: ", OL, " absent (write it with Rscript R/analysis/kurmangaliyev_sifar_by_type.R)", call. = FALSE)

bg <- meta |> filter(is.na(sifar_type), super_class %in% c("central_brain_intrinsic","visual_projection","visual_centrifugal")) |>
  slice_sample(n = BG_N) |> mutate(arm = "background", sifar_level = NA_real_, level = NA_character_)
targets <- bind_rows(tgt_cb, tgt_ol, bg)
message(sprintf("%d target neurons: %s", nrow(targets), paste(names(table(targets$arm)), table(targets$arm), collapse = ", ")))

dcv <- read_csv_robust("data/derived/sifa/sifa_dcv_release_sites.csv.gz")   # readr dies on .csv.gz on O2; robust falls back, warned
dcv_m <- as.matrix(dcv[, c("x","y","z")])
message(sprintf("%d DNc01/02 DCVs", nrow(dcv_m)))

ids <- unique(targets$id)
syn <- open_dataset(pinned_input("data/fafb/fafb_783_synapses.parquet")) |>
  filter(pre %in% ids | post %in% ids) |> select(pre, post, x, y, z) |> collect()
pts <- bind_rows(syn |> filter(pre %in% ids) |> transmute(id = pre, x, y, z),
                 syn |> filter(post %in% ids) |> transmute(id = post, x, y, z))
message(sprintf("%d arbour points over %d neurons", nrow(pts), n_distinct(pts$id)))

# one knn over all points (a per-neuron call rebuilds the DCV tree thousands of times; far slower)
pts <- pts |> group_by(id) |> slice_sample(n = MAX_PTS) |> ungroup()
pts$d_um <- nabor::knn(dcv_m, as.matrix(pts[, c("x","y","z")]), k = 1)$nn.dists[, 1] / 1000
score <- pts |> group_by(id) |>
  summarise(n_points = dplyr::n(), median_dist_um = median(d_um), p10_dist_um = quantile(d_um, 0.1),
            frac_within_2um = mean(d_um <= NEAR_UM), .groups = "drop")
out <- targets |> select(id, cell_type, sifar_type, arm, sifar_level, level, side, super_class) |>
  inner_join(score, by = "id") |> filter(n_points >= 50)
message(sprintf("%d neurons scored (>= 50 points)", nrow(out)))
write_csv(out, OUT); message("wrote ", OUT)
