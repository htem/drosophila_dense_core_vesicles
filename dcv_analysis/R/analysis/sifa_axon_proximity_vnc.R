#!/usr/bin/env Rscript
########################################################################
#### Producer: data/derived/sifa/sifa_axon_proximity_vnc_banc.csv           ####
########################################################################
# Figure S13 distance analysis (ASB, 2026-10-07). For nerve-cord neurons with a hemilineage (all
# 15B members plus a fixed sample of every other hemilineage): distance from each skeleton node to
# the nearest node of the DNc01/02 (SIFa) AXON in the nerve cord, summarised per neuron as the
# median nearest distance and the fraction of nodes within 2 um.
#
# The axon is a PROXY for DCV positions (the legend must say so): no dataset has cell-DCV
# coordinates for the cord half of DNc01/02, and in FAFB most SIFa DCVs sit along the axon,
# away from presynapses (figure S12a).
#
# Inputs : BANC split skeletons, gs://.../banc_888/banc_banc_space_split_swc/<id>_split.swc
#            (Label 2 = axon, 3 = dendrite, 4 = linker, 7 = soma; fetched with gsutil and cached,
#            thinned, under data/cache/banc_split_swc/)
#          data/banc/banc_888_annotations_cache.feather (region, hemilineage, cell_type)
#          data/derived/sifa/sifar_vnc_hemilineage.csv (SIFaR % per hemilineage, for the panel's x axis)
# Output : data/derived/sifa/sifa_axon_proximity_vnc_banc.csv -- one row per sampled neuron
#
#   Rscript R/analysis/sifa_axon_proximity_vnc.R
########################################################################
suppressMessages({ library(dplyr); library(readr); library(nat); library(nabor) })
set.seed(1)

CACHE   <- "data/cache/banc_split_swc"
OUT     <- "data/derived/sifa/sifa_axon_proximity_vnc_banc.csv"
BUCKET  <- "gs://lee-lab_brain-and-nerve-cord-fly-connectome/compiled_data/banc_888/banc_banc_space_split_swc"
PER_HL  <- 12L      # neurons sampled per non-15B hemilineage
MAX_NODES <- 4000L  # nodes kept per target neuron (uniform subsample)
NEAR_UM <- 2
dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)

# Fetch one split skeleton, keep a thinned node table as .rds, and delete the swc. The rds is
# the cache: a second run costs no network. `label` is the SWC compartment label.
fetch_nodes <- function(id, keep_labels = NULL, max_nodes = MAX_NODES) {
  rds <- file.path(CACHE, paste0(id, "_nodes.rds"))
  if (file.exists(rds)) return(readRDS(rds))
  swc <- file.path(CACHE, paste0(id, "_split.swc"))
  if (!file.exists(swc)) {
    st <- system2("gsutil", c("-q", "cp", paste0(BUCKET, "/", id, "_split.swc"), CACHE),
                  stdout = FALSE, stderr = FALSE)
    if (st != 0 || !file.exists(swc)) { warning("no skeleton for ", id, call. = FALSE); return(NULL) }
  }
  d <- tryCatch(read.table(swc, comment.char = "#", col.names = c("id","label","x","y","z","r","parent")),
                error = function(e) NULL)
  unlink(swc)
  if (is.null(d) || !nrow(d)) return(NULL)
  if (!is.null(keep_labels)) d <- d[d$label %in% keep_labels, ]
  if (nrow(d) > max_nodes) d <- d[sort(sample.int(nrow(d), max_nodes)), ]
  nodes <- d[, c("label","x","y","z")]
  saveRDS(nodes, rds)
  nodes
}

meta <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather") |>
  mutate(root_id = as.character(root_id))
sifa <- meta |> filter(cell_type %in% c("DNc01", "DNc02"))
stopifnot(nrow(sifa) == 4)

# The SIFa axon in the nerve cord: every axon node (label 2) of the four neurons, kept in full.
message("fetching DNc01/02 axons")
ax <- bind_rows(lapply(sifa$root_id, function(id) {
  n <- fetch_nodes(id, keep_labels = 2, max_nodes = .Machine$integer.max)
  if (is.null(n)) return(NULL); n$root_id <- id; n }))
cord_z <- meta |> filter(region == "ventral_nerve_cord") |>
  tidyr::separate(root_position_nm, c("sx","sy","sz"), sep = ",\\s*", convert = TRUE) |>
  summarise(lo = quantile(sz, 0.01, na.rm = TRUE), hi = quantile(sz, 0.99, na.rm = TRUE))
message(sprintf("  %d axon nodes; cord soma z range %.0f - %.0f", nrow(ax), cord_z$lo, cord_z$hi))
# an axon node is 'in the cord' if it lies within the bounding box of the cord somata, padded by 20 um
cord_box <- meta |> filter(region == "ventral_nerve_cord") |>
  tidyr::separate(root_position_nm, c("sx","sy","sz"), sep = ",\\s*", convert = TRUE) |>
  summarise(across(c(sx, sy, sz), list(lo = ~min(.x, na.rm = TRUE) - 2e4, hi = ~max(.x, na.rm = TRUE) + 2e4)))
ax_cord <- ax |> filter(x >= cord_box$sx_lo, x <= cord_box$sx_hi, y >= cord_box$sy_lo, y <= cord_box$sy_hi,
                        z >= cord_box$sz_lo, z <= cord_box$sz_hi)
message(sprintf("  %d of %d axon nodes fall in the nerve-cord box", nrow(ax_cord), nrow(ax)))
if (nrow(ax_cord) < 100) stop("too few DNc01/02 axon nodes in the cord -- check the box")

# Targets: all 15B, PER_HL per other hemilineage.
vnc <- meta |> filter(region == "ventral_nerve_cord", !is.na(hemilineage), hemilineage != "")
targets <- bind_rows(
  vnc |> filter(hemilineage == "15B"),
  vnc |> filter(hemilineage != "15B") |> group_by(hemilineage) |> slice_sample(n = PER_HL) |> ungroup())
message(sprintf("%d target neurons over %d hemilineages", nrow(targets), n_distinct(targets$hemilineage)))

# per target: nearest-axon-node distance (um) for each of its axon/dendrite/linker nodes
res <- vector("list", nrow(targets)); ax_m <- as.matrix(ax_cord[, c("x","y","z")])
for (i in seq_len(nrow(targets))) {
  id <- targets$root_id[i]
  n <- fetch_nodes(id, keep_labels = c(2, 3, 4))
  if (is.null(n) || nrow(n) < 20) next
  d <- nabor::knn(ax_m, as.matrix(n[, c("x","y","z")]), k = 1)$nn.dists[, 1] / 1000
  res[[i]] <- tibble(root_id = id, cell_type = targets$cell_type[i], hemilineage = targets$hemilineage[i],
                     side = targets$side[i], n_nodes = nrow(n), median_dist_um = median(d),
                     p10_dist_um = quantile(d, 0.1), frac_within_2um = mean(d <= NEAR_UM))
  if (i %% 50 == 0) message("  ", i, " / ", nrow(targets))
}
out <- bind_rows(res)
sif <- read_csv("data/derived/sifa/sifar_vnc_hemilineage.csv", show_col_types = FALSE) |>
  select(hemilineage, sifar_pct, n_cells_rna = n)
out <- left_join(out, sif, by = "hemilineage")
message(sprintf("%d neurons scored; %d hemilineages carry SIFaR %%", nrow(out), sum(!is.na(unique(out$sifar_pct)))))
write_csv(out, OUT)
message("wrote ", OUT)
