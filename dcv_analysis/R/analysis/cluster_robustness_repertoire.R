#### Robustness of Figure 2k's vesicle-repertoire communities to the clustering method (review 2026-10-19) ####
#
# HOW THE PUBLISHED COMMUNITIES WERE MADE (O2 script figure5_celltype_embedding.py): Leiden (RBConfiguration,
# resolution 1.0, seed 42) on a 15-NN COSINE graph over the FULL type-mean vectors -- not on the 2-D UMAP, which
# is drawn only for display (cosine UMAP, 15 neighbours, min_dist 0.2). This script tests the partition three ways:
#
#   (0) FAITHFUL, no substitution: Leiden on a 15-NN graph of the PUBLISHED 2-D layout (hx, hy). Does the
#       2-D picture agree with the full-space communities?
#   (1) the published method re-run on the vectors this script has (see VECTORS), Leiden res 1.0 on 15-NN
#       cosine -- the baseline that separates a change of vectors from a change of method;
#   (2) Leiden on a 15-NN Euclidean graph in PCA space (centred type means; PCs to 90% variance), several
#       resolutions;
#   (3) cosine UMAP with n_neighbors / min_dist swept, then Leiden on a 15-NN graph of the 2-D coordinates.
# Each partition is scored by adjusted Rand index (ARI) against the published partition AND against (1), and by the
# two headline groupings: the share of the motor types in their single most-populated community, and of the
# neuroendocrine (visceral/circulatory) types in theirs. Every count is READ from celltype_embedding.csv and
# cluster_identity_types.csv, never typed, because a re-cut of the communities changes every count.
#
# VECTORS. The published vectors are the banked lrproj_soft_cov_mean neuron recipe (figure_2_cluster_identity_
# stats.txt names it), which lives on O2 only. Pass it as  --bank <parquet with nucleus_id + feature columns>
# and every number below is the faithful one. WITHOUT --bank the script builds a PROXY and says so on every
# output row: per neuron, log10(1 + count) over the 10 neuropeptidergic appearance kinds (data/derived/dcv_appearance/
# banc_kind15_composition.csv.gz, display kinds 0-9; non-NP kinds 10-14 dropped, figures/figure_2/class_display_
# order.csv) -- the class-count block of the published representation only, without its covariance and
# mean-position blocks or the learned projection. Proxy numbers are PROVISIONAL.
# Members, either way, as the producer (figure5_celltype_embedding.py --members rich): typed and sided neurons with
# >= 10 kept detections whose own soma NP-DCV density (the R loader's banc_soma_np_dcv_density, on the soma
# vintage the threshold was fitted on) exceeds the BANC NP-DCV cut (`banc`) in data/thresholds/peptidergic_threshold.json,
# restricted to the drawn types; type vector = unweighted member mean.
#
# Out: data/derived/connectivity/clust_robust_repertoire{_proxy}.csv   one row per alternative partition
#      data/derived/clust_robust_repertoire{_proxy}_stats.txt
# Run:  Rscript R/analysis/cluster_robustness_repertoire.R [--bank path.parquet]

suppressMessages({ library(dplyr); library(arrow); library(igraph) })
stopifnot(requireNamespace("RANN", quietly = TRUE), requireNamespace("uwot", quietly = TRUE))
args <- commandArgs(trailingOnly = TRUE)
BANK <- if (length(i <- which(args == "--bank"))) args[i + 1] else NA_character_
PROXY <- is.na(BANK)
OUT <- paste0("data/derived/connectivity/clust_robust_repertoire", if (PROXY) "_proxy" else "")
K_NN <- 15L; SEED <- 42L

# ---- partition comparison (same definitions as cluster_robustness_connectivity.R) ---------------------
source("R/startup/cluster_utils.R")   # ch2(), ari(), pair_keep()
max_n <- function(lab, flag) max(table(lab[flag]))                                   # flagged types in their largest cluster
# do the motor and the neuroendocrine majorities land in DIFFERENT communities (as published)?
apart <- function(lab, m, n) names(which.max(table(lab[m]))) != names(which.max(table(lab[n])))

# ---- the published partition and the type flags --------------------------------------------------------
emb <- read.csv("data/derived/dcv_appearance/celltype_embedding.csv", colClasses = c(cell_type = "character"))
idt <- read.csv("data/derived/dcv_appearance/cluster_identity_types.csv", colClasses = "character")
stopifnot(setequal(emb$cell_type, idt$cell_type), nrow(idt) == nrow(emb))
idt <- idt[match(emb$cell_type, idt$cell_type), ]
stopifnot(all(as.integer(idt$community) == emb$h_community))
ref <- as.character(emb$h_community)
is_motor <- idt$motor == "True"; is_ne <- idt$neuroendocrine == "True"
N_COMM <- length(unique(ref))
PUB_LINE <- sprintf("published: %d types, %d communities; motor %d of %d in one, neuroendocrine %d of %d in one",
                    nrow(emb), N_COMM, max_n(ref, is_motor), sum(is_motor), max_n(ref, is_ne), sum(is_ne))
message(PUB_LINE)

# ---- members and vectors --------------------------------------------------------------------------------
thj <- jsonlite::fromJSON("data/thresholds/peptidergic_threshold.json")
THR <- as.numeric(thj$banc)
# NP-DCV rule: the json `banc` cut is fitted on soma NP-DCV density, so members are cut on the loader's
# banc_soma_np_dcv_density (soma DCV density x NP share, R/startup/np_dcv_density.R), as the producer's
# paper_soma_density_by_id(). Guard both the metric and the soma vintage: either mismatch puts members on the wrong scale.
if (!identical(thj$density_metric, "soma_np_dcv_density"))
  stop("cluster_robustness_repertoire: data/thresholds/peptidergic_threshold.json density_metric is '", if (is.null(thj$density_metric)) "<absent>" else thj$density_metric,
       "', not 'soma_np_dcv_density' -- the cut predates the NP-DCV switch; rerun R/process/compute_threshold.R.")
if (!exists("banc.dcv.all")) suppressMessages(source("R/startup/load_light.R"))
if (!grepl(banc.dcv.name, thj$soma_dcv_score, fixed = TRUE))
  stop("cluster_robustness_repertoire: the loader read ", banc.dcv.name, " but the threshold was fitted on ",
       thj$soma_dcv_score, " -- members would be cut on the wrong scale.")
if (!"banc_soma_np_dcv_density" %in% names(banc.dcv.all))
  stop("cluster_robustness_repertoire: banc.dcv.all has no banc_soma_np_dcv_density (R/startup/np_dcv_density.R).")
ann <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather", col_select = c("nucleus_id", "cell_type", "side"))
stopifnot(is.character(ann$nucleus_id))
ann <- ann %>% filter(!is.na(nucleus_id), grepl("^[0-9]+$", nucleus_id), side %in% c("left", "right"), !is.na(cell_type)) %>%
  distinct(nucleus_id, .keep_all = TRUE)
den <- banc.dcv.all %>% transmute(nucleus_id = as.character(banc_id), den = banc_soma_np_dcv_density) %>%
  filter(!is.na(nucleus_id), grepl("^[0-9]+$", nucleus_id), !is.na(den)) %>%
  group_by(nucleus_id) %>% summarise(den = max(den), .groups = "drop")

if (PROXY) {
  disp <- read.csv("data/derived/dcv_appearance/class_display_order.csv")
  keep_disp <- sort(disp$display_id[disp$non_np == "False"])
  stopifnot(identical(keep_disp, 0:9))
  comp <- read.csv("data/derived/dcv_appearance/banc_kind15_composition.csv.gz", colClasses = c(nucleus_id = "character"))
  kc <- paste0("k", keep_disp)
  V <- as.matrix(comp[, kc]); rownames(V) <- comp$nucleus_id
  V <- V[rowSums(V) >= 10, , drop = FALSE]                         # the producer's --min-det 10, after the drop
  V <- log10(1 + V)
  VEC_NOTE <- "PROXY: log10(1+count) over the 10 NP kinds (class-count block only; no covariance/mean blocks, no learned projection)"
} else {
  b <- arrow::read_parquet(BANK, as_data_frame = FALSE)
  b$nucleus_id <- b$nucleus_id$cast(arrow::utf8())
  b <- as.data.frame(b)
  V <- as.matrix(b[, setdiff(names(b), "nucleus_id")]); rownames(V) <- b$nucleus_id
  VEC_NOTE <- paste("BANK:", BANK)
}
mem <- data.frame(nucleus_id = rownames(V)) %>% inner_join(ann, by = "nucleus_id") %>% inner_join(den, by = "nucleus_id") %>%
  filter(den > THR, cell_type %in% emb$cell_type)
TM <- rowsum(V[mem$nucleus_id, , drop = FALSE], mem$cell_type)
nm <- rowsum(rep(1, nrow(mem)), mem$cell_type)
stopifnot(identical(rownames(TM), rownames(nm)))
TM <- TM / nm[, 1]
miss <- setdiff(emb$cell_type, rownames(TM))
message(sprintf("%s\nmembers: %d neurons; types with vectors %d of %d (missing %d)",
                VEC_NOTE, nrow(mem), nrow(TM), nrow(emb), length(miss)))
ix <- match(rownames(TM), emb$cell_type)                            # score on the types that have vectors
R  <- ref[ix]; MO <- is_motor[ix]; NE <- is_ne[ix]

# ---- clustering helpers ---------------------------------------------------------------------------------
# Undirected k-NN graph on the rows of M (rows unit-normalised first when cosine = TRUE).
# Seeded Leiden (modularity) membership at resolution res.
# knn_graph() and leiden() are in R/startup/cluster_utils.R; this script scores labels as text
leiden_chr <- function(g, res) as.character(leiden(g, res, seed = SEED))

rows <- list()
# Append one scored partition to `rows` and print a summary line.
score <- function(family, space, setting, lab, ref_lab, mo, ne, base = NULL) {
  rows[[length(rows) + 1L]] <<- data.frame(
    vectors = if (family == "layout2d_published") "published_layout" else if (PROXY) "proxy" else "bank",
    family = family, space = space, setting = setting, n_types = length(lab), n_clusters = length(unique(lab)),
    ari_vs_published = ari(ref_lab, lab), pairs_kept_vs_published = pair_keep(ref_lab, lab),
    ari_vs_same_vectors_baseline = if (is.null(base)) NA_real_ else ari(base, lab),
    motor_in_top = max_n(lab, mo), motor_n = sum(mo), ne_in_top = max_n(lab, ne), ne_n = sum(ne),
    motor_ne_apart = apart(lab, mo, ne), stringsAsFactors = FALSE)
  r <- tail(rows, 1)[[1]]
  message(sprintf("  %-20s %-18s K=%3d ARI(pub) %.3f ARI(base) %s motor %d/%d NE %d/%d apart %s", family, setting,
                  r$n_clusters, r$ari_vs_published, ifelse(is.na(r$ari_vs_same_vectors_baseline), "  -  ",
                  sprintf("%.3f", r$ari_vs_same_vectors_baseline)), r$motor_in_top, r$motor_n, r$ne_in_top, r$ne_n, r$motor_ne_apart))
}
score("published", "full", "leiden_res1_cosine15", ref, ref, is_motor, is_ne)

# (0) the published 2-D layout itself, every drawn type
g_lay <- knn_graph(as.matrix(emb[, c("hx", "hy")]), cosine = FALSE)
for (r in c(0.25, 0.5, 1, 2)) score("layout2d_published", "umap2d", sprintf("leiden_res%g", r), leiden_chr(g_lay, r), ref, is_motor, is_ne)

# (1) the published method on these vectors
base <- leiden_chr(knn_graph(TM, cosine = TRUE), 1.0)
score("full_space_cosine", "full", "leiden_res1 (published method)", base, R, MO, NE, base)
for (r in c(0.5, 0.7, 1.5)) score("full_space_cosine", "full", sprintf("leiden_res%g", r), leiden_chr(knn_graph(TM), r), R, MO, NE, base)

# (2) PCA space
pc <- stats::prcomp(TM, center = TRUE, scale. = FALSE)
npc <- which(cumsum(pc$sdev^2) / sum(pc$sdev^2) >= 0.90)[1]
g_pc <- knn_graph(pc$x[, seq_len(npc), drop = FALSE], cosine = FALSE)
for (r in c(0.25, 0.5, 0.75, 1, 1.5, 2)) score("pca_leiden", sprintf("pc%d", npc), sprintf("leiden_res%g", r), leiden_chr(g_pc, r), R, MO, NE, base)

# (3) UMAP sweep then Leiden in 2-D
grid <- data.frame(nn = c(15L, 5L, 30L, 50L, 15L, 15L), md = c(0.2, 0.2, 0.2, 0.2, 0.0, 0.5))
for (i in seq_len(nrow(grid))) {
  set.seed(SEED)
  um <- uwot::umap(TM, metric = "cosine", n_neighbors = grid$nn[i], min_dist = grid$md[i], n_components = 2)
  g2 <- knn_graph(um, cosine = FALSE)
  for (r in c(0.25, 0.5, 1)) score("umap_sweep_leiden", "umap2d", sprintf("nn%d_md%g_res%g", grid$nn[i], grid$md[i], r),
                                   leiden_chr(g2, r), R, MO, NE, base)
}

tab <- dplyr::bind_rows(rows)
tab$note <- VEC_NOTE
utils::write.csv(tab, paste0(OUT, ".csv"), row.names = FALSE)
f2 <- function(x) sprintf("%.2f", x)
lay <- tab[tab$family == "layout2d_published", ]; alt <- tab[!tab$family %in% c("published", "layout2d_published"), ]
lines <- c(
  "Robustness of the Figure 2k vesicle-repertoire communities to the clustering method (review 2026-10-19)",
  paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste("vectors:", VEC_NOTE),
  sprintf("members: %d neurons above the DCV-rich threshold %g (%s); types with vectors %d of %d", nrow(mem), THR, banc.dcv.name, nrow(TM), nrow(emb)),
  paste("published: Leiden res 1.0 on a 15-NN cosine graph of the FULL type vectors (not the 2-D UMAP);", sub("^published: ", "", PUB_LINE)),
  sprintf("published 2-D layout, Leiden: ARI vs published %s", paste(sprintf("%s=%s (K=%d)", lay$setting, f2(lay$ari_vs_published), lay$n_clusters), collapse = "; ")),
  sprintf("alternatives on these vectors: ARI vs published %s-%s; ARI vs same-vector baseline %s-%s; motor/NE majorities apart in %d of %d",
          f2(min(alt$ari_vs_published)), f2(max(alt$ari_vs_published)), f2(min(alt$ari_vs_same_vectors_baseline, na.rm = TRUE)),
          f2(max(alt$ari_vs_same_vectors_baseline, na.rm = TRUE)), sum(alt$motor_ne_apart), nrow(alt)),
  sprintf("motor in top community: %d-%d of %d; NE in top community: %d-%d of %d",
          min(alt$motor_in_top), max(alt$motor_in_top), alt$motor_n[1], min(alt$ne_in_top), max(alt$ne_in_top), alt$ne_n[1]),
  "source: R/analysis/cluster_robustness_repertoire.R")
writeLines(lines, paste0(OUT, "_stats.txt"))
message(paste(lines, collapse = "\n"))
