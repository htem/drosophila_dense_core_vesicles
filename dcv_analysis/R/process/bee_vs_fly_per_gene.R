# RECOVERED 2026-11-14 for release provenance.
# Produces: data/derived/single_cell/bee_vs_fly_per_gene.csv. Run from the repo root: Rscript R/process/bee_vs_fly_per_gene.R
# Source: the Claude Science artifact store, artifact 00e59089-3b76-41a1-a30a-c9a188ade40b version b05d168c-df82-434e-a4e3-5287d9403265, which is
# BYTE-IDENTICAL (md5) to the committed data/derived/single_cell/bee_vs_fly_per_gene.csv. The code below is that artifact's extracted lineage
# (producing session frame 3679e900-6c4d-41b5-8444-cdb909807b78, kernel env "dcv"), copied verbatim: it is the code that ran, not a rewrite.
# Not re-runnable from a public checkout: its bee gene-id map, handoff/insect_rule_gene_ids.json, is a gitignored session
# intermediate (an NCBI Gene search) that was not kept.
# The atlas path is read with dcv_path("singlecell_root") and the output goes to data/derived/; the computation is the
# artifact's.
# Inputs: (public) Li et al. 2022 honeybee brain Seurat object Amel.rds, figshare 16616353 file 34314752
# (md5 524c8ff456ce48fb89bfb6686ea8024c), listed in data/sources/single_cell_sources.csv and fetched by
# `python3 python/fetch/fetch_single_cell_atlases.py --execute` into <singlecell_root>/Ant_bee_single_cell_RNA/;
# (not public) handoff/insect_rule_gene_ids.json, see above.
# The fly columns (optic, central brain, cord detection rates) are typed constants, as in the session.
#
library(Seurat)
library(Matrix)
library(jsonlite)
source("R/startup/gcs_functions.R")   # dcv_path(): per-machine paths from data/private/paths.csv

SCDIR <- dcv_path("singlecell_root")

o <- readRDS(file.path(SCDIR, "Ant_bee_single_cell_RNA", "Amel.rds"))

# Not a public file: a gitignored session intermediate (see header).
GI <- jsonlite::fromJSON("handoff/insect_rule_gene_ids.json", simplifyVector = FALSE)

map_species <- function(rn, sp) {
  out <- list()
  for (g in names(GI[[sp]])) {
    recs <- GI[[sp]][[g]]
    hits <- character(0)
    for (r in recs) {
      for (cand in c(r$symbol, r$loc)) if (nzchar(cand) && cand %in% rn) hits <- c(hits, cand)
    }
    out[[g]] <- unique(hits)
  }
  out
}
bee <- map_species(rownames(o), "Apis mellifera")

ct <- Seurat::GetAssayData(o, assay = "RNA", layer = "counts")
tot <- Matrix::colSums(ct)
TARGET <- 2817
keep <- which(tot >= TARGET)

SEEDS <- c(amon=11, Pal2=12, `7B2`=13, svr=14, Phm=15, Nplp1=16, dimm=17, repo=18)

det_seeded <- function(g) {
  if (!length(bee[[g]])) return(NA_real_)
  set.seed(SEEDS[[g]])
  m <- rep(FALSE, length(keep))
  for (f in bee[[g]]) {
    raw <- as.integer(as.numeric(ct[f, keep]))
    m <- m | (rbinom(length(raw), size = raw, prob = pmin(TARGET/tot[keep], 1)) > 0)
  }
  100*mean(m)
}

fly <- data.frame(
  gene  = c("amon","Pal2","7B2","svr","Phm","Nplp1"),
  optic = c(50.07, 50.04, 83.73, 26.29, 17.62, 14.42),
  brain = c(54.64, 46.58, 97.07, 52.77, 25.79, 29.69),
  cord  = c(15.66,  9.91, 44.33, 26.08,  8.74, 19.08))
fly$bee <- vapply(fly$gene, det_seeded, 0.0)
fly$vs_fly_brain <- round(fly$bee / fly$brain, 2)

write.csv(fly, "data/derived/single_cell/bee_vs_fly_per_gene.csv", row.names = FALSE)
