# RECOVERED 2026-11-14 for release provenance.
# Produces: data/derived/single_cell/ant_detection_rates.csv. Run from the repo root: Rscript R/process/ant_detection_rates.R
# Source: the Claude Science artifact store, artifact 023438b1-dc15-49d1-b4bc-d77522b38f87 version 27668e41-74c0-4216-af35-ec770791f3c6, which is
# BYTE-IDENTICAL (md5) to the committed data/derived/single_cell/ant_detection_rates.csv. The code below is that artifact's extracted lineage
# (producing session frame 3679e900-6c4d-41b5-8444-cdb909807b78, kernel env "dcv"), copied verbatim: it is the code that ran, not a rewrite.
# The atlas path is read with dcv_path("singlecell_root") and the output goes to data/derived/; the computation is the
# artifact's.
# Input (public): Li et al. 2022 ant brain Seurat object Mpha.rds, figshare 16616353 file 33881081
# (md5 a1f14945a19c66e752deb0cdef4d829f), listed in data/sources/single_cell_sources.csv;
# `python3 python/fetch/fetch_single_cell_atlases.py --execute` puts it in <singlecell_root>/Ant_bee_single_cell_RNA/.
# Needs ~13 GB RAM to load the 6.6 GB object.
#
library(Seurat)
library(Matrix)
source("R/startup/gcs_functions.R")   # dcv_path(): per-machine paths from data/private/paths.csv

SCDIR <- dcv_path("singlecell_root")

a <- readRDS(file.path(SCDIR, "Ant_bee_single_cell_RNA", "Mpha.rds"))
ctA <- Seurat::GetAssayData(a, assay = "RNA", layer = "counts")
totA <- Matrix::colSums(ctA)
TARGET <- 2817
keepA <- which(totA >= TARGET)

ant2 <- list(amon="amon", Pal1="Pal1", Pal2="Pal2", `7B2`="7B2", svr="svr", Phm="Phm",
             Nplp1="Nplp1", dimm="dimm", CrebA="CrebA", repo="repo", fne="fne")
SEEDS2 <- setNames(seq_len(length(ant2)) + 100, names(ant2))
dA <- function(g) { set.seed(SEEDS2[[g]])
  raw <- as.integer(as.numeric(ctA[ant2[[g]], keepA]))
  rbinom(length(raw), size = raw, prob = pmin(TARGET/totA[keepA], 1)) > 0 }
DD <- lapply(names(ant2), dA); names(DD) <- names(ant2)
tri <- (as.integer(DD$amon) + as.integer(DD$Pal2) + as.integer(DD[["7B2"]])) >= 2

out <- data.frame(species="Monomorium pharaonis", gene=c(names(DD),"trio_ge2"),
                  pct=c(vapply(DD, function(v) 100*mean(v), 0.0), 100*mean(tri)),
                  n_cells=length(keepA), row.names=NULL)
write.csv(out, "data/derived/single_cell/ant_detection_rates.csv", row.names=FALSE)
