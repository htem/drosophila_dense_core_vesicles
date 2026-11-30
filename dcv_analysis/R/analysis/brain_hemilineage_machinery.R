# Per-hemilineage peptide-processing MACHINERY expression for the brain, from Clowney
# GSE298900, so brain hemilineages can be co-plotted on figure 3(b) (ASB, 2026-08-28).
# Figure 3(b)'s x is the geometric mean of amon, svr and Cadps (panels_cachero_validation.R);
# the existing gse298900_hemilineage_np_expression.csv has peptides only.
# Units: `mean_*` is the mean of the Seurat `data` layer (log1p normalised) over a hemilineage's
# cells -- the same quantity as Cachero's cachero_hemilineage_metrics.csv. An atlas on another
# normalisation does not belong on the same axis.
# The 906 MB object is read ONCE; everything needed goes to a small tracked CSV.
#
#   Rscript R/analysis/brain_hemilineage_machinery.R
# Writes: data/derived/single_cell/gse298900_hemilineage_machinery.csv

suppressMessages({ library(Seurat); library(Matrix); library(dplyr); library(readr) })

source("R/startup/load_light.R")   # dcv_path(); this script is run standalone
RDS <- file.path(dcv_path("singlecell_root"), "GSE298900_elkahlah_2026_et_al",
                  "GSE298900_Final_integrated.rds")
OUT <- "data/derived/single_cell/gse298900_hemilineage_machinery.csv"
# The three the panel's composite uses, plus the rest of the known machinery so a later question
# does not need this 906 MB load again.
GENES <- c("amon", "svr", "Cadps", "Phm", "Pal1", "Pal2", "7B2", "IA-2", "dimm", "CrebA")
MIN_CELLS <- 20     # a hemilineage mean below this is noise, and the panel plots per-hemilineage

if (!file.exists(RDS)) stop("brain_hemilineage_machinery: ", RDS, " ABSENT (GEO GSE298900).")
if (file.exists(OUT)) {
  message("exists: ", OUT, " -- delete it to rebuild"); quit(save = "no")
}

message("Loading ", RDS, " (906 MB) -- once ...")
obj <- readRDS(RDS)
md <- obj@meta.data
message("  ", ncol(obj), " cells; metadata columns: ", paste(head(colnames(md), 25), collapse = ", "))
hcol <- intersect(c("Hemilineage", "hemilineage"), colnames(md))[1]
if (is.na(hcol)) stop("no Hemilineage column in the object's metadata")

dat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
# The project gene-symbol rule (exact, then a unique case-insensitive match); the resolver names
# every rescue, ambiguity and absence. `found` keeps OUR spelling; `found_sym` is the atlas row.
.gres <- resolve_gene_symbols(GENES, rownames(dat), context = "Elkahlah GSE298900 brain hemilineages")
found <- names(.gres)[!is.na(.gres)]
found_sym <- unname(.gres[found])
if (!all(c("amon", "svr", "Cadps") %in% found))
  stop("brain_hemilineage_machinery: the panel's three composite genes are not all present (",
       paste(setdiff(c("amon", "svr", "Cadps"), found), collapse = ", "),
       ") -- the brain arm cannot be put on figure 3(b)'s axis.")

h <- as.character(md[[hcol]])
keep <- !is.na(h) & nzchar(h) & !h %in% c("NA", "unknown", "Unknown")
tab <- table(h[keep])
hs <- names(tab)[tab >= MIN_CELLS]
message("  ", length(hs), " hemilineages with >= ", MIN_CELLS, " cells (of ", length(tab), ")")

sub <- dat[found_sym, , drop = FALSE]
rownames(sub) <- found
res <- do.call(rbind, lapply(hs, function(x) {
  i <- which(keep & h == x)
  m <- Matrix::rowMeans(sub[, i, drop = FALSE])
  f <- Matrix::rowMeans(sub[, i, drop = FALSE] > 0)
  out <- as.data.frame(c(list(hemilineage = x, n_cells = length(i)),
                         setNames(as.list(m), paste0("mean_", found)),
                         setNames(as.list(f), paste0("frac_", found))))
  out
}))
# Median sequencing depth per hemilineage, so the panel can partial it out (as for the nerve cord).
if ("nCount_RNA" %in% colnames(md))
  res$med_nUMI <- vapply(res$hemilineage,
                         function(x) stats::median(md$nCount_RNA[keep & h == x]), numeric(1))

readr::write_csv(res, OUT)
message("wrote ", OUT, " (", nrow(res), " hemilineages x ", length(found), " genes)")
message("  mean_amon  ", paste(signif(range(res$mean_amon), 3), collapse = " .. "))
message("  mean_svr   ", paste(signif(range(res$mean_svr), 3), collapse = " .. "))
message("  mean_Cadps ", paste(signif(range(res$mean_Cadps), 3), collapse = " .. "))
