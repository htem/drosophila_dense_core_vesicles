# Allen et al. 2026 type-II central-complex object (GSE296540_typeII.rds) -> compact per-cell
# cache, for the central-complex single-cell supplement panels.
#
# Per-cell values are needed because "fraction of a type's cells expressing >= 1 neuropeptide"
# is a joint per-cell detection, and fold changes need the same log1p CP10k normalisation as the
# whole-brain background (allen_percell_expr_brain.csv.gz, from allen_brain_peptides.R).
# The 2.5 GB object is read ONCE here; python/single_cell/np_expression_vs_atlas.py builds the per-type
# tables from the cache. Do not add a second readRDS.
#
#   Rscript R/analysis/allen_typeII_percell.R
# Writes: <allen_root>/allen_typeII_percell_expr.csv.gz (one row per cell: meta + expr_<gene>)

suppressMessages({ library(Seurat); library(Matrix); library(dplyr); library(readr) })
source("R/startup/gcs_functions.R")   # dcv_ext()
source("R/startup/get_gene_panels.R")  # resolve_gene_symbols(): the project gene-symbol rule

out_dir   <- dcv_ext("allen_et_al_2026")
cache     <- file.path(out_dir, "allen_typeII_percell_expr.csv.gz")
rds_path  <- dcv_single_cell_file("allen_et_al_2026", "GSE296540_typeII.rds")  # absent: stops with whom to ask
if (file.exists(cache)) { message("cache exists: ", cache, " -- delete it to rebuild"); quit(save = "no") }

# Wanted genes, read from the project's own lists: the gene census, the gene families and the
# held-out discovery set (Burs/CCAP/Hug are the atlas symbols of burs/Ccap/hug).
census <- read_csv(file.path(out_dir, "allen_np_gene_census.csv"), show_col_types = FALSE)
fam    <- read_csv("data/derived/dcv_appearance/np_gene_families.csv", show_col_types = FALSE)
disc   <- read_csv("data/derived/dcv_appearance/np_gene_discovery_heldout.csv", show_col_types = FALSE)
wanted <- unique(c(census$gene, census$atlas_symbol, fam$gene, disc$gene,
                   "burs", "Ccap", "hug", "Burs", "CCAP", "Hug", "Fur1", "Fur2"))
wanted <- wanted[!is.na(wanted) & nzchar(wanted)]

message("Loading ", rds_path, " (2.5 GB) -- once ...")
obj <- readRDS(rds_path)
message(sprintf("  loaded: %d genes x %d cells", nrow(obj), ncol(obj)))
md <- obj@meta.data
message("  metadata columns: ", paste(colnames(md), collapse = ", "))
if (!"cell_type" %in% colnames(md)) stop("no `cell_type` column in the type-II object's metadata")
message("  cell_type levels: ", paste(head(sort(unique(as.character(md$cell_type))), 40), collapse = " | "))

layers <- SeuratObject::Layers(obj, assay = "RNA")
message("  RNA layers: ", paste(layers, collapse = ", "))
# Normalised layer, checked rather than assumed: expm1(colSums) should be ~1e4 if log1p CP10k.
dat <- SeuratObject::LayerData(obj, assay = "RNA", layer = if ("data" %in% layers) "data" else layers[1])
cs  <- Matrix::colSums(expm1(dat[, 1:50]))
message(sprintf("  expm1(colSums) over 50 cells: median %.0f (min %.0f, max %.0f)",
                median(cs), min(cs), max(cs)))
if (abs(log10(median(cs)) - 4) > 0.3)
  warning("normalised layer does NOT look like log1p CP10k (median expm1 colSum ", round(median(cs)),
          ") -- the whole-brain background cache is CP10k; fold changes would be off. Check.")
n_umi <- if ("nCount_RNA" %in% colnames(md)) md$nCount_RNA else Matrix::colSums(SeuratObject::LayerData(obj, assay = "RNA", layer = "counts"))

# The project gene-symbol rule (exact, then a unique case-insensitive match; ambiguous and absent
# genes are named). Columns keep the ATLAS symbol, so the two spellings in `wanted` collapse to one.
.res <- resolve_gene_symbols(wanted, rownames(dat), context = "Allen type-II object")
found <- unique(unname(.res[!is.na(.res)]))
message("  genes found: ", length(found), " atlas genes for ", sum(!is.na(.res)), " of ",
        length(wanted), " requested symbols")
ex <- as.matrix(Matrix::t(dat[found, , drop = FALSE]))
colnames(ex) <- paste0("expr_", found)
rm(obj, dat); invisible(gc())

out <- dplyr::bind_cols(
  tibble::tibble(cell_id = rownames(md), nUMI = n_umi,
                 cell_type = as.character(md$cell_type)),
  md %>% dplyr::select(-dplyr::any_of(c("cell_type", "nCount_RNA"))) %>%
    dplyr::select(where(~ !is.list(.x))) %>% tibble::as_tibble(),
  tibble::as_tibble(round(ex, 4)))
write_csv(out, cache)
message("wrote ", cache, " (", nrow(out), " cells x ", ncol(out), " cols)")
