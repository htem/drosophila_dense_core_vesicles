# =============================================================================
# Spider (Hylyphantes graminicola, Jin et al. 2023) brain detection rates for the nine rule genes, at a common depth.
#
# Writes:  data/derived/single_cell/spider_detection_rates.csv (9 rows: species, gene, pct, n_cells; n_cells 14,486 at the committed
#          vintage). Reader: R/figures/panels_crossspecies_rule.R (panel crossspecies_rule_consistency, figure S4).
# Inputs:
#   1. figshare article 22303228, file 42310044 Supplmentary_Data_1_19.xlsx (public; md5 23ad3d37bde6aee3aa3f950c4a3f11e7),
#      sheet 1: the authors' gene annotation. Downloaded to a temporary directory if --xlsx is not given.
#      Gene ids: the 1:1 reciprocal best hit to the fly (`fruit_fly_RBHS`, column 15) for Nplp1, amon, Pal1, 7B2, svr,
#      Phm, dimm and CrebA; Proc has no RBHS, so it is the authors' own proctolin gene from their `neuropeptide`
#      column (column 21).
#   2. <singlecell_root>/GSE241696_Jin_et_al_2023/Jin_etal2023_Spider_scRNA_Seurat.harmony.rds.gz, the authors'
#      Seurat object (30,877 cells x 19,195 genes; double-gzipped). NOT PUBLIC: GEO GSE241696 holds only per-sample
#      10x matrices and figshare 22303228 only the QC script (7.singlecellQC_and_cluster.R). Override with --seurat.
# Method:  nUMI = column sums of the RNA counts; keep cells with nUMI >= 2,817; each gene's counts are binomially
#          thinned to 2,817 UMI (p = 2817 / nUMI, set.seed(300 + i) for the i-th gene in the order below); pct = percent
#          of kept cells with >= 1 count.
# Run:     Rscript R/process/spider_detection_rates.R [--seurat PATH] [--xlsx PATH] [--write]
#          Compares with the committed file; overwrites it only with --write (or writes it if absent).
# Vintage: logic from the session cells that wrote the committed file (claude-science frame 3679e900, idx 7029-7041,
#          2026-09-30; written to review/ then moved to data/derived/). STATUS 2026-11-19: PARTIAL. The gene-id
#          derivation from the public xlsx was re-run and gives the session's nine ids; the thinning step was NOT re-run
#          (the Seurat object is an online-only Dropbox placeholder on the laptop and is not public).
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag) { i <- match(flag, args); if (is.na(i)) NA_character_ else args[i + 1] }
do_write <- "--write" %in% args

repo <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", ".."))
out_file <- file.path(repo, "data/derived/single_cell/spider_detection_rates.csv")
TARGET <- 2817
RULE_GENES <- c("Nplp1", "amon", "Pal1", "7B2", "svr", "Phm", "dimm", "CrebA", "Proc")
XLSX_URL <- "https://ndownloader.figshare.com/files/42310044"
XLSX_MD5 <- "23ad3d37bde6aee3aa3f950c4a3f11e7"

# --- private path lookup (data/private/paths.csv), as dcv_path() does -------------------------------------------
path_key <- function(key) {
  env <- Sys.getenv(paste0("DCV_", toupper(key)))
  if (nzchar(env)) return(env)
  cfg <- file.path(repo, "data/private/paths.csv")
  if (file.exists(cfg)) { p <- read.csv(cfg, stringsAsFactors = FALSE); if (key %in% p$key) return(p$path[p$key == key][1]) }
  stop("no path for ", key, ": set $DCV_", toupper(key), " or add it to data/private/paths.csv")
}

# --- 1. gene ids from the authors' annotation -------------------------------------------------------------------
xlsx <- arg_value("--xlsx")
if (is.na(xlsx)) {
  xlsx <- file.path(tempdir(), "Supplmentary_Data_1_19.xlsx")
  if (!file.exists(xlsx)) download.file(XLSX_URL, xlsx, mode = "wb", quiet = TRUE)
}
md5 <- unname(tools::md5sum(xlsx))
if (md5 != XLSX_MD5) warning("figshare xlsx md5 is ", md5, ", expected ", XLSX_MD5, ": the annotation may have changed")
annot <- readxl::read_excel(xlsx, sheet = 1, col_names = FALSE, skip = 2, col_types = "text", .name_repair = "minimal")
annot <- annot[!is.na(annot[[1]]), ]
blank <- c("", "0", "NA", "None", "nan", "-")
clean <- function(x) { x <- trimws(ifelse(is.na(x), "", x)); x }
gene_map <- data.frame(spider = clean(annot[[1]]), rbhs = clean(annot[[15]]), np = clean(annot[[21]]),
                       stringsAsFactors = FALSE)
cat(sprintf("annotation rows %d (session: 19,124)\n", nrow(gene_map)))
spider_id <- character()
for (g in setdiff(RULE_GENES, "Proc")) {
  hit <- gene_map$spider[gene_map$rbhs == g]
  if (length(hit) != 1) stop(g, ": expected one RBHS spider gene, found ", length(hit))
  spider_id[g] <- hit
}
proc <- gene_map$spider[grepl("proctolin", gene_map$np, ignore.case = TRUE) & !grepl("receptor", gene_map$np, ignore.case = TRUE)]
if (length(proc) != 1) stop("Proc: expected one authors' proctolin gene, found ", length(proc), ": ", paste(proc, collapse = ", "))
spider_id["Proc"] <- proc
spider_id <- spider_id[RULE_GENES]
SESSION_IDS <- c(Nplp1 = "evm.TU.CTG-813.23", amon = "evm.TU.CTG-783.15-evm.TU.CTG-783.10", Pal1 = "evm.TU.CTG-1495.11",
                 `7B2` = "evm.TU.CTG-937.22", svr = "evm.TU.CTG-1031.27", Phm = "evm.TU.CTG-467.18",
                 dimm = "evm.TU.CTG-280.12", CrebA = "evm.TU.CTG-607.2", Proc = "evm.TU.CTG-453.33")
id_match <- identical(unname(spider_id), unname(SESSION_IDS[RULE_GENES]))
cat("gene ids:", paste(names(spider_id), spider_id, sep = "=", collapse = "  "), "\n")
cat("gene ids identical to the session's:", id_match, "\n")
if (!id_match) warning("gene ids differ from the session's; the rates will not reproduce the committed file")

# --- 2. counts from the authors' Seurat object ------------------------------------------------------------------
seurat_gz <- arg_value("--seurat")
if (is.na(seurat_gz)) seurat_gz <- file.path(path_key("singlecell_root"), "GSE241696_Jin_et_al_2023",
                                             "Jin_etal2023_Spider_scRNA_Seurat.harmony.rds.gz")
if (!file.exists(seurat_gz) || file.size(seurat_gz) == 0) {
  warning("STOPPED before thinning: no usable Seurat object at ", seurat_gz,
          " (0 bytes means an online-only Dropbox placeholder). The object is not public; pass --seurat PATH.")
  quit(save = "no", status = 0)
}
inner_rds <- tempfile(fileext = ".rds")
# the file is gzip inside gzip: strip the outer layer, readRDS handles the inner one
status <- system2("sh", c("-c", shQuote(sprintf("gzip -dc '%s' > '%s'", seurat_gz, inner_rds))))
if (status != 0) stop("gzip -dc failed on ", seurat_gz)
suppressMessages({ library(Seurat); library(Matrix) })
obj <- readRDS(inner_rds); unlink(inner_rds)
counts <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                   error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
cat(sprintf("Seurat counts: %d genes x %d cells (session: 19,195 x 30,877)\n", nrow(counts), ncol(counts)))
nUMI <- Matrix::colSums(counts)
rm(obj); invisible(gc())
missing_rows <- setdiff(spider_id, rownames(counts))
if (length(missing_rows)) stop("gene ids absent from the counts: ", paste(missing_rows, collapse = ", "))

# --- 3. thin to the common depth, one seeded draw per gene ------------------------------------------------------
keep <- which(nUMI >= TARGET)
p <- pmin(TARGET / nUMI[keep], 1)
rates <- data.frame()
for (i in seq_along(RULE_GENES)) {
  g <- RULE_GENES[i]
  set.seed(300 + i)
  v <- as.numeric(counts[spider_id[[g]], keep])
  detected <- rbinom(length(v), size = as.integer(v), prob = p) > 0
  rates <- rbind(rates, data.frame(species = "Hylyphantes graminicola", gene = g, pct = 100 * mean(detected),
                                   n_cells = length(keep)))
}
print(rates, row.names = FALSE, digits = 6)

# --- 4. compare with the committed file -------------------------------------------------------------------------
if (file.exists(out_file)) {
  old <- read.csv(out_file, stringsAsFactors = FALSE)
  same_shape <- identical(old$gene, rates$gene) && all(old$n_cells == rates$n_cells)
  max_diff <- if (same_shape) max(abs(old$pct - rates$pct)) else NA
  cat(sprintf("committed n_cells %s, rebuilt %d; max |diff| pct %s\n", paste(unique(old$n_cells), collapse = ","),
              length(keep), format(max_diff)))
  if (do_write) { write.csv(rates, out_file, row.names = FALSE); cat("overwrote", out_file, "\n") }
  else cat("not written (pass --write to overwrite the committed file)\n")
} else {
  write.csv(rates, out_file, row.names = FALSE); cat("wrote", out_file, "\n")
}
