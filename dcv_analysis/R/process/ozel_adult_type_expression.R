#!/usr/bin/env Rscript
########################################################################
####  Per-cell-type peptide/machinery expression from Ozel's ADULT  ####
####  optic-lobe Seurat object                                      ####
########################################################################
# For seven optic cell types: per gene, % of cells detecting it (det_pct) and mean cp10k, for
# neuropeptides, peptide machinery and the RpL32 housekeeping gene. Feeds the optic-lobe
# supplement (panels_optic_dcv_supplement.R).
# Input: <singlecell_root>/ozel_lab/Adult.rds (3.8 GB). Output: data/derived/optic_lobe/
#   ozel_adult_type_expression.csv (only with write = TRUE; by default it compares group sizes
#   with the committed CSV). Validated 2026-10-05: all seven group sizes reproduce exactly.
# Two connectome types are split into subtypes by Ozel and are merged OVER CELLS (never by
# averaging the subtypes' percentages): Pm09 <- Pm3a + Pm3b, Tm9 <- Tm9d + Tm9v. An atlas name
# that does not appear is usually a split type, not a missing one.
#   source("R/startup/startup.R"); source("R/process/ozel_adult_type_expression.R")
#   ozel_adult_type_expression()                 # compare against the committed CSV
#   ozel_adult_type_expression(write = TRUE)
suppressMessages({ library(dplyr) })

OZEL_OUT <- "data/derived/optic_lobe/ozel_adult_type_expression.csv"

# Connectome cell type -> Ozel atlas name(s).
OZEL_TYPE_MAP <- list(
  T1   = "T1",
  C2   = "C2",
  C3   = "C3",
  L4   = "L4",
  L5   = "L5",
  Tm9  = c("Tm9d", "Tm9v"),      # Ozel splits Tm9; the connectome carries one type
  Pm09 = c("Pm3a", "Pm3b")       # and Pm3; `Pm09` is the Matsliah name for it
)

OZEL_NP   <- c("AstA", "AstC", "CCHa1", "CCHa2", "Capa", "Crz", "Dh31", "Dh44", "ITP", "Lk",
               "Mip", "NPF", "Nplp1", "Pdf", "Proc", "Tk", "sNPF")
OZEL_MACH <- c("CrebA", "Pal2", "Phm", "amon", "dimm", "svr")

# Housekeeping denominator for the bar plots (ASB, 2026-10-05). RpL32 (rp49) is the fly standard
# and the most stable candidate across the mapped types (CV 0.103 vs 0.156-0.245 for the others).
# Dividing by it puts Ozel (adult cp10k) and the developmental atlas on one dimensionless scale.
OZEL_HK <- "RpL32"
OZEL_HK_ALT <- c("RpL32", "rp49", "RpS17", "Act5C", "Gapdh1", "alphaTub84B")

#' Path to Adult.rds, resolved from `singlecell_root` (data/private/paths.csv).
.ozel_adult_path <- function() {
  root <- tryCatch(dcv_path("singlecell_root"), error = function(e) NULL)
  if (is.null(root) || !nzchar(root))
    stop("ozel adult: `singlecell_root` is not set. Per-machine paths live in ",
         "data/private/paths.csv (gitignored; see paths.example.csv), NEVER in a script.")
  p <- file.path(root, "ozel_lab", "Adult.rds")
  if (!file.exists(p))
    stop("ozel adult: ", p, " is absent. ASB pointed at this directory on 2026-10-04 and it ",
         "holds exactly one file, Adult.rds (3.8 GB).")
  p
}

# Build the table; `obj` can pass an already-loaded Seurat object. Writes only if `write`.
ozel_adult_type_expression <- function(write = FALSE, obj = NULL) {
  if (is.null(obj)) {
    p <- .ozel_adult_path()
    message("ozel adult: reading ", p, " (3.8 GB -- this is slow and memory-hungry)")
    obj <- readRDS(p)
  }

  # Find the cell-type column (the one containing most atlas names); a wrong guess would silently
  # give zero cells per type.
  md <- tryCatch(obj@meta.data, error = function(e) NULL)
  if (is.null(md)) stop("ozel adult: the object has no @meta.data -- is it a Seurat object?")
  want <- unique(unlist(OZEL_TYPE_MAP))
  hits <- vapply(names(md), function(cc)
    sum(want %in% unique(as.character(md[[cc]]))), integer(1))
  if (max(hits) == 0L)
    stop("ozel adult: NO column of @meta.data contains any of ",
         paste(want, collapse = ", "), ". Columns present: ",
         paste(names(md), collapse = ", "))
  ct_col <- names(md)[which.max(hits)]
  message(sprintf("ozel adult: cell types read from `%s` (%d of %d atlas names present)",
                  ct_col, max(hits), length(want)))
  missing <- setdiff(want, unique(as.character(md[[ct_col]])))
  if (length(missing))
    warning("ozel adult: these atlas type names are ABSENT from `", ct_col, "`: ",
            paste(missing, collapse = ", "), ". A name that does not appear is usually a type ",
            "that is SPLIT, not one that is missing -- check the object's own levels before ",
            "dropping it, which is the error this script's header records being made twice.",
            call. = FALSE)

  # cp10k: library-size normalised counts per 10,000. det_pct: % of the (pooled) cells with a
  # non-zero count. Gene membership is tested against the COUNTS matrix's own rownames: the
  # default assay (`integrated`) has a different, smaller feature set.
  assays <- tryCatch(names(obj@assays), error = function(e) character(0))
  message("ozel adult: assays present -- ", paste(assays, collapse = ", "),
          "; default = ", tryCatch(Seurat::DefaultAssay(obj), error = function(e) "?"))
  rna <- intersect(c("RNA", "SCT", "originalexp"), assays)
  cnt <- NULL
  for (a in c(rna, assays)) {
    cnt <- tryCatch(SeuratObject::LayerData(obj, assay = a, layer = "counts"),
                    error = function(e) tryCatch(Seurat::GetAssayData(obj, assay = a,
                                                                     slot = "counts"),
                                                 error = function(e2) NULL))
    if (!is.null(cnt) && nrow(cnt)) {
      message("ozel adult: counts from assay `", a, "` (", nrow(cnt), " features x ", ncol(cnt),
              " cells)")
      break
    }
  }
  if (is.null(cnt) || !nrow(cnt))
    stop("ozel adult: no assay yielded a counts layer. Assays: ", paste(assays, collapse = ", "))
  lib <- Matrix::colSums(cnt)

  # The housekeeping gene is written as its own row; the ratio is taken downstream.
  # Every symbol goes through the project gene-symbol rule (resolve_gene_symbols: exact, then a
  # unique case-insensitive match; rescues, ambiguities and absences are named).
  .hkres <- resolve_gene_symbols(OZEL_HK_ALT, rownames(cnt), context = "Ozel adult, housekeeping")
  hk <- names(.hkres)[!is.na(.hkres)]
  if (!length(hk))
    stop("ozel adult: NONE of ", paste(OZEL_HK_ALT, collapse = ", "), " is in the object, so the ",
         "bar plots have no denominator. Check the symbol spelling against rownames(obj) before ",
         "falling back to an unnormalised panel.")
  if (!identical(hk[1], OZEL_HK))
    warning("ozel adult: ", OZEL_HK, " is absent; falling back to ", hk[1], " as the housekeeping ",
            "denominator. The panel's y axis must then say so -- it is NOT rp49.", call. = FALSE)
  message("ozel adult: housekeeping denominator = ", hk[1])
  genes <- c(OZEL_NP, OZEL_MACH, hk[1])
  # Unresolved symbols are DROPPED rather than written as zero (the resolver names them): a zero
  # row would read as 'measured and absent', which is a different claim.
  .gres <- resolve_gene_symbols(genes, rownames(cnt), context = "Ozel adult")
  present <- names(.gres)[!is.na(.gres)]
  present_sym <- unname(.gres[present])

  rows <- lapply(names(OZEL_TYPE_MAP), function(ct) {
    keys <- OZEL_TYPE_MAP[[ct]]
    sel <- as.character(md[[ct_col]]) %in% keys
    n <- sum(sel)
    if (!n) {
      warning("ozel adult: no cells for ", ct, " (", paste(keys, collapse = "+"),
              ") -- it is NOT written, rather than written as zero.", call. = FALSE)
      return(NULL)
    }
    sub <- cnt[present_sym, sel, drop = FALSE]
    l   <- lib[sel]
    data.frame(cell_type = ct,
               atlas_type = paste(keys, collapse = "+"),
               n_cells = n,
               gene = present,
               det_pct = 100 * Matrix::rowSums(sub > 0) / n,
               # mean over cells of count / lib * 1e4, as one sparse matrix-vector product
               # (transposing a dgCMatrix and dividing drops the Matrix class).
               cp10k = as.numeric(sub %*% (1 / l)) / n * 1e4,
               kind = ifelse(present %in% OZEL_MACH, "machinery",
                             ifelse(present %in% OZEL_HK_ALT, "housekeeping", "neuropeptide")),
               stringsAsFactors = FALSE, row.names = NULL)
  })
  out <- dplyr::bind_rows(rows)
  message(sprintf("ozel adult: %d rows, %d types, %d genes",
                  nrow(out), dplyr::n_distinct(out$cell_type), dplyr::n_distinct(out$gene)))

  # Vintage test: compare per-type cell counts with the committed CSV before trusting values.
  if (file.exists(OZEL_OUT)) {
    old <- utils::read.csv(OZEL_OUT, stringsAsFactors = FALSE)
    cmp <- dplyr::full_join(
      dplyr::distinct(out, cell_type, n_cells),
      dplyr::rename(dplyr::distinct(old, cell_type, n_cells), n_committed = n_cells),
      by = "cell_type")
    print(cmp)
    bad <- cmp[is.na(cmp$n_cells) | is.na(cmp$n_committed) | cmp$n_cells != cmp$n_committed, ]
    if (nrow(bad))
      warning("ozel adult: ", nrow(bad), " type(s) differ in CELL COUNT from the committed CSV. ",
              "The committed numbers then belong to a subset of the object that this recipe does ",
              "not reproduce -- say so; do NOT tune towards them.", call. = FALSE)
    else message("ozel adult: group sizes MATCH the committed CSV -- the vintage holds.")
  }

  if (write) {
    utils::write.csv(out, OZEL_OUT, row.names = FALSE)
    message("wrote ", OZEL_OUT, " (", nrow(out), " rows)")
    message("REMEMBER: a tracked figure input needs a data/PROVENANCE.tsv row in the SAME commit, ",
            "or check_provenance.py (stage 0) fails for everyone.")
  } else message("compare only -- pass write = TRUE to overwrite ", OZEL_OUT)
  invisible(out)
}
