# syn_label_swc.R -- pre_label of a synapse table from the split skeletons under DCV_CONNECTOMES, in place of the label column of the
# published synapse table (which was computed on the published splits). Rule: the Label of the nearest skeleton node (after
# DCV_TWIG_PRUNE_UM), the rule every DCV label in this project follows. On when env DCV_SYN_LABEL = "swc"; unset = unchanged.
#   s: data.table(pre, x, y, z nm, pre_label, ...). A neuron without a readable split skeleton gets label "no_skeleton" (counted).
source("R/startup/swc_prune.R")
SYN_LABEL_NAMES <- c("2" = "axon", "3" = "dendrite", "4" = "linker", "7" = "primary_neurite")
syn_label_swc_on <- function(ds) identical(Sys.getenv("DCV_SYN_LABEL", ""), "swc") && ds == "banc"   # FAFB's skeletons are the published ones
syn_label_from_swc <- function(s, swc_dir, fmt = "%s_split.swc", cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")), log = NULL) {
  ids <- unique(s$pre); ix <- split(seq_len(nrow(s)), s$pre)
  one <- function(id) {
    f <- file.path(swc_dir, sprintf(fmt, id)); i <- ix[[id]]
    if (!file.exists(f)) return(list(i = i, l = rep("no_skeleton", length(i)), d = NA_real_))
    l <- readLines(f, warn = FALSE); l <- l[!grepl("^\\s*#", l) & nzchar(trimws(l))]
    w <- data.table::fread(text = l, header = FALSE)[, 1:7]
    data.table::setnames(w, c("node", "lab", "x", "y", "z", "r", "par")); w <- swc_prune_table(w)
    k <- nabor::knn(as.matrix(w[, c("x", "y", "z"), with = FALSE]), as.matrix(s[i, c("x", "y", "z"), with = FALSE]), k = 1)
    v <- unname(SYN_LABEL_NAMES[as.character(w$lab[k$nn.idx[, 1]])]); v[is.na(v)] <- "unknown"
    list(i = i, l = v, d = stats::median(k$nn.dists[, 1]))
  }
  r <- parallel::mclapply(ids, one, mc.cores = max(1L, cores), mc.preschedule = FALSE)
  bad <- vapply(r, function(x) inherits(x, "try-error") || is.null(x$l), logical(1))
  if (any(bad)) stop("syn_label_from_swc: ", sum(bad), " neurons failed, e.g. ", ids[which(bad)[1]], ": ", r[[which(bad)[1]]][1])
  new <- character(nrow(s)); for (x in r) new[x$i] <- x$l
  old <- s$pre_label; old[is.na(old)] <- "NA"
  nos <- vapply(r, function(x) is.na(x$d), logical(1))
  message(sprintf("syn labels from %s: %d neurons (%d without a skeleton), %s rows; agreement with the published label %.1f%%; median snap %.0f nm",
                  swc_dir, length(ids), sum(nos), format(nrow(s), big.mark = ","), 100 * mean(new == old), stats::median(unlist(lapply(r, `[[`, "d")), na.rm = TRUE)))
  tab <- as.data.frame(table(published = old, new = new), stringsAsFactors = FALSE)
  if (!is.null(log)) utils::write.csv(tab[tab$Freq > 0, ], log, row.names = FALSE)
  new
}
