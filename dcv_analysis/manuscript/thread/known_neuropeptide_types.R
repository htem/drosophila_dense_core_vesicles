source("R/startup/np_symbols.R")
r <- read.delim("data/derived/supplemental_information/si2_gallery_neurons.tsv", colClasses = "character")
k <- r[!is.na(r$peptides) & nzchar(r$peptides), ]
k$order <- match(k$cell_type, r$cell_type)
k$label <- vapply(k$peptides, function(p) paste(sort(unique(np_symbol(trimws(unlist(strsplit(p, "[,;]")))))), collapse = ", "), "")
k$stem <- gsub("[^A-Za-z0-9]+", "_", k$cell_type)
write.table(k[, c("cell_type", "stem", "order", "density", "pct", "count", "super_class", "peptides", "label")],
            commandArgs(TRUE)[1], sep = "\t", quote = FALSE, row.names = FALSE)
