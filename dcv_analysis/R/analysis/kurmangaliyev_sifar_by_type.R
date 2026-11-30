#!/usr/bin/env Rscript
########################################################################
#### Producer: data/derived/optic_lobe/kurmangaliyev_sifar_by_type.csv      ####
########################################################################
# SIFa-receptor (SIFaR) expression per optic-lobe cell type from Kurmangaliyev et al. 2020 V1.1a
# (type x time x replicate pseudobulk; the atlas is PUPAL, 24-96 h APF, so the adult-nearest value
# is 96 h APF and that is the column figure S12 uses). type2 is mapped to the connectome name
# through cell_types_V1.1a.tsv's Schlegel_type, the FAFB cell_type vocabulary.
#
# The expression table is 357 MB gzipped, so the one gene is pulled with a gzcat | awk pipe
# rather than read whole.
#
# Inputs : <singlecell_root>/kurmangaliyev_2020_et_al_V1.1a/{expr_V1.1a.tsv.gz, cell_types_V1.1a.tsv}
# Output : data/derived/optic_lobe/kurmangaliyev_sifar_by_type.csv
#   Rscript R/analysis/kurmangaliyev_sifar_by_type.R
########################################################################
suppressMessages({ library(dplyr); library(readr) })
source("R/startup/load_light.R")
src  <- file.path(dcv_path("singlecell_root"), "kurmangaliyev_2020_et_al_V1.1a")
expr <- file.path(src, "expr_V1.1a.tsv.gz"); types <- file.path(src, "cell_types_V1.1a.tsv")
stopifnot(file.exists(expr), file.exists(types), file.size(expr) > 1e6)
# Pull every case variant of the symbol, then apply the project gene-symbol rule
# (resolve_gene_symbols: exact first, a case-insensitive match only when unique, logged loudly).
con <- pipe(sprintf("gzcat '%s' | awk -F'\\t' 'NR==1 || tolower($9)==\"sifar\"'", expr))
d <- read_tsv(con, show_col_types = FALSE)
.sym <- resolve_gene_symbols("SIFaR", unique(d$gene), context = "Kurmangaliyev V1.1a expr")
if (is.na(.sym[["SIFaR"]])) stop("SIFaR did not resolve to one gene in ", expr)
d <- d[d$gene == .sym[["SIFaR"]], , drop = FALSE]
stopifnot(nrow(d) > 1000)
ann <- read_tsv(types, show_col_types = FALSE)
out <- d |> group_by(type2, class1) |>
  summarise(n_cells_max = max(n), sifar_expr_mean = mean(expr),
            sifar_expr_96h = mean(expr[time == "96h"]), n_rep_96h = sum(time == "96h"), .groups = "drop") |>
  left_join(ann |> select(type2, Schlegel_type, Nern_type, Matsliah_type), by = "type2") |>
  mutate(cell_type = ifelse(is.na(Schlegel_type) | Schlegel_type == "", NA, Schlegel_type)) |>
  arrange(desc(sifar_expr_96h))
message(sprintf("%d type2 values, %d with a connectome name; SIFaR 96 h APF: median %.3f, max %.3f (%s)",
                nrow(out), sum(!is.na(out$cell_type)), median(out$sifar_expr_96h, na.rm = TRUE),
                max(out$sifar_expr_96h, na.rm = TRUE), out$type2[1]))
write_csv(out, "data/derived/optic_lobe/kurmangaliyev_sifar_by_type.csv")
message("wrote data/derived/optic_lobe/kurmangaliyev_sifar_by_type.csv")
