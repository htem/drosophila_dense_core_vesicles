# Rows of the CNN map's reproducibility. Read from the JSON sidecars O2 script fig2_step2t/{axis,repro,cluster,discrim}_2t.py leave in figures/figure_2/links/. Sourced by numbers.R.
add_cnn_axis_rows <- function(df) {
  L <- "figures/figure_2/links/"
  rd <- function(n) { f <- paste0(L, n); if (!file.exists(f)) { warning("numbers_cnn_axis.R: ", f, " ABSENT -- its rows NOT written.", call. = FALSE); return(NULL) }; jsonlite::fromJSON(f, simplifyVector = TRUE) }
  f2 <- function(x) sprintf("%.2f", x); g2 <- function(x) trimws(formatC(signif(x, 2), format = "fg", digits = 2)); pct <- function(x) paste0(g2(100 * x), "%")
  add <- function(nm, v, d) df <<- add_row(df, nm, v, "auto", d)
  A <- rd("cell_dcv_cnn_axis_read.json")
  if (!is.null(A)) {
    for (ds in c("banc", "fafb")) {
      R <- A$reads[[ds]]; G <- R$groups; M <- R$metrics; DS <- toupper(ds)
      add(sprintf("fig2_axis1_lr_r_%s", ds), f2(R$lr_corr[1]), sprintf("Top shared axis: correlation between left and right copies of held-out cell types, %s. Results.", DS))
      # sign: higher = larger DCV, from the fit as panels_fig2_cnn.py sets AXIS_SIGN (the canonical axis has no sign of its own; it flipped on the final rows)
      sg <- if (A$reads$banc$metrics$diameter$a1 > 0) 1 else -1
      for (m in c("diameter", "darkness", "rim", "contrast", "soma_dcv_density")) add(sprintf("fig2_axis1_rho_%s_%s", m, ds), f2(sg * M[[m]]$a1), sprintf("Spearman of the top shared axis with the cell type's %s, held-out cell types, %s. Results.", m, DS))
      # the row quoted is the 32-d cosine (not UMAP distance); the null is drawn from held-out cell types, so "_all" rows also hold training cell types and the "_heldout" rows are the clean read. BANC's motor types include the nerve cord, FAFB's are brain only: no comparison between datasets.
      for (g in c("motor_all", "motor_heldout", "nsc_annotated_all", "nsc_annotated_heldout", "vc_other_all", "vc_other_heldout")) {
        if (is.null(G[[g]]$cosine)) next
        add(sprintf("fig2_group_%s_n_%s", g, ds), G[[g]]$n, sprintf("Cell types in group %s, by annotation, %s. Results.", g, DS))
        add(sprintf("fig2_group_%s_ratio_%s", g, ds), f2(G[[g]]$cosine$ratio), sprintf("Group %s: mean pairwise cosine distance in the 32-d CNN space over that of random held-out cell types, %s. %s. Results.", g, DS, if (grepl("_all", g)) "The group includes training cell types." else "Held-out cell types only."))
        add(sprintf("fig2_group_%s_p_%s", g, ds), g2(G[[g]]$cosine$p), sprintf("P of fig2_group_%s_ratio_%s, 10,000 draws. Results.", g, ds))
        add(sprintf("fig2_group_%s_map_p_%s", g, ds), g2(G[[g]]$map$p), sprintf("The same test on cell-type map distance, %s, for the record.", DS))
      }
      for (m in c("motor", "nsc_annotated", "vc_other", "held_out")) add(sprintf("fig2_axis1_median_%s_%s", m, ds), sprintf("%+.1f", sg * R$axis1_group_median[[m]]), sprintf("Median position of %s on the top shared axis (training-type standard deviations), %s. Results.", m, DS))
      R_ <- rd("cell_dcv_cnn_repro_read.json")
      if (!is.null(R_)) {
        add(sprintf("fig2_cluster_seed_ari_lo_%s", ds), f2(min(unlist(R_[[ds]]$seed_ari_unfiltered))), sprintf("Held-out cell-type clusters: lowest adjusted Rand between CNN seeds, %s.", DS))
        add(sprintf("fig2_cluster_seed_ari_hi_%s", ds), f2(max(unlist(R_[[ds]]$seed_ari_unfiltered))), sprintf("Held-out cell-type clusters: highest adjusted Rand between CNN seeds, %s.", DS))
        add(sprintf("fig2_cluster_lr_ari_%s", ds), f2(R_[[ds]]$lr$unfiltered$ari), sprintf("Held-out cell-type clusters: adjusted Rand between left and right copies clustered apart (repro_2t.py), %s.", DS))
      }
      s2 <- function(x) formatC(signif(x, 2), format = "fg", digits = 2, flag = "#")
      X <- rd(sprintf("cell_dcv_cnn_discrim_read_%s.json", ds))
      if (!is.null(X)) {
        for (k in c("top1", "top10", "chance_top1", "chance_top10")) add(sprintf("fig2_discrim_%s_%s", k, ds), pct(X$test[[k]]), sprintf("Discriminability, held-out cell types among themselves: %s, %s. Results.", k, DS))
        add(sprintf("fig2_discrim_types_%s", ds), X$test$n_types, sprintf("Held-out cell types in the discriminability read, %s.", DS))
      }
    }
  }
  sb <- paste0(L, "cell_dcv_cnn_dcv_umap_fafb_stats.txt")
  if (file.exists(sb)) { m_ <- regmatches(paste(readLines(sb), collapse = " "), regexec("bags ([0-9,]+) of 16", paste(readLines(sb), collapse = " ")))[[1]]; if (length(m_) == 2) add("cnn_bags_fafb", m_[2], "Bags of 16 DCVs, FAFB.") }
  Pr <- rd("cell_dcv_cnn_proto_read.json")
  if (!is.null(Pr)) { add("proto_ari_lo_banc", f2(min(Pr$ari_seed_pairs)), "Prototype model, K = 8: lowest adjusted Rand between seeds, held-out neurons. Results; Methods.");  }
  lb <- paste0(L, "cell_dcv_celltype_profile_banc.labs.tsv")
  if (file.exists(lb)) {     # the page's count, the pool of the whole-cell metrics table; the row read an older type table and gave 204
    m_ <- regmatches(paste(readLines(lb), collapse = " "), regexec("motor neurons \\(([0-9]+) types\\)", paste(readLines(lb), collapse = " ")))[[1]]
    if (length(m_) == 2) add("celltypes_motor_n_banc", m_[2], "Motor cell types pooled in the cell-type matrix.")
  }
  df
}
