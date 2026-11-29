# =============================================================================
# Which VNC populations can RESPOND to descending SIFa? (ASB idea)
# -----------------------------------------------------------------------------
# SIFa (DNc01/02) are DESCENDING neurons, so their peptide reaches the nerve cord.
# The connectome cannot read receptor expression — but the Cachero VNC atlas can, and
# hemilineage is our shared key. So we can map SIFaR across VNC hemilineages and ask
# which populations are equipped to respond.
#
# Two panels, each its own asset, so each can be lettered and reviewed alone:
#   sifar_vnc_receptor_map_banc        supplement-7(d): the receptor field. Every VNC
#                                      hemilineage is 11-40% SIFaR+; 15B (octopaminergic) tops.
#   sifar_vnc_receptor_vs_wiring_banc  supplement-7(e): receptor field vs synaptic field.
#                                      DNc01/02 make few synapses on labeled VNC neurons (about
#                                      one per partner; counts from the table), so the receptor
#                                      field vastly exceeds the wiring — volume transmission
#                                      in one contrast. Read the wiring as an upper bound,
#                                      not a graded null: at ~1 synapse per partner the test
#                                      could not have detected a graded relationship.
#
# No plot of SIFaR% against the hemilineage's OWN soma-DCV density: a near-zero Spearman over
# 34 aggregated points is weak evidence of orthogonality, and no outcome of that correlation
# would surprise a fly neurobiologist. The underlying columns go to
# data/derived/sifa/sifar_vnc_hemilineage.csv for anyone who wants them.
#
# DNc01/02 ARE in BANC, though not in the loaded `banc.dcv`, whose loader whitelists 18 of the
# raw meta's 77 columns and keeps only DCV-scored neurons. In the raw GCS meta all four
# DNc01/02 neurons are present and carry the correct `fafb_cell_type`, recoverable via
# `fafb_match`. That is what lets the connectivity test (panel e) run at all.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_sifar_vnc.R"); build_sifar_vnc()
# =============================================================================
source("R/startup/load_light.R")
suppressMessages({ library(ggplot2); library(dplyr); library(readr); library(ggrepel) })

build_sifar_vnc <- function() {
  # Figure S12, written by figure_3_supplement_sifa. The assets live in figures/figure_3/links/, beside the page that draws them.
  # supplement supports; the exploratory note and data tables stay in figure_sifa/.
  outdir <- "figures/figure_3/links"; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  sp <- dcv_ext("cachero_et_al_2026", "cachero_sifar_by_hemilineage.csv")
  ip <- dcv_ext("cachero_et_al_2026", "cachero_hemilineage_identity_markers.csv")
  if (!file.exists(sp)) {
    warning("panels_sifar_vnc: ", sp, " ABSENT -- supplement-8 (d,e) NOT built. THE TABLE HAS ",
            "NO PRODUCER IN THIS TREE (checked 2026-09-22: `find . -iname '*sifar*'` returns ",
            "only python/single_cell/optic_lobe_sifar.py, this file and six data CSVs). This warning named ",
            "R/analysis/cachero_sifar_vnc.py (not in this repo), which does not exist and never has. The table is ",
            "an external Dropbox file reached through dcv_ext(), so the detection rule behind ",
            "its pct_pos is unreadable -- settle that before drawing any second arm beside it.",
            call. = FALSE)
    return(invisible())
  }
  s <- readr::read_csv(sp, show_col_types = FALSE) %>% rename(hemilineage = h, sifar_pct = pct_pos)
  id <- if (file.exists(ip)) readr::read_csv(ip, show_col_types = FALSE) %>% rename(hemilineage = h) else NULL
  # the BANC DCV columns no longer feed a panel (see header) but stay in the exported table
  bd <- banc.dcv %>% filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0,
                            !is.na(hemilineage), !hemilineage %in% c("", "TBD", "NA")) %>%
    group_by(hemilineage) %>% summarise(banc_n = dplyr::n(), banc_med_dcv = median(banc_soma_dcv_density), .groups = "drop")
  m <- s %>% left_join(bd, by = "hemilineage")
  if (!is.null(id)) m <- m %>% left_join(id %>% dplyr::select(hemilineage, pct_dimm, pct_Tdc2, pct_octopamine), by = "hemilineage")
  m <- m %>% mutate(call = dplyr::case_when(hemilineage == "15B" ~ "aminergic (15B)",
                                            hemilineage == "27X" ~ "neurosecretory (27X)",
                                            TRUE ~ "other"))
  # Purpose-named palette keys, not `gaba` for 15B (an OCTOPAMINERGIC hemilineage would be drawn
  # in the colour that means GABA everywhere else) or `highlight` for 27X. `sifar_aminergic` carries octopamine's hue (semantically right, and
  # both calls are direct-labelled in bold so colour is never the sole encoding);
  # `neurosecretory` is the CSV's existing purpose key for that class.
  # The two calls keep their palette keys (ASB: not ink and gold-brown; "removed way too much color").
  ccol <- c(`aminergic (15B)`      = unname(paper.cols[["sifar_aminergic"]]),
            `neurosecretory (27X)` = unname(paper.cols[["neurosecretory"]]),
            other = unname(paper.cols[["structural_grey"]]))

  # The SIFaR map across VNC hemilineages (sifar_vnc_receptor_map_banc, old S13 d) was RETIRED
  # 2026-10-07 (ASB: "We can drop S13b,d"); its code is in the history before this date. The
  # receptor % per hemilineage it drew now reaches the page as the x axis of
  # panels_sifa.R::panel_sifa_axon_proximity_vnc().

  # --- (supplement-7e) the receptor field is far larger than the wiring ---
  cp <- "data/derived/sifa/sifar_vs_dnc_connectivity.csv"
  if (file.exists(cp)) {
    cn <- readr::read_csv(cp, show_col_types = FALSE) %>%
      mutate(call = dplyr::case_when(hemilineage == "15B" ~ "aminergic (15B)",
                                     hemilineage == "27X" ~ "neurosecretory (27X)", TRUE ~ "other"),
             syn_pct = 100 * syn_frac)
    # The subtitle's counts are read from this table, so the text cannot drift from it. The table
    # comes from R/analysis/sifa_dnc_vnc_connectivity.R on an earlier BANC annotation (see its
    # PROVENANCE row). It counts synapses onto neurons with a hemilineage label, so it is not the
    # neuron's whole nerve-cord output.
    n_synapses <- sum(cn$syn, na.rm = TRUE)
    n_partners <- sum(cn$n_partners, na.rm = TRUE)
    rc <- suppressWarnings(cor(cn$sifar_pct, cn$syn_pct, method = "spearman"))
    pc <- suppressWarnings(cor.test(cn$sifar_pct, cn$syn_pct, method = "spearman"))$p.value
    # SEEDED: this panel's labels CONTEND, and without a seed it does not reproduce.
    # Measured 2026-09-22 across two separate `Rscript` processes (SS622af):
    # `sifar_vnc_receptor_vs_wiring_banc` differs by 32,806 px, 1.46% of `_main`, all of it label
    # placement. `ggrepel` starts each label from a random jitter and consumes the RNG, so
    # identical code on identical data gives different bytes -- which inverts what
    # `check_page_manifests` is for: it hashes CONTENT precisely because an mtime can move
    # without a pixel moving, and an unseeded repel moves pixels without anything changing. The
    # page then reads stale on every rebuild and a real edit cannot be told from jitter.
    # THE SIBLING PANEL IN THIS FILE IS NOT SEEDED and must not be: `sifar_vnc_receptor_map_banc`
    # tested identical across processes, so seeding it would move its committed bytes -- and its
    # page with them -- to fix nothing. Jitter changes the OUTCOME only where labels crowd.
    # The seed goes immediately before the plot that consumes it, so an edit inserting another
    # RNG user between them cannot silently unfix this.
    set.seed(42)
    # HOUSE STYLE (2026-10-21): names at 6 pt (were 7, the axis-title size; review S13f), keys on two lines
    pC <- ggplot(cn, aes(syn_pct, sifar_pct)) + theme_house(legend = "inside") +
      geom_point(aes(colour = call), size = 2.4, alpha = 0.9) +
      house_labels(aes(label = hemilineage), max.overlaps = 12, min.segment.length = 0) +
      scale_colour_manual(values = ccol, name = NULL, guide = guide_house_keys(nrow = 2)) +
      labs(title = "Who can respond is not who is wired",
           subtitle = sprintf(paste0("DNc01/02 make %d synapses on labeled nerve-cord hemilineages\n",
                                     "(%d partners, ~%.1f each), yet every hemilineage is 11-40%% SIFaR+.\n",
                                     "No relation (Spearman %.2f, p = %.2f); 15B, the highest-SIFaR\n",
                                     "hemilineage, receives zero. Sparse wiring = upper bound, not a null."),
                              n_synapses, n_partners, n_synapses / n_partners, rc, pc),
           # one wording for the quantity on (e) and (f) (review S12 e,f)
           x = "% of DNc01/02 VNC synapses received", y = "cells expressing SIFaR (%)") +
      house_legend("inside", pos = c(0.98, 0.98))   # 662e: inside, top-right (empty corner)
    # half slot less the tag gutter; h_main 4.567 -> 3.4, (e)'s plot height, so the row's x axes align (review S13 e,f)
    save_panel(pC, "sifar_vnc_receptor_vs_wiring_banc", w = (PAGE_W / 2 - 8 / 72) / 0.625, h = 4.5, h_main = 3.4,
               fig = basename(dirname(outdir)), axis_one_line = TRUE)   # x title fits one line
  } else {
    warning("panels_sifar_vnc: ", cp, " ABSENT -- supplement-8(e) receptor-vs-wiring panel NOT ",
            "built; the page would silently lose the volume-transmission contrast. Regenerate ",
            "the DNc01/02 VNC connectivity table first.", call. = FALSE)
  }

  readr::write_csv(m %>% arrange(desc(sifar_pct)), "data/derived/sifa/sifar_vnc_hemilineage.csv")
  message("wrote sifar_vnc_receptor_map_banc",
          if (file.exists(cp)) " + sifar_vnc_receptor_vs_wiring_banc" else "")
  print(m %>% arrange(desc(sifar_pct)) %>% dplyr::select(hemilineage, n, sifar_pct, banc_med_dcv, pct_dimm, pct_octopamine) %>% head(8) %>% as.data.frame())
  invisible(m)
}


if (identical(environment(), globalenv()) && !interactive()) build_sifar_vnc()
