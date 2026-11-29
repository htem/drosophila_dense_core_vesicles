# Pages for M. Zandawala's LM-EM matches, kept OUT of assemble_manuscript.R so that
# other sessions' edits there do not collide with these while the pages are WIP. Uses that file's helpers.
#
#   Figure S4 (S3 until the 2026-11-28 renumber; S2b until 2026-10-24): (a) FAFB, (b) BANC neuropeptide cell types with LM images.
#   Figure S14 (S16 until the 2026-11-10 renumber): the 11 MANC MNad types, skeleton + soma EM field.
#
#   Rscript -e 'source("R/startup/load_light.R"); source("R/figures/assemble_manuscript.R");
#               source("R/figures/panels_lmem_galleries.R"); build_lmem_galleries();
#               source("R/figures/assemble_lmem_pages.R"); figure_1_supplement_lmem(); figure_4_supplement_mnad()'
#
# Built by build_paper.sh stage 5 ("5-lmem"). Inputs: Meet's final
# pages in data/external/meet_galleries/ -> python/em_panels/extract_lm_images.py -> data/derived/lm_images/ -> R/figures/panels_lmem_galleries.R.

figure_1_supplement_lmem <- function() {
  .seq_reset()
  A <- panel("lmem_np_gallery_fafb", dir = "figure_1", slot_in = PAGE_W / 2,
             text = "FAFB: neuropeptidergic cell types matched to light microscopy, with their neuropeptidergic DCVs.")
  B <- panel("lmem_np_gallery_banc", dir = "figure_1", slot_in = PAGE_W / 2,
             text = "BANC: the same, for cell types in the nerve cord.")
  design <- "\nAAAAAABBBBBB\n"
  hs <- rows_in(row_h(c("lmem_np_gallery_fafb", "lmem_np_gallery_banc"), c(6, 6) / 12))
  plots <- list(A, B)
  .check_design(design, length(plots), "figure_1_supplement_lmem", heights = hs)
  fig <- Reduce(`+`, plots) + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_1_supplement_lmem")
  .save(.tags(fig), "1_supplement_lmem", PAGE_W, sum(hs), file = "supplement-4",   # S4 (was S3; S2 freed for the triage supplement, 2026-11-28)
        title = "Neuropeptidergic cell types matched between light microscopy and the connectomes",
        lead = paste("Each row is one neuropeptide: the cell types matched to it, drawn on the neuropil, and the",
                     "light-microscopy image they were matched to. Matches by M. Zandawala's lab",
                     "(driver lines, recorded as transgenic evidence, confidence 3, in the ground truth), except the BANC",
                     "CCHa1 row: a CCHa1-M nerve-cord image (Deng et al. 2019) that we match to AN05B100. Neurons are",
                     "drawn in gray from their meshes, with their whole-cell DCV detections on top (a uniform subsample,",
                     "at most 7,551 per row). Only detections in neuropeptidergic classes are drawn (Methods). Where a row has two types, the first is dark gray with amber DCVs and the second light",
                     "gray with blue DCVs; a dot before each type name gives its DCV color. (a) FAFB, brain. (b) BANC: the nerve cord",
                     "alone, or brain and nerve cord where a neuron reaches the brain. One scale per column (scale bar, 100 \u00b5m).",
                     "DCV-rich cell types are named in bold. Circles: one EM section through the soma of one neuron of the",
                     "row's first cell type, with that neuron's neuropeptidergic DCVs in amber (scale bar, 500 nm).",
                     "Light-microscopy images: GFP (green) driven in each peptide's cells, neuropil (blue) where shown;",
                     "scale bars, 50 \u00b5m."))
}

figure_4_supplement_mnad <- function() {
  .seq_reset()
  A <- panel("lmem_mnad_gallery_manc", dir = "figure_4", slot_in = PAGE_W,
             text = "MNad types: BANC meshes on the nerve cord and one MANC soma EM field.")
  B <- panel("cell_dcv_proctolin_motor_meshes_banc", dir = "figure_4", slot_in = PAGE_W,
             text = "BANC meshes of DCV-rich motor types of the pharynx, neck and wing.")
  design <- "\nAAAAAAAAAAAA\nBBBBBBBBBBBB\n"
  hs <- rows_in(c(row_h("lmem_mnad_gallery_manc", 1), row_h("cell_dcv_proctolin_motor_meshes_banc", 1)))
  plots <- list(A, B)
  .check_design(design, length(plots), "figure_4_supplement_mnad", heights = hs)
  fig <- Reduce(`+`, plots) + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_4_supplement_mnad")
  .save(.tags(fig), "4_supplement_mnad", PAGE_W, sum(hs), file = "supplement-14",
        title = "Abdominal motor neuron types matched to light microscopy",
        lead = paste("(a) The 11 MNad types matched by M. Zandawala's lab. Left of each tile, the BANC neurons given that",
                     "type name by MANC or the male CNS (BANC meshes in dark gray on the posterior nerve-cord neuropil, metathoracic and abdominal",
                     "neuromeres; processes that run further anterior leave the frame; scale bar, 100 um; n, BANC neurons;",
                     "types with no BANC counterpart are marked). Right, a circular MANC EM field 10 um across through one",
                     "soma (scale bar, 2 um). Bottom right: the abdominal neuromeres in Lk > GFP flies (green), neuropil",
                     "(blue); scale bar, 50 um. (b) BANC meshes of DCV-rich motor cell types whose effector is the pharynx,",
                     "neck or wing, the body parts labeled by the Proctolin-T2A-LexA driver (n, neurons per tile; types",
                     "named in bold; one color per body part). The three tiles share one scale (scale bar, 100 um), each",
                     "centered on its neurons; pharynx and neck, front view; wing, nerve-cord view, where processes that run",
                     "further laterally leave the frame.",
                     "These types are DCV-rich; they are not shown to express proctolin."))
}
