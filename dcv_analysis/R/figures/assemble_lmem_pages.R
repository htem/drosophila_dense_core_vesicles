# Pages for the LM-EM matches, kept separate from assemble_manuscript.R; uses that file's helpers.
#
# Figure S4: (A) FAFB, (B) BANC neuropeptide cell types with LM images.
#   Figure S14: the 11 MANC MNad types, skeleton + soma EM field.
#
#   Rscript -e 'source("R/startup/load_light.R"); source("R/figures/assemble_manuscript.R");
#               source("R/figures/panels_lmem_galleries.R"); build_lmem_galleries();
#               source("R/figures/assemble_lmem_pages.R"); figure_2_supplement_lmem(); figure_4_supplement_mnad()'
#
# Built by build_paper.sh stage 5 ("5-lmem"). Inputs: the curated
# pages in data/external/meet_galleries/ -> python/em_panels/extract_lm_images.py -> data/derived/lm_images/ -> R/figures/panels_lmem_galleries.R.

figure_2_supplement_lmem <- function() {
  .seq_reset()
  A <- panel("lmem_np_gallery_fafb", dir = "figure_1", slot_in = PAGE_W / 2,
             text = "FAFB: neuropeptidergic cell types matched to light microscopy, with their neuropeptidergic DCVs.")
  B <- panel("lmem_np_gallery_banc", dir = "figure_1", slot_in = PAGE_W / 2,
             text = "BANC: the same, for cell types in the nerve cord.")
  design <- "\nAAAAAABBBBBB\n"
  hs <- rows_in(row_h(c("lmem_np_gallery_fafb", "lmem_np_gallery_banc"), c(6, 6) / 12))
  plots <- list(A, B)
  .check_design(design, length(plots), "figure_2_supplement_lmem", heights = hs)
  fig <- Reduce(`+`, plots) + plot_layout(design = design, heights = hs) + .annot()
  .check_composition(fig, design, "figure_2_supplement_lmem")
  .save(.tags(fig), "2_supplement_lmem", PAGE_W, sum(hs), file = "supplement-4", parent = 2,   # S4; stored beside Figure 2
        title = "Neuropeptidergic cell types matched between light microscopy and connectomes",
        lead = paste("Each row is one neuropeptide: the cell types matched to it, drawn on the neuropil, and the",
                     "light-microscopy image they were matched to. Matches by M. Zandawala's lab",
                     "(driver lines, recorded as transgenic evidence, confidence 3, in the ground truth), except the BANC",
                     "CCHa1 row: a CCHa1-M nerve cord image (Deng et al. 2019) that we match to AN05B100, and the FAFB AstA and AstC rows, which match",
                     "Pm05 and Pm09 (AstA) and MLt5 (AstC) to optic-lobe images from the same study. Neurons are",
                     "drawn in gray from their meshes, with their whole-cell DCV detections on top (a uniform subsample,",
                     "at most 7,551 per row). Only NP-DCVs, the DCVs the triage network calls neuropeptidergic, are drawn (Methods). Where a row has two types, the first is dark gray with amber DCVs and the second light",
                     "gray with blue DCVs; a dot before each type name gives its DCV color. (A) FAFB, brain. (B) BANC: the nerve cord",
                     "alone, or brain and nerve cord where a neuron reaches the brain. One scale per column (scale bar, 100 \u00b5m).",
                     "DCV-rich cell types are named in bold. Circles: one EM section through the cell body of one neuron of the",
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
        title = "Putative abdominal leucokinin (ABLK) neuroendocrine neurons matched to light microscopy, and DCV-rich motor neuron types",
        lead = paste("(A) The 11 MNad types matched by M. Zandawala's lab. Left of each tile, the BANC neurons matched to that",
                     "type by their MANC, male CNS or BANC cell type (BANC meshes in dark gray on the posterior nerve cord neuropil, metathoracic and abdominal",
                     "neuromeres; processes that run further anterior leave the frame; scale bar, 100 um; n, BANC neurons;",
                     "types with no BANC counterpart are marked). Right, a circular MANC EM field 10 um across through one",
                     "cell body (scale bar, 2 um). Bottom right: the abdominal neuromeres in Lk > GFP flies (green), neuropil",
                     "(blue); scale bar, 50 um. (B) BANC meshes of DCV-rich motor cell types whose effector is the pharynx,",
                     "neck or wing, the body parts labeled by the Proctolin-T2A-LexA driver (types",
                     "named in bold; one color per body part). The three tiles share one scale (scale bar, 100 um), each",
                     "centered on its neurons; pharynx and neck, front view; wing, nerve cord view, where processes that run",
                     "further laterally leave the frame.",
                     "These types are DCV-rich; they are not shown to express proctolin."))
}
