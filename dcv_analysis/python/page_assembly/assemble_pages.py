#!/usr/bin/env python3
"""Figure 2 and its supplements S8-S10, assembled to ASB's flow (step 3 on continuous axes).

Replaces the retired O2 script figure5_assemble_v2.py's production page, figure5_supplement_assemble.py (S9),
figure5_supplement_peptides_assemble.py (now S10) and assemble_manuscript.R's figure_2_supplement_identity() (S8) and
figure_2_supplement_grid() (S10), which drew the retired kinds / vision-arm design.

  figure 2   (a, b) the metric classes of all whole-cell detections and their evidence, which calls NP by one rule;
             (c) the cell-type matrix; (d) the supervised F1 per neuropeptide; (e-g) the 4 nm vision model of primary-neurite and linker NP-DCVs.
  S8         the FAFB versions of (a, b) and of the bag map and exemplars (d, e), by the same code and settings
             + (g, h) the supervised CNN's neuropeptide sets and RNA-evidence test (from the old S10; ASB 2026-11-11)
  S9         the metric classes in detail, the DCV-level space, hand-feature reproducibility, and (k, l) the supervised CNN's
             similarity and breadth tests (old S10 b, c). S8-S10 became two pages on 2026-11-11 (ASB): S9k (types on the axes)
             and the S10a schematic dropped, the rest of S10 split between S8 and S9; O2 script fig2_step2m/assemble_s26.py now writes panels only

PANEL_SCALE CONTRACT (assemble_manuscript.R): every panel's trimmed ink is drawn at exactly 0.625 x its saved
size, top-left in its slot; a panel wider than its slot is shrunk and WARNS; a page over 9.0 in WARNS. Each page writes
<page>.pdf/.png (300 dpi), <page>.txt (draft legend from the panels' labs.tsv), <page>.manifest.json.
Run: /home/ab714/.conda/envs/dcvssl/bin/python python/page_assembly/assemble_pages.py [figure_2 figure_S8 ...]   (default: all)

LAYOUTS (ASB 2026-11-23): FIG2_LAYOUT=v2 (run_final.sh passes it) draws the per-DCV triage pages -- figure 2 (a) the measurement map by
triage call + the diameter per call, (b) held-out triage separation against the logistic baseline, (c) the test of the calls (the old
2b), (d) pooling, (e) the cell-type map, (f) metrics + embedding, (g) supervised F1; S8 the FAFB analogues of (a-e) and the supervised
sets / RNA panels and FAFB's supervised F1; S9 the triage separation (both datasets), the decile test, the triage calls within the metric classes, the DCV-level controls and the shared-neuropeptide panels (re-cut ASB 2026-11-26). FIG2_LAYOUT=v1 (the default, so build_paper.sh
and run_chain.sh --phase2 keep drawing the current pages until the triage panels exist) draws the metric-class pages (PAGES_V1) unchanged. The saved width each producer must use is listed beside PAGES_V2.
"""
from __future__ import annotations
import datetime, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "python"))
from common import page_tools                                                     # noqa: E402
from common.page_tools import read_labs, imread_panel, write_page_manifest       # noqa: E402
from common.plot_style import use_house_style                                    # noqa: E402
use_house_style()

F2 = os.path.join(REPO, "figures", "figure_2")
L = os.path.join(F2, "links")
PAGE_W, PAGE_H = 6.85, 9.0
LEFT, TOP, BOTTOM = 0.030, 0.988, 0.012
HGAP, WGAP = 0.10, 0.055
PANEL_SCALE = 0.625
# the map + EM asset and the size densities share the first row of figure 2 and of S8
# (a) frac = (its drawn width + the half gap the slot gives up) / usable; the density's frac holds its saved slot, up to the page's right edge
FRAC_A_BANC, FRAC_A_FAFB = 0.76, 0.76
# the matrix (4.78 in drawn) and the F1 panel (1.58 in), with the letter of (d) in the gap between
FRAC_C, FRAC_D = 0.7600, 0.2737
# Read by zooming the PDF: drawn at their native pixels there. Their labels are small, and the 300 dpi the rest of the page is resampled to would blur them.
NATIVE_IN_PDF = {"cell_dcv_celltype_profile_banc_sp", "cell_dcv_peptide_cnn_s26_f1_banc", "cell_dcv_peptide_cnn_s26_f1_fafb"}

# A STACK entry has a list of (letter, stem) in place of the stem: its panels are drawn one above the other in that slot
# (VGAP apart), each at PANEL_SCALE and lettered; the first item of the tuple is ignored.
VGAP = 0.08
# rows of (letter, asset stem, slot fraction of the usable width). A letter with a suffix ("a_right") is an unlettered part of panel (a):
# it draws no tag of its own, so later letters do not shift, and its legend line reads "(a, right)".
PAGES_V1 = {
    "figure_2": dict(
        title="Figure 2. Which dense core vesicles are neuropeptidergic, and how their appearance follows cell type.",
        lead=("(a, b) The metric classes of every whole-cell DCV of BANC brain and nerve-cord cell types, the EM they contain, where each "
              "DCV-rich cell type sits, the size of the DCVs in each class, and the evidence that calls each class neuropeptidergic (NP) or not, by one rule. "
              "(c) Each labeled cell type's DCVs, as a network trained without labels sees them. (d) How often a held-out neuron's nearest neuron is of its own "
              "cell type, as more of its DCVs are pooled. (e) Cell types placed by the network. (f) Which metrics and which classes of the network's DCV space each peptidergic cell type is enriched for. "
              "(g) How well a supervised CNN names each neuropeptide from primary-neurite and linker NP-DCVs."),
        # (ASB 2026-11-21): "make 2c a heatmap against the incoming 2e classes rather than the classes in 2a, as they are too continuous
        # ... swap the positions of panels after b": the metric classes are a continuum, so after (a, b) come the network's panels (old e-h ->
        # c-f), then the cell-type heatmap on the network's DCV classes (old c -> g) and the supervised F1 (old d -> h).
        # ASB 2026-11-23 (narrative agreed): the neuron map (cell_dcv_rd_neuron_map_<ds>) leaves the page, the cell-type map takes the width; old g, h -> f, g.
        # ASB 2026-11-23 (later): row order follows the text -- exemplars, pooling, then the cell-type and neuron maps. Earlier: (c) is the network's embedding space (the old 2e, cell_dcv_rd_dcv_map_banc); the pooling curve moves to (e) and the
        # rank panel cell_dcv_rd_retrieval_banc leaves the page (its asset is still written by panels_rd.py)
        rows=[[("a", "cell_dcv_metric_class_umap_banc_sp", FRAC_A_BANC), ("a_right", "cell_dcv_class_size_density_banc_sp", 0.268)],
              [("b", "cell_dcv_class_inclusion_banc_sp", 1.0)],
              [("c", "cell_dcv_rd_exemplars_banc", 0.2620), ("d", "cell_dcv_rd_pooling_banc", 0.2385), ("e", "cell_dcv_rd_type_map_banc", 0.4995)],
              # widths: the matrix and the supervised F1 share a row, up to the page's right edge
              [("f", "cell_dcv_celltype_profile_banc_sp", FRAC_C), ("g", "cell_dcv_peptide_cnn_s26_f1_banc", FRAC_D)]]),
    "figure_S8": dict(
        title="Figure S8. Figure 2 in FAFB, and the neuropeptide sets the supervised network recovers. Related to Figure 2.",
        # (a) draws _fafbcellcore3, FAFB's own refit (14 classes on BANC's 14 measurements), so its numbers and colors do not correspond to BANC's.
        # DN, efferent and artifact-rule statements from cell_dcv_cnn_vision_parity_combined.csv and parity_2p.csv.
        # (c, d): O2 script fig2_step2l/panels_fig2_cnn.py --dataset fafb, the code and settings of figure 2 (e, f).
        lead=("The FAFB whole-cell detections (8 nm imagery): (a) FAFB's own metric classes (14, a separate fit on the same 14 "
              "measurements as BANC's classes), with their EM, each DCV-rich cell type's position and each class's DCV size, (b) their inclusion evidence and call, by the rule of Figure 2(b). "
              "FAFB's class numbers and colors do not correspond to BANC's. (c-f) As Figure 2(e-h), from a network trained on FAFB alone. 4 cervical-nerve motor neurons and 4 l_NSC_ITP neurons are absent because no trunk was routed for them, "
              "and the mask dilated 24 nm reaches the edge of the 256 nm window in 2.7% of FAFB efferent crops (BANC 0.49%); pipeline differences, not differences between the flies. (e, f) As Figure 2(g, h), the color on FAFB's own scale. "
              "FAFB descending-neuron skeletons carry no trunk label, so for 125 of the 126 DCV-rich descending neurons present (of 127) the trunk is the path from the soma along the primary neurite, which covers about half the trunk; differences in descending neurons between the datasets are not to be read. "
              "Separate fits, so classes and maps do not correspond; EM 8 nm because the FlyWire-frame FAFB volume exists on O2 only at 8 nm; clear-core cut calibrated per dataset (1.00 against 1.19); "
              "artifact rules 3 against 5, because the warp and halo rules flag ordinary FAFB vesicles with correct masks. "
              "(g, h) BANC: the supervised network of Figure 2d, a ResNet-18 with one sigmoid output per neuropeptide trained on primary-neurite and linker DCVs of "
              "cell types with protein-level evidence; a neuron's score is the mean over its DCVs. (g) The neuropeptide sets it recovers, by cell type. "
              "(h) Its scores for cell types with RNA-level or other non-protein evidence, which were not used in training."),
        rows=[[("a", "cell_dcv_metric_class_umap_fafb_sp", FRAC_A_FAFB), ("a_right", "cell_dcv_class_size_density_fafb_sp", 0.268)],
              [("b", "cell_dcv_class_inclusion_fafb_sp", 1.0)],
              [("c", "cell_dcv_rd_exemplars_fafb", 0.2620), ("d", "cell_dcv_rd_pooling_fafb", 0.2385), ("e", "cell_dcv_rd_type_map_fafb", 0.4995)],
              # ASB 2026-11-11: S8-S10 as two pages; the old S10 d, e fill S8's free space
              [("f", "cell_dcv_peptide_cnn_s26_coexpression_banc", 0.5), ("g", "cell_dcv_peptide_cnn_s26_rna_banc", 0.5)]]),
    "figure_S9": dict(
        # the metric classes and the DCV-level space as one page; the single-DCV map is left out
        title="Figure S9. The metric classes, the DCV-level space and the supervised network. Related to Figure 2.",
        lead=("How one vesicle is measured for the metric classes of Figure 2(a) and what each class looks like; the per-dataset rule that removes "
              "clear-core vesicles; then the label-free DCV-level network of Figure 2e (BANC; FAFB in Figure S8). (a, b) The plane and the measurements of one vesicle. "
              "(c) Each compartment's NP-DCVs on the network's map of single DCVs: the compartments overlap. (d) Each metric class, by example. (e) The metric "
              "vector of each class. (f) The clear-core cut on core-to-ring intensity, per dataset. (g) A DCV resembles its own neuron's nearest DCV more than another "
              "neuron's at the same distance, in both datasets. (h) Held-out cell-type retrieval as DCVs are pooled: the network of Figure 2 against the same "
              "network untrained, the hand features and other training objectives; dotted, shuffled labels. (i) How mixed a neuron's DCVs are agrees between a cell type's left and right copies. (j) How well the "
              "cell-type medians of the 4 nm mask features agree between hemispheres and connectomes. (k, l) The supervised network of Figure 2d: "
              "(k) similarity between held-out cell types that share a neuropeptide or none, in its embedding and its output scores; "
              "(l) its significant outputs as each neuron is capped at fewer DCVs."),
        rows=[[("a", "dcv_plane_choice_banccelldark3", 6 / 24, "fit"), ("b", "dcv_metric_anatomy_banccelldark3", 5 / 24, "fit"),
               ("c", "cell_dcv_rd_dcv_map_compartments_banc", 13 / 24)],
              [("d", "class_medoid_gallery_banccellsp_step1", 11 / 24, "fit"), ("e", "dcv_metric_vector_banccellsp", 8 / 24, "fit"),   # r20 classes / metrics
               ("f", "cell_dcv_core_ring_ccv_cut_combined", 5 / 24)],
              [("g", "cell_dcv_rd_distance_combined", 7 / 24), ("h", "cell_dcv_rd_compare_combined", 10 / 24), ("i", "cell_dcv_rd_mixedness_lr_combined", 7 / 24)],
              # ASB 2026-11-11: S9k (cell_dcv_axes_types_banc; its sidecar still feeds numbers.R) dropped; the old S10 b, c stacked in its slot
              [("j", "cell_dcv_axes_reproducibility_combined", 12 / 24),
               ("kl", [("k", "cell_dcv_peptide_cnn_s26_similarity_banc"), ("l", "cell_dcv_peptide_cnn_s26_breadth_banc")], 12 / 24)]]),

}

# ---------------------------------------------------------------------------------------------------------------------------------
# V2: THE PER-DCV TRIAGE LAYOUT (ASB 2026-11-23: per-DCV triage replaces the class-level NP / non-NP call of figure 2, the
# old 2(b) becomes the test of its calls; plan "Figure 2 final run", panel plan). Drawn with FIG2_LAYOUT=v2 (run_final.sh); the default v1 draws the pages above.
# SAVED WIDTHS (the PANEL_SCALE contract: save at slot_in / 0.625). usable width 6.54 in; a row of 2 gives up 0.18 in per slot, of 3
# 0.24 in, of 4 or more 0.12 in (build()). Heights are the drawn row heights the 9.0 in page budget leaves (saved = drawn / 0.625).
#   figure 2 / S8  (a) cell_dcv_triage_map_<ds>        frac 0.76   slot 4.79 in -> saved <= 7.67 in wide (run_final.sh MAP_SCALE)
#                  (a, right) cell_dcv_triage_size_<ds> frac 0.268 slot 1.57 in -> saved <= 2.52 in (class_size_density --slot-in 1.55)
#                  (b) cell_dcv_triage_test_<ds>       frac 0.68   slot 4.27 in -> saved <= 6.83 in wide (TEST_SAVED_W 6.70); grows in HEIGHT
#                      with the metric-class rows (ASB 2026-11-25; panels.py CALL_ROW_IN_WITH_REGIONS / REGION_ROW_IN)
#                  ASB 2026-11-25 ("Have we lost the DCV example panel from fig 2? We need it kept"): row 3 is three across again, at the
#                  1.54 in drawn height the type map had alone (the page is at 8.97 of 9.0 in, so the row may not grow):
#                  (c) cell_dcv_rd_exemplars_<ds>      frac 0.25   slot 1.40 in -> saved <= 2.23 in (panels_rd.py EX_TILE_IN, 9 canaries + motor)
#                  (d) cell_dcv_rd_pooling_<ds>        frac 0.27   slot 1.53 in -> saved <= 2.45 in (pool_rd.py v2 figsize 2.35 x 2.50)
#                  (e) cell_dcv_rd_type_map_<ds>       frac 0.48   slot 2.90 in -> saved <= 4.64 in (panels_rd.py type map figsize 5.0 x 2.60)
#                  (the held-out separation, figure 2(b) / S8(b) until ASB 2026-11-25 "current 2b is more of a supplement", is on S9 (l, m))
#                  figure 2 (f, g) as v1 (f, g)
#   S8 (f-h)       ASB 2026-11-25 ("we can have no more S fig space ... add FAFB supervised panel"): three across, (f) cell_dcv_peptide_cnn_s26_f1_fafb
#                  FRAC_S8_F1, slot 1.46 in (assemble_s26.py --dataset fafb, F1_SLOT_S8_IN 1.40 drawn); (g) the BANC co-expression sets FRAC_S8_COEXP,
#                  slot 1.72 (FIG2_LAYOUT=v2: key under the grid, 0.15 in cells; 1.58 drawn on the 2026-11-24 smoke results); (h) the BANC RNA test
#                  FRAC_S8_RNA, slot 2.64 (v2: axes 0.85 in narrower; 2.46 drawn). The co-expression width grows with its number of outputs: a
#                  PANEL SHRUNK warning on (g) means more columns than the smoke run had.
#   S9             ASB 2026-11-25 ("re-arrange to fit shared peptides panel on S9, S9c can likely just be removed ... S9f can also be dropped"):
#                  the training-class overlay (cell_dcv_triage_trainmap_banc) and the clear-core cut (cell_dcv_core_ring_ccv_cut_combined) leave;
#                  the shared-neuropeptide panels (O2 script fig2_redirect/npshare_rd.py) join. Drawn widths and the saved widths they need:
#                  (a, b) plane choice over metric anatomy, stacked in 5/24, slot 1.12 -> saved <= 1.80 in (figure5_plane_choice.py --width-in 1.75;
#                  figure5_metric_anatomy.py --width-in 1.36, run_final.sh's pages job; 1.09 x 1.04 and 0.85 x 0.95 drawn); (c) cell_dcv_triage_calibration_banc
#                  7/24, slot 1.67 -> <= 2.67 in (--cal-slot-in 1.60, 1.60 x 2.0 drawn); (d) cell_dcv_triage_decile_test_banc 12/24, slot 3.03 -> <= 4.85 in
#                  (DECILE_SAVED_W 4.70; ~2.6 in drawn high, the row's height); (e) cell_dcv_rd_dcv_map_compartments_banc 13/24, slot 3.36 -> <= 5.38 in;
#                  (f) cell_dcv_rd_compare_combined 11/24, slot 2.82 -> <= 4.51 in; (g, h) distance over mixedness 8/24, slot 1.94 -> <= 3.10 in each;
#                  (i) reproducibility 8/24 (panels.py --panel repro, 3.0 in); (j) cell_dcv_rd_npshare_type_map_peptides_banc 8/24 (npshare_rd.py, 1.90 x 3.10
#                  drawn); (k) cell_dcv_rd_npshare_similarity_combined, (l) cell_dcv_peptide_cnn_s26_similarity_banc, (m) cell_dcv_peptide_cnn_s26_breadth_banc
#                  8/24 each, side by side (1.90 x 1.40 drawn each; npshare_rd.py and assemble_s26.py with FIG2_LAYOUT=v2). The optional per-peptide
#                  panel (cell_dcv_rd_npshare_per_peptide_combined, written by npshare_rd.py) is not placed: no room without crowding.
FRAC_B_T = 1.0                           # ASB 2026-11-25: (b) the test alone on its row (saved TEST_SAVED_W 10.6)
FRAC_EX_T, FRAC_C_T, FRAC_D_T = 0.25, 0.27, 0.48   # row 3 (ASB 2026-11-25, the exemplars restored): exemplars, pooling, the cell-type map
# S9 rows 2 and 3 (ASB 2026-11-26 re-cut). Three per row, so each slot gives up 0.24 in of gutter: (e) the class agreement (class_agreement.py
# --panel --slot-in 1.6) | (f, g) stacked, 1.63 / 1.67 in drawn | (h, i) stacked, the compare panel 2.46 in drawn; then (j) 1.73 in, (k) 1.80 in, (l) 1.85 in
FRAC_S9_AGREE, FRAC_S9_FG, FRAC_S9_HI = 0.290, 0.295, 0.415
# S9 rows 4 and 5 (ASB 2026-11-27: "remove S9j. S9k should be its own row ... showing 2e coloured by region, and by DCV-density, would be
# helpful"): (j) the per-peptide maps on the Figure 2e layout, a row of their own (npshare_rd.py PEP_ROW_W, 6.50 in drawn); then (k) the map
# by region and (l) by soma DCV density (npshare_rd.py OVL_W, 1.95 in drawn, slot 1.97) beside (m) the supervised breadth panel (1.85 in
# drawn, slot 1.89: the slot is cut to the panel so the width-bound maps get the rest)
FRAC_S9_OVL = 0.3375
# S9 rows 2 and 3 (ASB 2026-11-29 re-cut, "weird use of space on final row"). Drawn widths: (g, h) stack 3.22 (h), (i) 1.37, (j) 1.67, (k) 2.45,
# (l) 3.88 (assemble_s26.py BREADTH_W). Both rows are declared row_gutter 0 (the slot IS the advance): each frac = (drawn width + the
# 0.14-0.16 in gap that holds the next letter) / usable, so the full row fits the usable width; the generic 0.24 in per slot of a
# three-panel row would not leave room for (j)
FRAC_S9_GH, FRAC_S9_F1 = 0.5136, 0.2308
FRAC_S9_COEXP = 1.0 - FRAC_S9_GH - FRAC_S9_F1
FRAC_S9_RNA = 0.4000
FRAC_S9_BREADTH = 1.0 - FRAC_S9_RNA
FRAC_S8_F1, FRAC_S8_COEXP, FRAC_S8_RNA = 0.26, 0.30, 0.44   # S8 (d-f): FAFB's supervised F1, the BANC co-expression sets and RNA test
# (ASB 2026-11-28, Figure 1-2 re-organisation, option A) the triage panels (old 2a, 2b) leave for Figure 1 (R assembler);
# Figure 2 opens with the known-peptide cell types coloured by appearance cluster (soma_dcv_known_peptides_cluster_banc, R:
# panels_soma_dcv_validation.R panel_known_peptidergic(colour_by = "cluster"), saved 10.45 in = the usable width / 0.625), then the
# retrieval and exemplars, the all-types map, the profiles and the supervised network. Old S8 (FAFB) and old S9 (methods) are re-cut into
# figure_S2 (the triage supplement, Related to Figure 1, written beside Figure 1: "dir") and figure_S9 (one supplement for
# Figure 2, one page). Saved widths of the moved panels are unchanged (see the notes above).
FRAC_EX_R, FRAC_POOL_R, FRAC_MAP_R = 0.25, 0.27, 0.48   # figure 2 row 2: pooling, exemplars, the cell-type map (slots as the 2026-11-25 row)
PAGES_V2 = {
    "figure_2": dict(
        title="Figure 2. DCV-rich cell types, and how dense core vesicle appearance follows cell type.",
        # (ASB 2026-11-28: "1l, 1m and 1n all move to Figure 2 ... that's the whole point of the re-org") (a) replaces old 1l
        # (the same plot, each type median filled by appearance cluster), (b, c) old 1m and 1n re-saved at these slots by
        # R/figures/panels_soma_dcv_validation.R; then the retrieval, exemplars, the all-types map, the profiles and the supervised network
        lead=("(a) BANC cell types with protein-level evidence of neuropeptide expression (Kenyon cells excluded), ordered by median soma "
              "NP-DCV density: gray points, neurons; discs, each cell type's median, filled with the color of its appearance cluster in (f) "
              "(gray, cell types not on the map; diamonds, cell types with one neuron); bars, interquartile range; dashed line, the "
              "NP-DCV threshold; dotted lines, 50th and 99th percentiles of all scored neurons; bold, DCV-rich cell types; right of the "
              "rule, cell types known to express no neuropeptide. "
              "(b) Median soma NP-DCV density per cell type either side of the NP-DCV threshold (dashed), for cell types with "
              "protein-level neuropeptide evidence and for all others, in each part of the nervous system; the brain panels name the "
              "same six cell types. "
              "(c) Soma NP-DCV density of BANC neurons by super class (kernel density over log density; dotted, percentiles of all scored "
              "neurons; dashed, the NP-DCV threshold). "
              "(d) The share of held-out neurons whose nearest held-out neuron is of their own cell type, as more of their NP-DCVs "
              "are included: a network trained without labels (band, range over random draws of the DCVs), the 13 mask features and "
              "the untrained network; dotted, chance (cell-type labels shuffled). "
              "(e) Each labeled cell type's DCVs, and the held-out motor neurons', as that network sees them: the five nearest "
              "the type's mean, from different neurons where it has enough. "
              "(f) Every cell type with at least two neurons, DCV-rich or not, placed by that network (each the mean of its neurons' "
              "embeddings; cell types outside the network's training population were never seen), colored by appearance cluster "
              "(Leiden clustering of the cell types in the network's space, A1-A8); black icons, neuroendocrine and motor cell types; "
              "lines, the labeled cell types. (g) Which metrics each peptidergic cell type is enriched for, and the network embedding "
              "that places it in (f); cell types grouped by cluster, Ward-ordered within each; after the gap, the same for each "
              "appearance cluster of (f) (all its cell types), each row as a robust z-score across the clusters. "
              "(h) How well a supervised CNN names each neuropeptide from primary-neurite and linker NP-DCVs."),
        rows=[[("a", "soma_dcv_known_peptides_cluster_banc", 1.0)],
              [("b", "soma_dcv_threshold_separation", 0.44), ("c", "soma_dcv_density_by_superclass_banc", 0.56)],
              [("d", "cell_dcv_rd_pooling_banc", FRAC_POOL_R), ("e", "cell_dcv_rd_exemplars_banc", FRAC_EX_R),
               ("f", "cell_dcv_rd_type_map_banc", FRAC_MAP_R)],
              # widths: the matrix and the supervised F1 share a row, up to the page's right edge
              [("g", "cell_dcv_celltype_profile_banc_sp", FRAC_C), ("h", "cell_dcv_peptide_cnn_s26_f1_banc", FRAC_D)]]),
    "figure_S2": dict(
        dir="figure_1",
        title="Figure S2. The triage network. Related to Figure 1.",
        # ONE page (coordinator decision 2026-11-28): measurement (a, b), separation (c), decile test (d, facets re-saved shorter), the FULL
        # BANC test of the calls (e; Figure 1 draws its 5 + 5 metric classes and points here), then FAFB: the map (f) beside the triage
        # calls within the metric classes of both datasets (g, re-saved to the slot), and FAFB's test (h, its 3 + 3 most and least
        # soma-enriched metric classes). The FAFB diameter-by-call density (cell_dcv_triage_size_fafb) is off the page; its result is in the lead.
        lead=("How one vesicle is measured, how well the triage network of Figure 1 separates its classes, and the same analysis in FAFB. "
              "(a, b) The plane and the measurements of one vesicle. (c) How well the triage network separates each class in cell types "
              "it never saw (five-fold cross-validation by cell type): one-vs-rest ROC curves in BANC, and below, the AUC of the network "
              "(net) and of a logistic model on the 19 measurements (base) in BANC and in FAFB. (d) The test of the triage calls "
              "by decile of the network's probability that a DCV is not NP, one facet per column of that test. (e) The test of the "
              "triage calls of Figure 1 with every metric class of the BANC measurement map, ordered by soma enrichment. "
              "(f-h) The FAFB whole-cell detections (8 nm imagery), by the same code and settings, with a triage network trained on FAFB "
              "alone: (f) the measurement map colored by its calls, with FAFB's own metric classes (separate fits, so the maps and the "
              "classes do not correspond between the datasets); median DCV diameter by call: non-NP 55 nm (414,525 DCVs), 5-HT 61 nm "
              "(418,318), NP 74 nm (4,294,221), OA 92 nm (211,652). (g) The triage calls of held-out DCVs within each metric class of the "
              "BANC and FAFB measurement maps, the metric classes grouped by their own NP or non-NP verdict. (h) The test of FAFB's calls "
              "on held-out cell types, with the three most and three least soma-enriched of FAFB's metric classes."),
        rows=[[("ab", [("a", "dcv_plane_choice_banccelldark3"), ("b", "dcv_metric_anatomy_banccelldark3")], 5 / 24),
               ("c", "cell_dcv_triage_separation_combined", 7 / 24), ("d", "cell_dcv_triage_decile_test_banc", 12 / 24)],
              [("e", "cell_dcv_triage_test_full_banc", 1.0)],
              [("f", "cell_dcv_triage_map_fafb", 0.686), ("g", "cell_dcv_triage_class_agreement_combined", 0.314)],
              [("h", "cell_dcv_triage_test_fafb", 1.0)]]),
    "figure_S9": dict(
        # ONE page (ASB 2026-11-28: "We DO NOT WANT two page figures EVER"): the region / density maps re-saved two to a row
        # (npshare_rd.py NPSHARE_OVL_W), the FAFB type map at half width (panels_rd.py DCV_RD_TYPE_MAP_IN) beside the per-peptide maps
        # wrapped into two rows (NPSHARE_PEP_ROW_W / NPSHARE_PEP_NCOL); the supervised network's panels as on old S8 / S9
        title="Figure S9. The label-free DCV network, the cell-type map and the supervised network. Related to Figure 2.",
        lead=("The label-free DCV-level network of Figure 2(d-f) (BANC unless stated) and the supervised network of Figure 2h. "
              "(a) Held-out cell-type retrieval as more of its DCVs are included: the network of Figure 2 against the same network "
              "untrained, the hand features and other training objectives, among them sets drawn from two neurons of one cell type; "
              "dotted, shuffled labels. (b) How well the cell-type medians of the 4 nm mask features agree between hemispheres and "
              "connectomes. (c) A DCV resembles its own neuron's nearest DCV more than another neuron's at the same distance, in both "
              "datasets. (d) How mixed a neuron's DCVs are agrees between a cell type's left and right copies. (e, f) The map of Figure 2f colored by "
              "each cell type's main region (e) and by its median soma NP-DCV density, as a percentile among BANC cell types (f; cut, the "
              "NP-DCV threshold; gray, no scored soma). (g) As Figure 2f in FAFB (8 nm imagery), from a network trained on FAFB alone; a "
              "separate fit, so its clusters do not correspond to BANC's. (h) The map of Figure 2f once per neuropeptide carried by at "
              "least 4 of its cell types, most carriers first: in color, the cell types with protein-level evidence for it; dark gray, "
              "other cell types with neuropeptide evidence; q, the carriers' mean similarity in the network's space against random cell "
              "types with neuropeptide evidence from the same super classes. (i-l) The supervised network of Figure 2h, a ResNet-18 with "
              "one sigmoid output per neuropeptide trained on primary-neurite and linker NP-DCVs of cell types with protein-level "
              "evidence; a neuron's score is the mean over its DCVs. (i) As Figure 2h, from a supervised network trained on FAFB alone. "
              "(j) The neuropeptide sets the BANC network recovers, by cell type. (k) Its scores for cell types with RNA-level or other "
              "non-protein evidence, which were not used in training. (l) Its significant outputs as each neuron is capped at fewer "
              "DCVs, and its output scores for carrier cell types against matched look-alike cell types that do not carry the neuropeptide."),
        # citation order (coordinator 2026-11-28): compare, reproducibility, distance, mixedness, then the map colourings; three stacked
        # columns keep the six panels in one band of the page
        rows=[[("ab", [("a", "cell_dcv_rd_compare_combined"), ("b", "cell_dcv_axes_reproducibility_combined")], 0.415),
               ("cd", [("c", "cell_dcv_rd_distance_combined"), ("d", "cell_dcv_rd_mixedness_lr_combined")], 0.295),
               ("ef", [("e", "cell_dcv_rd_type_map_region_banc"), ("f", "cell_dcv_rd_type_map_density_banc")], 0.29)],
              # ASB 2026-11-29 ("S9 weird use of space on final row": (l) sat alone at 1.85 of 6.54 in): (g) over (h) beside (i) and (j),
              # then (k) beside (l), re-saved at its slot (assemble_s26.py BREADTH_W). Letters and their order are unchanged
              [("gh", [("g", "cell_dcv_rd_type_map_fafb"), ("h", "cell_dcv_rd_npshare_type_map_peptides_banc")], FRAC_S9_GH),
               ("i", "cell_dcv_peptide_cnn_s26_f1_fafb", FRAC_S9_F1), ("j", "cell_dcv_peptide_cnn_s26_coexpression_banc", FRAC_S9_COEXP)],
              [("k", "cell_dcv_peptide_cnn_s26_rna_banc", FRAC_S9_RNA), ("l", "cell_dcv_peptide_cnn_s26_breadth_banc", FRAC_S9_BREADTH)]],
        row_gutter={1: 0.0, 2: 0.0}),
}
# TEMPORARY SWITCH (CLAUDE.md rule 11, no parallel copies): PAGES_V1 and FIG2_LAYOUT are deleted, and PAGES_V2 becomes PAGES, once ASB
# approves the v2 pages. Until then v1 is the default: the triage panels v2 places exist only after run_final.sh's phase 2.
LAYOUT = os.environ.get("FIG2_LAYOUT", "v1")
if LAYOUT not in ("v1", "v2"):
    raise SystemExit(f"FATAL: FIG2_LAYOUT={LAYOUT!r}: v1 (the metric-class pages, default) or v2 (the per-DCV triage pages, run_final.sh)")
PAGES = PAGES_V2 if LAYOUT == "v2" else PAGES_V1
print(f"assemble_pages.py: layout {LAYOUT} ({'per-DCV triage; FIG2_LAYOUT=v2' if LAYOUT == 'v2' else 'metric classes, the default'})", flush=True)


def _dpi(p):
    if p.endswith(".png") and os.path.exists(p):
        from PIL import Image
        d = Image.open(p).info.get("dpi")
        if d:
            return float(d[0])
    return 600.0


def build(name):
    page_tools._DRAWN.clear()   # one page, one manifest: several pages in one process must not inherit each other's assets
    spec = PAGES[name]
    rows_ = [[tuple(e) + (None,) * (4 - len(e)) for e in row] for row in spec["rows"]]
    items = lambda e: e[1] if isinstance(e[1], list) else [(e[0], e[1])]   # (letter, stem) pairs of an entry, stack or not
    paths = {k: os.path.join(L, f"{stem}_main.png") for row in rows_ for e in row for k, stem in items(e)}
    miss = [p for p in paths.values() if not (os.path.exists(p) or os.path.exists(p[:-4] + ".pdf"))]
    if miss:
        raise SystemExit(f"FATAL {name}: missing panels\n  " + "\n  ".join(os.path.relpath(p, REPO) for p in miss))
    IM = {k: imread_panel(p) for k, p in paths.items()}
    usable_w = PAGE_W * (1 - LEFT - 0.015)
    geo = {}
    print(f"{name}: SCALE REPORT (panel: saved in -> drawn in, slot in)", flush=True)
    gutter = spec.get("row_gutter", {})   # {row index: inches each slot gives up}; a declared row whose fracs already hold the gaps
    for ri, row in enumerate(rows_):
        n = len(row)
        for e in row:
            frac, dw = e[2], e[3]
            for k, stem in items(e):
                sw = usable_w * frac - (gutter[ri] if ri in gutter else 0.12 if n >= 4 else WGAP * usable_w * (n - 1) / n if n > 1 else 0)   # four panels in a row: the letter's gutter only
                dpi = _dpi(paths[k])
                wa, ha = IM[k].shape[1] / dpi, IM[k].shape[0] / dpi
                # dw "fit": a declared exception drawn at its slot width (S9 a-d of the merged S9+S10 page, until re-saved)
                sc = PANEL_SCALE if dw is None else (1.0 if dw == "1:1" else sw / wa if dw == "fit" else dw / wa)
                w, h = wa * sc, ha * sc
                note = "" if dw is None else f"  (declared exception: drawn at {sc:.2f} of saved size)"
                if w > sw + 0.01:
                    note = f"  WARNING PANEL SHRUNK to {sw / w:.2f}: save it at <= {sw / PANEL_SCALE:.2f} in wide"
                    h *= sw / w; w = sw
                geo[k] = (w, h)
                print(f"  ({k}) {stem}: {wa:.2f} x {ha:.2f} -> {w:.2f} x {h:.2f}, slot {sw:.2f}{note}", flush=True)
    eh = lambda e: sum(geo[k][1] for k, _ in items(e)) + VGAP * (len(items(e)) - 1)   # an entry's height (a stack's summed)
    heights = [max(eh(e) for e in row) for row in rows_]
    total = sum(heights) + HGAP * (len(heights) - 1)
    top_in, bot_in = PAGE_H * (1 - TOP), PAGE_H * BOTTOM
    page_h = total + top_in + bot_in
    print(f"  row heights " + ", ".join(f"{h:.2f}" for h in heights) + f"; page {PAGE_W} x {page_h:.2f} in", flush=True)
    if page_h > PAGE_H + 1e-6:
        print(f"  WARNING {name} is {page_h - PAGE_H:.2f} in OVER the 9.0 in budget", flush=True)
    fig = plt.figure(figsize=(PAGE_W, page_h))
    y = page_h - top_in
    native = []
    for row, h in zip(rows_, heights):
        x = PAGE_W * LEFT
        for e in row:
            yy = y
            for k, stem in items(e):
                w, hh = geo[k]
                ax = fig.add_axes([x / PAGE_W, (yy - hh) / page_h, w / PAGE_W, hh / page_h])
                ax.axis("off")
                shown = ax.imshow(IM[k], interpolation="lanczos", aspect="auto")
                if stem in NATIVE_IN_PDF:
                    native.append(shown)
                if len(k) == 1:
                    fig.text((x - 0.02) / PAGE_W, yy / page_h, k, fontsize=8, fontweight="bold", va="top", ha="right")
                yy -= hh + VGAP
            x += usable_w * e[2]
        y -= h + HGAP
    out = os.path.join(REPO, "figures", spec.get("dir", "figure_2"), name)   # a supplement lives beside its figure (S2 in figure_1)
    fig.savefig(out + ".png", dpi=300)
    for shown in native:
        shown.set_interpolation("none")
    fig.savefig(out + ".pdf", dpi=300)
    plt.close(fig)
    write_page_manifest(out, REPO)
    txt = [spec["title"], f"(draft legend, {datetime.date.today()})", "", spec["lead"], ""]
    for row in rows_:
        for k, stem in [p for e in row for p in items(e)]:
            line = f"({k.replace('_', ', ')}) {stem}"
            lp = os.path.join(L, stem + ".labs.tsv")
            if os.path.exists(lp):
                kv = read_labs(lp)
                if kv.get("title"):
                    line += f" -- {kv['title']}."
                if kv.get("subtitle"):
                    line += f" {kv['subtitle']}"
            sp = os.path.join(L, stem + "_stats.txt")
            if os.path.exists(sp):
                line += f"  [stats: {stem}_stats.txt]"
            txt.append(line)
    txt += ["", "-- draft legend, written by python/page_assembly/assemble_pages.py in assemble_manuscript.R's .legend() format --"]
    open(out + ".txt", "w").write("\n".join(txt) + "\n")
    print(f"wrote {os.path.relpath(out, REPO)}.pdf/.png/.txt ({PAGE_W} x {page_h:.2f} in)", flush=True)


if __name__ == "__main__":
    for nm in (sys.argv[1:] or list(PAGES)):
        build(nm)
