#!/usr/bin/env python3
"""Figure 2, figure S2 and figure S9, assembled from their panel assets.

  figure 2   the known-peptide cell types coloured by appearance cluster, retrieval and exemplars, the all-types map, the cell-type
             profiles and the supervised neuropeptide network (BANC).
  S2         the per-DCV triage supplement (related to Figure 1; written to figures/figure_1/).
  S9         the methods and FAFB supplement of Figure 2.
The rows of each page are in PAGES below.

PANEL_SCALE CONTRACT (assemble_manuscript.R): every panel's trimmed ink is drawn at exactly 0.625 x its saved
size, top-left in its slot; a panel wider than its slot is shrunk and WARNS; a page over 9.0 in WARNS. Each page writes
<page>.pdf/.png (300 dpi), <page>.txt (draft legend from the panels' labs.tsv), <page>.manifest.json.
Run: python3 python/page_assembly/assemble_pages.py [figure_2 figure_S2 figure_S9]   (default: all)
Use matplotlib 3.11.1: other versions redraw every pixel (check the PNG Software tag).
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
# The matrix (4.78 in drawn) and the F1 panel (1.58 in), with the letter of (d) in the gap between
FRAC_C, FRAC_D = 0.7600, 0.2737
# Read by zooming the PDF: drawn at their native pixels there. Their labels are small, and the 300 dpi the rest of the page is resampled to would blur them.
NATIVE_IN_PDF = {"cell_dcv_celltype_profile_banc_sp", "cell_dcv_peptide_cnn_s26_f1_banc", "cell_dcv_peptide_cnn_s26_f1_fafb"}

# A STACK entry has a list of (letter, stem) in place of the stem: its panels are drawn one above the other in that slot
# (VGAP apart), each at PANEL_SCALE and lettered; the first item of the tuple is ignored.
VGAP = 0.08
# rows of (letter, asset stem, slot fraction of the usable width). A letter with a suffix ("a_right") is an unlettered part of panel (a):
# it draws no tag of its own, so later letters do not shift, and its legend line reads "(a, right)".
# ---------------------------------------------------------------------------------------------------------------------------------
# THE PAGES: figure 2, figure_S2 (written beside Figure 1) and figure_S9. The notes below record the saved width each producer must use.
# SAVED WIDTHS (the PANEL_SCALE contract: save at slot_in / 0.625). usable width 6.54 in; a row of 2 gives up 0.18 in per slot, of 3
# 0.24 in, of 4 or more 0.12 in (build()). Heights are the drawn row heights the 9.0 in page budget leaves (saved = drawn / 0.625).
#   figure 2 / S8  (a) cell_dcv_triage_map_<ds>        frac 0.76   slot 4.79 in -> saved <= 7.67 in wide (run_final.sh MAP_SCALE)
#                  (a, right) cell_dcv_triage_size_<ds> frac 0.268 slot 1.57 in -> saved <= 2.52 in (class_size_density --slot-in 1.55)
#                  (b) cell_dcv_triage_test_<ds>       frac 0.68   slot 4.27 in -> saved <= 6.83 in wide (TEST_SAVED_W 6.70); grows in HEIGHT
#                      with the metric-class rows (panels.py CALL_ROW_IN_WITH_REGIONS / REGION_ROW_IN)
#                  row 3 is three across, at a 1.54 in drawn height (the page is at 8.97 of 9.0 in, so the row may not grow):
#                  (c) cell_dcv_rd_exemplars_<ds>      frac 0.25   slot 1.40 in -> saved <= 2.23 in (panels_rd.py EX_TILE_IN, 9 canaries + motor)
#                  (d) cell_dcv_rd_pooling_<ds>        frac 0.27   slot 1.53 in -> saved <= 2.45 in (pool_rd.py v2 figsize 2.35 x 2.50)
#                  (e) cell_dcv_rd_type_map_<ds>       frac 0.48   slot 2.90 in -> saved <= 4.64 in (panels_rd.py type map figsize 5.0 x 2.60)
#                  (the held-out separation is on S9 (l, m))
#   S8 (f-h)       three across, (f) cell_dcv_peptide_cnn_s26_f1_fafb
#                  FRAC_S8_F1, slot 1.46 in (assemble_s26.py --dataset fafb, F1_SLOT_S8_IN 1.40 drawn); (g) the BANC co-expression sets FRAC_S8_COEXP,
#                  slot 1.72 (FIG2_LAYOUT=v2: key under the grid, 0.15 in cells; 1.58 drawn on the smoke results); (h) the BANC RNA test
#                  FRAC_S8_RNA, slot 2.64 (v2: axes 0.85 in narrower; 2.46 drawn). The co-expression width grows with its number of outputs: a
#                  PANEL SHRUNK warning on (g) means more columns than the smoke run had.
#   S9             the training-class overlay (cell_dcv_triage_trainmap_banc) and the clear-core cut (cell_dcv_core_ring_ccv_cut_combined)
#                  are not placed; the shared-neuropeptide panels (O2 script fig2_redirect/npshare_rd.py) are. Drawn widths and the saved widths they need:
#                  (a, b) plane choice over metric anatomy, stacked in 5/24, slot 1.12 -> saved <= 1.80 in (figure5_plane_choice.py --width-in 1.75;
#                  figure5_metric_anatomy.py --width-in 1.36, run_final.sh's pages job; 1.09 x 1.04 and 0.85 x 0.95 drawn); (c) cell_dcv_triage_calibration_banc
#                  7/24, slot 1.67 -> <= 2.67 in (--cal-slot-in 1.60, 1.60 x 2.0 drawn); (d) cell_dcv_triage_decile_test_banc 12/24, slot 3.03 -> <= 4.85 in
#                  (DECILE_SAVED_W 4.70; ~2.6 in drawn high, the row's height); (e) cell_dcv_rd_dcv_map_compartments_banc 13/24, slot 3.36 -> <= 5.38 in;
#                  (f) cell_dcv_rd_compare_combined 11/24, slot 2.82 -> <= 4.51 in; (g, h) distance over mixedness 8/24, slot 1.94 -> <= 3.10 in each;
#                  (i) reproducibility 8/24 (panels.py --panel repro, 3.0 in); (j) cell_dcv_rd_npshare_type_map_peptides_banc 8/24 (npshare_rd.py, 1.90 x 3.10
#                  drawn); (k) cell_dcv_rd_npshare_similarity_combined, (l) cell_dcv_peptide_cnn_s26_similarity_banc, (m) cell_dcv_peptide_cnn_s26_breadth_banc
#                  8/24 each, side by side (1.90 x 1.40 drawn each; npshare_rd.py and assemble_s26.py with FIG2_LAYOUT=v2). The optional per-peptide
#                  panel (cell_dcv_rd_npshare_per_peptide_combined, written by npshare_rd.py) is not placed: no room without crowding.
# S9 rows 2 and 3. Drawn widths: (g, h) stack 3.22 (h), (i) 1.37, (j) 1.67, (k) 2.45,
# (l) 3.88 (assemble_s26.py BREADTH_W). Both rows are declared row_gutter 0 (the slot IS the advance): each frac = (drawn width + the
# 0.14-0.16 in gap that holds the next letter) / usable, so the full row fits the usable width; the generic 0.24 in per slot of a
# three-panel row would not leave room for (j)
FRAC_S9_GH, FRAC_S9_F1 = 0.5136, 0.2308
FRAC_S9_COEXP = 1.0 - FRAC_S9_GH - FRAC_S9_F1
FRAC_S9_RNA = 0.4000
FRAC_S9_BREADTH = 1.0 - FRAC_S9_RNA
FRAC_S8_F1, FRAC_S8_COEXP, FRAC_S8_RNA = 0.26, 0.30, 0.44   # S8 (d-f): FAFB's supervised F1, the BANC co-expression sets and RNA test
# The triage panels are on Figure 1 (R assembler).
# Figure 2 opens with the known-peptide cell types coloured by appearance cluster (soma_dcv_known_peptides_cluster_banc, R:
# panels_soma_dcv_validation.R panel_known_peptidergic(colour_by = "cluster"), saved 10.45 in = the usable width / 0.625), then the
# retrieval and exemplars, the all-types map, the profiles and the supervised network. The supplements are
# figure_S2 (the triage supplement, Related to Figure 1, written beside Figure 1: "dir") and figure_S9 (one supplement for
# Figure 2, one page). Saved widths are in the notes above.
FRAC_EX_R, FRAC_POOL_R, FRAC_MAP_R = 0.25, 0.27, 0.48   # figure 2 row 2: pooling, exemplars, the cell-type map
PAGES = {
    "figure_2": dict(
        title="Figure 2. DCV-rich cell types, and how dense core vesicle appearance follows cell type.",
        # (a) the known-peptide plot, each type median filled by appearance cluster; (b, c) saved at these slots by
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
              # the matrix and the supervised F1 share a row, up to the page's right edge
              [("g", "cell_dcv_celltype_profile_banc_sp", FRAC_C), ("h", "cell_dcv_peptide_cnn_s26_f1_banc", FRAC_D)]]),
    "figure_S2": dict(
        dir="figure_1",
        title="Figure S2. The triage network. Related to Figure 1.",
        # ONE page: measurement (a, b), separation (c), decile test (d, facets re-saved shorter), the FULL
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
        # ONE page (no figure spans two pages): the region / density maps re-saved two to a row
        # (npshare_rd.py NPSHARE_OVL_W), the FAFB type map at half width (panels_rd.py DCV_RD_TYPE_MAP_IN) beside the per-peptide maps
        # wrapped into two rows (NPSHARE_PEP_ROW_W / NPSHARE_PEP_NCOL); then the supervised network's panels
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
        # citation order: compare, reproducibility, distance, mixedness, then the map colourings; three stacked
        # columns keep the six panels in one band of the page
        rows=[[("ab", [("a", "cell_dcv_rd_compare_combined"), ("b", "cell_dcv_axes_reproducibility_combined")], 0.415),
               ("cd", [("c", "cell_dcv_rd_distance_combined"), ("d", "cell_dcv_rd_mixedness_lr_combined")], 0.295),
               ("ef", [("e", "cell_dcv_rd_type_map_region_banc"), ("f", "cell_dcv_rd_type_map_density_banc")], 0.29)],
              # (g) over (h) beside (i) and (j), then (k) beside (l), re-saved at its slot (assemble_s26.py BREADTH_W)
              [("gh", [("g", "cell_dcv_rd_type_map_fafb"), ("h", "cell_dcv_rd_npshare_type_map_peptides_banc")], FRAC_S9_GH),
               ("i", "cell_dcv_peptide_cnn_s26_f1_fafb", FRAC_S9_F1), ("j", "cell_dcv_peptide_cnn_s26_coexpression_banc", FRAC_S9_COEXP)],
              [("k", "cell_dcv_peptide_cnn_s26_rna_banc", FRAC_S9_RNA), ("l", "cell_dcv_peptide_cnn_s26_breadth_banc", FRAC_S9_BREADTH)]],
        row_gutter={1: 0.0, 2: 0.0}),
}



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
                # dw "fit": a declared exception drawn at its slot width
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
