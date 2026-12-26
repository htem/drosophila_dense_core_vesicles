#!/usr/bin/env python3
"""Figure 2, Figure 4, figure S2 and figure S12, assembled from their panel assets.

  figure 2   the DCV-rich cell types: the known-peptide cell types with medians coloured by super class, the separation at the
             threshold, the super classes (BANC), and BANC exemplar cell types, one row per class (known, undescribed, DCV-poor).
  figure 4   DCV appearance: exemplars, the all-types map, retrieval, the cell-type profiles and the supervised neuropeptide
             network (BANC). Written to figures/figure_4/; its panels live in figures/figure_2/links.
  S2         the per-DCV triage supplement (related to Figure 1; written to figures/figure_1/).
  S12        the methods and FAFB supplement of Figure 4 (written to figures/figure_4/).
The rows of each page are in PAGES below.

PANEL_SCALE CONTRACT (assemble_manuscript.R): every panel's trimmed ink is drawn at exactly 0.625 x its saved
size, top-left in its slot; a panel wider than its slot is shrunk and WARNS; a page over 9.0 in WARNS. Each page writes
<page>.pdf/.png (300 dpi), <page>.txt (draft legend from the panels' labs.tsv), <page>.manifest.json.
Run: python3 python/page_assembly/assemble_pages.py [--rebuild] [figure_2 figure_4 figure_S2 figure_S12]   (default: all)

WHICH FILE A PANEL IS READ FROM. Without --rebuild a page is REPRODUCED: each panel is read from the exact file its tracked
<page>.manifest.json names (a `_main.png`, or a `_main.pdf` rasterised at 600 dpi), and the run stops if that file is absent
or its md5 is not the one recorded, so a fresh clone redraws the committed page and a stale or newer panel cannot be drawn
silently. With --rebuild the panels now on disk are ACCEPTED (a tracked PNG; else an untracked PNG, or the tracked PDF when that PNG is absent or older), every
panel that differs from the manifest is listed, and the manifest is rewritten. A placed PNG must be tracked: add an exact-path
`!` line to .gitignore and commit it with the page (python/checks/check_page_manifests.py reports any that is not).
Use matplotlib 3.11.1: other versions redraw every pixel (check the PNG Software tag).
"""
from __future__ import annotations
import os, re, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "python"))
from common import page_tools                                                     # noqa: E402
from common.page_tools import read_labs, imread_panel, write_page_manifest, resolve_panel, panel_dpi, _md5   # noqa: E402
from common.plot_style import use_house_style                                    # noqa: E402
use_house_style()

F2 = os.path.join(REPO, "figures", "figure_2")
L = os.path.join(F2, "links")
PAGE_W, PAGE_H = 6.85, 9.0
LEFT, TOP, BOTTOM = 0.030, 0.988, 0.012
HGAP, WGAP = 0.10, 0.055
PANEL_SCALE = 0.625
# The matrix (4.78 in drawn) and the F1 panel (1.58 in), with the letter of (D) in the gap between
FRAC_C, FRAC_D = 0.7600, 0.2737
# Read by zooming the PDF: drawn at their native pixels there. Their labels are small, and the 300 dpi the rest of the page is resampled to would blur them.
NATIVE_IN_PDF = {"cell_dcv_celltype_profile_banc_sp", "cell_dcv_peptide_cnn_s26_f1_banc", "cell_dcv_peptide_cnn_s26_f1_fafb"}

# A STACK entry has a list of (letter, stem) in place of the stem: its panels are drawn one above the other in that slot
# (VGAP apart), each at PANEL_SCALE and lettered; the first item of the tuple is ignored.
VGAP = 0.08
# rows of (letter, asset stem, slot fraction of the usable width). A letter with a suffix ("a_right") is an unlettered part of panel (A):
# it draws no tag of its own, so later letters do not shift, and its legend line reads "(A, right)".
# ---------------------------------------------------------------------------------------------------------------------------------
# THE PAGES: figure 2, figure 4, figure_S2 (written beside Figure 1) and figure_S12 (beside Figure 4).
# SAVED WIDTHS (the PANEL_SCALE contract: save at slot_in / 0.625). Usable width 6.54 in; a row of 2 gives up 0.18 in per slot, of 3
# 0.24 in, of 4 or more 0.12 in (build()). The widths each producer must use:
#   figure 2   (A) soma_dcv_known_peptides_superclass_banc, full width, saved 10.45 in (R: panels_soma_dcv_validation.R
#              panel_known_peptidergic(colour_by = "super_class_median")); (B, C) saved at their slots by the same file.
#              (D-F) exemplars_banc/cell_dcv_exemplar_<type>_banc, three per row at 1/3 each, slot 1.94 in -> saved 3.11 in
#              (panels_chosen_cell_types.R build_figure2_exemplars(), FIG2_TILE_SLOT_IN; rows and types in
#              data/derived/dcv_appearance/chosen_exemplars_fig2_banc.csv).
#   figure 4   row 1, three across at a 1.54 in drawn height: (A) cell_dcv_rd_exemplars_<ds> frac 0.25, slot 1.40 in -> saved <= 2.23 in
#              (panels_rd.py EX_TILE_IN); (B) cell_dcv_rd_pooling_<ds> frac 0.27, slot 1.53 in -> saved <= 2.45 in (pool_rd.py v2 figsize
#              2.35 x 2.50); (C) cell_dcv_rd_type_map_<ds> frac 0.48, slot 2.90 in -> saved <= 4.64 in (panels_rd.py type map figsize 5.0 x 2.60).
#              Row 2: the matrix (4.78 in drawn) and the supervised F1 panel (1.58 in), FRAC_C and FRAC_D above.
#   S2         (A, B) plane choice over metric anatomy, stacked in 5/24, slot 1.12 in -> saved <= 1.80 in; (C) 7/24; (D)
#              cell_dcv_triage_decile_test_banc 12/24, slot 3.03 in -> saved <= 4.85 in; (E-H) at the fracs in PAGES.
#   S12        rows 2 and 3 are declared row_gutter 0 (the slot IS the advance): each frac = (drawn width + the 0.14-0.16 in gap that
#              holds the next letter) / usable, so the full row fits the usable width. Drawn widths: (G, H) stack 3.22 in, (I) 1.37,
#              (J) 1.67, (K) 2.45, (L) 3.88 (assemble_s26.py BREADTH_W).
FRAC_SUP_GH, FRAC_SUP_F1 = 0.5136, 0.2308
FRAC_SUP_COEXP = 1.0 - FRAC_SUP_GH - FRAC_SUP_F1
FRAC_SUP_RNA = 0.4000
FRAC_SUP_BREADTH = 1.0 - FRAC_SUP_RNA
# Figure 4 row 1: exemplars, the cell-type map, pooling (input, space, then the test of the space)
FRAC_EX_R, FRAC_POOL_R, FRAC_MAP_R = 0.25, 0.27, 0.48


def _fig2_exemplar_rows():
    """Figure 2 (D-F): one row per class of chosen_exemplars_fig2_banc.csv (written by build_figure2_exemplars()), its two brain
    tiles then its nerve-cord tile, so the page and the renders cannot disagree about which types are shown."""
    import csv
    p = os.path.join(REPO, "data", "derived", "dcv_appearance", "chosen_exemplars_fig2_banc.csv")
    if not os.path.exists(p):
        raise SystemExit(f"FATAL figure_2: {p} ABSENT -- run build_figure2_exemplars() (R/figures/panels_chosen_cell_types.R)")
    with open(p) as fh:
        rd = csv.DictReader(fh)
        need = {"row", "scope", "cell_type"} - set(rd.fieldnames or [])
        if need:
            raise SystemExit(f"FATAL figure_2: {p} lacks column(s) {sorted(need)}")
        rows = list(rd)
    out = []
    for letter, cls in zip("def", ("known", "undescribed", "poor")):
        cts = [r["cell_type"] for r in rows if r["row"] == cls and r["scope"] == "brain"] + \
              [r["cell_type"] for r in rows if r["row"] == cls and r["scope"] == "vnc"]
        if len(cts) != 3:
            raise SystemExit(f"FATAL figure_2: {p} gives row {cls} {len(cts)} cell types, not 2 brain + 1 nerve cord")
        stub = lambda ct: "exemplars_banc/cell_dcv_exemplar_" + re.sub(r"[^A-Za-z0-9]+", "_", ct) + "_banc"
        out.append([(k, stub(ct), 1 / 3) for k, ct in zip((letter, letter + "_middle", letter + "_right"), cts)])
    return out


PAGES = {
    "figure_2": dict(
        title="Figure 2. Cell body NP-DCV density identifies DCV-rich cell types.",
        # (A) the known-peptide plot, each type median filled by super class; (B, C) saved at these slots by
        # R/figures/panels_soma_dcv_validation.R; (D-F) BANC exemplars, one row per class, two brain types then one nerve-cord type
        # (R/figures/panels_chosen_cell_types.R build_figure2_exemplars(); the types are in chosen_exemplars_fig2_banc.csv)
        lead=("DCVs that the triage network classifies as neuropeptidergic (Figure 1H) are henceforth considered neuropeptidergic DCVs "
              "(NP-DCVs). (A) Cell body NP-DCV density of the 72 BANC cell types with protein-level neuropeptide evidence (Kenyon cells "
              "excluded). Gray dots, neurons. Discs, cell-type medians, colored by super class. Diamonds, cell types with one neuron. "
              "Bars, interquartile range. Bold, DCV-rich cell types, classified on all neurons of the type (for LNd and lLN2P the "
              "median over all neurons of the type is below the threshold). Right of the vertical line, the known negative cell types "
              "C3 and Dm2, with no neuropeptide detected by single-cell RNA sequencing. In (A–C), dashed line, the DCV-rich threshold. "
              "Dotted lines, percentiles of scored neurons. (B) Median cell body NP-DCV density per cell type by region of the nervous "
              "system, in FAFB and BANC. Violet, cell types with protein-level evidence. Gray, all others (gold-brown above the "
              "threshold). Large labeled dots, example cell types, named by cell type or neuropeptide. Small dots (FAFB brain), cell "
              "types in the human review (Figure S1D), black if DCVs were observed and gray if not. (C) Distribution of cell body "
              "NP-DCV density among BANC neurons, by super class. (D–F) BANC cell types, two in the brain (left and middle columns, "
              "frontal view) and one in the nerve cord (right column, ventral view). (D) DCV-rich, with protein-level neuropeptide "
              "evidence. (E) DCV-rich, with no known neuropeptide. (F) DCV-poor, median below the 5th percentile of cell-type medians. "
              "Gray, up to six neurons per type rendered. Amber, whole-cell NP-DCV detections (subsampled). Under each name, the median "
              "percentile of the type's neurons by cell body density of all detected DCVs, and any known neuropeptide. Bold, DCV-rich. "
              "Insets, EM through one cell body, with NP-DCVs overlaid in amber. Scale bars, 100 µm (first brain and first nerve cord "
              "tile of D) and 500 nm (insets). See also Figures S3–S8."),
        rows=[[("a", "soma_dcv_known_peptides_superclass_banc", 1.0)],
              [("b", "soma_dcv_threshold_separation", 0.44), ("c", "soma_dcv_density_by_superclass_banc", 0.56)]]
             + [_fig2_exemplar_rows]),   # a callable: resolved in build(), so a bad exemplar table fails Figure 2 only
    "figure_4": dict(
        dir="figure_4",
        title="Figure 4. DCV appearance predicts cell type and identifies a subset of neuropeptides.",
        # the exemplars, the retrieval and the all-types map (input, the test of the space, then the space), the profiles and the
        # supervised network; the panels are those of the appearance rows the DCV-rich figure gave up, at the same slots
        lead=("BANC NP-DCVs. (A) The five NP-DCVs nearest the mean contrastive-network output of each cell type labeled in (C) and of"
              " held-out motor neurons. Tiles, 256 × 256 nm. (B) Fraction of neurons whose most similar neuron is of the same cell "
              "type, as a function of the number of NP-DCVs sampled per neuron (1,492 neurons of 399 held-out cell types). Black "
              "line, the contrastive network, trained so that sets of 64 NP-DCVs from two neurons of the same cell type give similar"
              " outputs (shaded band, range over random draws of NP-DCVs). Amber line, 13 measured features of each DCV (mask "
              "features). Gray line, the untrained network. Dotted line, chance. (C) UMAP of the mean network embeddings of all "
              "9,881 cell types with at least 2 neurons (1,696 of them DCV-rich), colored by appearance cluster (A1–A8). Black "
              "squares, neuroendocrine. Triangles, motor neurons. Open circles, labeled cell types. (D) Cell types with protein-level neuropeptide"
              " evidence (columns, neuropeptides in parentheses) and motor neurons. Top, median of six of the 19 measurements used "
              "for metric classes. Bottom, mean 64-dimensional embedding. Both as robust z-scores. Cell types are grouped by cluster "
              "in (C) (strip) and ordered by hierarchical clustering within each group. Bold, labeled in (A) and (C). After the gap, "
              "the mean of each appearance cluster of (C) over all its cell types. (E) Maximum F1 score per neuropeptide over "
              "held-out neurons (305 neurons, 72 cell types with protein-level evidence) for a supervised network trained on "
              "primary-neurite and linker NP-DCVs of 63 cell types (in parentheses, neurons with each neuropeptide). Gray bar, 95th "
              "percentile of a cell-type permutation null. Gold, Benjamini–Hochberg q < 0.05 on held-out cell types (15 of 21 "
              "neuropeptides). Red, neuropeptides found in a single cell type, tested on held-out neurons. Blue diamonds, AUC over "
              "cell types with RNA-level evidence. See also Figure S12."),
        rows=[[("a", "cell_dcv_rd_exemplars_banc", FRAC_EX_R), ("b", "cell_dcv_rd_pooling_banc", FRAC_POOL_R),
               ("c", "cell_dcv_rd_type_map_banc", FRAC_MAP_R)],
              # the matrix and the supervised F1 share a row, up to the page's right edge
              [("d", "cell_dcv_celltype_profile_banc_sp", FRAC_C), ("e", "cell_dcv_peptide_cnn_s26_f1_banc", FRAC_D)]]),
    "figure_S2": dict(
        dir="figure_1",
        title="Figure S2. The triage network. Related to Figure 1.",
        # ONE page: measurement (A, B), separation (C), decile test (D, facets re-saved shorter), the FULL
        # BANC test of the calls (E; Figure 1 draws its 5 + 5 metric classes and points here), then FAFB: the map (F) beside the triage
        # calls within the metric classes of both datasets (G, re-saved to the slot), and FAFB's test (H, its 3 + 3 most and least
        # soma-enriched metric classes). The FAFB diameter-by-call density (cell_dcv_triage_size_fafb) is off the page; its result is in the lead.
        lead=("(A) Electron micrographs of one DCV (from DNp32) across four serial-sections. Check mark on the section (z4092) where it "
              "is the largest (number of pixels the DCV covers below each micrograph). Below, the number of serial-sections each DCV "
              "spans (88% are in one). (B) DCV outline, axes and regions (with number of pixels in the core, shell, and ring regions). "
              "(C) Performance of the triage network on DCVs of cell types held out of training. Each curve is the receiver operating "
              "characteristic (ROC) for separating one triage class from the other three, in BANC (158,212 DCVs of 703 cell types). "
              "Below, area under the curve (AUC) for the network (net) and for a logistic regression on the 19 measurements (base), "
              "BANC and FAFB (101,280 DCVs of 508 cell types). (D) As Figure 1I, with held-out DCVs divided into ten equal groups "
              "(deciles) by the probability that the network assigns to the non-NP classes, 1 − p(NP), from the most NP-like (decile 1) "
              "to the least (decile 10). (E) The test of Figure 1I with every BANC metric class, ordered by cell body enrichment. (F–H) "
              "FAFB whole-cell DCVs, with a triage network, metric classes and maps fitted on FAFB alone. (F) As Figure 1H, for FAFB "
              "(945,022 DCVs from 690 neurons, EM at 8 nm, 18 metric classes, black dots for 1,699 DCV-rich cell types), with NP "
              "assigned at p(NP) ≥ 0.17. (G) Triage classifications of held-out DCVs of labeled cell types (BANC 151,842, FAFB 100,843) "
              "in each metric class of Figure 1H and (F), with classes grouped as enriched in DCV-poor neurons or not. (H) As Figure 1I "
              "(5,338,716 held-out DCVs in 8,413 neurons), with FAFB's three most and three least cell-body-enriched metric classes."),
        rows=[[("ab", [("a", "dcv_plane_choice_banccelldark3"), ("b", "dcv_metric_anatomy_banccelldark3")], 5 / 24),
               ("c", "cell_dcv_triage_separation_combined", 7 / 24), ("d", "cell_dcv_triage_decile_test_banc", 12 / 24)],
              [("e", "cell_dcv_triage_test_full_banc", 1.0)],
              [("f", "cell_dcv_triage_map_fafb", 0.686), ("g", "cell_dcv_triage_class_agreement_combined", 0.314)],
              [("h", "cell_dcv_triage_test_fafb", 1.0)]]),
    "figure_S12": dict(
        dir="figure_4",
        # ONE page (no figure spans two pages): the region / density maps re-saved two to a row
        # (npshare_rd.py NPSHARE_OVL_W), the FAFB type map at half width (panels_rd.py DCV_RD_TYPE_MAP_IN) beside the per-peptide maps
        # wrapped into two rows (NPSHARE_PEP_ROW_W / NPSHARE_PEP_NCOL); then the supervised network's panels
        title="Figure S12. The contrastive DCV network, the cell-type map and the supervised network. Related to Figure 4.",
        lead=("(A) As Figure 4B, for BANC and FAFB, comparing representations of a neuron's NP-DCVs. Black, the network of Figure 4. "
              "Blue, contrastive networks trained on sets of 32 or 64 NP-DCVs from two compartments of the same neuron (far). "
              "Magenta, features of the supervised network of Figure 4E. Dotted line, mask features. Dashed line, the untrained "
              "network. (B) Spearman correlation of cell-type medians of the 13 "
              "mask features between hemispheres (BANC 1,420, FAFB 1,814 cell types) and connectomes (1,105). Gray ticks, shuffle 95th "
              "percentile. (C) Cosine similarity (contrastive-network output) of a DCV to a neighbor in its own neuron minus that to a "
              "neighbor in another neuron, by physical distance. (D) How varied a neuron's NP-DCVs are in appearance, as the effective "
              "number of groups of similar-looking DCVs (regions of the network's DCV space) that they fall into. Dots, cell types not "
              "used in training (median over neurons), left vs. right side. (E, F) UMAP from Figure 4C colored by main region (E) and "
              "by median cell body NP-DCV density (F, gray if no cell body was scored). (G) As Figure 4C, but for FAFB, from a network "
              "trained on FAFB alone (8,568 cell types). (H) The map of Figure 4C once per neuropeptide expressed by at least 4 cell "
              "types. Color, cell types with protein-level evidence for it. Dark gray, other cell types with neuropeptide evidence. q, "
              "Benjamini–Hochberg q for clustering of these cell types. (I) As Figure 4E, for a network trained on FAFB alone (306 "
              "neurons, 60 cell types, with 5 of 20 outputs passing). (J–L) The network of Figure 4E. (J) Fraction of a cell type's "
              "neurons that score above threshold on each neuropeptide output (shading), for outputs that were significant on held-out "
              "cell types and for cell types that express 2 or more of those neuropeptides. Black outline, a neuropeptide that the cell "
              "type expresses. (K) Cell types with RNA-level (circle) or other non-protein (diamond) evidence, not used in training (17 "
              "pairs, 15 cell types). Printed, AUC and q. (L) Left, significant outputs with each neuron capped at n NP-DCVs. Right, "
              "cell types expressing a neuropeptide against the nearest cell type that does not, in the contrastive embedding (50 of 67 "
              "pairs, sign test, P = 3.4 × 10⁻⁵). BANC unless otherwise stated."),
        # citation order: compare, reproducibility, distance, mixedness, then the map colourings; three stacked
        # columns keep the six panels in one band of the page
        rows=[[("ab", [("a", "cell_dcv_rd_compare_combined"), ("b", "cell_dcv_axes_reproducibility_combined")], 0.415),
               ("cd", [("c", "cell_dcv_rd_distance_combined"), ("d", "cell_dcv_rd_mixedness_lr_combined")], 0.295),
               ("ef", [("e", "cell_dcv_rd_type_map_region_banc"), ("f", "cell_dcv_rd_type_map_density_banc")], 0.29)],
              # (G) over (H) beside (I) and (J), then (K) beside (L), re-saved at its slot (assemble_s26.py BREADTH_W)
              [("gh", [("g", "cell_dcv_rd_type_map_fafb"), ("h", "cell_dcv_rd_npshare_type_map_peptides_banc")], FRAC_SUP_GH),
               ("i", "cell_dcv_peptide_cnn_s26_f1_fafb", FRAC_SUP_F1), ("j", "cell_dcv_peptide_cnn_s26_coexpression_banc", FRAC_SUP_COEXP)],
              [("k", "cell_dcv_peptide_cnn_s26_rna_banc", FRAC_SUP_RNA), ("l", "cell_dcv_peptide_cnn_s26_breadth_banc", FRAC_SUP_BREADTH)]],
        row_gutter={1: 0.0, 2: 0.0}),
}



# bracketed panel letters in a panel's own collected text: "(a)", "(c-e)", "(h, i, j)"
_CAP = re.compile(r"(?<![A-Za-z0-9_])\(([a-m](?:(?:-|, )[a-m])*)(?=[);,])")


def _tracked(path):
    """The git-tracked files under `path` (repo-relative), or None, with a warning, when git cannot say."""
    import subprocess
    try:
        r = subprocess.run(["git", "-C", REPO, "ls-files", "--", path], capture_output=True, text=True)
        err = r.stderr.strip() if r.returncode else ""
    except OSError as e:
        r, err = None, str(e)
    if r is None or r.returncode:
        print(f"WARNING: `git ls-files` FAILED ({err or 'no message'}), so which panels are tracked is UNKNOWN: every panel falls "
              f"back to the PNG-or-newer-PDF rule and no untracked panel is reported.", flush=True)
        return None
    return set(r.stdout.split("\n"))


def _panel_files(name, out, stems, rebuild):
    """{panel key: file to read} for a page. REPRODUCE (default): the file the page manifest names, which must be present with
    the recorded md5. --rebuild: the file resolve_panel() picks from what is on disk, with every change from the manifest listed."""
    import json
    man_path = out + ".manifest.json"
    recorded = json.load(open(man_path)).get("assets", {}) if os.path.exists(man_path) else {}
    rel = lambda p: os.path.relpath(p, REPO)
    files, bad = {}, []
    tracked = _tracked(rel(L)) if rebuild else None   # None: not asked for (reproduce), or git could not say
    for k, stem in stems.items():
        png = os.path.join(L, f"{stem}_main.png")
        cands = [p for p in (png, png[:-4] + ".pdf") if rel(p) in recorded]
        if rebuild:
            # a TRACKED PNG is the panel: its file time is the checkout's, so the older-than-its-PDF rule says nothing about it
            f, note = (png, None) if tracked is not None and rel(png) in tracked and os.path.exists(png) else resolve_panel(png)
            if note:
                print("  " + note, flush=True)
            if not os.path.exists(f):
                bad.append(f"{rel(png)} (and its .pdf): absent")
                continue
            was = recorded.get(rel(f))
            if was is None:
                print(f"  PANEL CHANGED ({k}) {rel(f)}: not in the manifest" + (f", which names {rel(cands[0])}" if cands else ""), flush=True)
            elif was != _md5(f):
                print(f"  PANEL CHANGED ({k}) {rel(f)}: md5 {was[:8]} -> {_md5(f)[:8]}", flush=True)
            files[k] = f
            continue
        if not recorded:
            raise SystemExit(f"FATAL {name}: {rel(man_path)} is absent or names no asset, so there is no page to reproduce. "
                             f"Run with --rebuild to assemble from the panels on disk.")
        if len(cands) != 1:
            bad.append(f"{stem}: the manifest names {len(cands)} file(s) for this panel (the page's rows have changed)")
        elif not os.path.exists(cands[0]):
            bad.append(f"{rel(cands[0])}: ABSENT (recorded md5 {recorded[rel(cands[0])][:8]})")
        elif _md5(cands[0]) != recorded[rel(cands[0])]:
            bad.append(f"{rel(cands[0])}: md5 {_md5(cands[0])[:8]}, the manifest records {recorded[rel(cands[0])][:8]}")
        else:
            files[k] = cands[0]
    if bad:
        raise SystemExit(f"FATAL {name}: " + ("missing panels" if rebuild else f"the panels on disk are not the ones {rel(man_path)} "
                         f"records, so the committed page cannot be reproduced") + "\n  " + "\n  ".join(bad)
                         + ("" if rebuild else "\n  Restore the recorded file (git checkout -- <file>), or, if the panel was rebuilt "
                            "on purpose, run with --rebuild to accept the panels on disk and rewrite the manifest."))
    if rebuild and tracked is not None:
        for f in sorted(set(files.values())):
            if rel(f) not in tracked:
                print(f"  WARNING {name}: {rel(f)} is NOT TRACKED in git, so a clone cannot reproduce this page. Add an exact-path "
                      f"`!` line to .gitignore and commit the file with the page.", flush=True)
    return files


def build(name, rebuild=False):
    page_tools._DRAWN.clear()   # one page, one manifest: several pages in one process must not inherit each other's assets
    spec = PAGES[name]
    rows_spec = [r for row in spec["rows"] for r in (row() if callable(row) else [row])]   # a callable entry yields its rows now
    rows_ = [[tuple(e) + (None,) * (4 - len(e)) for e in row] for row in rows_spec]
    items = lambda e: e[1] if isinstance(e[1], list) else [(e[0], e[1])]   # (letter, stem) pairs of an entry, stack or not
    out = os.path.join(REPO, "figures", spec.get("dir", "figure_2"), name)   # a supplement lives beside its figure (S2 in figure_1)
    paths = _panel_files(name, out, {k: stem for row in rows_ for e in row for k, stem in items(e)}, rebuild)
    IM = {k: imread_panel(p, exact=True) for k, p in paths.items()}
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
                dpi = panel_dpi(paths[k])   # of the file read, not of a PNG beside it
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
                    fig.text((x - 0.02) / PAGE_W, yy / page_h, k.upper(), fontsize=8, fontweight="bold", va="top", ha="right")   # capital panel letters
                yy -= hh + VGAP
            x += usable_w * e[2]
        y -= h + HGAP
    fig.savefig(out + ".png", dpi=300)
    for shown in native:
        shown.set_interpolation("none")
    fig.savefig(out + ".pdf", dpi=300)
    plt.close(fig)
    write_page_manifest(out, REPO)
    txt = [spec["title"], "", spec["lead"], ""]
    for row in rows_:
        for k, stem in [p for e in row for p in items(e)]:
            line = f"({k[0].upper() + k[1:].replace('_', ', ')}) {stem}"
            lp = os.path.join(L, stem + ".labs.tsv")
            if os.path.exists(lp):
                kv = {k_: _CAP.sub(lambda m: "(" + m.group(1).upper(), v) for k_, v in read_labs(lp).items()}   # panel letters in capitals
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
    _args = [a for a in sys.argv[1:] if a != "--rebuild"]
    _unknown = [a for a in _args if a not in PAGES]
    if _unknown:
        raise SystemExit(f"FATAL: unknown page or flag {_unknown}; pages are {list(PAGES)}, the one flag is --rebuild")
    _failed = []
    for nm in (_args or list(PAGES)):
        # one page's failure must not stop the others
        try:
            build(nm, rebuild="--rebuild" in sys.argv[1:])
        except (SystemExit, Exception) as e:
            if not isinstance(e, SystemExit):
                import traceback
                traceback.print_exc()
            print(f"PAGE FAILED {nm}: {e if str(e) else type(e).__name__}", flush=True)
            _failed.append(nm)
    if _failed:
        raise SystemExit(f"FATAL: {len(_failed)} page(s) NOT built: {', '.join(_failed)} (see PAGE FAILED above)")
