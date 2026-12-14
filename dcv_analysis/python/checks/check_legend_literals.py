#!/usr/bin/env python3
"""Compare the statistics typed into legend leads with manuscript/preprint/numbers.csv.

The `lead =` prose of a page is typed text, so a number in it does not move when the analysis does. CHECKS maps a
phrase of a lead, with `{}` where a number sits, to the numbers.csv variables that should fill it, in order.
  MISMATCH  the phrase is in the lead with other numbers than numbers.csv holds (exit 1).
  WORDING   the phrase is not in the lead (reworded or removed): update CHECKS. Reported, not a failure.
Leads read: R/figures/assemble_manuscript.R (by `file = "supplement-N"`, or by the `.save()` tag for a main figure
written as "figure_N") and python/page_assembly/assemble_pages.py (by PAGES key). A number with no row in CHECKS is NOT checked; the summary prints the coverage.

    python3 python/checks/check_legend_literals.py
"""
from __future__ import annotations

import ast
import csv
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R_SRC, PY_SRC = "R/figures/assemble_manuscript.R", "python/page_assembly/assemble_pages.py"
NUM = r"([0-9][0-9,.]*%?(?:–[0-9][0-9,.]*%?)?)"     # 109,406 / 3.8% / 5.1-7.3 with an en dash

# (lead, phrase, variables). A lead is "supplement-N" or "figure_N" (R; a python PAGES key takes precedence) or a PAGES key (python).
CHECKS = [
    ("supplement-1", "(A) FAFB ({}), frontal view. (B) BANC ({}, {} in the nerve cord, with {} drawn",
     ["fafb_soma_gt_somata", "banc_soma_gt_somata", "banc_soma_gt_somata_vnc", "banc_soma_gt_somata_placed"]),
    ("supplement-1", "Human review of {} FAFB and {} type-matched BANC cell bodies", ["fafb_soma_dcv_reviewed_drawn", "banc_soma_dcv_reviewed"]),
    ("supplement-1", "per neuron (AUC {}, n = {}) and per cell type (AUC {}, n = {} types)",
     ["review_auc_neuron", "review_roc_neurons", "review_auc_celltype", "review_roc_celltypes"]),
    ("supplement-9", "({} neurons, all neurons {}, odds ratio per 10-fold density {}, 95% CI {})",
     ["cyt_population_neurons_fafb", "cyt_share_all_neurons_fafb", "cyt_density_or_fafb", "cyt_density_or_ci_fafb"]),
    ("supplement-9", "({} of {} type pairs,", ["cyt_app_cells_above", "cyt_app_cells_n"]),
    ("supplement-9", "Processes carry {} times (95% CI {}) the NP-DCVs per µm where they contact another cell body ({} processes)",
     ["cyt_contact_dcv_rr", "cyt_contact_dcv_rr_ci", "cyt_contact_n_proc"]),
    ("supplement-9", "({} neurons) and is not DCV-rich", ["dng28_neurons_banc"]),
    ("supplement-11", "({} neurons, {} fusion sites). Fusion sites, {}-fold 0.2–1 µm and {}-fold beyond 1 µm",
     ["slnv_fusion_neurons", "slnv_fusion_sites_n", "slnv_fusion_perisynaptic_oe", "slnv_fusion_extrasynaptic_oe"]),
    ("figure_4", "Spearman rho over {} (neuroendocrine) and {} (motor) sensory channels",
     ["brain_cord_agreement_channels_neuroendocrine", "brain_cord_agreement_channels_motor"]),
    ("figure_2", "of the {} BANC cell types with protein-level neuropeptide evidence", ["known_pep_protein_types_banc"]),
    ("figure_7", "all {} cell types with at least 2 neurons ({} of them DCV-rich)", ["celltype_map_types_banc", "celltype_map_types_dcv_rich_banc"]),
    ("figure_7", "({} neurons of {} held-out cell types)", ["rd_heldout_neurons_banc", "rd_heldout_types_banc"]),
    ("figure_7", "({} neurons, {} cell types with protein-level evidence)", ["sup_eval_population_neurons_banc", "sup_eval_population_types_banc"]),
    ("figure_7", "linker NP-DCVs of {} cell types", ["sup_types_n"]),
    ("figure_7", "({} of {} neuropeptides)", ["sup_heads_pass_heldout_n", "sup_heads_heldout_n"]),
    ("figure_S2", "({} are in one)", ["single_section_pct"]),
    ("figure_S2", "in BANC ({} DCVs of {} cell types)", ["triage_heldout_dcvs_banc", "triage_heldout_types_banc"]),
    ("figure_S2", "BANC and FAFB ({} DCVs of {} cell types)", ["triage_heldout_dcvs_fafb", "triage_heldout_types_fafb"]),
    ("figure_S2", "({} DCVs from {} neurons, EM at 8 nm, {} metric classes, black dots for {} DCV-rich cell types), with NP assigned at p(NP) ≥ {}.",
     ["appearance_corpus_vesicles_fafb", "appearance_corpus_neurons_fafb", "metric_classes_n_fafb", "rich_map_types_fafb", "triage_np_threshold_fafb"]),
    ("figure_S2", "(BANC {}, FAFB {}) in each metric class", ["triage_class_agreement_dcvs_banc", "triage_class_agreement_dcvs_fafb"]),
    ("figure_S2", "({} held-out DCVs in {} neurons)", ["calls_test_dcvs_fafb", "calls_test_neurons_fafb"]),
    ("figure_S20", "(BANC {}, FAFB {} cell types) and connectomes ({})", ["axes_two_sided_types_banc", "axes_two_sided_types_fafb", "axes_shared_types"]),
    ("figure_S20", "trained on FAFB alone ({} cell types)", ["celltype_map_types_fafb"]),
    ("figure_S20", "({} neurons, {} cell types, with {} of {} outputs passing)",
     ["sup_eval_population_neurons_fafb", "sup_eval_population_types_fafb", "sup_heads_pass_heldout_n_fafb", "sup_heads_heldout_n_fafb"]),
    ("figure_S20", "({} pairs, {} cell types)", ["sup_rna_pairs_n", "sup_rna_types_n"]),
    ("figure_S20", "({} of {} pairs, sign test", ["sup_lookalike_pairs_carrier_higher_n", "sup_lookalike_pairs_n"]),
]


def r_lead(src: str, page: str):
    """The string literals of the `lead = paste(...)` that follows `file = "<page>"`, joined as paste() joins them.
    A main figure has no `file =`: "figure_N" is found by its `.save(.tags(fig), N,` call."""
    main = re.fullmatch(r"figure_(\d+)", page)
    if main:
        hit = re.search(r'\.save\(\.tags\(fig\), "?%s"?,' % main.group(1), src)
        at = hit.start() if hit else -1
    else:
        at = src.find('file = "%s"' % page)
    m = re.compile(r"lead\s*=\s*paste\(").search(src, at) if at >= 0 else None
    if not m:
        return None
    depth, parts = 1, []
    for t in re.finditer(r'"((?:[^"\\]|\\.)*)"|[()]', src[m.end():]):
        if t.group(0) in "()":
            depth += 1 if t.group(0) == "(" else -1
            if depth == 0:
                break
        elif depth == 1:
            parts.append(re.sub(r"\\u([0-9a-fA-F]{4})", lambda u: chr(int(u.group(1), 16)), t.group(1)))
    return " ".join(parts)


def py_leads(src: str) -> dict:
    """{page: lead} from the PAGES dict, read from the syntax tree (nothing is imported or run)."""
    out = {}
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.Dict):
            for k, v in zip(node.keys, node.values):
                if isinstance(k, ast.Constant) and isinstance(v, ast.Call):
                    for kw in v.keywords:
                        if kw.arg == "lead":
                            out[k.value] = ast.literal_eval(kw.value)
    return out


def main() -> int:
    with open(os.path.join(REPO, "manuscript/preprint/numbers.csv"), newline="") as fh:
        numbers = {r["variable_name"]: r["value"] for r in csv.DictReader(fh)}
    r_src = open(os.path.join(REPO, R_SRC)).read()
    leads = py_leads(open(os.path.join(REPO, PY_SRC)).read())
    mismatch, wording, n_ok, n_num = [], [], 0, 0
    for page, phrase, names in CHECKS:
        lead = leads.get(page) if page in leads else r_lead(r_src, page)
        absent = [n for n in names if n not in numbers]
        if lead is None or absent:
            wording.append("%s: %s" % (page, "lead NOT FOUND" if lead is None else "no numbers.csv row for " + ", ".join(absent)))
            continue
        m = re.search(NUM.join(re.escape(p) for p in phrase.split("{}")), lead)
        if not m:
            wording.append('%s: phrase not in the lead: "%s"' % (page, phrase))
            continue
        n_num += len(names)
        diff = ["%s: lead %s, numbers.csv %s" % (n, got, numbers[n]) for n, got in zip(names, m.groups()) if got != numbers[n]]
        if diff:
            mismatch.append('%s "%s"\n      ' % (page, m.group(0)) + "\n      ".join(diff))
        else:
            n_ok += 1
    print("check_legend_literals: %d phrase(s) of %d lead(s), %d number(s) compared with numbers.csv -- %d phrase(s) agree, "
          "%d MISMATCH, %d not comparable. Numbers outside these phrases are NOT checked."
          % (len(CHECKS), len({c[0] for c in CHECKS}), n_num, n_ok, len(mismatch), len(wording)))
    for x in mismatch:
        print("  MISMATCH " + x)
    for x in wording:
        print("  WORDING  " + x + "  -> update CHECKS in this file")
    return 1 if mismatch else 0


if __name__ == "__main__":
    sys.exit(main())
