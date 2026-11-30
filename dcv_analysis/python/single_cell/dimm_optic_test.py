# RECOVERED 2026-11-14 for release provenance.
# Produces: data/derived/single_cell/dimm_optic_test.csv.  Run: python3 python/single_cell/dimm_optic_test.py
# Source: the Claude Science artifact store, artifact c2128fea-334b-4c5c-af82-106169081012 version 083b9ff6-88f5-46eb-b073-3199d15c12d9, which is
# BYTE-IDENTICAL (md5) to the committed data/derived/single_cell/dimm_optic_test.csv. The code below is that artifact's extracted lineage
# (producing session frame 3679e900-6c4d-41b5-8444-cdb909807b78, kernel env "dcv"), copied verbatim: it is the code that ran, not a rewrite.
# Not re-runnable from a public checkout: its per-cell gene counts (optic_dimm_genes.npz) are a session intermediate whose
# producer was not recovered.
# Paths resolve through dcv_path() keys and repo_file(); the output goes to data/derived/.
# Inputs:
#   (not public) optic_dimm_genes.npz, artifact-store version 6c5a1530-cd39-49a4-8d7f-c38f197c8c3e: per-cell raw counts of
#     dimm, amon, Pal2, 7B2, CrebA, svr and total UMI (`tot`) over the GSE156455 _main cells, with a leading pad element
#     dropped below; path from key optic_dimm_genes_npz (data/private/paths.csv). Its producer, a session cell, read
#     GSE156455_{matrix,features}_main from GEO and was not recovered.
#   (public) GEO GSE156455 GSE156455_metadata_main.tsv.gz (Kurmangaliyev et al. 2020) in
#     <singlecell_root>/GSE156455_kurmangaliyev_2020_et_al/ (data/sources/single_cell_sources.csv;
#     `python3 python/fetch/fetch_single_cell_atlases.py --execute` fetches it).
#   (repo) data/derived/single_cell/trio_rule_motor_neuroendocrine.csv (R/analysis/trio_rule_motor_neuroendocrine.R).
#
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import dcv_path, repo_file  # noqa: E402
from single_cell.build_single_cell_np_tables import singlecell_root  # noqa: E402

# Load the pre-computed per-cell gene counts (not a public file: a session intermediate, see header)
d = np.load(dcv_path("optic_dimm_genes_npz"))
tot = d["tot"][1:]
G = {g: d[g][1:] for g in d.files if g != "tot"}

# Metadata from GSE156455
SC = os.path.join(singlecell_root(), "GSE156455_kurmangaliyev_2020_et_al")
import gzip, csv
meta = [r for r in csv.reader(gzip.open(os.path.join(SC, "GSE156455_metadata_main.tsv.gz"), "rt"), delimiter="\t")]
hdr = meta[0]
rows = meta[1:]
ci = {c: i for i, c in enumerate(hdr)}

cls = np.array([r[ci["class"]] for r in rows])
tme = np.array([r[ci["time"]] for r in rows])

N = cls == "N"
TARGET = 2817
rng = np.random.default_rng(1)

sub = N & (tot >= TARGET)

def thin(counts, totals, target):
    p = np.clip(target / np.maximum(totals, 1), 0, 1)
    return rng.binomial(counts, p)

th = {g: thin(G[g][sub], tot[sub], TARGET) for g in ("dimm", "amon", "Pal2", "7B2", "CrebA", "svr")}
trio = (th["amon"] > 0) & (th["Pal2"] > 0) & (th["7B2"] > 0)

tsub = tme[sub]

# Reference data from committed table
g2 = pd.read_csv(repo_file("data", "derived", "single_cell", "trio_rule_motor_neuroendocrine.csv"))

out = []
for t in ["24h", "36h", "48h", "60h", "72h", "84h", "96h"]:
    m = tsub == t
    if m.sum() < 500:
        continue
    out.append({
        "atlas": "Kurmangaliyev optic (pupal)",
        "stage": t,
        "n_neurons": int(m.sum()),
        "frac_dimm": round(float((th["dimm"][m] > 0).mean()), 6),
        "frac_amon": round(float((th["amon"][m] > 0).mean()), 5),
        "frac_trio": round(float(trio[m].mean()), 5),
        "frac_CrebA": round(float((th["CrebA"][m] > 0).mean()), 5)
    })

for _, r in g2[g2.region.str.contains("2817") & (g2.group == "all neurons")].iterrows():
    out.append({
        "atlas": "Cachero nerve cord (adult)",
        "stage": "adult",
        "n_neurons": int(r.n_cells),
        "frac_dimm": round(float(r.frac_dimm_ds), 6),
        "frac_amon": round(float(r.frac_amon_ds), 5),
        "frac_trio": round(float(r.frac_all3_ds), 5),
        "frac_CrebA": round(float(r.frac_CrebA_ds), 5)
    })

b = g2[(g2.region == "central brain") & (g2.group == "all neurons")].iloc[0]
out.append({
    "atlas": "Allen central brain (adult)",
    "stage": "adult",
    "n_neurons": int(b.n_cells),
    "frac_dimm": round(float(b.frac_dimm_ds), 6),
    "frac_amon": round(float(b.frac_amon_ds), 5),
    "frac_trio": round(float(b.frac_all3_ds), 5),
    "frac_CrebA": round(float(b.frac_CrebA_ds), 5)
})

D = pd.DataFrame(out)
D.to_csv(repo_file("data", "derived", "single_cell", "dimm_optic_test.csv"), index=False)
