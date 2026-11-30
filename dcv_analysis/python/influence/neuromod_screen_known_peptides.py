"""Figure 7h call-outs: screen cell types whose neuropeptide is known at protein level.

Usage: python neuromod_screen_known_peptides.py [fafb|banc]. Keeps the screen rows (status ok, ranked by
rel_change) whose cell type carries a peptide in the ground-truth table at confidence >= 3, peptides joined
by "/". Writes data/derived/influence/neuromod_screen_known_peptide_types{,_banc}.csv; panels_neuromod_screen_distribution.R labels those
ranked within F6SD_KNOWN_RANK.
"""
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import os

import pandas as pd

from common.dcv_paths import REPO
from fetch.fetch_data import np_truth_file

B = REPO + "/"
GT = np_truth_file("gt_np_data.csv")   # local drosophila_neuropeptides clone, else fetched
PEPS = ["snpf","mip","asta","sifa","npf","ccha1","ccha2","dh31","dh44","dsk","pdf","proc","tk","astc","burs",
        "capa","crz","eh","ets","fmrfa","hug","itp","lk","ms","nplp1","orcokinin","spab","trissin","nplp2",
        "nplp3","nplp4","akh","ccap","dilp2"]
import sys
DS = sys.argv[1] if len(sys.argv) > 1 else "fafb"          # Figure 7h is drawn from BANC
assert DS in ("fafb", "banc"), DS
SUF = "_banc" if DS == "banc" else ""
S = pd.read_csv(B + f"data/derived/influence/neuromod_screen_final_unsigned_sil{SUF}.csv")
ok = S[S.status == "ok"].sort_values("rel_change", ascending=False).reset_index(drop=True); ok["rank"] = ok.index + 1
G = pd.read_csv(GT, low_memory=False); peps = [c for c in PEPS if c in G.columns]
G["conf"] = pd.to_numeric(G.neuropeptide_verified_confidence, errors="coerce")
rows = []
for ct, g in G[G.conf >= 3].groupby(G.cell_type.astype(str)):
    pp = sorted({p for p in peps if (g[p].astype(str) == "1").any()})
    if pp: rows.append(dict(cell_type=ct, peptides="/".join(pp), conf=int(g.conf.max())))
GTP = pd.DataFrame(rows)
if DS == "fafb":
    K = ok.merge(GTP, on="cell_type")
else:
    # BANC joins the ground truth through fafb_cell_type (BANC's own cell_type agrees with the per-neuron
    # FAFB match only ~91%), plus the type's own name, which is how nerve-cord (MANC-named) types match.
    import pyarrow.feather as ft
    A = ft.read_feather(B + "data/banc/banc_888_annotations_cache.feather", columns=["cell_type", "fafb_cell_type"])
    A["ct"] = A.cell_type.astype(str).str.replace(r"_[a-z]$", "", regex=True)
    alias = A.dropna(subset=["fafb_cell_type"]).groupby("ct").fafb_cell_type.agg(lambda v: set(map(str, v))).to_dict()
    g = GTP.set_index("cell_type")
    out = []
    for _, r in ok.iterrows():
        names = {r.cell_type} | alias.get(r.cell_type, set())
        hit = [n for n in names if n in g.index]
        if hit:
            pp = sorted({p for n in hit for p in g.loc[n, "peptides"].split("/")})
            out.append(dict(r, peptides="/".join(pp), conf=int(max(g.loc[n, "conf"] for n in hit)), gt_names="/".join(sorted(hit))))
    K = pd.DataFrame(out)
OUTK = B + f"data/derived/influence/neuromod_screen_known_peptide_types{SUF}.csv"
K.to_csv(OUTK, index=False)
print("wrote %s: %d types (%d peptide columns)" % (OUTK, len(K), len(peps)))
