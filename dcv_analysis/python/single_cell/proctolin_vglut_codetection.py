#!/usr/bin/env python3
"""Do proctolin-positive motor-neuron transcriptomes also carry VGlut? (A. Crown's comment on the 2026-11-05 draft; ASB 2026-11-22)

Fly motor neurons are glutamatergic, so "motor neurons co-transmit proctolin" predicts that the Proc-positive motor
transcriptomes also detect VGlut. Adult central brain only (Allen et al. 2026 per-cell cache): the nerve-cord arm of
python/connectivity/proctolin_motor_enrichment.py is a per-gene summary without per-cell VGlut. The motor call is that producer's
(rhea AND futsch AND twit detected). Reported: P(VGlut | Proc, motor), P(VGlut | no Proc, motor), the same for
non-motor neurons, a Fisher test within motor neurons, and the depth-matched (ds_) versions where the cache has them.

    python3 python/single_cell/proctolin_vglut_codetection.py
Writes: data/derived/single_cell/proctolin_vglut_codetection.csv
"""
import os, sys
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join("data", "derived", "single_cell", "proctolin_vglut_codetection.csv")
MOTOR = ["det_rhea", "det_futsch", "det_twit"]


def _ext(key, fname):
    import csv
    roots = {r["key"]: r["path"] for r in csv.DictReader(open(os.path.join("data", "private", "paths.csv")))}
    root = os.environ.get("DCV_" + key.upper()) or roots.get(key + "_root") or roots.get(key)
    if not root: raise SystemExit(f"cannot resolve the {key} root; add it to data/private/paths.csv")
    return os.path.join(root, fname)


def _tf(col):
    return col if col.dtype == bool else col.astype(str).str.strip().str.upper().isin(["TRUE", "1", "T"])


allen = _ext("allen", "allen_percell_brain.csv.gz")
if not os.path.exists(allen) or os.path.getsize(allen) == 0: raise SystemExit(f"{allen} missing or an online-only placeholder")
hdr = pd.read_csv(allen, nrows=0).columns.tolist()
rows = []
for pre, label in (("det_", "detected (>= 1 read)"), ("ds_", "depth-matched")):
    cols = [pre + "Proc", pre + "VGlut"]
    if not all(c in hdr for c in cols):
        print(f"WARNING no {pre} columns for Proc and VGlut -- the {label} rows are omitted", file=sys.stderr); continue
    pc = pd.read_csv(allen, usecols=MOTOR + cols, low_memory=False)
    mn = _tf(pc[MOTOR[0]]) & _tf(pc[MOTOR[1]]) & _tf(pc[MOTOR[2]])
    proc, vg = _tf(pc[cols[0]]), _tf(pc[cols[1]])
    for pop, m in (("motor", mn), ("non-motor", ~mn)):
        a, b = int((proc & vg & m).sum()), int((proc & ~vg & m).sum()); c, d = int((~proc & vg & m).sum()), int((~proc & ~vg & m).sum())
        odds, p = fisher_exact([[a, b], [c, d]])
        rows.append(dict(atlas="Allen et al. 2026 (adult central brain)", measure=label, population=pop, n=int(m.sum()), n_proc=a + b,
                         frac_proc=(a + b) / m.sum(), frac_vglut=(a + c) / m.sum(), frac_vglut_given_proc=a / (a + b) if a + b else float("nan"),
                         frac_vglut_given_no_proc=c / (c + d) if c + d else float("nan"), frac_proc_given_vglut=a / (a + c) if a + c else float("nan"),
                         odds_ratio=odds, p_fisher=p))
if not rows: raise SystemExit("nothing computed")
t = pd.DataFrame(rows); t.to_csv(OUT, index=False)
print(t.drop(columns=["atlas"]).round(3).to_string(index=False))
