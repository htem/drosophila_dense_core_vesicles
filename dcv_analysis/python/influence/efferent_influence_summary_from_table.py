#!/usr/bin/env python3
"""Recompute the efferent brain-vs-cord influence summary FROM AN INFLUENCE TABLE.

python/influence/efferent_sensory_influence.py computes the K=3 truncated influence and its summary in one
pass, so its statistics cannot be applied to another table. This script takes the table as input,
so the same summary can be computed on the full-graph calculator table
(R/process/efferent_sensory_influence_calculator.R); read by panels_efferent_neuroendocrine.R.
Statistic: Spearman rho between brain and cord mean sensory-influence profiles, for endocrine and
motor efferents; the difference is tested by region shuffle, with an n-matched motor bootstrap.

--validate recomputes the summary from the hop table and diffs it against its committed JSON; run
it before trusting numbers on the calculator table.
--log1p is REQUIRED for the calculator table: the hop table is already log1p, the calculator table
is not, and the statistic averages before correlating (a mean is not transform-invariant).
Default is compare-and-print; --write <path> persists.

Usage:
  python3 python/influence/efferent_influence_summary_from_table.py --validate
  python3 python/influence/efferent_influence_summary_from_table.py \
      --table data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator.csv --log1p \
      --compare data/derived/influence/efferent_sensory_influence_cell_sub_class_summary.json
  ... add --write data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_summary.json
"""
import argparse, json, os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "data", "derived", "influence")
SEED = 42
HOP  = os.path.join(DATA, "efferent_sensory_influence_cell_sub_class.csv")
HOPJ = os.path.join(DATA, "efferent_sensory_influence_cell_sub_class_summary.json")



def load(path, do_log1p):
    """Influence table -> (table, inf_* matrix, sensory class names)."""
    # root_id as string: 18-digit ids read as doubles lose precision
    d = pd.read_csv(path, dtype={"root_id": str})
    infc = [c for c in d.columns if c.startswith("inf_")]
    if not infc:
        sys.exit(f"no inf_* columns in {path}")
    M = d[infc].to_numpy(dtype=np.float64)
    if do_log1p:
        M = np.log1p(M)
    return d, M, [c[4:] for c in infc]


def summarise(eff, Ml, names, seed=SEED, n_shuffle=2000, n_boot=2000):
    """The same statistic as efferent_sensory_influence.py lines 175-232."""
    rng = np.random.default_rng(seed)
    eff = eff.reset_index(drop=True)
    prof = lambda mask: Ml[mask.values].mean(0)
    res = {}
    for k in ("endocrine", "motor"):
        b = prof((eff.klass == k) & (eff.region == "central_brain"))
        c = prof((eff.klass == k) & (eff.region == "ventral_nerve_cord"))
        res[k] = dict(rho=float(spearmanr(b, c).statistic),
                      n_brain=int(((eff.klass == k) & (eff.region == "central_brain")).sum()),
                      n_cord=int(((eff.klass == k) & (eff.region == "ventral_nerve_cord")).sum()))
    obs = res["endocrine"]["rho"] - res["motor"]["rho"]

    null = []
    for _ in range(n_shuffle):
        d = {}
        for k in ("endocrine", "motor"):
            sub = eff.index[eff.klass == k].values
            # copy to a plain object array: shuffling an ArrowStringArray in place is unsafe
            reg = np.asarray(eff.loc[sub, "region"], dtype=object); rng.shuffle(reg)
            bm = np.zeros(len(eff), bool); cm = np.zeros(len(eff), bool)
            bm[sub[reg == "central_brain"]] = True
            cm[sub[reg == "ventral_nerve_cord"]] = True
            d[k] = spearmanr(Ml[bm].mean(0), Ml[cm].mean(0)).statistic
        null.append(d["endocrine"] - d["motor"])
    null = np.array(null)
    # add-one permutation P (never exactly 0)
    n_exceed = int((np.abs(null) >= abs(obs)).sum())
    p = float((n_exceed + 1) / (null.size + 1))

    nb, nc = res["endocrine"]["n_brain"], res["endocrine"]["n_cord"]
    mb = eff.index[(eff.klass == "motor") & (eff.region == "central_brain")].values
    mc = eff.index[(eff.klass == "motor") & (eff.region == "ventral_nerve_cord")].values
    sub_rhos = np.array([
        spearmanr(Ml[rng.choice(mb, min(nb, len(mb)), replace=False)].mean(0),
                  Ml[rng.choice(mc, min(nc, len(mc)), replace=False)].mean(0)).statistic
        for _ in range(n_boot)])

    res.update(dict(observed_difference=float(obs), region_shuffle_p=p,
                    region_shuffle_exceed=n_exceed, region_shuffle_n=int(null.size),
                    motor_nmatched_mean=float(sub_rhos.mean()),
                    motor_nmatched_lo=float(np.percentile(sub_rhos, 2.5)),
                    motor_nmatched_hi=float(np.percentile(sub_rhos, 97.5)),
                    endocrine_pctile_vs_nmatched=float((sub_rhos < res["endocrine"]["rho"]).mean() * 100),
                    sensory_classes=names, n_sensory_classes=len(names)))
    return res


KEYS = ["endocrine", "motor", "observed_difference", "region_shuffle_p",
        "motor_nmatched_mean", "motor_nmatched_lo", "motor_nmatched_hi",
        "endocrine_pctile_vs_nmatched", "n_sensory_classes"]


def show(res, ref=None, label=""):
    """Print the KEYS of a summary, with the reference value alongside if given."""
    print(f"\n{label}")
    for k in KEYS:
        v = res.get(k)
        if isinstance(v, dict):
            for kk in ("rho", "n_brain", "n_cord"):
                r = ref.get(k, {}).get(kk) if ref else None
                d = f"   (was {r:+.4f})" if isinstance(r, float) else (f"   (was {r})" if r is not None else "")
                print(f"  {k}.{kk:8s} = {v[kk]}{d}")
        else:
            r = ref.get(k) if ref else None
            d = f"   (was {r:.6g})" if isinstance(r, (int, float)) and ref else ""
            print(f"  {k:30s} = {v}{d}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table"); ap.add_argument("--log1p", action="store_true")
    ap.add_argument("--compare"); ap.add_argument("--write")
    ap.add_argument("--validate", action="store_true",
                    help="recompute from the HOP table and diff against its committed summary")
    a = ap.parse_args()

    if a.validate:
        eff, Ml, names = load(HOP, do_log1p=False)   # the hop table is already log1p
        got = summarise(eff, Ml, names)
        ref = json.load(open(HOPJ))
        show(got, ref, "VALIDATION -- recomputed from the hop table, against its committed summary")
        bad = [k for k in ("observed_difference", "region_shuffle_p") if abs(got[k] - ref[k]) > 1e-6]
        bad += [k for k in ("endocrine", "motor") if abs(got[k]["rho"] - ref[k]["rho"]) > 1e-9]
        print("\nVALIDATION:", "FAILED on " + ", ".join(bad) if bad else
              "rho and the headline statistics reproduce -- this script computes the producer's statistic")
        return 1 if bad else 0

    if not a.table:
        sys.exit("--table or --validate required")
    eff, Ml, names = load(a.table, a.log1p)
    got = summarise(eff, Ml, names)
    ref = json.load(open(a.compare)) if a.compare else None
    show(got, ref, f"{a.table}{' (log1p applied)' if a.log1p else ''}")
    if a.write:
        json.dump(got, open(a.write, "w"), indent=1)
        print(f"\nwrote {a.write}")
    else:
        print("\n(compare only -- pass --write <path> to persist)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
