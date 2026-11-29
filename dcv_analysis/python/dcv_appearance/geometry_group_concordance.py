"""Cross-dataset concordance of the unsupervised geometry groups (figure 6b, per type) -> JSON for numbers.csv.

Do the same shared cell types land in geometry-enriched groups in both FAFB and BANC? Reports Spearman rho,
a Fisher odds ratio and agreement against a permutation null. The join is on type-name strings; a
mislabelled pair dilutes concordance, so the odds ratio is conservative.
Out: data/derived/dcv_appearance/geometry_group_concordance.json.   Run: python3 python/dcv_appearance/geometry_group_concordance.py
"""
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, fisher_exact

IN = "data/derived/dcv_appearance"


def main():
    fa = pd.read_csv(f"{IN}/fafb_geometry_celltype_assignment.csv")
    ba = pd.read_csv(f"{IN}/banc_geometry_celltype_assignment.csv")
    fg = pd.read_csv(f"{IN}/fafb_geometry_celltype_groups.csv")
    bg = pd.read_csv(f"{IN}/banc_geometry_celltype_groups.csv")
    fa["g"] = "g" + fa.group.astype(str); ba["g"] = "g" + ba.group.astype(str)
    fa["r"] = fa.g.map(dict(zip(fg.group, fg.frac_rich)))
    ba["r"] = ba.g.map(dict(zip(bg.group, bg.frac_rich)))
    j = fa.merge(ba, on="cell_type", suffixes=("_f", "_b")).dropna(subset=["r_f", "r_b"])
    rho, p = spearmanr(j.r_f, j.r_b)
    ef = j.r_f > fg.baseline_frac_rich.iloc[0]
    eb = j.r_b > bg.baseline_frac_rich.iloc[0]
    a, b = int((ef & eb).sum()), int((ef & ~eb).sum())
    c, d = int((~ef & eb).sum()), int((~ef & ~eb).sum())
    orr, pf = fisher_exact([[a, b], [c, d]])
    rng = np.random.default_rng(42)
    null = float(np.mean([((ef.values & rng.permutation(eb.values)) |
                           (~ef.values & ~rng.permutation(eb.values))).mean()
                          for _ in range(200)]))
    out = {"n_shared": int(len(j)), "spearman": float(rho), "p": float(p),
           "odds_ratio": float(orr), "fisher_p": float(pf),
           "agreement": float((a + d) / len(j)), "null_agreement": null}
    json.dump(out, open(f"{IN}/geometry_group_concordance.json", "w"), indent=2)
    print(f"OR {orr:.2f}, agreement {100*(a+d)/len(j):.1f}% vs null {100*null:.1f}%, "
          f"n={len(j):,}", flush=True)


if __name__ == "__main__":
    main()
