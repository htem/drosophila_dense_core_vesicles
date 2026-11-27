"""Pool the per-fold cross-validation scores into the two numbers worth reporting.

MACRO (per-fold F1 averaged, with the spread) is the headline. It answers the question
cross-validation exists to answer -- how much does the score move when you change which
cutouts are held out -- and the sd is the error bar. Each fold counts once regardless of
how many objects it holds.

MICRO (counts summed across folds, then one P/R/F1) is the single aggregate over all
8,117 objects in all 46 cutouts. Tighter, and it is what people expect to see, but it is
dominated by the object-heavy cutouts and carries no spread.

They are reported together because they disagree in an informative way: a gap between
them means fold difficulty is correlated with fold size, i.e. the single-split number
depends on which cutouts the split happened to contain -- exactly the thing being tested.

  python pool_cv_results.py --dir results/cv_fafb
"""
import argparse, glob, json, os, re
import numpy as np, pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default="results/cv_fafb")
    ap.add_argument("--level", default="instance", choices=["instance", "voxel"])
    a = ap.parse_args()

    # "*cvf*", not "cvf*": the per-dataset runs tag their folds <ds>cvf<k> so that a
    # BANC checkpoint cannot be picked up by a FAFB glob. A pattern anchored at the
    # start silently matched nothing and reported "no per-fold metrics".
    fs = sorted(glob.glob(os.path.join(a.dir, "*cvf*_test_metrics.csv")))
    if not fs:
        raise SystemExit(f"no per-fold metrics in {a.dir}")
    # the fold number is parsed, not taken from a fixed character offset: basename[3]
    # was the "f" of "cvf0" only while every tag began "cvf".
    def _fold(f):
        m = re.search(r"cvf(\d+)_test_metrics\.csv$", os.path.basename(f))
        if not m:
            raise SystemExit(f"cannot read a fold number from {f}")
        return int(m.group(1))
    d = pd.concat([pd.read_csv(f).assign(fold=_fold(f)) for f in fs])
    d = d[d.level == a.level]
    print(f"{len(fs)} folds, level={a.level}\n")

    rows = []
    for t, g in d.groupby("threshold"):
        # MACRO: each fold's own F1, then mean and sd over folds
        f1 = g.f1.to_numpy(float)
        # MICRO: sum the raw counts first. instance level stores n_gt/detected/n_pred;
        # recall = detected/n_gt and precision = detected/n_pred is how prf() derives them
        # from the same columns, so summing counts is the correct pooled equivalent.
        if a.level == "instance":
            det, ngt, npr = g.detected.sum(), g.n_gt.sum(), g.n_pred.sum()
            p, r = det / npr, det / ngt
        else:
            tp, fp, fn = g.tp.sum(), g.fp.sum(), g.fn.sum()
            p, r = tp / (tp + fp), tp / (tp + fn)
        mf1 = 2 * p * r / (p + r) if (p + r) else 0.0
        rows.append(dict(threshold=t, macro_f1=f1.mean(), macro_sd=f1.std(ddof=1),
                         macro_min=f1.min(), macro_max=f1.max(),
                         micro_p=p, micro_r=r, micro_f1=mf1,
                         n_gt=int(g.n_gt.sum()) if "n_gt" in g else np.nan))
    out = pd.DataFrame(rows)
    print(out.to_string(index=False, float_format=lambda v: f"{v:,.4f}"))

    best = out.loc[out.macro_f1.idxmax()]
    print(f"\nbest macro F1 at threshold {best.threshold:g}: "
          f"{best.macro_f1:.4f} +/- {best.macro_sd:.4f} "
          f"(range {best.macro_min:.4f}-{best.macro_max:.4f}, n=5 folds)")
    print(f"  micro at the same threshold: {best.micro_f1:.4f} "
          f"(P {best.micro_p:.4f}, R {best.micro_r:.4f})")

    print("\nper-fold F1:")
    piv = d.pivot_table(index="fold", columns="threshold", values="f1")
    print(piv.to_string(float_format=lambda v: f"{v:,.4f}"))

    p = os.path.join(a.dir, f"pooled_{a.level}.csv")
    out.to_csv(p, index=False)
    print(f"\nwrote {p}")


if __name__ == "__main__":
    main()
