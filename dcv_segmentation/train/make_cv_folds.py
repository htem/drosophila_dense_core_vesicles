"""Build k-fold cross-validation splits over a dataset's soma ground-truth cutouts.

WHY. Every FAFB number we report rests on fafbtest_v3 -- SIX cutouts. That is too few to
separate model quality from which six cutouts happened to land in the split, and it gives
no spread to quote. Pooling k held-out folds predicts all 46 cutouts exactly once, each by
a model that never saw it, and the fold-to-fold scatter is the error bar.

PROTOCOL, per fold k:
  test  = fold k                      -- scored, never trained or selected on
  val   = VAL_N cutouts from fold k+1 -- checkpoint selection ONLY
  train = everything else
The inner val is what keeps this honest. Selecting the checkpoint on the same cutouts you
then score is the usual way a cross-validation quietly becomes optimistic, so the held-out
fold is never shown to the training loop at all.

STRATIFIED BY OBJECT COUNT, greedily packed from the largest cutout down.
These cutouts are wildly uneven -- the old BANC val split had one cutout carrying 87% of
its objects -- so a random partition would give folds whose scores differ by composition
rather than by model. Greedy packing keeps the folds within a few percent of each
other on object count.

The syn domain is NOT folded: there are only 8 syn cutouts and they are a different
annotation convention, so they stay at their fixed fafbsyntrain_v3 / fafbsynval_v3 split
in every fold. This cross-validates the SOMA score, which is what the comparison reports.

  python make_cv_folds.py --k 5 --prefix fafb
  python make_cv_folds.py --k 5 --prefix banc
"""
import argparse, glob, os
import numpy as np, zarr

HERE = os.path.dirname(os.path.abspath(__file__))
# --prefix selects BOTH the source lists and the output names. It used to select only the
# output names while SRC was pinned to FAFB, so `--prefix banc` wrote folds named banc_*
# that held FAFB cutouts -- a silent wrong answer, since every later step keys on the
# name. One entry per dataset; the soma lists are the ones folded (the syn domain keeps
# its fixed split in every fold, see the docstring).
SRC = {
    "fafb": ["dataset/fafbtrain_v3.lst", "dataset/fafbval_v3.lst", "dataset/fafbtest_v3.lst"],
    "banc": ["dataset/banctrain_v3.lst", "dataset/bancval_v3.lst", "dataset/banctest_v3.lst"],
}
OUT = os.path.join(HERE, "dataset", "cv")


def read_lst(p):
    return [l.strip().strip("'\"") for l in open(os.path.join(HERE, p)) if l.strip()]


def n_objects(path):
    """GT object count, the quantity folds are balanced on. Connected components are
    enough here -- this only has to RANK cutouts, not match the deployed instancing."""
    from scipy import ndimage as ndi
    v = zarr.open(path, mode="r")["volumes"]
    g = np.asarray(v["dcv_annot"][:])
    g = g > (127 if g.max() > 1 else 0)
    return int(ndi.label(g)[1])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--val-n", type=int, default=6)
    ap.add_argument("--prefix", default="fafb", choices=sorted(SRC))
    a = ap.parse_args()

    src = SRC[a.prefix]
    paths = []
    for s in src:
        paths += read_lst(s)
    paths = sorted(set(paths))
    print(f"{a.prefix}: {len(paths)} cutouts from {len(src)} lists")

    counts = {p: n_objects(p) for p in paths}
    order = sorted(paths, key=lambda p: -counts[p])
    # GREEDY, not round-robin: dealing a sorted list cyclically gives fold 0 the biggest
    # cutout on every pass, so it accumulates -- measured 2,483 objects against 1,068 for
    # fold 4. Assigning each cutout to the currently-lightest fold is the standard
    # longest-processing-time heuristic and lands them within a few percent.
    folds = [[] for _ in range(a.k)]
    load = [0] * a.k
    for p in order:
        j = int(np.argmin(load))
        folds[j].append(p)
        load[j] += counts[p]

    os.makedirs(OUT, exist_ok=True)
    print(f"\n{'fold':>5}{'cutouts':>9}{'objects':>10}")
    for k in range(a.k):
        test = folds[k]
        val = folds[(k + 1) % a.k][:a.val_n]
        train = [p for p in paths if p not in set(test) | set(val)]
        for tag, rows in (("train", train), ("val", val), ("test", test)):
            with open(os.path.join(OUT, f"{a.prefix}_f{k}_{tag}.lst"), "w") as f:
                for p in rows:
                    f.write(f"'{p}'\n")
        print(f"{k:>5}{len(test):>9}{sum(counts[p] for p in test):>10}"
              f"   (train {len(train)}, val {len(val)})")
    tot = sum(counts.values())
    print(f"\ntotal {tot:,} objects; every cutout is in exactly one test fold")
    print(f"wrote {a.k*3} lists to {OUT}")


if __name__ == "__main__":
    main()
