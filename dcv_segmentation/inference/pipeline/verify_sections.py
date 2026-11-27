#!/usr/bin/env python3
"""Verify inference completeness from the DATA, with neighbour comparison.

Markers are unreliable: task 84 wrote z1700/1702/1703 on the cluster, exited
COMPLETED, and marked none of them. So a missing marker does not mean a missing
section.

But "has any data" is not enough either. OOM and TIMEOUT kill tasks mid-slab, so
a section can be HALF written -- enough to look non-empty, not enough to use.
A partial section is worse than an empty one because it silently corrupts counts.

So each section is scored against the local trend: coverage = its sampled nonzero
count divided by the median of nearby sections that ARE marked. Complete sections
sit near 1.0; partial ones sit well below.

    python verify_sections.py --config ../configs/fafb_cell_783_v6.yaml
    python verify_sections.py --config ... --quiet      # z list needing rerun
"""
import argparse, os, sys
import numpy as np, tensorstore as ts, yaml

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--stride", type=int, default=32)
    p.add_argument("--min-coverage", type=float, default=0.55,
                   help="fraction of the local marked median below which a section "
                        "counts as PARTIAL and must be recomputed")
    p.add_argument("--window", type=int, default=40,
                   help="+/- sections used for the local marked median")
    p.add_argument("--quiet", action="store_true")
    p.add_argument("--out", default="/tmp/sections_needing_rerun.txt")
    a = p.parse_args()

    cfg = yaml.safe_load(open(a.config))
    out = ts.open({"driver": "zarr",
                   "kvstore": {"driver": "file", "path": cfg["global_dcvs"]["path"]}}).result()
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from utils import open_tensorstore_vol
    em = open_tensorstore_vol(cfg["highres_em"]["path"], cfg["highres_em"]["mip"],
                              ts.Context(), coord_offset=cfg["highres_em"].get("coord_offset"))
    d = em.domain
    Z0, Z1 = int(d[2].inclusive_min), int(d[2].exclusive_max)
    X0, X1 = int(d[0].inclusive_min), int(d[0].exclusive_max)
    Y0, Y1 = int(d[1].inclusive_min), int(d[1].exclusive_max)
    k = a.stride
    prog = f"{cfg['global_dcvs']['path'].rstrip('/')}_progress"
    marked = {int(f[1:-5]) for f in os.listdir(prog)
              if f.startswith("z") and f.endswith(".done")} if os.path.isdir(prog) else set()

    nz = {}
    for i, z in enumerate(range(Z0, Z1)):
        v = np.asarray(out[X0:X1:k, Y0:Y1:k, z].read().result())
        nz[z] = int((v > 0).sum())
        if not a.quiet and i % 250 == 0:
            print(f"  scanned {i}/{Z1-Z0}  (z={z}, nonzero {nz[z]:,})", flush=True)

    complete, partial, empty = [], [], []
    for z in range(Z0, Z1):
        ref = [nz[w] for w in range(z - a.window, z + a.window + 1)
               if w in marked and w in nz and nz[w] > 0]
        med = np.median(ref) if ref else 0
        if nz[z] == 0:
            empty.append(z)
        elif med and nz[z] < a.min_coverage * med:
            partial.append(z)
        else:
            complete.append(z)

    rerun = sorted(set(empty) | set(partial))
    if a.quiet:
        print(",".join(map(str, rerun))); return
    c = Z0
    cs = set(complete)
    while c in cs: c += 1
    print(f"\nz {Z0}..{Z1-1}   stride {k}   min-coverage {a.min_coverage}")
    print(f"  markers present      : {len(marked):,}")
    print(f"  COMPLETE             : {len(complete):,}")
    print(f"  PARTIAL (needs rerun): {len(partial):,}   <- looked non-empty, under-filled")
    print(f"  EMPTY   (needs rerun): {len(empty):,}")
    print(f"  complete but unmarked: {len([z for z in complete if z not in marked]):,}"
          f"   <- marker bug, already done")
    print(f"\nCONTIGUOUS COMPLETE from z={Z0} to z={c-1}  ({c-Z0:,} sections)")
    with open(a.out, "w") as fh:
        fh.write("\n".join(map(str, rerun)))
    print(f"sections needing rerun written to {a.out}  ({len(rerun)})")
    if partial[:15]:
        print(f"  sample PARTIAL: {partial[:15]}")

if __name__ == "__main__":
    main()
