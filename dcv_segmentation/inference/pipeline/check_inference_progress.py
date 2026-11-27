#!/usr/bin/env python3
"""Report FAFB/BANC inference progress and emit the --array spec to finish it.

A task is only resubmitted if some of ITS z sections lack a .done marker. Because
inference.py skips marked slices on startup, resubmitting a partly-done task is
cheap -- it recomputes only what is missing.

    python check_inference_progress.py --config ../configs/fafb_cell_783_v6.yaml
    python check_inference_progress.py --config ... --slices 20 --quiet
"""
import argparse, os, sys
import yaml


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", required=True)
    p.add_argument("--slices", type=int, default=20, help="must match SLICES in the .job")
    p.add_argument("--z-min", type=int, default=None, help="default: EM domain min")
    p.add_argument("--z-max", type=int, default=None, help="default: EM domain max")
    p.add_argument("--quiet", action="store_true", help="print only the --array spec")
    p.add_argument("--exclude", default="",
                   help="Comma/range list of task ids to leave OUT of the resubmit spec "
                        "(e.g. tasks being recovered elsewhere). Accepts '84,124,194-197'.")
    a = p.parse_args()

    cfg = yaml.safe_load(open(a.config))
    out = cfg["global_dcvs"]["path"].rstrip("/")
    prog = f"{out}_progress"

    z0, z1 = a.z_min, a.z_max
    if z0 is None or z1 is None:
        import tensorstore as ts
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from utils import open_tensorstore_vol
        ctx = ts.Context()
        v = open_tensorstore_vol(cfg["highres_em"]["path"], cfg["highres_em"]["mip"], ctx,
                                 coord_offset=cfg["highres_em"].get("coord_offset"))
        z0 = v.domain[2].inclusive_min if z0 is None else z0
        z1 = v.domain[2].exclusive_max if z1 is None else z1

    done = set()
    if os.path.isdir(prog):
        for f in os.listdir(prog):
            if f.startswith("z") and f.endswith(".done"):
                try: done.add(int(f[1:-5]))
                except ValueError: pass

    total = z1 - z0
    n_done = sum(1 for z in range(z0, z1) if z in done)
    ntasks = (total + a.slices - 1) // a.slices

    skip = set()
    for part in filter(None, (x.strip() for x in a.exclude.split(","))):
        if "-" in part:
            lo, hi = part.split("-"); skip.update(range(int(lo), int(hi) + 1))
        else:
            skip.add(int(part))

    incomplete = []
    for t in range(ntasks):
        if t in skip:
            continue
        s = z0 + t * a.slices
        e = min(s + a.slices, z1)
        missing = sum(1 for z in range(s, e) if z not in done)
        if missing:
            incomplete.append((t, missing, e - s))

    # collapse consecutive task ids into ranges for a compact --array spec
    ids = [t for t, _, _ in incomplete]
    spec, i = [], 0
    while i < len(ids):
        j = i
        while j + 1 < len(ids) and ids[j + 1] == ids[j] + 1:
            j += 1
        spec.append(str(ids[i]) if i == j else f"{ids[i]}-{ids[j]}")
        i = j + 1
    spec = ",".join(spec)

    if a.quiet:
        print(spec); return

    print(f"output   : {out}")
    print(f"progress : {prog}")
    print(f"z range  : [{z0}, {z1})   {total} sections, {a.slices} per task -> {ntasks} tasks")
    print(f"sections : {n_done:,}/{total:,} done ({100*n_done/max(total,1):.1f}%)")
    print(f"tasks    : {ntasks - len(incomplete)}/{ntasks} complete, {len(incomplete)} outstanding")
    if skip and not a.quiet:
        print(f"excluded   : {len(skip)} task ids (handled elsewhere)")
    if incomplete:
        worst = sorted(incomplete, key=lambda r: -r[1])[:8]
        print("\n  most-incomplete tasks (id: missing/total sections)")
        for t, m, n in worst:
            print(f"    {t:>4}: {m}/{n}")
        print(f"\nresubmit with:\n  sbatch --array={spec}%20 inference_v6.job")
    else:
        print("\nAll sections complete.")


if __name__ == "__main__":
    main()
