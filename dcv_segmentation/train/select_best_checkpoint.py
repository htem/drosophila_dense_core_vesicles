"""
select_best_checkpoint.py

Pick the best checkpoint of a run by a criterion chosen AFTER training.

train_v2.py writes best_model.pt using BEST_METRIC_DOMAIN/SELECT_ON as they
were set when the run started, and that choice has been wrong more than once:
Dice@0.5 mis-picked in three of three v1/v2 runs, and selecting on a single
domain can take an epoch that is strong on whole-cell while having quietly lost
soma. Every ckpt_epoch_*.pt carries val_ap_per_domain / val_dice_per_domain, so
the right epoch can be chosen later without re-running anything.

Usage
-----
python select_best_checkpoint.py <run_dir> [--metric ap|dice] [--domain mean|<name>]
"""
import argparse, glob, os, re
import torch


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--metric", default="ap", choices=["ap", "dice"])
    ap.add_argument("--domain", default="mean")
    ap.add_argument("--top", type=int, default=10)
    a = ap.parse_args()

    key = f"val_{a.metric}_per_domain"
    rows = []
    for f in sorted(glob.glob(os.path.join(a.run_dir, "ckpt_epoch_*.pt"))):
        d = torch.load(f, map_location="cpu")
        per = d.get(key)
        if not per:
            continue
        score = sum(per.values()) / len(per) if a.domain == "mean" else per.get(a.domain)
        rows.append((d["epoch"], score, dict(per), os.path.basename(f)))
    if not rows:
        raise SystemExit(f"no checkpoints with {key} in {a.run_dir}")

    doms = sorted(rows[0][2])
    rows.sort(key=lambda r: -r[1])
    print(f"{len(rows)} checkpoints   metric={a.metric}   domain={a.domain}\n")
    hdr = f'{"epoch":>6} {"score":>8}  ' + "  ".join(f"{d:>12}" for d in doms)
    print(hdr); print("-" * len(hdr))
    for ep, sc, per, _ in rows[: a.top]:
        print(f"{ep:>6} {sc:>8.4f}  " + "  ".join(f"{per[d]:>12.4f}" for d in doms))
    best = rows[0]
    print(f"\nBEST: epoch {best[0]}  {a.metric}({a.domain}) = {best[1]:.4f}   -> {best[3]}")
    # what the run itself saved, for comparison
    bm = os.path.join(a.run_dir, "best_model.pt")
    if os.path.exists(bm):
        d = torch.load(bm, map_location="cpu")
        per = d.get(key, {})
        sc = sum(per.values()) / len(per) if per else float("nan")
        print(f"best_model.pt is epoch {d.get('epoch')}  "
              f"(selected on {d.get('select_on','?')}/{d.get('best_metric_domain','?')})"
              f"  {a.metric}(mean) = {sc:.4f}")


if __name__ == "__main__":
    main()
