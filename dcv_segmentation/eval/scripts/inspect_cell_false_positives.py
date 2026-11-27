"""
inspect_cell_false_positives.py

Show what the whole-cell model detects that the annotator did not mark.

Precision against the new DCV-scale stacks is ~0.5, i.e. roughly half of the detected
objects have no ground-truth counterpart. Two explanations look identical in a metrics
table and completely different in the EM:

  a) the model over-detects -- the extras are membrane, mitochondria, clear vesicles
  b) the annotation is incomplete -- the extras are real DCVs that were missed

This crops the EM around false positives and lays them out as a grid, one figure per
volume, so the question can be settled by looking.

A false positive here is a predicted 3D object that overlaps NO annotated voxel, scored
against the UNFILTERED ground truth -- the point is "the annotator marked nothing here",
so applying a size floor to the GT first would manufacture false positives out of small
annotated objects.

Each panel is centred on the object's centroid at its largest z, and reports the object's
apparent diameter, its mean predicted probability, and the distance to the nearest
annotated DCV. That last number separates the two hypotheses further: a missed annotation
sits far from any marked object, whereas a split or halo artefact sits right on top of one.

Usage
-----
python inspect_cell_false_positives.py --checkpoint <ckpt> --threshold 0.7
python inspect_cell_false_positives.py --checkpoint <ckpt> --stacks 006 --order largest
"""

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import zarr
from matplotlib.patches import Rectangle
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # eval/, one up
#            from scripts/: every path below is written relative to EVAL, not to
#            the script's own directory, and this file moved down a level.
ROOT = os.path.dirname(HERE)
SYN = f"{ROOT}/groundtruth/fafb/syn_gt_zarr"
# --stacks defaults to the FAFB syn stacks; pass --out-dir for other datasets
FIG_DIR = f"{HERE}/figures/fafbsyn"

NM_PER_PX_8 = 8.0            # EM grid the crops are taken from
STRIDE = 2                   # instances are formed at 16 nm, as deployed
PRED_EDGE = "#eb6834"        # the detected object
GT_EDGE = "#2a78d6"          # an annotated DCV, when one is in frame
RC = {"font.family": "sans-serif",
      "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
      "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 7}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--checkpoint", required=True)
    p.add_argument("--stacks", nargs="*", default=["004", "006", "007"],
                   help=f"FAFB syn stack numbers under {SYN}")
    p.add_argument("--zarr", nargs="*", default=None,
                   help="Explicit GT zarr paths instead of --stacks, so the same figure "
                        "can be made for any dataset (e.g. the BANC syn cutouts)")
    p.add_argument("--z-nm", type=float, default=40.0,
                   help="Section thickness in nm, used for the anisotropic distance to "
                        "the nearest annotation (FAFB 40, BANC 45)")
    p.add_argument("--threshold", type=float, default=0.7)
    p.add_argument("--inst-overlap", type=float, default=0.25,
                   help="--mode fn only: the fraction of a GT object that must be predicted "
                        "foreground for it to count as detected. 0.25 is evaluate_model.py's "
                        "default, so the miss count here matches the one behind the reported "
                        "recall; pass a smaller value to see only the objects the model "
                        "does not touch at all.")
    p.add_argument("--mode", choices=["fp", "fn"], default="fp",
                   help="fp (default): predicted objects overlapping NO annotation -- what "
                        "the model finds that the annotator did not mark. fn: the mirror -- "
                        "ANNOTATED objects that no prediction overlaps, i.e. what the model "
                        "MISSED. For fn the reported probability is the model's mean "
                        "probability INSIDE the missed object, which separates a near-miss "
                        "(just under threshold) from something the model cannot see at all, "
                        "and 'nearest GT' becomes the distance to the nearest OTHER "
                        "annotated object.")
    p.add_argument("--coord-scale", type=float, default=1.0,
                   help="Multiply the reported x/y by this before printing, to convert the "
                        "zarr's grid into the resolution WebKnossos shows. fafbdcvsyn004 is "
                        "325 px at 8 nm but is viewed at 4 nm, so pass 2. z is never scaled "
                        "-- it is a slice index in both.")
    p.add_argument("--flip-xy", type=float, nargs=2, default=None, metavar=("W", "H"),
                   help="Mirror the SCALED x/y inside this extent: x -> W - x, y -> H - y. "
                        "WebKnossos shows these stacks with both axes reversed, so without "
                        "this the printed coordinate points at the opposite corner. For "
                        "fafbdcvsyn004 pass 650 650 (its 4 nm extent).")
    p.add_argument("--min-gt-diameter-px", type=float, default=0.0,
                   help="Drop GT objects below this apparent diameter (px of the zarr grid) "
                        "BEFORE scoring, using evaluate_model.filter_gt_by_size -- so the "
                        "figure can be put on the same inclusion convention as the eval. "
                        "6.3125 px = 50.5 nm at 8 nm, the training filter. Needed for stacks "
                        "annotated to a finer floor (fafbdcvsyn004 keeps 854 of 2,686 "
                        "objects); leave at 0 for DCV-scale stacks like 006/007, where it "
                        "would only discard real labels. Dropped objects become part of the "
                        "background, so predictions landing on them count as FALSE POSITIVES "
                        "-- that is the point, it is what the eval counts.")
    p.add_argument("--grid", type=int, default=5, help="grid is N x N")
    p.add_argument("--crop", type=int, default=96, help="crop size in 8 nm px")
    p.add_argument("--order", choices=["random", "largest", "confident"], default="random",
                   help="which false positives to show; random is the representative one")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--alpha", type=float, default=0.45,
                   help="Border opacity; lower keeps the EM underneath readable")
    p.add_argument("--ring", type=int, default=2,
                   help="Dilation in 8 nm px before contouring, so the border clears the object")
    p.add_argument("--out-dir", default=FIG_DIR)
    p.add_argument("--export-csv", action="store_true",
                   help="Also write EVERY false positive (not just the 25 plotted) as a CSV: "
                        "id, xyz, diameter, probability, distance to the nearest annotation. "
                        "Coordinates follow --coord-scale/--flip-xy, so they paste straight "
                        "into the viewer. Use it to audit a sample properly instead of "
                        "eyeballing a grid.")
    return p.parse_args()


def load_model_and_predict(ckpt, em):
    """Reuse evaluate_model.py so the prediction path cannot drift."""
    sys.argv = ["x", "--checkpoint", ckpt, "--lst", "x", "--tag", "x"]
    sys.path.insert(0, HERE)
    import evaluate_model as E
    a = E.parse_args()
    a.checkpoint = ckpt
    model, meta = E.load_model(a)
    prob = np.stack([E.predict_slice(model, em[z].astype(np.float32) / 255.0, a)
                     for z in range(em.shape[0])])
    return prob, meta, E


def upsample_labels(lab, shape):
    """16 nm instance labels -> the 8 nm grid of the EM/GT."""
    up = np.repeat(np.repeat(lab, STRIDE, axis=1), STRIDE, axis=2)
    return up[:, :shape[1], :shape[2]]


def false_positives(prob, gt, thr, E):
    """-> (labels at 16 nm, list of fp ids, gt foreground at 16 nm)

    The overlap test is done at FULL resolution: instances are formed at 16 nm (as
    deployed) but compared against the unsubsampled GT. Testing against gt[:, ::2, ::2]
    would drop the rim of a small annotated object and report a correct detection as a
    false positive -- precisely the error that would send an annotator chasing nothing.
    """
    k = STRIDE
    p16 = prob[:, ::k, ::k]
    g16 = gt[:, ::k, ::k]
    lab = E.pipeline_instance_labels(p16, thr)
    ids = np.unique(lab)
    ids = ids[ids > 0]
    if not len(ids):
        return lab, [], g16
    lab8 = upsample_labels(lab, gt.shape)
    hit = np.zeros(int(lab.max()) + 1, dtype=bool)
    fgl = lab8[gt]
    hit[np.unique(fgl[fgl > 0])] = True
    fp = [int(i) for i in ids if not hit[i]]
    return lab, fp, g16


def false_negatives(prob, gt, thr, E, inst_overlap):
    """-> (GT labels at 16 nm, list of missed gt ids, predicted foreground at 16 nm)

    The mirror of false_positives, and it uses THE EVAL'S OWN definition of a miss so the
    count here equals the one behind the reported recall: evaluate_model.instance_metrics
    calls a GT object detected when `covered / total >= inst_overlap` of its voxels are
    predicted foreground, at the 16 nm instancing grid. An any-overlap test instead reports
    ~2/3 as many misses -- the difference is GT objects that are clipped by a prediction but
    not really found, which are exactly the cases worth looking at.
    """
    k = STRIDE
    p16 = prob[:, ::k, ::k]
    g16 = gt[:, ::k, ::k]
    gl = E.pipeline_instance_labels(g16.astype(np.float32), 0.5)
    gl = np.where(g16, gl, 0)                     # as instance_metrics does
    ids = np.unique(gl)
    ids = ids[ids > 0]
    # THE PREDICTED FOREGROUND IS THE WATERSHED MASK, not prob >= thr. When
    # instance_metrics is given a pred_lab it sets `pred = pred_lab > 0`, and the deployed
    # watershed does not claim every voxel over threshold -- so using the raw threshold mask
    # here over-credits coverage and under-reports misses (128 against the eval's 144).
    pred16 = E.pipeline_instance_labels(p16, thr) > 0
    if not len(ids):
        return gl, [], pred16
    covered = np.atleast_1d(ndi.sum(pred16.astype(np.float32), gl, index=ids))
    total = np.atleast_1d(ndi.sum(np.ones_like(g16, dtype=np.float32), gl, index=ids))
    frac = covered / np.maximum(total, 1)
    fn = [int(i) for i, f in zip(ids, frac) if f < inst_overlap]
    return gl, fn, pred16


def object_stats(lab, prob16, fp_ids):
    """Per-object centroid (at its largest z), voxel count and mean probability."""
    out = {}
    objs = ndi.find_objects(lab)
    for i in fp_ids:
        sl = objs[i - 1]
        if sl is None:
            continue
        sub = lab[sl] == i
        per_z = sub.sum(axis=(1, 2))
        zbest = int(np.argmax(per_z))
        area = int(per_z[zbest])
        yy, xx = np.nonzero(sub[zbest])
        cy = yy.mean() + sl[1].start
        cx = xx.mean() + sl[2].start
        out[i] = dict(z=zbest + sl[0].start, y=cy, x=cx, area=area,
                      n_vox=int(sub.sum()),
                      diam_nm=2 * np.sqrt(area / np.pi) * NM_PER_PX_8 * STRIDE,
                      prob=float(prob16[sl][sub].mean()))
    return out


def scale_bar(ax, crop_px, nm=100):
    px = nm / NM_PER_PX_8
    x0, y0 = crop_px * 0.06, crop_px * 0.92
    ax.add_patch(Rectangle((x0, y0), px, max(1.2, crop_px * 0.016),
                           color="white", ec="black", lw=0.3, zorder=6))
    ax.text(x0 + px / 2, y0 - crop_px * 0.035, f"{nm} nm", color="white", fontsize=5.5,
            ha="center", va="bottom", zorder=6,
            path_effects=None)


def make_figure(stack, em, gt, prob, lab, fp_ids, stats, args, n_pred, n_gt_obj):
    # filter state goes in the name so a filtered run cannot overwrite an
    # unfiltered one -- they are different measurements of the same stack
    g = args.grid
    chosen = list(fp_ids)
    if args.order == "largest":
        chosen.sort(key=lambda i: -stats[i]["diam_nm"])
    elif args.order == "confident":
        chosen.sort(key=lambda i: -stats[i]["prob"])
    else:
        rng = np.random.default_rng(args.seed)
        rng.shuffle(chosen)
    chosen = [i for i in chosen if i in stats][:g * g]

    c = args.crop
    # anisotropic: 8 nm in xy, --z-nm between sections. Without `sampling` the transform
    # counts one section as one 8 nm step.
    gt_dist = ndi.distance_transform_edt(~gt,
                                         sampling=(args.z_nm, NM_PER_PX_8, NM_PER_PX_8))
    # every predicted object that overlaps no annotation, as one mask -- so a crop shows all
    # of them, not just the one it is centred on
    fp_mask16 = np.isin(lab, np.asarray(fp_ids, dtype=lab.dtype)) if len(fp_ids) else \
        np.zeros(lab.shape, bool)
    fig, axes = plt.subplots(g, g, figsize=(g * 1.5, g * 1.70), facecolor="white")
    plt.rcParams.update(RC)
    for ax in axes.ravel():
        ax.axis("off")
    for ax, i in zip(axes.ravel(), chosen):
        s = stats[i]
        # instance coords are 16 nm; the EM crop is 8 nm
        cy, cx, z = int(s["y"] * STRIDE), int(s["x"] * STRIDE), int(s["z"])
        y0 = int(np.clip(cy - c // 2, 0, em.shape[1] - c))
        x0 = int(np.clip(cx - c // 2, 0, em.shape[2] - c))
        ax.imshow(em[z, y0:y0 + c, x0:x0 + c], cmap="gray", vmin=0, vmax=255,
                  interpolation="nearest")
        # all non-overlapping predictions in frame: translucent orange border.
        # instance labels are 16 nm, the crop is 8 nm, so upsample before slicing.
        fp8 = np.repeat(np.repeat(fp_mask16[z], STRIDE, axis=0), STRIDE, axis=1)
        fp8 = fp8[y0:y0 + c, x0:x0 + c]
        # Dilate before contouring so the ring sits just OUTSIDE the object: a contour on
        # the exact mask lands on the vesicle rim and hides the very thing being judged.
        if fp8.any():
            ax.contour(ndi.binary_dilation(fp8, iterations=args.ring),
                       levels=[0.5], colors=[PRED_EDGE], linewidths=0.7, alpha=args.alpha)
        gm = gt[z, y0:y0 + c, x0:x0 + c]
        if gm.any():
            ax.contour(ndi.binary_dilation(gm, iterations=args.ring),
                       levels=[0.5], colors=[GT_EDGE], linewidths=0.7, alpha=args.alpha)
        # mark which one the title describes, offset so it does not cover the object
        ax.plot(cx - x0, cy - y0 - 9, "v", color=PRED_EDGE, ms=2.6, mew=0, alpha=0.55)
        d_nm = gt_dist[z, min(cy, gt.shape[1] - 1), min(cx, gt.shape[2] - 1)]
        # LOCAL coordinate, reported the way WebKnossos shows this stack: scaled by
        # --coord-scale (8 nm grid -> the viewing resolution) and mirrored by --flip-xy,
        # because WK displays these cutouts with x and y reversed. z is a slice index in
        # both frames and is never transformed. Not a dataset-global coordinate.
        wx, wy = cx * args.coord_scale, cy * args.coord_scale
        if args.flip_xy:
            wx, wy = args.flip_xy[0] - wx, args.flip_xy[1] - wy
        ax.set_title(f"{s['diam_nm']:.0f} nm  p={s['prob']:.2f}\n"
                     f"nearest GT {d_nm:.0f} nm\n"
                     f"xyz {wx:.0f},{wy:.0f},{z}",
                     fontsize=5.6, pad=1.5, linespacing=1.25)
        scale_bar(ax, c)

    fn = args.mode == "fn"
    fig.suptitle((f"{stack}: MISSED annotations at threshold {args.threshold:g}"
                  f"   ({len(fp_ids):,} of {n_pred:,} annotated objects have no overlapping "
                  f"prediction; {n_gt_obj:,} predicted)\n"
                  f"orange = annotated DCV the model MISSED (+ marks the one described), "
                  f"blue = annotated DCV; "
                  if fn else
                  f"{stack}: false positives at threshold {args.threshold:g}"
                  f"   ({len(fp_ids):,} of {n_pred:,} predicted objects match no annotation; "
                  f"{n_gt_obj:,} annotated)\n"
                  f"orange = every prediction overlapping no annotation (+ marks the one "
                  f"described), blue = annotated DCV; ")
                 + f"{args.order} sample of {len(chosen)}; "
                 f"xyz is LOCAL: " + (
                     f"x, y at {8/args.coord_scale:g} nm"
                     + (f", mirrored in {args.flip_xy[0]:g}x{args.flip_xy[1]:g}"
                        if args.flip_xy else "")
                     + "; z = slice index"),
                 fontsize=7.5, y=0.985)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    os.makedirs(args.out_dir, exist_ok=True)
    suf = f"_gtmin{args.min_gt_diameter_px:g}px" if args.min_gt_diameter_px > 0 else ""
    kind = "fn" if args.mode == "fn" else "fp"
    out = os.path.join(args.out_dir,
                       f"cell_{kind}_{stack}_thr{args.threshold:g}_{args.order}{suf}")
    fig.savefig(f"{out}.png", dpi=350, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"    wrote {out}.png")
    return chosen


def main():
    args = parse_args()
    plt.rcParams.update(RC)
    summary = []
    targets = ([(os.path.splitext(os.path.basename(z))[0], z) for z in args.zarr]
               if args.zarr else
               [(f"fafbdcvsyn{st}", f"{SYN}/fafbdcvsyn{st}.zarr") for st in args.stacks])
    for st, path in targets:
        print(f"\n[{st}]")
        v = zarr.open(path, "r")["volumes"]
        em = np.asarray(v["em"][:])
        gt = np.asarray(v["dcv_annot"][:]) > 127
        prob, meta, E = load_model_and_predict(args.checkpoint, em)
        if args.min_gt_diameter_px > 0:
            n_before = int(gt.sum())
            gt, n_kept, n_drop = E.filter_gt_by_size(gt, args.min_gt_diameter_px)
            print(f"    GT size filter >={args.min_gt_diameter_px:g}px -> kept {n_kept}, "
                  f"dropped {n_drop} objects "
                  f"({100*(1-gt.sum()/max(n_before,1)):.1f}% of voxels removed)")
        if args.mode == "fn":
            # the mirror: ANNOTATED objects no prediction touches. `lab` becomes the GT
            # labelling and `fp` the missed ids, so every downstream step -- stats, crops,
            # csv -- works unchanged; only what the contours mean is swapped.
            lab, fp, _ = false_negatives(prob, gt, args.threshold, E, args.inst_overlap)
            n_pred_obj = int(len(np.unique(
                E.pipeline_instance_labels(prob[:, ::STRIDE, ::STRIDE], args.threshold))) - 1)
            n_pred = int(len(np.unique(lab)) - 1)      # here: number of GT objects
            n_gt_obj = n_pred_obj
            stats = object_stats(lab, prob[:, ::STRIDE, ::STRIDE], fp)
            print(f"    {n_pred:,} annotated objects, {len(fp):,} MISSED by the model "
                  f"({100*len(fp)/max(n_pred,1):.1f}%);  {n_pred_obj:,} predicted")
        else:
            lab, fp, g16 = false_positives(prob, gt, args.threshold, E)
            n_pred = int(len(np.unique(lab)) - 1)
            gl = E.pipeline_instance_labels(g16.astype(np.float32), 0.5)
            n_gt_obj = int(len(np.unique(gl)) - (1 if (gl == 0).any() else 0))
            stats = object_stats(lab, prob[:, ::STRIDE, ::STRIDE], fp)
            print(f"    {n_pred:,} predicted objects, {len(fp):,} match no annotation "
                  f"({100*len(fp)/max(n_pred,1):.1f}%)")
        if stats:
            d = np.array([s["diam_nm"] for s in stats.values()])
            p = np.array([s["prob"] for s in stats.values()])
            w = "missed" if args.mode == "fn" else "FP"
            print(f"    {w} diameter: median {np.median(d):.0f} nm, "
                  f"p90 {np.percentile(d,90):.0f} nm")
            print(f"    {w} mean prob: median {np.median(p):.2f}"
                  + ("   (the model's probability INSIDE the missed object: low = unseen, "
                     "near-threshold = a near-miss)" if args.mode == "fn" else ""))
            print(f"    {w} >= 80 nm: {100*(d>=80).mean():.1f}%   "
                  f">= 50 nm: {100*(d>=50).mean():.1f}%")
            summary.append((st, n_pred, len(fp), np.median(d), 100*(d >= 80).mean()))
            if args.export_csv:
                import csv as _csv
                gtd = ndi.distance_transform_edt(
                    ~gt, sampling=(args.z_nm, NM_PER_PX_8, NM_PER_PX_8))
                cp = os.path.join(args.out_dir,
                                  f"cell_{'fn' if args.mode=='fn' else 'fp'}_{st}"
                                  f"_thr{args.threshold:g}"
                                  + (f"_gtmin{args.min_gt_diameter_px:g}px"
                                     if args.min_gt_diameter_px > 0 else "") + ".csv")
                with open(cp, "w", newline="") as fh:
                    w = _csv.writer(fh)
                    w.writerow(["id", "x", "y", "z", "diam_nm", "prob",
                                "nearest_gt_nm", "n_vox"])
                    for i, st_ in sorted(stats.items(), key=lambda kv: -kv[1]["prob"]):
                        cy, cx, zz = int(st_["y"] * STRIDE), int(st_["x"] * STRIDE), int(st_["z"])
                        wx, wy = cx * args.coord_scale, cy * args.coord_scale
                        if args.flip_xy:
                            wx, wy = args.flip_xy[0] - wx, args.flip_xy[1] - wy
                        w.writerow([i, int(wx), int(wy), zz, round(st_["diam_nm"], 1),
                                    round(st_["prob"], 4),
                                    int(gtd[zz, min(cy, gt.shape[1]-1), min(cx, gt.shape[2]-1)]),
                                    st_["n_vox"]])
                print(f"    wrote {cp}  ({len(stats):,} rows)")
            make_figure(st, em, gt, prob, lab, fp, stats, args, n_pred, int(n_gt_obj))
    if summary:
        _w = "missed" if args.mode == "fn" else "FP"
        print(f"\n{'stack':>8} {'nobj':>8} {_w:>8} {'%':>6} {'med diam':>12} {'>=80nm':>9}")
        for st, npred, nfp, med, big in summary:
            print(f"{st:>8} {npred:>8,} {nfp:>8,} {100*nfp/npred:>5.1f}% {med:>11.0f}n {big:>8.1f}%")


if __name__ == "__main__":
    main()
