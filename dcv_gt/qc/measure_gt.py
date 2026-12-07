"""Measure the ground truth from the annotation masks. No model, no threshold.

Objects use the DEPLOYED watershed at 16 nm (`pipeline_instance_labels`, the same call the
eval uses), not connected components -- CCA merges touching vesicles and undercounts by
roughly half. Diameter is the apparent diameter of each object's largest section.
"""
import glob, os, sys, numpy as np, pandas as pd, zarr
from scipy import ndimage as ndi

# Detector repository with the ground-truth zarrs: set DCV_DETECTOR_ROOT.
ROOT = os.environ.get("DCV_DETECTOR_ROOT", "/path/to/banc_dcv")
sys.path.insert(0, f"{ROOT}/eval/scripts")
import evaluate_model as E                                        # noqa: E402

G, D, STRIDE = f"{ROOT}/groundtruth", f"{ROOT}/dcv-gt", 2
SETS = {
 "FAFB SOMA GT": ([f"{G}/fafb/soma_gt_zarr/fafbsoma_relabel/{w}.zarr" for w in
                   pd.read_csv(f"{D}/fafb/fafb_soma_dcv_ground_truth_reannotated.csv").wk_id],
                  8.0, 40.0),
 "BANC SOMA GT": (sorted(glob.glob(f"{G}/banc/soma_gt_zarr/bancsoma/*.zarr")), 8.0, 45.0),
 "FAFB CELL GT": ([f"{G}/fafb/syn_gt_zarr/fafbdcvsyn{n:03d}.zarr" for n in range(1, 9)],
                  8.0, 40.0),
 "BANC CELL GT": (sorted(glob.glob(f"{G}/banc/syn_gt_zarr/*.zarr")), 8.0, 45.0),
}

rows = []
for name, (paths, nm_xy, nm_z) in SETS.items():
    for p in paths:
        if not os.path.isdir(p):
            continue
        v = zarr.open(p, mode="r")["volumes"]
        if "dcv_annot" not in v:
            continue
        gt = np.asarray(v["dcv_annot"])
        gt = gt > (127 if gt.max() > 1 else 0)
        if "cell_seg" in v:
            cell = np.asarray(v["cell_seg"]) > 0
            gt &= cell
            denom = int(cell.sum())
        else:
            denom = int(gt.size)
        um3 = denom * nm_xy * nm_xy * nm_z / 1e9
        r = dict(dataset=name, stack=os.path.basename(p)[:-5], cell_um3=um3,
                 annot_vox=int(gt.sum()))
        if gt.any():
            g16 = gt[:, ::STRIDE, ::STRIDE]
            # grid_nm IS NOT OPTIONAL. Seeding is defined in nm (SEED_MIN_DISTANCE_NM =
            # 32), and seed_params() falls back to GRID_NM = 8 when it is not passed -- so
            # striding to 16 nm and staying silent gives md 4 px = 64 nm, double the intended
            # spacing, which under-splits touching vesicles. Measured: 14% fewer objects over
            # six BANC cutouts. Every production and eval caller threads it; these GT summary
            # scripts were the only two that did not.
            lab = np.where(g16, E.pipeline_instance_labels(g16.astype(np.float32), 0.5,
                                                           grid_nm=nm_xy * STRIDE), 0)
            ids = np.unique(lab); ids = ids[ids > 0]
            objs = ndi.find_objects(lab)
            diam, nvox = [], []
            for i in ids:
                sl = objs[i - 1]
                if sl is None:
                    continue
                sub = lab[sl] == i
                diam.append(2 * np.sqrt(int(sub.sum(axis=(1, 2)).max()) / np.pi) * nm_xy * STRIDE)
                nvox.append(int(sub.sum()))
            r.update(n_obj=len(diam), med_vox=float(np.median(nvox)) if nvox else np.nan,
                     med_diam_nm=float(np.median(diam)) if diam else np.nan)
        else:
            r.update(n_obj=0, med_vox=np.nan, med_diam_nm=np.nan)
        r["rate"] = r["annot_vox"] / um3 if um3 else np.nan
        rows.append(r)
        print(f"  {name} {r['stack']:<18} {r['annot_vox']:>9,} vox  {r['n_obj']:>5} obj",
              end="\r", flush=True)

T = pd.DataFrame(rows)
T.to_csv("gt_measurements.csv", index=False)
print("\n")
for name, g in T.groupby("dataset", sort=False):
    print(f"{name}: {len(g)} cutouts | vox {g.annot_vox.sum():,} | obj {g.n_obj.sum():,} | "
          f"med_vox {g.med_vox.median():.0f} | med_diam {g.med_diam_nm.median():.0f} nm | "
          f"rate {g.rate.median():,.0f}")
