"""inspect_gt.py -- inventory of the painted soma ground truth for the VesiclePy comparison (ROADMAP §766).

Reads (never writes) KMD's soma cutouts listed in the 5-fold cross-validation test lists
  <KD>/train/dataset/cv/{fafb,banc}_f{0..4}_test.lst
and writes one row per cutout: dataset, fold, zarr name, array shapes, the label values in
volumes/dcv_annot (binary mask or instance ids?), cell_seg values, EM range, and the number of
3D connected components in the annotation. This is what the scoring harness must agree with.

    /home/ab714/.conda/envs/dcvssl/bin/python inspect_gt.py <KD root> <out.csv>
"""
import glob
import os
import re
import sys
import warnings

import numpy as np
import pandas as pd
import zarr
from scipy import ndimage as ndi

kd_root, out_csv = sys.argv[1], sys.argv[2]
cv_dir = os.path.join(kd_root, "train", "dataset", "cv")

rows = []
for dataset in ["fafb", "banc"]:
    test_lists = sorted(glob.glob(os.path.join(cv_dir, f"{dataset}_f*_test.lst")))
    assert len(test_lists) == 5, f"{dataset}: expected 5 test folds, found {len(test_lists)}"
    for test_list in test_lists:
        fold = int(re.search(r"_f(\d)_test", test_list).group(1))
        with open(test_list) as handle:
            zarr_paths = [line.strip().strip("'\"") for line in handle if line.strip()]
        for zarr_path in zarr_paths:
            volumes = zarr.open(zarr_path, mode="r")["volumes"]
            annotation = np.asarray(volumes["dcv_annot"][:])
            em = np.asarray(volumes["em"][:])
            em_context = np.asarray(volumes["em_zctx"][:])
            cell_seg = np.asarray(volumes["cell_seg"][:])
            label_values = np.unique(annotation)
            n_components = ndi.label(annotation > 0)[1]
            # em_zctx should be em with one extra section on each side (gt_z_offset 1)
            context_matches = bool(np.array_equal(em_context[1:1 + em.shape[0]], em))
            if not context_matches:
                warnings.warn(f"{zarr_path}: em_zctx[1:-1] != em -- z alignment of the context "
                              "sections differs from what the VesiclePy harness will assume")
            rows.append(dict(
                dataset=dataset, fold=fold, zarr=os.path.basename(zarr_path),
                em_shape="x".join(map(str, em.shape)),
                em_zctx_shape="x".join(map(str, em_context.shape)),
                em_dtype=str(em.dtype), em_min=int(em.min()), em_max=int(em.max()),
                em_zctx_inner_equals_em=context_matches,
                annot_dtype=str(annotation.dtype),
                annot_n_values=len(label_values),
                annot_values_head=";".join(map(str, label_values[:6])),
                annot_voxels=int((annotation > 0).sum()),
                annot_components_3d=int(n_components),
                cell_seg_values=";".join(map(str, np.unique(cell_seg)[:6])),
                cell_seg_voxels=int((cell_seg > 0).sum()),
                attrs=dict(zarr.open(zarr_path, mode="r").attrs),
            ))
            print(rows[-1]["dataset"], fold, rows[-1]["zarr"], rows[-1]["em_shape"],
                  rows[-1]["annot_values_head"], flush=True)

table = pd.DataFrame(rows)
table.to_csv(out_csv, index=False)
print(table.groupby("dataset").agg(n=("zarr", "size"), annot_voxels=("annot_voxels", "sum"),
                                   components=("annot_components_3d", "sum"),
                                   max_values=("annot_n_values", "max")))
print("wrote", out_csv, len(table), "rows")
