"""Cross-dataset eval (dcv-laptop2, 2026-11-19): record GT array version per cutout and checkpoint metadata.
Usage: python gt_and_ckpt_check.py OUT_DIR LST [LST ...] -- CKPT [CKPT ...]"""
import sys, csv, json, hashlib
import numpy as np, zarr, torch
out = sys.argv[1]; i = sys.argv.index("--")
lsts, ckpts = sys.argv[2:i], sys.argv[i + 1:]
rows = []
for lst in lsts:
    for line in open(lst):
        p = line.strip().strip("'\"")
        if not p:
            continue
        z = zarr.open(p, mode="r")
        v = z["volumes"]
        a = np.asarray(v["dcv_annot"][:]) > 0
        o = np.asarray(v["dcv_annot_original"][:]) > 0 if "dcv_annot_original" in v else None
        rows.append(dict(lst=lst.split("/")[-1], zarr=p.split("/")[-1], shape="x".join(map(str, a.shape)),
                         dcv_annot_vox=int(a.sum()),
                         dcv_annot_original_vox=(int(o.sum()) if o is not None else ""),
                         annot_subset_of_original=(bool((a & ~o).sum() == 0) if o is not None else ""),
                         annot_attrs=json.dumps(dict(v["dcv_annot"].attrs)), root_attrs=json.dumps(dict(z.attrs))[:400]))
with open(f"{out}/gt_version_check.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("gt rows", len(rows))
meta = {}
for c in ckpts:
    h = hashlib.sha256(open(c, "rb").read()).hexdigest()
    ck = torch.load(c, map_location="cpu", weights_only=False)
    m = {k: (val if isinstance(val, (int, float, str, bool, list, dict, type(None))) else str(type(val)))
         for k, val in ck.items() if "state" not in k and "optim" not in k} if isinstance(ck, dict) else {}
    meta[c] = dict(sha256=h, meta=m)
    print(c, h)
json.dump(meta, open(f"{out}/checkpoint_meta.json", "w"), indent=1, default=str)
