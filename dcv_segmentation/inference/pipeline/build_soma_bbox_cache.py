"""
build_soma_bbox_cache.py

One parquet holding every soma's bounding box and cytoplasm voxel count, so the per-soma
DCV assignment never has to touch 112,673 directories again.

WHY A CACHE. The per-soma metadata tree is one directory per soma, each holding a 250-byte
bbox_v1.json, a soma_voxel_count.json and a masks_v1.zarr. Reading those JSONs costs about
1.6 s per soma serially on this NFS under load -- 51 hours for the full set -- and 32 ms
threaded. The assignment pass needs the boxes for every DCV it places, so without a cache
it would pay that cost on every run. The MASKS are not cached (2.3 MB each, 260 GB total);
they are loaded lazily by the assignment pass, which walks z in order so each one is read
exactly once.

THE BOX IS IN NM AND THE MASK ORIGIN IS NOT THE BOX MIN. masks_v1.zarr covers the bbox
PADDED by nm_padding (1000 nm, inference/configs/*.yaml) and snapped down to the mask grid:

    origin_nm = floor((bbox_min_nm - 1000) / res) * res          res = [64, 64, 40]
    index     = floor((global_nm - origin_nm) / res)

That is recorded here as origin_x/y/z_nm so consumers cannot re-derive it wrongly.
Validated on soma_7449429: all 13 of its known DCVs land inside the mask.

soma_voxels is the CYTOPLASM count at 64x64x40 nm (163,840 nm3), excluding the nucleus --
the mask has a hole where the nucleus sits. It is the same quantity the old
fafb_783_soma_dcv_density_scores.parquet divides by, so densities stay comparable.

  python build_soma_bbox_cache.py --config ../configs/fafb_cell_783_v6.yaml
"""

import argparse
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import yaml

RES = np.array([64, 64, 40])          # mask_res_nm, from soma_voxel_count.json
NM_PADDING = 1000                     # inference/configs/*.yaml


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", required=True)
    p.add_argument("--soma-dir", default=None,
                   help="default: the config's paths.soma_metadata_dir")
    p.add_argument("--bbox-name", default=None, help="default: paths.bbox_file_name")
    p.add_argument("--threads", type=int, default=48)
    p.add_argument("--out", default=None,
                   help="default: <soma-dir>/../soma_bbox_cache.parquet")
    return p.parse_args()


def read_one(args):
    """(dir, bbox_name) -> one row, or None when the soma has no readable bbox."""
    d, bbox_name = args
    name = os.path.basename(d)
    try:
        b = json.load(open(os.path.join(d, bbox_name)))
    except Exception:
        return None
    try:
        v = json.load(open(os.path.join(d, "soma_voxel_count.json")))
        vox, res = int(v["soma_voxel_count"]), v.get("mask_res_nm", list(RES))
    except Exception:
        vox, res = -1, list(RES)      # mask missing or unreadable; kept, flagged by -1
    res = np.asarray(res)
    try:
        lo = np.array([b["x_min"], b["y_min"], b["z_min"]], dtype=np.int64)
        hi = np.array([b["x_max"], b["y_max"], b["z_max"]], dtype=np.int64)
    except KeyError:
        return None
    origin = np.floor((lo - NM_PADDING) / res).astype(np.int64) * res
    rid = b.get("proofreadseg_id") or b.get("flatseg_id") or 0
    return dict(
        soma_dir=name,
        nucleus_id=np.uint64(int(b.get("soma_id", name.split("_")[-1]))),
        root_id=np.uint64(int(rid) if rid else 0),
        x_min_nm=lo[0], y_min_nm=lo[1], z_min_nm=lo[2],
        x_max_nm=hi[0], y_max_nm=hi[1], z_max_nm=hi[2],
        origin_x_nm=origin[0], origin_y_nm=origin[1], origin_z_nm=origin[2],
        res_x_nm=res[0], res_y_nm=res[1], res_z_nm=res[2],
        soma_voxels=vox,
        soma_vol_nm3=float(vox) * float(np.prod(res)) if vox > 0 else np.nan,
    )


def main():
    a = parse_args()
    cfg = yaml.safe_load(open(a.config))
    sd = a.soma_dir or cfg["paths"]["soma_metadata_dir"]
    bbox_name = a.bbox_name or cfg["paths"]["bbox_file_name"]
    out = a.out or os.path.join(os.path.dirname(sd.rstrip("/")), "soma_bbox_cache.parquet")
    print(f"soma dir : {sd}")
    print(f"bbox file: {bbox_name}")

    t0 = time.time()
    dirs = [os.path.join(sd, n) for n in os.listdir(sd) if n.startswith("soma_")]
    print(f"{len(dirs):,} soma directories listed in {time.time()-t0:.0f}s")

    t0 = time.time()
    rows, done = [], 0
    with ThreadPoolExecutor(max_workers=a.threads) as ex:
        for r in ex.map(read_one, ((d, bbox_name) for d in dirs), chunksize=64):
            done += 1
            if r is not None:
                rows.append(r)
            if done % 10000 == 0:
                el = time.time() - t0
                print(f"  {done:,}/{len(dirs):,}  {el:.0f}s  "
                      f"eta {el/done*(len(dirs)-done):.0f}s", flush=True)
    d = pd.DataFrame(rows)
    print(f"\nread {len(d):,} of {len(dirs):,} in {time.time()-t0:.0f}s "
          f"({len(dirs)-len(d):,} unreadable)")

    # z span in SECTIONS, which is what the assignment pass filters shards on
    d["z_min_sec"] = (d.origin_z_nm // d.res_z_nm).astype(np.int64)
    # DERIVED, NOT A CONSTANT. masks_v1.zarr spans the bbox padded by NM_PADDING on both
    # sides, snapped down to the grid at the low end -- so its depth varies with the soma.
    # A fixed 128 truncates almost every soma: real FAFB depths run 54-794 sections,
    # median 161, and only a handful are 128. The assignment pass filters shards on this
    # range, so a short z_max_sec silently drops every DCV above it. Reproduces the
    # existing FAFB cache exactly (112,610/112,610 rows), and needs no extra file reads.
    d["z_max_sec"] = (d.z_min_sec
                      + np.ceil((d.z_max_nm + NM_PADDING - d.origin_z_nm)
                                / d.res_z_nm).astype(np.int64))
    d = d.sort_values("z_min_sec").reset_index(drop=True)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    d.to_parquet(out, index=False)

    print(f"\nwrote {out}  ({os.path.getsize(out)/1e6:.1f} MB)")
    print(f"  somata with a readable mask : {(d.soma_voxels > 0).sum():,}")
    print(f"  somata missing a mask       : {(d.soma_voxels <= 0).sum():,}")
    print(f"  median soma_vol_um3         : {(d.soma_vol_nm3/1e9).median():.2f}")
    print(f"  z section range             : {d.z_min_sec.min()}..{d.z_max_sec.max()}")
    print(f"  distinct root_ids           : {d.root_id.nunique():,}"
          f"   (0 = none recorded: {(d.root_id == 0).sum():,})")
    dup = d.root_id[d.root_id > 0].duplicated().sum()
    print(f"  root_ids carrying >1 nucleus: {dup:,}  "
          f"(fafb_783_id is not unique -- dedupe before per-neuron stats)")


if __name__ == "__main__":
    main()
