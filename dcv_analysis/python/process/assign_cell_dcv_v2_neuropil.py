#!/usr/bin/env python3
"""Label each FAFB cell-DCV v2 detection with a neuropil, transferred from v1 and validated.

v2 has no `neuropil` column; panels_dcv_by_neuropil.R and
compute_neuropil_direct_vs_inferred() need one. assign_neuropils() (point-in-mesh over FAFB14
meshes) is too slow at 200M points and uses a different frame (FAFB14 vs FlyWire). Instead: bin
space into cubes, give each cube the majority label of v1's 142M already-labelled detections (same
frame), and look v2 up in it, so per-neuropil changes reflect the detector, not a new parcellation.
Validation applies the grid back to v1 and scores it against v1's labels (per neuropil and overall).
Cubes with too few or indecisive votes are `unknown`, reported, never filled.

Writes: data/fafb/fafb_783_cell_dcv_v2_neuropil.parquet   (group_id -> neuropil)
        data/fafb/fafb_783_cell_dcv_v2_neuropil_accuracy.csv
Run   : python3 python/process/assign_cell_dcv_v2_neuropil.py [--cube-nm 4000] [--sweep]
"""
import argparse
import os
import sys
import time
from collections import defaultdict

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.feather as fe
import pyarrow.parquet as pq

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V1 = os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_detection.feather")
# The as-exported table (2026-10-21), a superset of the NP-only one; output is keyed on group_id,
# so labelling every detection also serves NP-only readers.
V2 = os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_v2_detections_all.parquet")
OUT = os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_v2_neuropil.parquet")
ACC = os.path.join(REPO, "data", "fafb", "fafb_783_cell_dcv_v2_neuropil_accuracy.csv")

MIN_VOTES = 3        # a cube with fewer labelled v1 detections than this stays unknown
MIN_FRACTION = 0.5   # and a cube whose top label is not a majority stays unknown


def v1_batches(batch_rows=8_000_000):
    """x, y, z, neuropil from v1. Columns are STRINGS in that file; cast once, here."""
    t = fe.read_table(V1, columns=["x", "y", "z", "neuropil"], memory_map=True)
    n = t.num_rows
    for lo in range(0, n, batch_rows):
        b = t.slice(lo, batch_rows).to_pandas()
        xyz = np.stack([pd.to_numeric(b[c], errors="coerce").to_numpy() for c in ("x", "y", "z")], 1)
        ok = np.isfinite(xyz).all(1)
        yield xyz[ok], b.neuropil.to_numpy()[ok]


def build_grid(cube_nm):
    """cube -> majority v1 neuropil. Keyed on a packed integer, so no 3D array is allocated."""
    votes = defaultdict(lambda: defaultdict(int))
    t0, seen = time.time(), 0
    for xyz, npl in v1_batches():
        key = (xyz // cube_nm).astype(np.int64)
        packed = (key[:, 0] + 2**20) * 2**42 + (key[:, 1] + 2**20) * 2**21 + (key[:, 2] + 2**20)
        for k, lab in zip(packed, npl):
            votes[k][lab] += 1
        seen += len(xyz)
        print(f"    v1 {seen:,} rows, {len(votes):,} cubes, {time.time() - t0:,.0f}s",
              file=sys.stderr, flush=True)
    grid, unk = {}, 0
    for k, d in votes.items():
        tot = sum(d.values())
        lab, cnt = max(d.items(), key=lambda kv: kv[1])
        if tot >= MIN_VOTES and cnt / tot >= MIN_FRACTION:
            grid[k] = lab
        else:
            unk += 1
    print(f"  cube {cube_nm} nm: {len(grid):,} labelled cubes, {unk:,} undecided", file=sys.stderr)
    return grid


def pack(xyz, cube_nm):
    key = (xyz // cube_nm).astype(np.int64)
    return (key[:, 0] + 2**20) * 2**42 + (key[:, 1] + 2**20) * 2**21 + (key[:, 2] + 2**20)


def validate(grid, cube_nm, sample=6_000_000):
    """Apply the grid back to v1 and score it against v1's own labels."""
    rows, seen = [], 0
    for xyz, npl in v1_batches():
        if seen >= sample:
            break
        take = min(len(xyz), sample - seen)
        xyz, npl = xyz[:take], npl[:take]
        seen += take
        got = pd.Series(pack(xyz, cube_nm)).map(grid).to_numpy()
        rows.append(pd.DataFrame({"true": npl, "pred": got}))
    d = pd.concat(rows, ignore_index=True)
    d["hit"] = d.pred == d.true
    per = (d.groupby("true").agg(n=("hit", "size"), acc=("hit", "mean"),
                                 unknown=("pred", lambda s: float(s.isna().mean())))
           .reset_index().rename(columns={"true": "neuropil"}).sort_values("n", ascending=False))
    per["cube_nm"] = cube_nm
    return float(d.hit.mean()), float(d.pred.isna().mean()), per


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cube-nm", type=int, default=4000)
    ap.add_argument("--sweep", action="store_true", help="score several cube sizes and stop")
    A = ap.parse_args()

    if A.sweep:
        out = []
        for c in (2000, 4000, 8000):
            g = build_grid(c)
            acc, unk, per = validate(g, c)
            print(f"cube {c:5d} nm: accuracy {acc:.4f}, unknown {unk:.4f}, cubes {len(g):,}")
            out.append(per)
        pd.concat(out).to_csv(ACC, index=False)
        print("wrote", os.path.relpath(ACC, REPO))
        raise SystemExit

    grid = build_grid(A.cube_nm)
    acc, unk, per = validate(grid, A.cube_nm)
    print(f"\nVALIDATION on v1's own detections: accuracy {acc:.4f}, unknown {unk:.4f}")
    per.to_csv(ACC, index=False)

    pf = pq.ParquetFile(V2)
    # snappy, not zstd: this project's R arrow is built without zstd, so a zstd parquet is
    # unreadable from R rather than merely slow. And the schema is passed to every `pa.table()`
    # below, because pandas hands back `large_string` and ParquetWriter rejects the mismatch --
    # after the expensive pass, which is the worst moment to discover it.
    NPL_SCHEMA = pa.schema([("group_id", pa.uint64()), ("neuropil", pa.string())])
    w = pq.ParquetWriter(OUT, NPL_SCHEMA, compression="snappy")
    n_assigned = n_total = 0
    try:
        for i in range(pf.metadata.num_row_groups):
            b = pf.read_row_group(i, columns=["group_id", "x", "y", "z"]).to_pandas()
            xyz = b[["x", "y", "z"]].to_numpy(np.int64)
            lab = pd.Series(pack(xyz, A.cube_nm)).map(grid)
            n_total += len(b)
            n_assigned += int(lab.notna().sum())
            w.write_table(pa.table({"group_id": pa.array(b.group_id.to_numpy("uint64")),
                                    "neuropil": pa.array(lab.fillna("unknown").astype(str),
                                                         type=pa.string())},
                                   schema=NPL_SCHEMA))
    finally:
        w.close()
    print(f"wrote {os.path.relpath(OUT, REPO)}: {n_total:,} detections, "
          f"{100 * n_assigned / max(n_total, 1):.2f}% assigned a neuropil")
