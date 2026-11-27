"""
build_soma_subpixel_export.py
-----------------------------
The soma analogue of build_subpixel_export.py, built by JOINING rather than re-measuring.

WHY A JOIN IS ENOUGH. banc_888_soma_dcv_assignments_v2_merged.parquet and
banc_888_cell_dcv_v2_keepunattr.parquet are produced from the SAME instance segmentation
shards (outputs/metadata/banccell_v6_thr0.8), so a soma DCV and its cell-export row are the
same object with the same group_id. Measured on z 3686..3718: 523,507 of 536,158 soma rows
(97.6%) are present in the cell export, and the shortfall is the cell master's 50 nm size
filter, which assign_dcvs_to_somata.py does not apply. So every metric the subpixel array
computed is already available for soma DCVs; nothing needs to be measured again.

  A WARNING ABOUT CHECKING THIS YOURSELF. The export's row groups OVERLAP in z -- a z-slab
  splits at parquet's 2^20 row cap, not at a section boundary, so one z band is spread over
  ~5 row groups. Matching a z band against a single row group gives ~33% and looks like a
  compartment split. It is not; it is the row-group layout.

DUPLICATE KEYS ARE KEPT, ALL OF THEM. 1.11% of assignment rows share a (group_id, z) with
another row, and in 70.6% of those the copies name DIFFERENT somata at the SAME position --
two nuclei whose masks both claim one vesicle section. Deduplicating would silently discard
~336,000 real assignments and pick a winner arbitrarily. So the join is one output row PER
ASSIGNMENT ROW: a contested DCV appears once per claiming soma, each with its own
nucleus_id, and the caller decides what to do about it. Output rows therefore EXCEED the
number of matched export rows, by design.

KEY. (group_id, z). The assignment table stores global_z_nm, not a section index, so z is
recovered with --z-pitch (45 nm BANC, 40 nm FAFB; no default, the wrong one silently
matches nothing). group_id and z are packed into one int64 so the join is a sort/searchsorted
rather than a pandas merge over 382 million rows.

PER-OBJECT COLUMNS, AND WHY THEY ARE PREFIXED. purity, low_purity, z_extent and
n_voxels_16nm are the OBJECT's value broadcast onto every slice (see
apply_boundary_merge_to_somata.py). The cell subpixel export ALREADY carries all four, so
writing the soma lineage's copies under the same names produced a file with duplicate column
names that pandas cannot index. They are not redundant either: measured over 1,413,876 values
in 5 row groups, 778 (0.055%) DIFFER, because the two lineages ran separate shard-boundary
merges and an object joined across a boundary is accounted differently in each. So the soma
lineage's copies are kept under a soma_ prefix and the cell export's keep the bare names.
Where they disagree, soma_* is what the soma density scores were computed from.

NOT CARRIED: the enclosure columns are written but are not meaningful here. Soma ownership is
geometric -- centroid-in-mask against the soma's own binary mask, keyed on nucleus_id -- and
owes nothing to the flat segmentation's vote. They are kept only so the schema matches the
cell table; use nucleus_id, not root_id_final, for soma work.
"""
import argparse, hashlib, json, os, time
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq

KEY_SHIFT = 8192          # z < 8192 sections; group_id * KEY_SHIFT + z fits int64


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--subpixel", required=True, help="the cell _subpixel.parquet")
    p.add_argument("--assignments", required=True, help="soma assignments (merged)")
    p.add_argument("--enriched", default=None,
                   help="v2 enriched soma table, for the per-object purity/low_purity/z_extent")
    p.add_argument("--z-pitch", type=float, required=True, help="nm per section: BANC 45, FAFB 40")
    p.add_argument("--out", required=True)
    p.add_argument("--limit-row-groups", type=int, default=None, help="probe: only the first N")
    return p.parse_args()


def main():
    a = parse_args()
    t0 = time.time()

    cols = ["nucleus_id", "group_id", "root_id", "global_z_nm", "n_voxels_16nm"]   # -> soma_*
    sm = pq.read_table(a.assignments, columns=cols).to_pandas()
    sm["z"] = np.rint(sm.global_z_nm.to_numpy(float) / a.z_pitch).astype(np.int64)
    sm["key"] = sm.group_id.to_numpy().astype(np.int64) * KEY_SHIFT + sm.z
    dup = int(sm.key.duplicated(keep=False).sum())
    if dup:
        print(f"note: {dup:,} rows ({100*dup/len(sm):.2f}%) share a (group_id, z) with another row; "
              f"ALL are kept -- see the module docstring")
    sm = sm.sort_values("key", kind="stable").reset_index(drop=True)
    skey = sm.key.to_numpy()
    print(f"soma assignments : {len(sm):,} rows, {sm.nucleus_id.nunique():,} somata", flush=True)

    obj = None
    if a.enriched:
        e = pq.read_table(a.enriched, columns=["group_id", "purity", "low_purity", "z_extent"]).to_pandas()
        obj = e.drop_duplicates("group_id").set_index("group_id")
        del e
        print(f"per-object flags : {len(obj):,} group_ids from the v2 enriched table", flush=True)

    pf = pq.ParquetFile(a.subpixel)
    N = a.limit_row_groups or pf.num_row_groups
    writer = None; n = 0; seen = np.zeros(len(sm), bool)
    for rg in range(N):
        t = pf.read_row_group(rg)
        k = t["group_id"].to_numpy().astype(np.int64) * KEY_SHIFT + t["z"].to_numpy().astype(np.int64)
        # EVERY soma row whose key matches, not one per export row: lo..hi is the whole run
        # of equal keys, so a vesicle claimed by two somata yields two output rows.
        lo = np.searchsorted(skey, k, side="left")
        hi = np.searchsorted(skey, k, side="right")
        cnt = hi - lo
        if not cnt.any():
            continue
        idx = np.repeat(np.arange(len(k)), cnt)                 # export row per output row
        sidx = (np.repeat(lo, cnt)
                + (np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)))
        seen[sidx] = True
        sub = t.take(pa.array(idx))
        s = sm.iloc[sidx]
        arrs = [pa.array(s.nucleus_id.to_numpy()), pa.array(s.root_id.to_numpy()),
                pa.array(s.n_voxels_16nm.to_numpy())]
        names = ["nucleus_id", "soma_root_id", "soma_n_voxels_16nm"]
        if obj is not None:
            g = obj.reindex(sub["group_id"].to_numpy())
            for c in ("purity", "low_purity", "z_extent"):
                arrs.append(pa.array(g[c].to_numpy())); names.append("soma_" + c)
        allnames = names + list(sub.column_names)
        if len(set(allnames)) != len(allnames):
            import collections as _c
            d = [k for k, v in _c.Counter(allnames).items() if v > 1]
            raise SystemExit(f"FATAL: duplicate column names {d}; pandas cannot index such a file")
        tab = pa.table(arrs + [sub[c] for c in sub.column_names], names=allnames)
        if writer is None:
            writer = pq.ParquetWriter(a.out + ".tmp", tab.schema, compression="zstd")
        writer.write_table(tab); n += tab.num_rows
        if (rg + 1) % 50 == 0:
            print(f"  [{rg+1}/{N}] {n:,} soma rows  {(time.time()-t0)/60:.1f} min", flush=True)
    if writer is None:
        raise SystemExit("FATAL: no soma rows matched; check --z-pitch")
    writer.close(); os.replace(a.out + ".tmp", a.out)

    miss = int((~seen).sum()); hitn = int(seen.sum())
    print(f"\nsoma rows matched: {hitn:,} of {len(sm):,} ({100*hitn/len(sm):.2f}%)")
    print(f"output rows: {n:,}" + ("" if n == hitn else f"  (> matched: contested DCVs appear once per claiming soma)"))
    if a.limit_row_groups:
        print("PARTIAL RUN -- the unmatched count below is meaningless until every row group is read")
    print(f"soma rows not found in the cell export: {miss:,} ({100*miss/len(sm):.2f}%) "
          f"(expected ~2.4%: the master's 50 nm size filter)")
    h = hashlib.md5()
    with open(a.out, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    meta = {"rows": n, "columns": [f.name for f in pq.ParquetFile(a.out).schema_arrow],
            "md5": h.hexdigest(), "source_subpixel": a.subpixel, "source_assignments": a.assignments,
            "soma_rows_unmatched": miss, "producer": "inference/pipeline/build_soma_subpixel_export.py"}
    json.dump(meta, open(os.path.splitext(a.out)[0] + ".json", "w"), indent=2)
    print(f"wrote {a.out}: {n:,} rows, md5 {meta['md5']}  [{(time.time()-t0)/60:.1f} min]")


if __name__ == "__main__":
    main()
