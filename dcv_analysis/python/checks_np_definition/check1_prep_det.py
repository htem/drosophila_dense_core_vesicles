#!/usr/bin/env python3
"""Check 1 prep (2026-11-29): the capped per-neuron triage sample (<= 256 DCVs per neuron) restricted to the f3r cohort
(data/derived/f3r_pools_cohort.csv, dcv_rich_type TRUE), with three flags per detection:
  tri_np   the triage network's per-DCV call == "np"     (full_scores/<ds>/sd_triage_calls_<ds>.parquet)
  core3_np the figure-3 M-core3 flag is_np (absent = not NP; fig2_step1/flags/detection_np_flag_fig3final_<ds>cellcore3.parquet)
  (all)    every capped detection
Positions: sd_keymap.parquet (global_x/y/z_nm of the is_rep_subpixel section), row-aligned with the calls by store_row.
Joins on group_id (+ root_id agreement printed). Ids kept as strings.
Usage: check1_prep_det.py <ds> <cohort.csv> <out.parquet>"""
import sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc

DS, COH, OUT = sys.argv[1:4]
D1 = "/n/data1/hms/neurobio/wilson/dcv_ssl"
FS = f"{D1}/fig2_final3/full_scores/{DS}"
FL = f"{D1}/fig2_step1/flags/detection_np_flag_fig3final_{DS}cellcore3.parquet"
co = pd.read_csv(COH, dtype={"id": str})
ids = set(co.loc[(co.dataset == DS) & (co.dcv_rich_type == True), "id"])
print(f"{DS}: cohort dcv_rich_type ids {len(ids):,}", flush=True)
km = pq.read_table(f"{FS}/sd_keymap.parquet", columns=["root_id", "group_id", "global_x_nm", "global_y_nm", "global_z_nm", "compartment"]).to_pandas()
ca = pq.read_table(f"{FS}/sd_triage_calls_{DS}.parquet", columns=["root_id", "group_id", "store_row", "call"]).to_pandas()
assert len(km) == len(ca) and (ca.store_row.to_numpy() == np.arange(len(ca))).all(), "calls not row-aligned with the keymap"
same = (km.group_id.to_numpy().astype(np.int64) == ca.group_id.to_numpy().astype(np.int64)).mean()
same_r = (km.root_id.astype(np.uint64).to_numpy() == ca.root_id.astype(np.uint64).to_numpy()).mean()
print(f"keymap vs calls: rows {len(km):,}; group_id equal {same:.6f}; root_id equal {same_r:.6f}", flush=True)
d = km.assign(call=ca.call.to_numpy())
d["root"] = d.root_id.astype(np.uint64).astype(str)
d = d[d.root.isin(ids)].reset_index(drop=True)
print(f"capped rows on cohort neurons: {len(d):,} on {d.root.nunique():,} neurons", flush=True)
gid = pa.array(d.group_id.astype(np.uint64).to_numpy())
pf = pq.ParquetFile(FL); parts = []
for i in range(pf.metadata.num_row_groups):
    t = pf.read_row_group(i, columns=["root_id", "group_id", "is_np"])
    t = t.filter(pc.is_in(t["group_id"], value_set=gid))
    if t.num_rows: parts.append(t.to_pandas())
fl = pd.concat(parts, ignore_index=True)
print(f"flags rows matched by group_id: {len(fl):,}; duplicated group_id {fl.group_id.duplicated().sum():,}", flush=True)
fl = fl.drop_duplicates("group_id")
fl["froot"] = fl.root_id.astype(np.uint64).astype(str)
d["group_id"] = d.group_id.astype(np.uint64)
d = d.merge(fl[["group_id", "froot", "is_np"]], on="group_id", how="left")
cov = d.is_np.notna().mean(); agree = (d.froot[d.froot.notna()] == d.root[d.froot.notna()]).mean()
print(f"JOIN COVERAGE capped->flags: {cov:.4%} of rows have a flag row; root agreement among matched {agree:.6f}", flush=True)
d["core3_np"] = d.is_np.fillna(False).astype(bool) & (d.froot == d.root)
d["tri_np"] = d.call.eq("np")
print("calls:", d.call.value_counts().to_dict(), flush=True)
print(f"tri_np {d.tri_np.mean():.4f}; core3_np {d.core3_np.mean():.4f}; both {(d.tri_np & d.core3_np).mean():.4f}; "
      f"tri only {(d.tri_np & ~d.core3_np).mean():.4f}; core3 only {(~d.tri_np & d.core3_np).mean():.4f}", flush=True)
o = d[["root", "group_id", "global_x_nm", "global_y_nm", "global_z_nm", "compartment", "call", "tri_np", "core3_np"]].rename(
    columns={"global_x_nm": "x", "global_y_nm": "y", "global_z_nm": "z"})
o["compartment"] = o.compartment.astype(str)
o[["x", "y", "z"]] = o[["x", "y", "z"]].astype(float)
o.to_parquet(OUT, index=False); print("wrote", OUT, len(o), flush=True)
