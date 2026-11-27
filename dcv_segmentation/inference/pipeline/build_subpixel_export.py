"""
build_subpixel_export.py
------------------------
Write the new whole-cell export with continuous shape metrics, next to the original:

    <stem>.parquet  ->  <stem>_subpixel.parquet
    e.g. banc_888_cell_dcv_v2.parquet -> banc_888_cell_dcv_v2_subpixel.parquet

The original file is never modified, so nothing that already reads it changes silently. In the
new file, every row and every non-shape column is the original's, in the original row order and
row groups; the binary-mask shape columns are renamed crop_<name>; the continuous ones from
add_subpixel_geometry.py take the canonical names (area, perimeter, equivalent_diameter_area,
major_axis_length, minor_axis_length, eccentricity, solidity, core_area; max_diameter_px, a copy
of the equivalent diameter, follows it), with subpixel_ok, and for BANC the 4 nm EM versions
em_<name> and em_subpixel_ok, and (when the shards were made with --em) the appearance columns
(subpixel_geometry.APPEARANCE_COLUMNS) and appearance_outline. Units are unchanged (8 nm px). solidity is new: the original export
has no binary solidity, so crop_solidity is absent.

is_rep_subpixel: each DCV's representative section re-picked on the sub-pixel area. KMD's is_rep is the
max-area section on the binary 16 nm-stepped area, so neighbouring sections often tie (the first wins) or
are ordered by grid position, not by which section is nearer the vesicle's equator. Here it is the section
with the largest continuous `area`, ties broken by prob_mean, then the lower z; a DCV with no measured
section keeps KMD's is_rep row. Rows of one DCV can fall in different row groups, so this is decided in a
first pass over the DCVs with more than one row (n_slices > 1), before writing. Needs shards made without
--rep-only.

ENCLOSURE (shards made with --seg). The shards carry a per-SECTION enclosure vote; a DCV is one
object, so the vote is rolled up here: votes are summed per candidate root over the DCV's
sections and the largest wins, as encl_root_id / encl_purity / encl_votes on every row of that
DCV. APPROXIMATE BY CONSTRUCTION -- a section stores only its own winner and that winner's voxel
count, not its full tally, so the rollup pools winners rather than re-pooling every voxel. With a
mean of 1.1 sections per vesicle in BANC this is the same answer for almost every object.

With --neuron-table the rule is applied too: root_id_final is the interior vote when its root is
a known neuron, else the enclosure vote when THAT is a known neuron, else 0; `attribution` says
which ("interior", "enclosure", "none"). The interior vote reads the vesicle's own voxels, which
the segmentation often carves out as its own fragment, so it fails confidently (purity ~1.0) on
exactly the objects the shell recovers -- hence the fallback, not a replacement.

Every row group's shard must hold exactly that row group's rows (group_id and z checked), so a
missing or partial shard stops the build instead of leaving NaNs.

    python build_subpixel_export.py --export .../banc_888_cell_dcv_v2.parquet --shards out_banc
Writes <dir of --out or the export's dir>/<stem>_subpixel.parquet and <stem>_subpixel.json (row
count, columns, md5), which upload_subpixel_export.sh checks before copying to GCS.
"""
import argparse, hashlib, json, os
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import subpixel_geometry as SPG

ALIASES = {"max_diameter_px": "equivalent_diameter_area"}   # columns that copy a shape column


def pick_representatives(pf, shards):
    """{row group: (rows set False, rows set True)} turning KMD's is_rep into is_rep_subpixel, for DCVs with
    more than one row; reads only group_id, z, n_slices, is_rep and the shards' area, subpixel_ok, prob_mean"""
    parts = []
    for rg in range(pf.num_row_groups):
        t = pf.read_row_group(rg, columns=["group_id", "z", "n_slices", "is_rep"]).to_pandas()
        sp = f"{shards}/subpixel_rg{rg:06d}.parquet"
        if not os.path.exists(sp):
            raise SystemExit(f"FATAL: shard {sp} missing; rerun add_subpixel_geometry.py for row group {rg}")
        s = pq.read_table(sp, columns=["group_id", "area", "subpixel_ok", "prob_mean"]).to_pandas()
        if len(s) != len(t) or not np.array_equal(s.group_id.to_numpy(), t.group_id.to_numpy()):
            raise SystemExit(f"FATAL: shard {sp} does not match row group {rg} (rows or keys differ)")
        m = (t.n_slices > 1).to_numpy()
        if m.sum():
            parts.append(pd.DataFrame({"gid": t.group_id[m].to_numpy(), "z": t.z[m].to_numpy(), "rg": rg,
                                       "row": np.flatnonzero(m), "rep": t.is_rep[m].to_numpy(bool),
                                       "area": np.where(s.subpixel_ok[m], s.area[m], np.nan),
                                       "pm": s.prob_mean[m].to_numpy()}))
    if not parts:
        return {}
    d = pd.concat(parts, ignore_index=True); del parts
    if d.area.notna().sum() < 0.5 * d.rep.sum():
        raise SystemExit("FATAL: most multi-section rows have no sub-pixel area; were the shards made with --rep-only?")
    d["meas"] = d.groupby("gid").area.transform("count") > 0
    d = d.sort_values(["gid", "area", "pm", "z"], ascending=[True, False, False, True], na_position="last")
    new = d.drop_duplicates("gid")
    new = new[new.meas]                                       # DCVs with no measured section keep KMD's row
    old = d[d.rep & d.gid.isin(new.gid)]
    nd = new.gid.nunique(); changed = int((~new.set_index("gid").rep).sum())
    print(f"is_rep_subpixel: {d.gid.nunique():,} DCVs with > 1 row; {nd:,} measured; representative section changed "
          f"for {changed:,} ({100 * changed / max(nd, 1):.1f}%)", flush=True)
    out = {}
    for rg in set(old.rg) | set(new.rg):
        out[rg] = (old.row[old.rg == rg].to_numpy(), new.row[new.rg == rg].to_numpy())
    return out


def roll_up_enclosure(pf, shards, known):
    """{group_id -> (root, purity, votes)} from the per-section votes, and the final rule.

    AGGREGATED PER ROW GROUP FIRST. A DCV's rows are nearly always inside one row group (the
    exports are z-contiguous and a vesicle spans 1.1 sections on average), so collapsing each
    row group before concatenating keeps this to a few million rows instead of 382 million.
    """
    parts = []
    for rg in range(pf.num_row_groups):
        s = pq.read_table(f"{shards}/subpixel_rg{rg:06d}.parquet").to_pandas()
        if "encl_root_id" not in s.columns:
            return None
        s = s.loc[(s.encl_votes > 0) & (s.encl_root_id != 0),
                  ["group_id", "encl_root_id", "encl_votes", "encl_purity"]].copy()
        if len(s):
            # VOTES FOR THE WINNER, not the whole shell: encl_votes counts every segmented voxel in
            # the section's shell, encl_purity the winner's share of them. Summing encl_votes as if
            # it were the winner's tally makes a one-section object read purity 1.00 whatever its
            # shell actually looked like.
            s["win"] = s.encl_purity * s.encl_votes
            parts.append(s.groupby(["group_id", "encl_root_id"], sort=False, as_index=False)
                         .agg(win=("win", "sum"), all=("encl_votes", "sum")))
    if not parts:
        return {}
    d = pd.concat(parts, ignore_index=True); del parts
    d = d.groupby(["group_id", "encl_root_id"], sort=False, as_index=False).agg(
        win=("win", "sum"), all=("all", "sum"))
    tot = d.groupby("group_id", sort=False)["all"].transform("sum")       # every voxel the DCV's shells saw
    d = d.sort_values("win", ascending=False).drop_duplicates("group_id")
    d["encl_purity"] = d.win / tot.loc[d.index]
    d["encl_votes"] = d.win.round().astype("int64")
    print(f"enclosure rollup: {len(d):,} DCVs with a shell vote", flush=True)
    return d.set_index("group_id")[["encl_root_id", "encl_votes", "encl_purity"]]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--export", required=True)
    p.add_argument("--shards", required=True, help="add_subpixel_geometry.py --out directory")
    p.add_argument("--out-dir", default=None, help="default: the export's directory")
    p.add_argument("--neuron-table", default=None,
                   help="feather/parquet of known neuron ids: applies the rule and writes "
                        "root_id_final and attribution. Without it the enclosure columns are "
                        "written but no decision is made")
    p.add_argument("--neuron-id-col", default="banc_888_id", help="FAFB: fafb_783_id")
    p.add_argument("--min-encl-purity", type=float, default=0.6,
                   help="the shell vote is accepted only at or above this purity. Measured on BANC row "
                        "groups 190 and 380 (1.26M objects where BOTH votes name a known neuron, so the "
                        "interior vote is the answer key): the shell disagrees 0.17%% / 0.13%% of the time "
                        "with no floor, 0.09%% / 0.06%% at 0.6, and 0.6 keeps 99%% of the recoveries. "
                        "0 accepts every shell vote")
    a = p.parse_args()
    stem = os.path.basename(a.export)[:-len(".parquet")]
    out = os.path.join(a.out_dir or os.path.dirname(os.path.abspath(a.export)), f"{stem}_subpixel.parquet")
    if os.path.exists(out):
        raise SystemExit(f"{out} exists; remove it first (an export is never overwritten in place)")
    pf = pq.ParquetFile(a.export)
    names = pf.schema_arrow.names
    rep_sub = pick_representatives(pf, a.shards)
    known = None
    if a.neuron_table:
        nt = (pd.read_feather(a.neuron_table, columns=[a.neuron_id_col]) if a.neuron_table.endswith(".feather")
              else pd.read_parquet(a.neuron_table, columns=[a.neuron_id_col]))
        known = np.sort(nt[a.neuron_id_col].astype("uint64").to_numpy())
        print(f"neuron table: {len(known):,} ids", flush=True)
    ENC = roll_up_enclosure(pf, a.shards, known)
    shape_in = [c for c in SPG.SHAPE_COLUMNS if c in names] + [c for c in ALIASES if c in names]
    writer = None; n = 0; nrec = [0]; ntot = [0]
    for rg in range(pf.num_row_groups):
        t = pf.read_row_group(rg)
        sp = f"{a.shards}/subpixel_rg{rg:06d}.parquet"
        if not os.path.exists(sp):
            raise SystemExit(f"FATAL: shard {sp} missing; rerun add_subpixel_geometry.py for row group {rg}")
        s = pq.read_table(sp)
        if s.num_rows != t.num_rows or not (np.array_equal(s["group_id"].to_numpy(), t["group_id"].to_numpy())
                                            and np.array_equal(s["z"].to_numpy(), t["z"].to_numpy())):
            raise SystemExit(f"FATAL: shard {sp} does not match row group {rg} (rows or keys differ)")
        cols, arrs = [], []
        for c in names:                                   # original columns, shape ones renamed crop_<name>
            cols.append(f"crop_{c}" if c in shape_in else c); arrs.append(t[c])
        for k in SPG.SHAPE_COLUMNS:                       # continuous, canonical names
            cols.append(k); arrs.append(s[k])
        for c, src in ALIASES.items():
            if c in names:
                cols.append(c); arrs.append(s[src])
        extra = ["subpixel_ok"] + [c for c in SPG.CONFIDENCE_COLUMNS if c in s.column_names] \
            + [c for c in s.column_names if c.startswith("em_")] \
            + [c for c in SPG.APPEARANCE_COLUMNS if c in s.column_names] \
            + (["appearance_outline"] if "appearance_outline" in s.column_names else [])
        for c in extra:
            cols.append(c); arrs.append(s[c])
        isr = t["is_rep"].to_numpy(zero_copy_only=False).copy()
        ch = rep_sub.get(rg)
        if ch is not None:
            isr[ch[0]] = False; isr[ch[1]] = True
        cols.append("is_rep_subpixel"); arrs.append(pa.array(isr))
        if ENC is not None and len(ENC):
            gid = pd.Index(t["group_id"].to_numpy())
            # ROOT IDS NEVER GO THROUGH FLOAT. A plain reindex fills misses with NaN, which
            # promotes the column to float64 -- 53 bits of mantissa against a 60-bit segment id,
            # so 720575941484353277 comes back as a different number and every comparison fails.
            # fill_value=0 keeps it uint64; only the purity, which is genuinely real-valued, is
            # allowed to carry NaN.
            er = ENC.encl_root_id.reindex(gid, fill_value=0).to_numpy().astype("uint64")
            ev = ENC.encl_votes.reindex(gid, fill_value=0).to_numpy().astype("int32")
            ep = ENC.encl_purity.reindex(gid).to_numpy().astype("float64")
            cols += ["encl_root_id", "encl_purity", "encl_votes"]
            arrs += [pa.array(er), pa.array(ep), pa.array(ev)]
            if known is not None:
                rid = t["root_id"].to_numpy().astype("uint64")
                i = np.searchsorted(known, rid); i[i >= len(known)] = 0
                int_ok = known[i] == rid
                j = np.searchsorted(known, er); j[j >= len(known)] = 0
                # the purity floor: a shell whose vote is split is not evidence. NaN purity
                # (no shell vote at all) must fail the comparison, which it does.
                enc_ok = (er != 0) & (known[j] == er) & (ep >= a.min_encl_purity)
                # interior first: it is right 96.7% of the time it has an answer at all, and the
                # shell is only consulted where it has none that names a neuron
                final = np.where(int_ok, rid, np.where(enc_ok, er, np.uint64(0)))
                att = np.where(int_ok, "interior", np.where(enc_ok, "enclosure", "none"))
                cols += ["root_id_final", "attribution"]
                arrs += [pa.array(final.astype("uint64")), pa.array(att)]
                nrec[0] += int((~int_ok & enc_ok).sum()); ntot[0] += len(rid)
        tab = pa.table(arrs, names=cols)
        if writer is None:
            writer = pq.ParquetWriter(out + ".tmp", tab.schema, compression="zstd")
        writer.write_table(tab); n += tab.num_rows
    writer.close(); os.replace(out + ".tmp", out)
    if known is not None and ntot[0]:
        print(f"attribution: {nrec[0]:,} of {ntot[0]:,} rows ({100*nrec[0]/ntot[0]:.2f}%) recovered by the "
              f"enclosure vote (interior had no known neuron)", flush=True)
    h = hashlib.md5()
    with open(out, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    meta = {"source": os.path.abspath(a.export), "rows": n, "row_groups": pf.num_row_groups, "columns": cols,
            "md5": h.hexdigest(), "producer": "inference/pipeline/build_subpixel_export.py"}
    json.dump(meta, open(out[:-len(".parquet")] + ".json", "w"), indent=1)
    print(f"wrote {out}: {n:,} rows, md5 {meta['md5']}")


if __name__ == "__main__":
    main()
