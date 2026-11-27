"""
build_cell_dcv_master.py

One DCV table per dataset: ONE ROW PER 2D DETECTION, filtered to real vesicles on real
neurons, with `group_id` grouping the rows of one 3D vesicle. Streams the cell-level
shards and writes incrementally, so it never holds the whole dataset.

NOT FAFB-ONLY -- everything dataset-specific comes from --config, which is what says
fafb or banc. The name said otherwise until 2026-10-27 and the BANC export was built
with it regardless.

PER-SLICE IS THE PRODUCT, not an option. The first v2 exports collapsed to one row per
3D object and that was the wrong call: `n_slices` records HOW MANY sections a vesicle
spans but never WHICH, so "what is on section N" became unanswerable -- measured on one
BANC neuron, a z-window query returned 67 objects against the 83 that really have a
slice there. Per-slice answers both questions from one file; `is_rep` marks the row the
collapsed table would have kept, so `df[df.is_rep]` is the 3D view.

THREE THINGS HAPPEN HERE, each of which the cell-level pass deliberately left undone so
it could be decided once, here, rather than baked into 36 GB of shards:

  1. is_rep AND THE OBJECT-LEVEL COLUMNS. Every row keeps its own 2D metrics; the object
     it belongs to contributes `n_slices`, `z_extent` and `max_diameter_px`, repeated on
     each of its rows, and `is_rep` marks its MAX-AREA slice. (Max-area and max-diameter
     are the same row by construction: equivalent_diameter_area is sqrt(4*area/pi), so it
     is monotone in area -- checked, the ratio is 1.000000 on every row of a shard.)
     --per-object collapses to is_rep only, which is what the first v2 exports were.

  2. SIZE FILTER at the GROUND TRUTH's rule: max-over-sections apparent diameter
     2*sqrt(area/pi) >= 6.25 px at 8 nm = 50 nm. Everything the model was trained on was
     filtered this way, so anything below it is outside the distribution the detector was
     taught. Taken as the MAX across slices. This used to say that was necessary because
     "an object can be widest in a slice that is not its largest by area" -- it cannot:
     equivalent_diameter_area IS sqrt(4*area/pi) (checked, the ratio is 1.000000 on every
     row of a shard), so it is monotone in area and the widest slice is always the
     largest-area one, on all 1,288,231 objects tested. The max across slices and the
     max-area slice agree by construction; the line is kept for clarity, not necessity.

  3. BOUNDARY MERGE. Each shard was instance-segmented over its own z range with one
     section of context, so a vesicle crossing a boundary is segmented TWICE, each copy
     clipped to what that shard could see -- one physical vesicle, two group_ids, and the
     shared sections counted twice. Measured: 0.05% of BANC objects, 0.07% of FAFB, and
     the two copies are NOT interchangeable (true span median 4 sections against 2 and 3
     for the copies; both are short for 23% of pairs, so no choose-one rule recovers it).
     The copies are joined here on exact (global_x_nm, global_y_nm, z), which paired
     every candidate row at every boundary sampled, and the union of their slices becomes
     one object. Objects that could still continue are held back until the next shard, so
     a vesicle spanning two boundaries chains correctly.

  4. NEURON FILTER: root_id must appear in fafb_783_meta. Objects on unproofread
     fragments and on root_id 0 (outside the segmentation) are dropped. In a sample block
     that was 115 fragment ids carrying 424 objects plus 112 background -- 11% of the
     block. They are real detections, just not attributable to a neuron.

WHAT IS NOT DONE HERE: no de-duplication of DCVs assigned to two somata (5.16% of
objects, 75% of them two nuclei on one root -- see the soma assignment table), and no
purity threshold. Both are per-analysis choices and the columns to make them are kept.

  python build_cell_dcv_master.py --config ../configs/fafb_cell_783_v6.yaml \
      --out ../../outputs/metadata/fafb/fafb_783_dcv_master_v6.parquet
"""

import argparse
import glob
import os
import re
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

MIN_DIAM_PX = 6.25          # 50 nm at 8 nm, the GT size filter
OBJ_KEY = "group_id"
POS_KEY = ["global_x_nm", "global_y_nm", "z"]
OVERLAP_SECTIONS = 2        # sections each shard shares with the next (measured)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", required=True)
    p.add_argument("--shard-dir", default=None)
    p.add_argument("--neuron-table", default=None,
                   help="default: the config's neuron_table_path (.feather or .parquet)")
    p.add_argument("--min-diameter-px", type=float, default=MIN_DIAM_PX,
                   help="0 disables the size filter")
    p.add_argument("--keep-unattributed", action="store_true",
                   help="keep objects whose root_id is not a known neuron")
    p.add_argument("--per-object", action="store_true",
                   help="collapse to the is_rep row only -- the superseded v2 layout")
    p.add_argument("--out", required=False,
                   help="not needed with --no-table")
    p.add_argument("--links-out", default=None,
                   help="write the boundary joins as from_group_id -> to_group_id")
    p.add_argument("--no-table", action="store_true",
                   help="only collect the joins; skip the main export")
    return p.parse_args()


def main():
    a = parse_args()
    if not a.out and not a.no_table:
        raise SystemExit("--out is required unless --no-table is given")
    cfg = yaml.safe_load(open(a.config))
    base = cfg["paths"]["base_user_dir"]
    # EVERYTHING DATASET-SPECIFIC COMES FROM THE CONFIG. These three used to be hardcoded
    # to FAFB, which does not fail on a BANC config -- it silently streams FAFB's shards
    # and filters against FAFB's neuron ids, yielding a table of near-nothing.
    shard_dir = a.shard_dir or cfg.get("cell_shard_dir") or os.path.join(
        base, "banc_dcv/outputs/metadata/fafbcell_v6_thr0.8")
    ntab = a.neuron_table or cfg.get("neuron_table_path") or os.path.join(
        base, "banc_dcv/groundtruth/fafb/data_files/fafb_783_meta.feather")

    nt = pd.read_feather(ntab) if ntab.endswith(".feather") else pd.read_parquet(ntab)
    idc = cfg.get("soma_table_rootid_colname", "fafb_783_id")
    if idc not in nt.columns:
        # The old code fell back to nt.columns[0] here. That is a silent wrong answer:
        # column 0 of a metadata table is not necessarily the segment id, so the neuron
        # filter would compare DCV root ids against an unrelated column and drop
        # everything as "unknown fragment".
        raise SystemExit(f"neuron table {ntab} has no column {idc!r}; "
                         f"columns are {list(nt.columns)[:8]}...")
    # ids may be stored as strings (fafb_783_meta.feather) or int64
    # (banc_888_meta_with_nucleusmeta.parquet); uint64 is the common ground.
    known = set(nt[idc].astype("uint64").tolist())
    print(f"neuron table: {len(known):,} ids from {os.path.basename(ntab)}  (column {idc})")
    print(f"shard dir   : {shard_dir}")

    shards = sorted(glob.glob(os.path.join(shard_dir, "*.parquet")))
    print(f"shards      : {len(shards)}")
    print(f"size filter : >= {a.min_diameter_px:g} px apparent diameter "
          f"({a.min_diameter_px*8:.0f} nm)" if a.min_diameter_px else "size filter : none")
    print(f"neuron filter: {'OFF' if a.keep_unattributed else 'root_id must be a known neuron'}\n")

    writer = None
    tot = kept = drop_small = drop_frag = drop_bg = merged = 0
    pending = None          # rows held back: objects that may continue into the next shard
    links = []              # (from_group_id, to_group_id) for every join made
    t0 = time.time()
    for i, f in enumerate(shards):
        d = pd.read_parquet(f)

        # --- join objects that continue from the previous shard
        # ONLY THE SHARED BAND IS EXAMINED. A duplicate can only exist on a section the
        # two shards both cover, so the match runs over those rows (~1e5) instead of
        # every row of the shard (~1.5e6). The earlier version deduplicated the whole
        # concatenated frame, which was both slower and how a bad key came to delete
        # rows far from any boundary.
        if pending is not None and len(pending):
            po = pending[pending.z >= d.z.min()]
            dn = d[d.z <= pending.z.max()]
            if len(po) and len(dn):
                j = dn[POS_KEY + [OBJ_KEY]].merge(
                    po[POS_KEY + [OBJ_KEY]], on=POS_KEY, suffixes=("_n", "_p"))
                if len(j):
                    # positions are unique within a shard, so a matched position names
                    # exactly one row of d: the truncated copy's slice, which goes.
                    key = pd.MultiIndex.from_frame(d[POS_KEY])
                    d = d[~key.isin(pd.MultiIndex.from_frame(j[POS_KEY]))]
                    u = j.drop_duplicates(subset=OBJ_KEY + "_n")
                    remap = dict(zip(u[OBJ_KEY + "_n"], u[OBJ_KEY + "_p"]))
                    d[OBJ_KEY] = d[OBJ_KEY].map(remap).fillna(d[OBJ_KEY]).astype(
                        pending[OBJ_KEY].dtype)
                    merged += len(u)
                    links.append(j.rename(columns={OBJ_KEY + "_n": "from_group_id",
                                                   OBJ_KEY + "_p": "to_group_id"})
                                  [["from_group_id", "to_group_id"] + POS_KEY])
            d = pd.concat([pending, d], ignore_index=True)

        # --- hold back anything that could still continue
        if i + 1 < len(shards):
            zcut = d.z.max() - OVERLAP_SECTIONS
            cont = d.loc[d.z > zcut, OBJ_KEY].unique()
            hold = d[OBJ_KEY].isin(cont)
            pending = d[hold].copy()
            d = d[~hold]
        else:
            pending = None
        if a.no_table:
            if (i + 1) % 25 == 0 or i + 1 == len(shards):
                el = time.time() - t0
                print(f"  [{i+1}/{len(shards)}] {merged:,} joins  {el/60:.1f} min  "
                      f"eta {el/(i+1)*(len(shards)-i-1)/60:.0f} min", flush=True)
            continue
        if not len(d):
            continue
        g = d.groupby(OBJ_KEY)
        tot += len(g)

        # --- widest section per object, for the size rule
        dmax = g["equivalent_diameter_area"].max()
        # --- the row that represents the object: its largest-area slice
        rep_ix = g["area"].idxmax()

        # BOTH FILTERS ARE OBJECT-LEVEL DECISIONS, so they are taken on the object and
        # then applied to all of its rows. Taking them per slice would keep an object on
        # the sections where it happens to be wide and drop it elsewhere, which is not a
        # size filter but a hole punched through one vesicle.
        obj = pd.DataFrame({"max_diameter_px": dmax, "n_slices": g.size(),
                            "root_id": g["root_id"].first()})
        # the counters are SEQUENTIAL, each on what the previous filter left, so the
        # three are disjoint and sum to the number dropped. Counting them independently
        # double-counts an object that is both small and on a fragment, and the printed
        # percentages then total more than 100 of the drops.
        keep_obj = pd.Series(True, index=obj.index)
        if a.min_diameter_px > 0:
            small = keep_obj & (obj.max_diameter_px < a.min_diameter_px)
            drop_small += int(small.sum())
            keep_obj &= ~small
        if not a.keep_unattributed:
            bg = keep_obj & (obj.root_id == 0)
            drop_bg += int(bg.sum())
            keep_obj &= ~bg
            unk = keep_obj & ~obj.root_id.isin(known)
            drop_frag += int(unk.sum())
            keep_obj &= ~unk
        ids = obj.index[keep_obj]

        if not a.per_object:
            rep = d[d[OBJ_KEY].isin(ids)].copy()
            rep["is_rep"] = rep.index.isin(rep_ix.values)
        else:
            rep = d.loc[rep_ix[keep_obj.values]].copy()
        rep["max_diameter_px"] = rep[OBJ_KEY].map(dmax)
        rep["n_slices"] = rep[OBJ_KEY].map(obj.n_slices)
        kept += len(ids)

        if len(rep):
            rep = rep.reset_index(drop=True)
            tbl = pa.Table.from_pandas(rep, preserve_index=False)
            if writer is None:
                writer = pq.ParquetWriter(a.out, tbl.schema, compression="zstd")
            writer.write_table(tbl)
        if (i + 1) % 25 == 0 or i + 1 == len(shards):
            el = time.time() - t0
            print(f"  [{i+1}/{len(shards)}] kept {kept:,} of {tot:,}  "
                  f"{el/60:.1f} min  eta {el/(i+1)*(len(shards)-i-1)/60:.0f} min", flush=True)
    if writer:
        writer.close()
    if a.links_out:
        lk = (pd.concat(links, ignore_index=True) if links else
              pd.DataFrame(columns=["from_group_id", "to_group_id"] + POS_KEY))
        lk["from_group_id"] = lk.from_group_id.astype("uint64")
        lk.to_parquet(a.links_out, index=False)
        print(f"wrote {a.links_out}  ({os.path.getsize(a.links_out)/1e6:.1f} MB)  "
              f"{len(lk):,} duplicated slices over "
              f"{lk.from_group_id.nunique():,} joined objects")
    if a.no_table:
        return

    print(f"\nwrote {a.out}  ({os.path.getsize(a.out)/1e9:.2f} GB)")
    print(f"  rows            : {'one per 3D object (--per-object)' if a.per_object else 'one per 2D slice; is_rep marks the 3D view'}")
    print(f"  3D objects in  : {tot:,}  (after joining {merged:,} across shard boundaries)")
    print(f"  dropped < {a.min_diameter_px:g} px : {drop_small:,} ({100*drop_small/max(tot,1):.1f}%)")
    print(f"  dropped root_id 0 : {drop_bg:,} ({100*drop_bg/max(tot,1):.1f}%)")
    print(f"  dropped fragments : {drop_frag:,} ({100*drop_frag/max(tot,1):.1f}%)")
    print(f"  KEPT              : {kept:,} ({100*kept/max(tot,1):.1f}%)")


if __name__ == "__main__":
    main()
