#!/usr/bin/env python3
"""BANC entry for python/presynapse/neurite_trunk.py (figure 3 panel d). Called by
R/process/neurite_trunk_measure_banc.R; do not run by hand.

ONE CODE PATH (FAFB and BANC share the pipeline, so a dataset difference is not a code difference). The trunk geometry, X scan, NP-DCV assignment, cable table and merge are
python/presynapse/neurite_trunk.py's functions, imported unchanged. This file only
  1. registers DS["banc"] (BANC v888 paths; NP-DCVs = the triage NP-DCV call's NP-only table, np_dcv_table("banc"),
     settings/np_dcv_source.csv, prepped by the R producer),
  2. points dcv_packets.pieces at BANC's `<id>_split.swc` names (neurite_trunk.pieces_from, which is dcv_packets.pieces for an
     in-memory tree, on the same a5 reader), and
  3. RE-BINS the cable table onto a regular 0.5-um grid in s. BANC SWC nodes are ~0.1 um apart, so a5's <= 0.5-um pieces
     are ~0.1 um there (FAFB median 0.31 um); without re-binning BANC would have ~3x the FAFB pieces per um and a
     piece-level flag (side_branch_here) would mean something else. A fine piece goes to the bin holding its centre;
     the bin keeps len_um = summed length, radius_swc = length-weighted mean, side_branch_here = any, and takes x, y, z,
     n_own_presyn_1um, mito and z_section from its fine piece nearest the bin centre (point measures at the bin centre).
     The neuron table and the NP-DCV table are not touched.

    python neurite_trunk_banc.py xscan banc <ids_file> <outcsv>
    python neurite_trunk_banc.py measure banc <out> <task> <ntask>     (F3R_TRUNK_X required)
    python neurite_trunk_banc.py merge banc <out>
Env F3R_TRUNK_CODE (checkout holding python/presynapse/neurite_trunk.py; default this repo), F3R_SOMA, F3R_BANC_ANN.
"""
import os
import sys

import numpy as np
import pandas as pd

CODE = os.environ.get("F3R_TRUNK_CODE", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.join(CODE, "python"))
from presynapse import neurite_trunk as F          # noqa: E402
from fetch.fetch_data import o2_root, connectomes_root   # O2 copy, else the public copy
from common.np_dcv_source import np_dcv_table, np_dcv_flags   # noqa: E402  the triage NP-DCV call

D1 = o2_root()
CN = connectomes_root()
BIN_UM = 0.5
F.DS["banc"] = dict(
    # NP-only per-section table. Not read here: xscan / measure / merge take the R producer's prepped shards, whose
    # stage prep picks one row per DCV by is_rep_subpixel (is_rep, with a warning, for a table cut from the plain export).
    det=np_dcv_table("banc"),
    det_counts=np_dcv_table("banc") + ".counts.json",
    np_flag=os.path.basename(np_dcv_flags("banc")), np_ds="banc", root_col="root_id",
    swc=os.environ.get("F3R_BANC_SWC", os.path.join(CN, "banc", "banc_888", "banc_banc_space_split_swc")),
    swc_fmt="{}_split.swc",
    syn=os.path.join(CN, "banc", "banc_888", "banc_888_synapses_v3_enriched.parquet"),
    mito=os.path.join(os.environ.get("DCV_MITO", "/path/to/mitochondria"), "banc_mito_hosts_v888.parquet"),
    mito_vox=(16.0, 16.0, 45.0), section_nm=45.0,
    verts=None,                                                             # no BANC mesh-vertex cache: radius_mesh NA
    meta=os.environ.get("F3R_BANC_ANN", "data/banc/banc_888_annotations_cache.feather"), meta_id="root_id")


def _pieces_banc(rid):
    cfg = F.DS["banc"]
    lab, xyz, rad, pi, root = F.A.read_swc(os.path.join(cfg["swc"], cfg["swc_fmt"].format(rid)))
    return F.pieces_from(lab, xyz, rad, pi, root)


def rebin(c):
    """Fine cable pieces of one neuron -> a regular BIN_UM grid in s (see the module docstring)."""
    c = c.sort_values("s_um", kind="stable").reset_index(drop=True)
    b = np.floor(c.s_um.to_numpy() / BIN_UM).astype(np.int64)
    cen = (b + 0.5) * BIN_UM
    c = c.assign(_b=b, _d=np.abs(c.s_um.to_numpy() - cen), _rl=c.radius_swc * c.len_um)
    g = c.groupby("_b", sort=True)
    agg = pd.DataFrame(dict(len_um=g.len_um.sum(), _rl=g._rl.sum(), side_branch_here=g.side_branch_here.any()))
    near = c.loc[g._d.idxmin().to_numpy(), ["_b", "id", "x", "y", "z", "radius_mesh", "n_own_presyn_1um", "mito", "z_section"]]
    out = near.set_index("_b").join(agg)
    out["radius_swc"] = out._rl / out.len_um
    out["s_um"] = (out.index.to_numpy() + 0.5) * BIN_UM
    return out.reset_index(drop=True)[["id", "s_um", "len_um", "x", "y", "z", "radius_swc", "radius_mesh",
                                       "side_branch_here", "n_own_presyn_1um", "mito", "z_section"]]


_measure_one = F.measure_one


def _measure_one_banc(*a, **k):
    r, d, c = _measure_one(*a, **k)
    if c is not None and len(c):
        r["n_cable_fine"] = int(len(c))
        c = rebin(c)
    return r, d, c


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) < 2 or a[1] != "banc":
        raise SystemExit(__doc__)
    F.DP.pieces = _pieces_banc                     # load_tree() calls DP.pieces(rid) when the root needs no re-rooting
    F.measure_one = _measure_one_banc              # measure() looks the name up at call time
    soma_csv = os.environ.get("F3R_SOMA", "")
    if a[0] == "xscan":
        F.xscan("banc", a[2], a[3], soma_csv)
    elif a[0] == "measure":
        X = float(os.environ.get("F3R_TRUNK_X", "nan"))
        if not np.isfinite(X):
            raise SystemExit("STOP: set F3R_TRUNK_X")
        F.measure("banc", a[2], int(a[3]), int(a[4]), X, soma_csv)
    elif a[0] == "merge":
        F.merge("banc", a[2])
    else:
        raise SystemExit(__doc__)
