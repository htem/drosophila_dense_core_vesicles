"""Figure 3 vignette: where do s-LNv dense-core vesicles fuse, relative to presynapses and to DCV stores?

Hand annotations (McKim / Zandawala, data/DCV_descript.xlsx) on the CATMAID tracing of Hofbauer et al.,
Eur J Neurosci (doi 10.1111/ejn.16294): 7 s-LNvs, omega (fusion) profiles and docked DCVs, each tagged
terminal / kink / axon. Three things must be right:
 1. Units: sheet coordinates are FAFB14 voxels (4 x 4 x 40 nm) -> nm.
 2. Space: FAFB14 -> FlyWire via the transform service fafbseg uses (flywire_v1_inverse, mip 4). Check:
    after the transform each annotated vesicle should sit on its neuron's own model DCV cloud.
 3. Identity: each CATMAID skeleton is matched to one of the FAFB s-LNv_b neurons by a vote of nearest
    own-cloud point (model DCVs + presynapses); two root-id matches made by lookup are the check.
Out: data/derived/presynapse/omega_slnv_points.csv (points in FlyWire nm, matched root, distances),
     data/derived/presynapse/omega_slnv_model_dcv.csv (model detections with distances), data/derived/presynapse/omega_slnv_summary.json
"""
import json, os, numpy as np, pandas as pd, requests, pyarrow as pa, pyarrow.dataset as ds, pyarrow.compute as pc
from scipy.spatial import cKDTree

B = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + "/"   # repo root, wherever it is checked out
XLSX = B + "data/DCV_descript.xlsx"
URL = "https://services.itanna.io/app/transform-service/transform/dataset/flywire_v1_inverse/s/4/values_binary/format/array_float_Nx3"
NEAR_NM = 1000          # "at a presynapse": within 1 um, the Figure 3c convention


def fafb14_to_flywire_nm(xyz_nm):
    """FAFB14 nm -> FlyWire (FAFB14.1) nm via the transform service; returns (points, xy shift in nm)."""
    vxl = np.floor(np.asarray(xyz_nm, float) / [4, 4, 40]).astype(np.float32)
    r = requests.post(URL, data=vxl.tobytes(order="C"), timeout=60); r.raise_for_status()
    off = np.frombuffer(r.content, dtype=np.float32).reshape(len(vxl), 2).astype(float)
    assert np.isfinite(off).all() and (np.abs(off) < 2000).all(), "transform failed for some points"
    out = np.asarray(xyz_nm, float).copy(); out[:, :2] += off * 4
    return out, off * 4


def main():
    a = pd.read_excel(XLSX, sheet_name=0)
    a.columns = [c.strip() for c in a.columns]
    a = a.rename(columns={a.columns[6]: "location"})
    a = a.dropna(subset=["x", "y", "z"]).copy()
    a["neuron"] = a.neuron.astype(int).astype(str)
    a["kind"] = np.where(a.quality.str.startswith("omega"), "omega", np.where(a.quality.str.startswith("docked"), "docked", a.quality))
    raw = a[["x", "y", "z"]].values * [4, 4, 40]
    fw, shift = fafb14_to_flywire_nm(raw)
    a[["x_fw", "y_fw", "z_fw"]] = fw
    a["shift_nm"] = np.linalg.norm(shift, axis=1)

    fm = pd.read_feather(B + "data/fafb/fafb_783_meta.feather", columns=["fafb_783_id", "cell_type", "side"])
    sl = fm[fm.cell_type == "s-LNv_b"].copy(); sl["root"] = sl.fafb_783_id.astype(str)
    roots = sl.root.tolist()
    det = ds.dataset(B + "data/fafb/fafb_783_cell_dcv_v2_detections.parquet")
    D = det.to_table(filter=pc.field("root_783").isin(pa.array(roots, type=pa.string())),
                     columns=["root_783", "x", "y", "z", "equiv_diam_px8", "low_purity"]).to_pandas()
    pre = ds.dataset(B + "data/fafb/fafb_783_presyn_dcv_load.parquet")
    S = pre.to_table(filter=pc.field("pre").isin(pa.array(roots, type=pa.large_string())),
                     columns=["pre", "x", "y", "z"]).to_pandas().rename(columns={"pre": "root_783"})
    S = S.drop_duplicates(["root_783", "x", "y", "z"])   # one point per presynapse, not per partner

    # identity vote: nearest point of any s-LNv_b's own cloud (detections + presynapses)
    C = pd.concat([D[["root_783", "x", "y", "z"]], S[["root_783", "x", "y", "z"]]])
    tC = cKDTree(C[["x", "y", "z"]].values)
    for col, P in [("d_cloud_fw", fw), ("d_cloud_raw", raw)]:
        dd, ii = tC.query(P); a[col] = dd
        if col == "d_cloud_fw": a["nearest_root"] = C.root_783.values[ii]
    vote = a.groupby("neuron").nearest_root.agg(lambda s: s.value_counts().index[0]).rename("root_783")
    frac = a.groupby("neuron").apply(lambda g: (g.nearest_root == g.nearest_root.value_counts().index[0]).mean()).rename("vote_frac")
    M = pd.concat([vote, frac], axis=1).reset_index().merge(sl[["root", "side"]], left_on="root_783", right_on="root").drop(columns="root")
    a = a.merge(M[["neuron", "root_783"]], on="neuron")

    # per matched neuron: each annotated point's distance to its OWN presynapses and OWN model DCVs, and
    # the same measures for every model DCV (the comparison set)
    rows, mrows = [], []
    for r in M.root_783:
        s_xyz = S.loc[S.root_783 == r, ["x", "y", "z"]].values
        d_xyz = D.loc[D.root_783 == r, ["x", "y", "z"]].values
        tS, tD = cKDTree(s_xyz), cKDTree(d_xyz)
        ai = a.root_783 == r
        P = a.loc[ai, ["x_fw", "y_fw", "z_fw"]].values
        a.loc[ai, "d_presyn_nm"] = tS.query(P)[0]
        a.loc[ai, "dcv_within_1um"] = [len(x) for x in tD.query_ball_point(P, 1000)]
        a.loc[ai, "d_own_dcv_nm"] = tD.query(P)[0]
        dm = tS.query(d_xyz)[0]
        cnt = np.array([len(x) for x in tD.query_ball_point(d_xyz, 1000)]) - 1
        mrows.append(pd.DataFrame({"root_783": r, "x": d_xyz[:, 0], "y": d_xyz[:, 1], "z": d_xyz[:, 2],
                                   "d_presyn_nm": dm, "dcv_within_1um": cnt}))
    MD = pd.concat(mrows)
    a.to_csv(B + "data/derived/presynapse/omega_slnv_points.csv", index=False)
    MD.to_csv(B + "data/derived/presynapse/omega_slnv_model_dcv.csv", index=False)
    summ = {
        "neurons_matched": M.to_dict("records"),
        "transform_shift_nm_median": float(a.shift_nm.median()),
        "dist_to_own_cloud_nm_median_raw_vs_fw": [float(a.d_cloud_raw.median()), float(a.d_cloud_fw.median())],
        "points_by_kind": a.kind.value_counts().to_dict(),
        "check_theresa": {"1861": "720575940631973089", "1882": "720575940642237344"},
    }
    json.dump(summ, open(B + "data/derived/presynapse/omega_slnv_summary.json", "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
