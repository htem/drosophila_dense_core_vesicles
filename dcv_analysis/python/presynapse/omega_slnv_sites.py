"""Figure 3 vignette: how many DCVs (all, non-NP, and clustered) sit around fusion sites vs presynapses?

Measuring from each DCV to its nearest fusion site is confounded: Hofbauer et al. 2024 scored fusion only in
chosen stretches of each neuron, so that distance partly measures distance from where someone looked.
Counting around each TARGET within the scored stretches avoids this. Targets per matched s-LNv_b: omega
sites, docked DCVs, and the neuron's own presynapses within 3 um of an annotated site. For each target,
own FAFB whole-cell detections within r = 0.25, 0.5, 1, 2 um. Test: target labels permuted within each
neuron (5,000 permutations), statistic = difference in mean count. Non-NP and cluster rows are written only
when data/derived/presynapse/slnv_detection_labels.csv (O15) is present; they are never guessed.
In:  data/derived/presynapse/omega_slnv_points.csv (omega_slnv.py), data/fafb/fafb_783_cell_dcv_v2_detections.parquet,
     data/fafb/fafb_783_synapses.parquet
Out: data/derived/omega_slnv_site_counts.csv (target x radius x set), data/derived/omega_slnv_site_tests.csv
"""
import os, zlib, numpy as np, pandas as pd, pyarrow as pa, pyarrow.dataset as ds, pyarrow.compute as pc
from scipy.spatial import cKDTree
import os as _os, sys as _sys  # python/ holds the shared helpers this script imports
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

B = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + "/"   # repo root, wherever it is checked out
RADII = [250, 500, 1000, 2000]
ZONE_NM = 3000
NPERM = 5000
O15 = B + "data/derived/presynapse/slnv_detection_labels.csv"


def load():
    """Annotated points, the neurons' presynapses, and the detection sets (all; non-NP and clustered if O15 is present)."""
    a = pd.read_csv(B + "data/derived/presynapse/omega_slnv_points.csv", dtype={"root_783": str})
    roots = sorted(a.root_783.unique())
    D = ds.dataset(B + "data/fafb/fafb_783_cell_dcv_v2_detections.parquet").to_table(
        filter=pc.field("root_783").isin(pa.array(roots, type=pa.string())), columns=["root_783", "x", "y", "z"]).to_pandas()
    S = ds.dataset(pinned_input(B + "data/fafb/fafb_783_synapses.parquet"))
    pt = S.schema.field("pre").type
    ids = pa.array([int(r) for r in roots], type=pt) if pa.types.is_integer(pt) else pa.array(roots, type=pt)
    P = S.to_table(filter=pc.field("pre").isin(ids), columns=["pre", "x", "y", "z"]).to_pandas()
    P["root_783"] = P.pre.astype(str); P = P.drop_duplicates(["root_783", "x", "y", "z"])
    sets = {"all": D}
    if os.path.exists(O15):
        L = pd.read_csv(O15, dtype={"root_783": str})
        # NP status is `np_status` ("NP"/"non_NP"). Repeated coordinates carry identical labels, so they are
        # dropped and the join is many-to-one.
        k = ["root_783", "x", "y", "z"]
        dup = L[L.duplicated(k, keep=False)]
        assert (dup.groupby(k)[["np_status", "cluster_window"]].nunique(dropna=False) <= 1).all().all(), \
            "O15 repeats a coordinate with DIFFERENT labels -- cannot deduplicate"
        L = L.drop_duplicates(k)[k + ["np_status", "cluster_window"]]
        L["non_np"] = L.np_status.map({"NP": False, "non_NP": True})
        D = D.merge(L, on=k, how="left", validate="many_to_one", indicator="o15_join")
        # the join is judged on the merge indicator: a joined DCV with no call has an empty np_status too
        assert (D.o15_join == "both").mean() > 0.99, "O15 labels do not join to the v2 detections"
        n_uncalled = int(((D.o15_join == "both") & D.non_np.isna()).sum())
        if n_uncalled:
            print(f"WARNING: {n_uncalled:,} of {len(D):,} detections join to O15 but carry NO NP call (np_status empty or "
                  f"unrecognised); they are in the 'all' set and in neither NP set", flush=True)
        sets["non-NP"] = D[D.non_np == True]
        sets["clustered"] = D[D.cluster_window.notna()]
    return a, P, sets


def targets(a, P):
    """Per neuron: annotated omega/docked sites plus own presynapses within ZONE_NM of an annotated site."""
    rows = []
    for r, g in a.groupby("root_783"):
        ann = g[g.kind.isin(["omega", "docked"])]
        T = cKDTree(ann[["x_fw", "y_fw", "z_fw"]].values)
        p = P[P.root_783 == r]; p = p[T.query(p[["x", "y", "z"]].values)[0] <= ZONE_NM]
        rows.append(pd.DataFrame({"root_783": r, "site": ann.kind.values, "x": ann.x_fw.values, "y": ann.y_fw.values, "z": ann.z_fw.values}))
        rows.append(pd.DataFrame({"root_783": r, "site": "presynapse", "x": p.x.values, "y": p.y.values, "z": p.z.values}))
    return pd.concat(rows, ignore_index=True)


def perm_test(df, a_lab, b_lab, rng):
    """Difference in mean count, site a minus site b; p from labels permuted WITHIN each neuron (two-sided)."""
    d = df[df.site.isin([a_lab, b_lab])]
    obs = d[d.site == a_lab]["n"].mean() - d[d.site == b_lab]["n"].mean()
    groups = [g for _, g in d.groupby("root_783")]
    null = np.empty(NPERM)
    for i in range(NPERM):
        lab = np.concatenate([rng.permutation(g.site.values) for g in groups]); n = np.concatenate([g["n"].values for g in groups])
        null[i] = n[lab == a_lab].mean() - n[lab == b_lab].mean()
    return obs, (np.abs(null) >= abs(obs)).mean()


def main():
    a, P, sets = load()
    T = targets(a, P)
    out = []
    for name, D in sets.items():
        for r in T.root_783.unique():
            t = T[T.root_783 == r]; d = D[D.root_783 == r][["x", "y", "z"]].values
            tr = cKDTree(d) if len(d) else None
            for rad in RADII:
                n = np.array([len(x) for x in tr.query_ball_point(t[["x", "y", "z"]].values, rad)]) if tr else np.zeros(len(t), int)
                out.append(t.assign(set=name, radius_nm=rad, n=n))
    C = pd.concat(out, ignore_index=True)
    C.to_csv(B + "data/derived/omega_slnv_site_counts.csv", index=False)
    tests = []
    for (name, rad), g in C.groupby(["set", "radius_nm"]):
        for a_lab, b_lab in [("omega", "presynapse"), ("docked", "presynapse"), ("omega", "docked")]:
            # one seeded stream per (set, radius, contrast), so adding a set cannot move the "all" p-values
            seed = [11, int(rad), zlib.crc32(f"{name}|{a_lab}|{b_lab}".encode())]
            obs, p = perm_test(g, a_lab, b_lab, np.random.default_rng(seed))
            m = g.groupby("site")["n"].mean()
            tests.append(dict(set=name, radius_nm=rad, contrast=f"{a_lab} - {b_lab}", mean_a=m.get(a_lab), mean_b=m.get(b_lab), diff=obs, p_perm=p,
                              n_a=int((g.site == a_lab).sum()), n_b=int((g.site == b_lab).sum())))
    R = pd.DataFrame(tests)
    if len(sets) > 1:   # BH across sets, within contrast x radius
        R["q_bh"] = R.groupby(["contrast", "radius_nm"]).p_perm.transform(lambda p: np.minimum.accumulate((p.sort_values()[::-1] * len(p) / np.arange(len(p), 0, -1)))[::-1].reindex(p.index).clip(upper=1))
    R.to_csv(B + "data/derived/omega_slnv_site_tests.csv", index=False)
    print(R[R.set == "all"].round(3).to_string(index=False))
    print("per-target counts by site (all detections, 1 um):")
    print(C[(C.set == "all") & (C.radius_nm == 1000)].groupby("site")["n"].describe(percentiles=[.25, .5, .75]).round(1).to_string())
    print("O15 labels present:", os.path.exists(O15))


if __name__ == "__main__":
    main()
