"""Figure 3 vignette (S11i): where do the model's DCVs sit relative to fusion sites, synapses and branch tips? (s-LNv_b, FAFB)

Fusion sites were scored exhaustively only on some cable (Hofbauer et al. 2024 went through every serial
section of proximal axon, kink and terminal), so the region is the neuron's own skeleton
(data/fafb/swc_cache) restricted to the labels the annotated points fall on (measured and printed).
On that scored cable, per neuron:
  detections  FAFB whole-cell v2 DCVs whose nearest skeleton node is scored and within 1.5 um
  targets     omega sites; docked DCVs; own presynapses; own postsynapses; leaf nodes; branch points (>= 2 children)
  statistic   each detection's distance to the nearest target of each type, observed median / median under a
              null of the same number of points placed uniformly along scored cable (1,000 draws); < 1 = closer
Also each DCV's nearest of four target kinds, and the cable-normalised density near each target type.
Out: data/derived/omega_slnv_targets_{per_neuron.csv, dcv.csv, union_density.csv, region.json (label check)}
"""
import json, os, numpy as np, pandas as pd, pyarrow as pa, pyarrow.dataset as ds, pyarrow.compute as pc
from scipy.spatial import cKDTree
from scipy import stats

B = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + "/"   # repo root, wherever it is checked out
import sys; sys.path.insert(0, B + "python")
from common.np_dcv_source import np_dcv_rows_fafb   # noqa: E402
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check
NDRAW, SNAP_NM = 1000, 1500
rng = np.random.default_rng(23)


def read_swc(root):  # cached FAFB skeleton: id, label (2 axon, 3 dendrite, 4/7 trunk), xyz, radius, parent
    s = pd.read_csv(B + f"data/fafb/swc_cache/{root}.swc", sep=r"\s+", comment="#", header=None,
                    names=["id", "lab", "x", "y", "z", "r", "parent"])
    import os as _o, sys as _s
    _s.path.insert(0, _o.path.join(_o.path.dirname(_o.path.dirname(_o.path.dirname(_o.path.abspath(__file__)))), "python"))
    from common.swc_prune import prune_table                # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
    return prune_table(s)


def leaves(s):  # degree-1 nodes, excluding the root
    deg = s.parent[s.parent > 0].value_counts()
    child = s.id.map(deg).fillna(0)
    return s[(child == 0) & (s.parent > 0)]


def branch_points(s):  # nodes with two or more children (branch points as a target, S11j)
    n_child = s.parent[s.parent > 0].value_counts()
    return s[s.id.map(n_child).fillna(0) >= 2]


def cable_points(s, keep_lab, step=50.0):
    """Points every ~step nm along edges whose child node is on scored cable."""
    p = s.set_index("id")
    e = s[(s.parent > 0) & s.lab.isin(keep_lab)]
    a = e[["x", "y", "z"]].values; b = p.loc[e.parent, ["x", "y", "z"]].values
    L = np.linalg.norm(a - b, axis=1); n = np.maximum(1, np.ceil(L / step).astype(int))
    t = np.concatenate([(np.arange(k) + 0.5) / k for k in n]); ai = np.repeat(np.arange(len(e)), n)
    return a[ai] + (b[ai] - a[ai]) * t[:, None], L.sum()


def main():
    A = pd.read_csv(B + "data/derived/presynapse/omega_slnv_points.csv", dtype={"root_783": str})
    roots = sorted(A.root_783.unique())
    D = np_dcv_rows_fafb(roots, ["root_783", "x", "y", "z"])
    S = ds.dataset(pinned_input(B + "data/fafb/fafb_783_synapses.parquet"))
    pt = S.schema.field("pre").type
    cast = (lambda v: pa.array([int(r) for r in v], type=pt)) if pa.types.is_integer(pt) else (lambda v: pa.array(v, type=pt))
    pre = S.to_table(filter=pc.field("pre").isin(cast(roots)), columns=["pre", "x", "y", "z"]).to_pandas()
    post = S.to_table(filter=pc.field("post").isin(cast(roots)), columns=["post", "x", "y", "z"]).to_pandas()
    pre["root_783"] = pre.pre.astype(str); post["root_783"] = post.post.astype(str)

    # --- which skeleton labels carry the annotations? Labels holding >= 2% of annotated points are scored ---
    region, have = {}, []
    for r in roots:
        try: s = read_swc(r)
        except FileNotFoundError: region[r] = "no skeleton"; continue
        g = A[A.root_783 == r]; T = cKDTree(s[["x", "y", "z"]].values)
        d, i = T.query(g[["x_fw", "y_fw", "z_fw"]].values)
        region[r] = {"labels_of_annotations": g.assign(lab=s.lab.values[i]).groupby("kind").lab.value_counts().unstack(fill_value=0).to_dict("index"),
                     "median_snap_nm": float(np.median(d)), "label_counts": s.lab.value_counts().to_dict()}
        have.append(r)
    lab_all = pd.concat([pd.Series(read_swc(r).lab.values[cKDTree(read_swc(r)[["x", "y", "z"]].values).query(A[A.root_783 == r][["x_fw", "y_fw", "z_fw"]].values)[1]]) for r in have])
    frac = lab_all.value_counts(normalize=True).to_dict()
    keep_lab = sorted(int(k) for k, v in frac.items() if v >= 0.02)
    region["_pooled_annotation_label_share"] = {int(k): round(v, 3) for k, v in frac.items()}
    region["_scored_labels"] = keep_lab
    json.dump(region, open(B + "data/derived/omega_slnv_targets_region.json", "w"), indent=1, default=str)
    print("annotation label shares:", region["_pooled_annotation_label_share"], "-> scored labels", keep_lab)

    rows, per_dcv = [], []
    KINDS = ["omega", "docked", "presynapse", "postsynapse", "leaf", "branch"]
    for r in have:
        s = read_swc(r); g = A[A.root_783 == r]
        nodes = s[["x", "y", "z"]].values; NT = cKDTree(nodes)
        on = s.lab.isin(keep_lab).values
        d = D[D.root_783 == r][["x", "y", "z"]].values.astype(float)
        dd, di = NT.query(d); d = d[(dd <= SNAP_NM) & on[di]]
        def scored(P):  # keep points within SNAP_NM of scored cable
            if not len(P): return P
            q, qi = NT.query(P); return P[(q <= SNAP_NM) & on[qi]]
        tg = {"omega": scored(g[g.kind == "omega"][["x_fw", "y_fw", "z_fw"]].values),
              "docked": scored(g[g.kind == "docked"][["x_fw", "y_fw", "z_fw"]].values),
              "presynapse": scored(pre[pre.root_783 == r].drop_duplicates(["x", "y", "z"])[["x", "y", "z"]].values.astype(float)),
              "postsynapse": scored(post[post.root_783 == r].drop_duplicates(["x", "y", "z"])[["x", "y", "z"]].values.astype(float)),
              "leaf": scored(leaves(s)[["x", "y", "z"]].values),
              "branch": scored(branch_points(s)[["x", "y", "z"]].values)}
        C, Lc = cable_points(s, keep_lab)
        dist = {k: (cKDTree(v).query(d)[0] if len(v) else np.full(len(d), np.nan)) for k, v in tg.items()}
        for k, v in tg.items():
            if len(v) < 2: continue
            obs = np.median(dist[k])
            nul = np.array([np.median(cKDTree(C[rng.choice(len(C), len(v), replace=False)]).query(d)[0]) for _ in range(NDRAW)])
            rows.append(dict(root_783=r, target=k, n_targets=len(v), n_dcv=len(d), cable_um=Lc / 1000, obs_median_nm=obs,
                             null_median_nm=np.median(nul), ratio=obs / np.median(nul), p_closer=(nul <= obs).mean(), p_further=(nul >= obs).mean()))
        four = ["omega", "presynapse", "postsynapse", "leaf"]
        M = np.vstack([dist[k] for k in four]).T
        nearest = np.array(four)[np.nanargmin(M, axis=1)]
        per_dcv.append(pd.DataFrame({"root_783": r, **{f"d_{k}_nm": dist[k] for k in KINDS}, "nearest_of_four": nearest}))
    R = pd.DataFrame(rows); P = pd.concat(per_dcv, ignore_index=True)
    R.to_csv(B + "data/derived/omega_slnv_targets_per_neuron.csv", index=False)
    P.to_csv(B + "data/derived/omega_slnv_targets_dcv.csv", index=False)
    print("\nper neuron, observed / cable-uniform null median distance from DCVs to nearest target:")
    print(R.pivot_table(index="root_783", columns="target", values="ratio").round(2).to_string())
    print("\nsummary over neurons (median ratio; neurons < 1; sign test p; targets per neuron):")
    for k, g in R.groupby("target"):
        w = int((g.ratio < 1).sum())
        print("  %-12s ratio %.2f | %d of %d closer | sign p %.3f | median targets %d | obs %.0f vs null %.0f nm"
              % (k, g.ratio.median(), w, len(g), stats.binomtest(w, len(g)).pvalue, g.n_targets.median(), g.obs_median_nm.median(), g.null_median_nm.median()))
    print("\nnearest of the four target kinds, share of DCVs:", P.nearest_of_four.value_counts(normalize=True).round(3).to_dict(), "| DCVs", len(P))

    # ---- cable-normalised density (the S11i headline). The per-DCV median above is dominated by diffuse DCVs
    # far from every site, because DCVs are clumped. Instead: DCVs on the scored cable within r of any target
    # of a type, divided by the neuron's mean DCVs per unit of scored cable, so the number and bunching of
    # targets cannot by themselves decide the answer.
    U = []
    for r in have:
        s = read_swc(r); g = A[A.root_783 == r]; NT = cKDTree(s[["x", "y", "z"]].values); on = s.lab.isin(keep_lab).values
        def scored(Pp):
            if not len(Pp): return Pp
            q, qi = NT.query(Pp); return Pp[(q <= SNAP_NM) & on[qi]]
        d = scored(D[D.root_783 == r][["x", "y", "z"]].values.astype(float)); C, _ = cable_points(s, keep_lab)
        base = len(d) / len(C)
        tg = {"omega": g[g.kind == "omega"][["x_fw", "y_fw", "z_fw"]].values, "docked": g[g.kind == "docked"][["x_fw", "y_fw", "z_fw"]].values,
              "presynapse": pre[pre.root_783 == r].drop_duplicates(["x", "y", "z"])[["x", "y", "z"]].values.astype(float),
              "postsynapse": post[post.root_783 == r].drop_duplicates(["x", "y", "z"])[["x", "y", "z"]].values.astype(float),
              "leaf": leaves(s)[["x", "y", "z"]].values, "branch": branch_points(s)[["x", "y", "z"]].values}
        for k, v in tg.items():
            v = scored(v)
            if len(v) < 2: continue
            V = cKDTree(v); dD = V.query(d)[0]; dC = V.query(C)[0]
            for rad in (500, 1000, 2000):
                U.append(dict(root_783=r, target=k, radius_um=rad / 1000, n_targets=len(v), n_dcv=len(d), cable_frac=(dC <= rad).mean(),
                              dcv_frac=(dD <= rad).mean(), density_ratio=((dD <= rad).sum() / max((dC <= rad).sum(), 1)) / base))
    U = pd.DataFrame(U); U.to_csv(B + "data/derived/presynapse/omega_slnv_targets_union_density.csv", index=False)
    w = U[U.radius_um == 1].pivot_table(index="root_783", columns="target", values="density_ratio")
    print("\ndensity within 1 um / neuron mean, median over neurons:", w.median().round(2).to_dict())
    print("fusion > presynapse in %d of %d neurons; Wilcoxon p %.3f" % ((w.omega > w.presynapse).sum(), len(w), stats.wilcoxon(w.omega, w.presynapse).pvalue))


if __name__ == "__main__":
    main()
