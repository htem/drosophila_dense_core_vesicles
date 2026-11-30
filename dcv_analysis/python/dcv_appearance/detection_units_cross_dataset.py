#!/usr/bin/env python3
"""A9 + A2: one detection unit across datasets, and why BANC soma DCV scores ~7x FAFB.

Analysis only (nothing is re-detected); output tables carry their source file in a column.

A9. Per dataset and region, three counts: per-section detections (sum dcv_2d_count), linked 3D
    vesicles (sum dcv_3d_count; IoU >= 0.15 at 16 nm) and rows of each table a figure draws.
    Inputs: data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet,
    data/banc/banc_888_soma_dcv_density_scores_v2.parquet (the v2 soma exports, cached by the R
    loaders), data/derived/dcv_appearance/{fafb,banc}_dcv_vesicle_features.parquet (one row
    per 3D vesicle), data/fafb/fafb_783_cell_dcv_v2_detections.parquet; BANC region from
    data/banc/banc_888_annotations_cache.feather.

A2. On fafb_match-matched neurons, density (dcv_vol_nm3 / soma_vol_nm3) factorises exactly as
        N3d * (N2d/N3d) * (mean section-profile area) * (section thickness) / V_soma
    so BANC/FAFB = [N3d ratio] * [sections-per-vesicle ratio] * [profile-area ratio] * [45/40]
    * [V_FAFB / V_BANC]. Also: ratio by density decile, an affine (floor + scale) fit, the detector
    floor on eye-reviewed somata, sections spanned vs sphere geometry, and the S1(f) overlay
    displacement check.

Ids are parsed as strings -> int64: pd.to_numeric goes via float64 and corrupts 18-digit ids.

    python3 python/dcv_appearance/detection_units_cross_dataset.py
"""
import os, json
import numpy as np
import pandas as pd
import pyarrow.ipc as ipc
import pyarrow.parquet as pq
from scipy.stats import spearmanr
from scipy.optimize import least_squares

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.chdir(REPO)
OUT = "data/derived/dcv_calls"
P = dict(
    fafb_dens="data/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet",
    banc_dens="data/banc/banc_888_soma_dcv_density_scores_v2.parquet",
    banc_ann="data/banc/banc_888_annotations_cache.feather",
    fafb_vf="data/derived/dcv_appearance/fafb_dcv_vesicle_features.parquet",
    banc_vf="data/derived/dcv_appearance/banc_dcv_vesicle_features.parquet",
    fafb_cell="data/fafb/fafb_783_cell_dcv_v2_detections.parquet",
    banc_spans="data/derived/dcv_appearance/sections_per_dcv.csv",
    fafbcell_spans="data/derived/dcv_appearance/sections_per_dcv_fafbcell.csv",
    rev_banc="data/ground_truth/dcv_detection_manual_review/DCV_assessment_SC_banc.csv",
    rev_fafb="data/ground_truth/dcv_detection_manual_review/DCV_assessment_SC_fafb.csv",
    em_coords="data/derived/dcv_appearance/fafb_em_panel_coords.csv",
)
T_NM = {"banc": 45.0, "fafb": 40.0}


def idcol(s):
    """18-19 digit ids as int64 WITHOUT a float64 round trip."""
    return s.astype("string").str.extract(r"^\s*(\d{15,20})")[0].astype("Int64")


# ---------------------------------------------------------------------------------------------
for _k in ("fafb_dens", "banc_dens"):
    if not os.path.exists(P[_k]):
        raise SystemExit(f"v2 soma DCV export absent: {P[_k]} (gs://brain-and-nerve-cord_exports/dcv/)")
fd = pd.read_parquet(P["fafb_dens"])
bd = pd.read_parquet(P["banc_dens"])
# v2 ids are uint64; pandas merges uint64 against int64 through float64, so make them int64 once
# (every v888/v783 id fits).
for _d, _cols in ((fd, ("nucleus_id", "fafb_783_id")), (bd, ("nucleus_id", "banc_888_id"))):
    for _c in _cols:
        _d[_c] = _d[_c].astype("int64")
ann = ipc.open_file(P["banc_ann"]).read_all().select(
    ["root_id", "region", "fafb_match"]).to_pandas()
ann["rid"] = idcol(ann.root_id)
ann = ann.dropna(subset=["rid"]).drop_duplicates("rid").set_index("rid")
bd["region"] = bd.banc_888_id.astype("int64").map(ann.region)
bd["region_group"] = bd.region.map({"central_brain": "brain", "optic_lobe": "brain",
                                    "ventral_nerve_cord": "nerve_cord"}).fillna("unassigned")

# ---- A9: counts ------------------------------------------------------------------------------
rows = []
def add(dataset, region, unit, value, n_somata, source, note=""):
    rows.append(dict(dataset=dataset, region=region, unit=unit, value=int(value),
                     n_somata_rows=int(n_somata), source=source, note=note))

add("FAFB", "brain somata", "per-section detections", fd.dcv_2d_count.sum(), len(fd), P["fafb_dens"], "sum dcv_2d_count")
add("FAFB", "brain somata", "linked 3D vesicles", fd.dcv_3d_count.sum(), len(fd), P["fafb_dens"], "sum dcv_3d_count; the Results' 23,515,574")
for reg in ["brain", "nerve_cord", "unassigned"]:
    s = bd[bd.region_group == reg]
    add("BANC", reg, "per-section detections", s.dcv_2d_count.sum(), len(s), P["banc_dens"], "sum dcv_2d_count")
    add("BANC", reg, "linked 3D vesicles", s.dcv_3d_count.sum(), len(s), P["banc_dens"], "sum dcv_3d_count")
add("BANC", "CNS total", "per-section detections", bd.dcv_2d_count.sum(), len(bd), P["banc_dens"], "sum dcv_2d_count")
add("BANC", "CNS total", "linked 3D vesicles", bd.dcv_3d_count.sum(), len(bd), P["banc_dens"], "sum dcv_3d_count; Figure 2a's 61.8 million")

# figure tables
for ds, key in [("FAFB", "fafb_vf"), ("BANC", "banc_vf")]:
    v = pd.read_parquet(P[key], columns=["nucleus_id", "n_sections"])
    add(ds, "somata", "table rows (one per linked 3D vesicle)", len(v), v.nucleus_id.nunique(), P[key],
        f"from {int(v.n_sections.sum()):,} per-section rows" + ("; Figure 1c map draws these (2026-08-05 export)" if ds == "BANC" else "; same run as the canonical export"))
add("FAFB", "whole cell", "table rows (one per linked 3D vesicle)", pq.ParquetFile(P["fafb_cell"]).metadata.num_rows, 0, P["fafb_cell"],
    "Figure 1e; cell model v2. sections_per_dcv_fafbcell.csv gives 199,993,681 vesicles from 225,875,232 sections")
counts = pd.DataFrame(rows)
counts.to_csv(f"{OUT}/a9_detection_counts.csv", index=False)

# per-nucleus agreement of the feature tables with the canonical counts
agree = []
for ds, key, d in [("FAFB", "fafb_vf", fd), ("BANC", "banc_vf", bd)]:
    v = pd.read_parquet(P[key], columns=["nucleus_id", "n_sections"])
    g = v.groupby("nucleus_id").agg(nv=("n_sections", "size"), nrows=("n_sections", "sum"))
    j = g.join(d.drop_duplicates("nucleus_id").set_index("nucleus_id")[["dcv_3d_count", "dcv_2d_count"]], how="inner")
    j = j[j.dcv_3d_count > 0]
    agree.append(dict(dataset=ds, table=P[key], nuclei_joined=len(j),
                      median_vesicles_over_dcv_3d=round((j.nv / j.dcv_3d_count).median(), 3),
                      median_rows_over_dcv_2d=round((j.nrows / j.dcv_2d_count).median(), 3),
                      frac_nuclei_exact_3d=round((j.nv == j.dcv_3d_count).mean(), 3),
                      spearman_3d=round(spearmanr(j.nv, j.dcv_3d_count)[0], 3)))
pd.DataFrame(agree).to_csv(f"{OUT}/a9_feature_table_vs_canonical.csv", index=False)

# ---- A2: matched neurons ------------------------------------------------------------------------
fdd = fd.dropna(subset=["dcv_density_score"]).sort_values("soma_vol_nm3", ascending=False).drop_duplicates("fafb_783_id")
bdd = bd.dropna(subset=["dcv_density_score"]).sort_values("dcv_density_score", ascending=False).drop_duplicates("nucleus_id").copy()
fm = idcol(ann.fafb_match).dropna()
bdd["fafb_match"] = bdd.banc_888_id.astype("int64").map(fm).astype("Int64")
mm = bdd.dropna(subset=["fafb_match"]).copy()
mm["fafb_match"] = mm.fafb_match.astype("int64")
m = mm.merge(fdd, left_on="fafb_match", right_on="fafb_783_id", suffixes=("_b", "_f"))
m = m[(m.dcv_density_score_b > 0) & (m.dcv_density_score_f > 0) & (m.dcv_3d_count_b > 0) & (m.dcv_3d_count_f > 0)].copy()
m["ratio"] = m.dcv_density_score_b / m.dcv_density_score_f
for s, ds in [("b", "banc"), ("f", "fafb")]:
    m[f"N3_{s}"] = m[f"dcv_3d_count_{s}"]; m[f"N2_{s}"] = m[f"dcv_2d_count_{s}"]; m[f"V_{s}"] = m[f"soma_vol_um3_{s}"]
    m[f"span_{s}"] = m[f"N2_{s}"] / m[f"N3_{s}"]
    m[f"A_{s}"] = m[f"dcv_voxels_{s}"] * 64.0 / m[f"N2_{s}"]          # nm^2 per section profile (8 nm px)
    m[f"rate3_{s}"] = m[f"N3_{s}"] / m[f"V_{s}"]
fac = {
    "3D vesicles per soma": m.N3_b / m.N3_f,
    "soma volume (FAFB/BANC)": m.V_f / m.V_b,
    "section thickness (45/40)": pd.Series(T_NM["banc"] / T_NM["fafb"], index=m.index),
    "mean section-profile area": m.A_b / m.A_f,
    "sections per 3D vesicle": m.span_b / m.span_f,
}
assert np.allclose(np.prod(np.column_stack(list(fac.values())), axis=1), m.ratio), "factorization broke"
L = np.log(m.ratio).mean()
dec = [dict(factor="TOTAL: soma DCV density (volume fraction)", median=m.ratio.median(),
            geometric_mean=np.exp(L), share_of_log_pct=100.0, n=len(m))]
for k, v in fac.items():
    dec.append(dict(factor=k, median=v.median(), geometric_mean=np.exp(np.log(v).mean()),
                    share_of_log_pct=100 * np.log(v).mean() / L, n=len(m)))
der = {"3D vesicles per um3 soma": m.rate3_b / m.rate3_f,
       "per-section detections per um3 soma": (m.N2_b / m.V_b) / (m.N2_f / m.V_f),
       "per-section detections per um2 of imaged section (N2d*t/V)": (m.N2_b * 45 / m.V_b) / (m.N2_f * 40 / m.V_f),
       "DCV volume per 3D vesicle": (m.dcv_vol_nm3_b / m.N3_b) / (m.dcv_vol_nm3_f / m.N3_f)}
for k, v in der.items():
    dec.append(dict(factor="derived: " + k, median=v.median(), geometric_mean=np.exp(np.log(v).mean()),
                    share_of_log_pct=np.nan, n=len(m)))
dec = pd.DataFrame(dec)
dec["source"] = f"{P['banc_dens']} x {P['fafb_dens']} on fafb_match ({P['banc_ann']})"
dec.round(4).to_csv(f"{OUT}/detection_units_matched_decomposition.csv", index=False)

# ratio by decile, three binnings (FAFB-binned is biased by regression to the mean; the
# geometric-mean binning is the symmetric one and is the one to quote)
m["gm"] = np.sqrt(m.dcv_density_score_f * m.dcv_density_score_b)
dl = []
for key, lab in [("gm", "geometric mean of both"), ("dcv_density_score_f", "FAFB density"), ("dcv_density_score_b", "BANC density")]:
    q = pd.qcut(m[key].rank(method="first"), 10, labels=range(1, 11))
    for d_, x in m.groupby(q, observed=True):
        dl.append(dict(binned_on=lab, decile=int(d_), n=len(x),
                       fafb_density_median=x.dcv_density_score_f.median(), banc_density_median=x.dcv_density_score_b.median(),
                       ratio_of_medians=x.dcv_density_score_b.median() / x.dcv_density_score_f.median(),
                       median_ratio=x.ratio.median(),
                       fafb_3d_per_soma_median=x.N3_f.median(), banc_3d_per_soma_median=x.N3_b.median(),
                       fafb_3d_per_um3_median=x.rate3_f.median(), banc_3d_per_um3_median=x.rate3_b.median(),
                       soma_vol_fafb_over_banc_median=(x.V_f / x.V_b).median()))
pd.DataFrame(dl).to_csv(f"{OUT}/detection_units_matched_by_decile.csv", index=False)

# affine fit: BANC = floor + scale * FAFB, robust, on log residuals
def affine(x, y, s0):
    f = least_squares(lambda p: np.log(p[0] * s0 + p[1] * x) - np.log(y), [1.0, 1.0],
                      bounds=([0, 0], [np.inf, np.inf]), loss="soft_l1", f_scale=0.5)
    a, c = f.x[0] * s0, f.x[1]
    return a, c, float(np.std(np.log(y / (a + c * x))))
fits = []
for lab, x, y, s0 in [("soma DCV density (volume fraction)", m.dcv_density_score_f.values, m.dcv_density_score_b.values, 1e-3),
                      ("3D vesicles per um3 soma", m.rate3_f.values, m.rate3_b.values, 1.0),
                      ("3D vesicles per soma", m.N3_f.values.astype(float), m.N3_b.values.astype(float), 10.0)]:
    a, c, sd = affine(x, y, s0)
    rng = np.random.default_rng(1); bs = []
    for _ in range(200):
        i = rng.integers(0, len(x), len(x)); bs.append(affine(x[i], y[i], s0)[:2])
    bs = np.array(bs)
    fits.append(dict(quantity=lab, floor_a=a, scale_c=c, floor_ci_lo=np.percentile(bs[:, 0], 2.5), floor_ci_hi=np.percentile(bs[:, 0], 97.5),
                     scale_ci_lo=np.percentile(bs[:, 1], 2.5), scale_ci_hi=np.percentile(bs[:, 1], 97.5),
                     resid_log_sd=sd, n=len(x), ci_note="naive neuron bootstrap (200), ignores within-type correlation"))
fits = pd.DataFrame(fits)
a_d, c_d = fits.iloc[0].floor_a, fits.iloc[0].scale_c
fits["fafb_threshold_mapped"] = np.nan
fits.loc[0, "fafb_threshold_mapped"] = a_d + c_d * 0.00319      # FAFB DCV-rich cut 0.00319 -> BANC
fits.to_csv(f"{OUT}/detection_units_affine_fit.csv", index=False)

# log-log majors
X, Y = np.log10(m.dcv_density_score_f), np.log10(m.dcv_density_score_b)
loglog = dict(n=len(m), spearman=spearmanr(m.dcv_density_score_b, m.dcv_density_score_f)[0],
              median_ratio=m.ratio.median(), sd_log10_fafb=X.std(), sd_log10_banc=Y.std(),
              sma_slope=Y.std() / X.std(), ols_slope=np.polyfit(X, Y, 1)[0])

# detector floor on the eye-reviewed somata (independent of the match)
rb = pd.read_csv(P["rev_banc"], dtype={"nucleus_id": "string"}); rb["nucleus_id"] = idcol(rb.nucleus_id).astype("int64")
rf = pd.read_csv(P["rev_fafb"], dtype={"root_783": "string"}); rf["root_783"] = idcol(rf.root_783).astype("int64")
jb = rb.merge(bdd[["nucleus_id", "dcv_3d_count", "dcv_2d_count", "soma_vol_um3", "dcv_density_score"]], on="nucleus_id")
jf = rf.merge(fdd[["fafb_783_id", "dcv_3d_count", "dcv_2d_count", "soma_vol_um3", "dcv_density_score"]], left_on="root_783", right_on="fafb_783_id")
ev = []
for ds, j, nrev in [("BANC", jb, len(rb)), ("FAFB", jf, len(rf))]:
    j = j.assign(call=np.where(j.Yes == 1, "DCVs present (eye)", "no DCVs (eye)"), rate=j.dcv_3d_count / j.soma_vol_um3)
    for call, x in j.groupby("call"):
        ev.append(dict(dataset=ds, call=call, n=len(x), n_reviewed=nrev,
                       vesicles3d_per_soma_median=x.dcv_3d_count.median(), q25=x.dcv_3d_count.quantile(.25), q75=x.dcv_3d_count.quantile(.75),
                       vesicles3d_per_um3_median=x.rate.median(), rate_q25=x.rate.quantile(.25), rate_q75=x.rate.quantile(.75),
                       density_median=x.dcv_density_score.median(), soma_um3_median=x.soma_vol_um3.median(),
                       spearman_count_vs_somavol=spearmanr(x.dcv_3d_count, x.soma_vol_um3)[0],
                       source=P["rev_banc"] if ds == "BANC" else P["rev_fafb"]))
pd.DataFrame(ev).to_csv(f"{OUT}/detection_units_eye_review_floor.csv", index=False)

# ---- sections spanned ---------------------------------------------------------------------------
def dist(k, n, label, unit, src):
    k = np.asarray(k); n = np.asarray(n, float); tot = n.sum()
    return dict(table=label, unit=unit, source=src, n_vesicles=int(tot), n_rows=int((k * n).sum()), mean=(k * n).sum() / tot,
                pct_1=100 * n[k == 1].sum() / tot, pct_2=100 * n[k == 2].sum() / tot, pct_3=100 * n[k == 3].sum() / tot,
                pct_4plus=100 * n[k >= 4].sum() / tot, pct_6plus=100 * n[k >= 6].sum() / tot, max=int(k.max()))
D = []
s = pd.read_csv(P["banc_spans"])
D.append(dist(s.sections, s.n_vesicles, "BANC soma, canonical 888 export (Figure 2a)", "rows per (nucleus_id, group_id)", P["banc_spans"]))
for lab, key in [("BANC soma, 2026-08-05 export", "banc_vf"), ("FAFB soma, current run", "fafb_vf")]:
    v = pd.read_parquet(P[key], columns=["n_sections", "z_span"])
    for col, u in [("n_sections", "rows per vesicle"), ("z_span", "distinct sections per vesicle")]:
        vc = v[col].value_counts().sort_index(); D.append(dist(vc.index, vc.values, lab, u, P[key]))
    D[-1]["pct_rows_gt_sections"] = 100 * (v.n_sections > v.z_span).mean()
s = pd.read_csv(P["fafbcell_spans"])
D.append(dist(s.sections, s.n_vesicles, "FAFB whole cell (v2)", "distinct sections per vesicle", P["fafbcell_spans"]))
for lab, d, src in [("FAFB soma, canonical per-soma totals", fd, P["fafb_dens"]), ("BANC soma, canonical per-soma totals", bd, P["banc_dens"])]:
    D.append(dict(table=lab, unit="sum dcv_2d_count / sum dcv_3d_count", source=src, n_vesicles=int(d.dcv_3d_count.sum()),
                  n_rows=int(d.dcv_2d_count.sum()), mean=d.dcv_2d_count.sum() / d.dcv_3d_count.sum()))
pd.DataFrame(D).to_csv(f"{OUT}/detection_units_sections_spanned.csv", index=False)

# sphere geometry: a sphere of diameter D cut into slabs of thickness t is seen, in projection,
# in 1 + H/t slabs on average, where H = sqrt(D^2 - F^2) is the height over which the profile
# is at least F wide (F = smallest profile the detector keeps).
G = []
for ds, t in [("FAFB", 40.0), ("BANC", 45.0)]:
    for Dn in [56, 72, 86, 95, 100]:
        for F in [0, 40]:
            H = np.sqrt(max(Dn ** 2 - F ** 2, 0))
            G.append(dict(dataset=ds, section_nm=t, diameter_nm=Dn, min_profile_nm=F, expected_mean_sections=1 + H / t))
pd.DataFrame(G).to_csv(f"{OUT}/detection_units_sections_geometry.csv", index=False)

# profile size from the canonical tables (8 nm voxels in both, so no unit ambiguity)
size = []
for ds, d in [("FAFB", fd), ("BANC", bd)]:
    A = d.dcv_voxels.sum() * 64.0 / d.dcv_2d_count.sum()
    size.append(dict(dataset=ds, mean_profile_area_nm2=A, equiv_diam_of_mean_area_nm=2 * np.sqrt(A / np.pi),
                     dcv_voxel_nm3=float((d.dcv_vol_nm3 / d.dcv_voxels).dropna().iloc[0]),
                     source=P["fafb_dens"] if ds == "FAFB" else P["banc_dens"]))
pd.DataFrame(size).to_csv(f"{OUT}/detection_units_profile_size_canonical.csv", index=False)

# per-neuron matched table for the R panels (slim)
m[["nucleus_id_b", "fafb_783_id", "dcv_density_score_f", "dcv_density_score_b", "N3_f", "N3_b", "N2_f", "N2_b",
   "V_f", "V_b", "A_f", "A_b"]].rename(columns={"nucleus_id_b": "banc_nucleus_id"}).to_csv(
    f"{OUT}/detection_units_matched_neurons.csv.gz", index=False)

# ---- S1(f) overlay: FlyWire -> FAFB14 displacement inside each exemplar crop ----------------------
ec = pd.read_csv(P["em_coords"])
EX = {6692852: "KCg-m", 4395409: "DNp29", 5343148: "DNg80"}
from scipy.spatial import cKDTree
S = []
for nid, ct in EX.items():
    v = ec[ec.nucleus_id == nid].rename(columns={"x": "xfw", "y": "yfw", "z": "zfw"}).rename(columns={"x14": "x", "y14": "y", "z14": "z"})
    zc = (v.z / 40).round().value_counts().idxmax() * 40
    sl = v[(v.z - zc).abs() <= v.equiv_diam / 2 + 20]          # the builder's own rule (equiv_diam in px, see note)
    sl_nm = v[(v.z - zc).abs() <= v.equiv_diam * 16 / 2 + 20]  # the rule as intended (radius in nm)
    cx, cy = sl.x.median(), sl.y.median()
    inc = sl[((sl.x - cx).abs() <= 1250) & ((sl.y - cy).abs() <= 1250)]
    d = np.c_[inc.x - inc.xfw, inc.y - inc.yfw]
    if len(inc) > 2:
        dd, ii = cKDTree(np.c_[inc.xfw, inc.yfw]).query(np.c_[inc.xfw, inc.yfw], k=2)
        nn = np.linalg.norm(d - d[ii[:, 1]], axis=1); nnd = dd[:, 1]
    else:
        nn = nnd = np.array([np.nan])
    S.append(dict(cell_type=ct, nucleus_id=nid, em_section_z_nm=zc, mask_section_z_nm=float(sl.zfw.median()),
                  same_section=int(zc // 40) == int(float(sl.zfw.median()) // 40),
                  in_section_builder_rule=len(sl), in_section_intended_rule=len(sl_nm), in_crop=len(inc),
                  disp_mean_x_nm=d[:, 0].mean(), disp_mean_y_nm=d[:, 1].mean(),
                  disp_sd_x_nm=d[:, 0].std(), disp_sd_y_nm=d[:, 1].std(),
                  disp_range_x_nm=float(np.ptp(d[:, 0])), disp_range_y_nm=float(np.ptp(d[:, 1])),
                  nn_disp_diff_median_nm=float(np.nanmedian(nn)), nn_dist_median_nm=float(np.nanmedian(nnd)),
                  source=P["em_coords"]))
pd.DataFrame(S).to_csv(f"{OUT}/a9_s1_overlay_offsets.csv", index=False)

json.dump(dict(loglog={k: float(v) for k, v in loglog.items()}), open(f"{OUT}/detection_units_loglog_summary.json", "w"), indent=1)
print("matched n", len(m), "median ratio", round(m.ratio.median(), 3), "rho", round(loglog["spearman"], 3))
