#!/usr/bin/env python3
"""Does the DCV-percentile wiring preference (Figure 6a) survive stratification by cell class and by lineage?

The published matrix compares observed synapses between somatic-DCV-density brackets of BANC intrinsic neurons with an
expectation formed within neuropil (python/connectivity/dcv_percentile_connectivity.py); a degree-preserving rewiring
within neuropil gives the same answer (python/connectivity/dcv_assortativity_nulls.py, `edge_neuropil`). DCV-poor
neurons also prefer one another, which a class or lineage effect would predict. This script forms the expectation
WITHIN STRATA and sums it. No proximity, sub-neuropil or Peters-rule null is built.

Unit, neuron set and brackets are the panel's: every synapse whose source AND target are in
data/derived/dcv_appearance/banc_intrinsic_dcv_brackets.csv (the three *_intrinsic super classes; all have
flow == "intrinsic", so no efferent neuron contributes a presynapse -- asserted). The panel applies NO minimum
synapse count to a connection, and neither does this script.

Arms (stratum = what the expectation is formed within; every arm also stratifies by neuropil):
  published                    neuropil only, all synapses (reproduces the panel and `edge_neuropil`)
  super_class_pair             neuropil x (source super class, target super class)
  same_super_class             as super_class_pair, synapses between neurons of the SAME super class
  different_super_class        as super_class_pair, synapses between neurons of DIFFERENT super classes
  no_neuroendocrine_motor      published, with neurons of the motor and visceral/circulatory (neuroendocrine) super
                               classes removed. The panel's neuron set holds none, so this arm EQUALS `published`
                               (written as such, with the count removed)
  hemilineage_annotated        neuropil only, synapses whose source and target both carry a hemilineage (the
                               like-for-like reference for the next arm)
  hemilineage_pair             neuropil x (source hemilineage, target hemilineage), same synapses
  hemilineage_source / hemilineage_target   neuropil x the hemilineage of ONE side only, same synapses: far fewer and
                               larger strata than the pair arm, so less is lost to stratum size
  hemilineage_pair_with_primary  as hemilineage_pair, keeping the birth-order labels `putative_primary` and `primary`
                               as if they were lineages (sensitivity; the two arms above treat them as no lineage)
  cell_class_annotated / cell_class_pair   the same pair of arms for `cell_class` (64 classes; super class has only
                               three levels in this neuron set, so this is the finer class test)
  hemilineage_pair_labels_permuted / cell_class_pair_labels_permuted   CALIBRATION of the stratification itself: the
                               labels are permuted among the annotated neurons of each super class (20 permutations,
                               analytic expectation only), so the strata are as many and as small as the real ones
                               but carry no lineage or class. What these arms lose against `*_annotated` is the
                               cost of fine strata; what the real arm loses beyond that is lineage or class.
                               Permuted labels are scattered across neuropils, so they fill MORE strata than real
                               lineages do (see n_strata): the calibration overstates the cost, and the lineage
                               share it leaves is a lower bound.

Per arm, two expectations:
  analytic   E[i,j] = sum_s C[s,i] P[s,j] / S_s over strata s -- the panel's formula with finer strata
  edge_w / edge_wbin   degree-preserving rewiring: a connection is (neuropil, source, target) with w synapses; targets
             are permuted among connections of the same stratum and the same w (edge_w, the published main null) or
             the same ~1.5x log bin of w (edge_wbin). Every neuron keeps its in- and out-degree in every stratum.
             Ratio = observed / null mean; interval = observed / (97.5%, 2.5%) null quantiles.
Fine strata leave little to permute, which pulls any ratio towards 1 whatever the biology; the share of each corner
cell's synapses lying in classes that CAN change the matrix is written beside every ratio (`*_mixable_share`).

Synapse table. The panel's set is the GCS parquet (168,930,931 rows; 19,173,795 intrinsic synapses). Pass the
per-neuropil connection table made from it by O2 script o9_extract_intrinsic_connections.py as --conn (on O2:
$DCV_SSL_DATA1/review_2026_10_15/o9/banc_intrinsic_connections.parquet). With no --conn the
script streams the Harvard Dataverse copy (doi:10.7910/DVN/7WTH1N, 155,247,357 rows; 17.67 million intrinsic synapses),
caches the same table under data/cache/dcv_assortativity/ and WARNS that it is the other synapse set; the outputs then
carry synapse_set = "dataverse". To rerun on the panel's set from the laptop:
    scp '<cluster>:$DCV_SSL_DATA1/review_2026_10_15/o9/banc_intrinsic_connections.parquet*' data/cache/dcv_assortativity/
    python python/connectivity/dcv_assortativity_stratified.py --conn data/cache/dcv_assortativity/banc_intrinsic_connections.parquet
(the script stops if that table was built from another bracket table; rebuild it on O2 with o9_extract_intrinsic_connections.py).
On macOS prefix VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 if the shell sets them otherwise.

    python python/connectivity/dcv_assortativity_stratified.py [--conn <connections.parquet>] [--draws 1000] [--proc 8]
Writes: data/derived/connectivity/assortativity_stratified.csv          (arm x null x 64 bracket pairs)
        data/derived/connectivity/assortativity_stratified_summary.csv  (one row per arm: both corners + coverage)
With --draws < 100 (a smoke test) both go to data/cache/dcv_assortativity/ instead, with a warning.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # before numpy: fork_pool refuses multithreaded BLAS on macOS
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(_HERE)); sys.path.insert(0, _HERE)
import argparse, json, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.parquet as pq
from common.fork_safe import fork_pool
from dcv_assortativity_nulls import ORDER, NB, wbin, dense_rank, blocks, repair_autapses

REPO = os.path.dirname(os.path.dirname(_HERE))
BRACKETS = os.path.join(REPO, "data", "derived", "dcv_appearance", "banc_intrinsic_dcv_brackets.csv")
ANN = os.path.join(REPO, "data", "banc", "banc_888_annotations_cache.feather")
STORED = os.path.join(REPO, "data", "derived", "connectivity", "assortativity_matrix_nulls.csv")
CACHE = os.path.join(REPO, "data", "cache", "dcv_assortativity")
OUT_DIR = os.path.join(REPO, "data", "derived", "connectivity")
NOT_A_LINEAGE = ("putative_primary", "primary")           # birth order, not a lineage
NEUROENDOCRINE_MOTOR = ("motor", "visceral_circulatory", "neuroendocrine", "endocrine")
SEED = 20261130
N_PLACEBO = 20
G = {}


def extract_dataverse(out):
    """Stream pre, post and neuropil of the Dataverse synapse parquet; keep synapses with both partners bracketed;
    write one row per (pre, post, neuropil) with its synapse count, in the layout of o9_extract_intrinsic_connections.py."""
    from common.dataverse_rangefile import RangeFile
    br = pd.read_csv(BRACKETS, dtype=str)
    ids = pa.array(br.root_id.tolist(), type=pa.large_string())
    pf0 = pq.ParquetFile(RangeFile()); meta = pf0.metadata; n_rg = meta.num_row_groups

    def work(chunk):
        pf = pq.ParquetFile(RangeFile(), metadata=meta); res = []
        for g in chunk:
            t = pf.read_row_group(g, columns=["pre_root_id", "post_root_id", "neuropil"])
            a = pc.index_in(t["pre_root_id"].cast(pa.large_string()), value_set=ids)
            b = pc.index_in(t["post_root_id"].cast(pa.large_string()), value_set=ids)
            keep = pc.and_(pc.is_valid(a), pc.is_valid(b))
            res.append((t.num_rows, a.filter(keep).to_numpy(zero_copy_only=False).astype(np.int32),
                        b.filter(keep).to_numpy(zero_copy_only=False).astype(np.int32),
                        t["neuropil"].filter(keep).fill_null("NA").to_pylist()))
        return res
    chunks = [list(range(s, n_rg, 32)) for s in range(32)]; res = []; t0 = time.time()
    with ThreadPoolExecutor(8) as ex:
        for k, r in enumerate(ex.map(work, chunks)):
            res.extend(r); print(f"  stream chunk {k + 1}/32  {time.time() - t0:.0f}s", flush=True)
    seen = sum(r[0] for r in res)
    if seen != meta.num_rows: sys.exit(f"scanned {seen:,} of {meta.num_rows:,} rows -- refusing to write a partial table")
    d = pd.DataFrame({"pre": np.concatenate([r[1] for r in res]), "post": np.concatenate([r[2] for r in res]),
                      "npl": pd.Categorical([x for r in res for x in r[3]])})
    names = list(d.npl.cat.categories); d["npl"] = d.npl.cat.codes.astype(np.int16); kept = len(d)
    conn = d.groupby(["pre", "post", "npl"], sort=False).size().rename("w").reset_index().astype({"w": np.int32})
    assert int(conn.w.sum()) == kept
    os.makedirs(os.path.dirname(out), exist_ok=True)
    conn.to_parquet(out, index=False)
    json.dump({"syn": "doi:10.7910/DVN/7WTH1N file 13992863 banc_888_synapses_v2_enriched.parquet (Harvard Dataverse)",
               "rows_scanned": int(seen), "synapses_kept": int(kept), "connections": int(len(conn)),
               "neuropils": {i: n for i, n in enumerate(names)}, "neurons": br.root_id.tolist(),
               "brackets": br.bracket.tolist(), "order": ORDER}, open(out + ".meta.json", "w"))
    print(f"kept {kept:,} of {seen:,} synapses in {len(conn):,} connections -> {out}", flush=True)


def draw(args):
    """One rewiring of null `name`: targets permuted within class -> 8 x 8 synapse matrix."""
    name, seed = args
    g = G[name]; rng = np.random.default_rng(seed)
    newpost = g["post"][np.argsort(g["rank"] + rng.random(len(g["rank"])))]
    newpost, _ = repair_autapses(g["pre"], newpost, g["bstart"], g["blen"], rng)
    keep = g["pre"] != newpost                       # an autapse that cannot be repaired is dropped, as in the published null
    return np.bincount((g["bpre"] * NB + G["bcode"][newpost])[keep], weights=g["w"][keep], minlength=NB * NB).reshape(NB, NB)


def classes(stratum, wkey, pre, post, w, bcode):
    """Sort connections by rewiring class (stratum, weight key) and describe what the class can change."""
    _, cls = np.unique(stratum * (int(wkey.max()) + 1) + wkey, return_inverse=True)
    o = np.argsort(cls, kind="stable"); cls = cls[o]; a = pre[o].astype(np.int64); b = post[o].astype(np.int64); ww = w[o].astype(float)
    df = pd.DataFrame({"c": cls, "bp": bcode[a], "bq": bcode[b]})
    agg = df.groupby("c").agg(n=("bp", "size"), npre=("bp", "nunique"), npost=("bq", "nunique"))
    mix = ((agg.n > 1) & (agg.npre > 1) & (agg.npost > 1)).to_numpy()[cls]
    return dict(rank=dense_rank(cls), **blocks(cls), pre=a, post=b, w=ww, bpre=bcode[a].astype(np.int64), mixable=mix,
                bpost=bcode[b].astype(np.int64), n_classes=int(len(agg)))


def analytic(npl, stratum, bp, bq, w):
    """Observed 8 x 8 matrix, E[i,j] = sum_s C[s,i] P[s,j] / S_s over strata s = (neuropil, stratum), and s itself."""
    O = np.bincount(bp * NB + bq, weights=w, minlength=NB * NB).reshape(NB, NB)
    _, s = np.unique(npl * (int(stratum.max()) + 1) + stratum, return_inverse=True); K = int(s.max()) + 1
    C = np.bincount(s * NB + bp, weights=w, minlength=K * NB).reshape(K, NB)
    P = np.bincount(s * NB + bq, weights=w, minlength=K * NB).reshape(K, NB)
    return O, (C / C.sum(1, keepdims=True)).T @ P, s, K


def run_arm(name, c, stratum, bcode, n_draws, n_proc, seed0):
    """Observed matrix, analytic stratified expectation and the two rewiring nulls for one arm."""
    pre = c.pre.to_numpy(); post = c.post.to_numpy(); w = c.w.to_numpy(); npl = c.npl.to_numpy().astype(np.int64)
    bp = bcode[pre]; bq = bcode[post]
    O, E, s, K = analytic(npl, stratum, bp, bq, w)
    rows = [dict(arm=name, null="analytic", pre_bracket=ORDER[i], post_bracket=ORDER[j], observed=O[i, j], expected=E[i, j],
                 oe=O[i, j] / E[i, j] if E[i, j] > 0 else np.nan, n_null=0) for i in range(NB) for j in range(NB)]
    summ = dict(arm=name, n_synapses=int(w.sum()), n_connections=int(len(c)), n_strata=K,
                n_source_neurons=int(len(np.unique(pre))), n_target_neurons=int(len(np.unique(post))))
    for tag, i in (("top", NB - 1), ("bottom", 0)):
        m = (bp == i) & (bq == i)
        summ.update({f"{tag}_observed": O[i, i], f"{tag}_oe_analytic": O[i, i] / E[i, i] if E[i, i] > 0 else np.nan,
                     f"{tag}_n_source_neurons": int(len(np.unique(pre[m]))), f"{tag}_n_target_neurons": int(len(np.unique(post[m])))})
    for k, (null, wkey) in enumerate((("edge_w", w.astype(np.int64)), ("edge_wbin", wbin(w)))):
        g = classes(s, wkey, pre, post, w, bcode); G.clear(); G[null] = g; G["bcode"] = bcode.astype(np.int64)
        t0 = time.time()
        with fork_pool(n_proc) as pool:
            D = np.array(pool.map(draw, [(null, seed0 + 100003 * k + r) for r in range(n_draws)], chunksize=4))
        Em = D.mean(0); sd = D.std(0, ddof=1); lo, hi = np.quantile(D, [0.025, 0.975], axis=0)
        p = (1 + (np.abs(D - Em) >= np.abs(O - Em)[None] - 1e-9).sum(0)) / (len(D) + 1)
        for i in range(NB):
            for j in range(NB):
                rows.append(dict(arm=name, null=null, pre_bracket=ORDER[i], post_bracket=ORDER[j], observed=O[i, j], expected=Em[i, j],
                                 oe=O[i, j] / Em[i, j] if Em[i, j] > 0 else np.nan,
                                 oe_lo=O[i, j] / hi[i, j] if hi[i, j] > 0 else np.nan, oe_hi=O[i, j] / lo[i, j] if lo[i, j] > 0 else np.nan,
                                 null_sd=sd[i, j], p_emp=p[i, j], n_null=len(D)))
        summ[f"{null}_n_classes"] = g["n_classes"]; summ[f"{null}_mixable_share"] = float(g["w"][g["mixable"]].sum() / w.sum())
        for tag, i in (("top", NB - 1), ("bottom", 0)):
            m = (g["bpre"] == i) & (g["bpost"] == i); tot = g["w"][m].sum()
            summ.update({f"{tag}_oe_{null}": O[i, i] / Em[i, i] if Em[i, i] > 0 else np.nan,
                         f"{tag}_oe_{null}_lo": O[i, i] / hi[i, i] if hi[i, i] > 0 else np.nan,
                         f"{tag}_oe_{null}_hi": O[i, i] / lo[i, i] if lo[i, i] > 0 else np.nan,
                         f"{tag}_p_{null}": p[i, i], f"{tag}_{null}_mixable_share": float(g["w"][m & g["mixable"]].sum() / tot) if tot > 0 else np.nan})
        print(f"  {name} {null}: {n_draws} draws {time.time() - t0:.0f}s; top {summ['top_oe_' + null]:.3f} "
              f"[{summ['top_oe_' + null + '_lo']:.3f}, {summ['top_oe_' + null + '_hi']:.3f}], bottom {summ['bottom_oe_' + null]:.3f} "
              f"[{summ['bottom_oe_' + null + '_lo']:.3f}, {summ['bottom_oe_' + null + '_hi']:.3f}]", flush=True)
    return rows, summ


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--conn", default=None, help="connection table from the GCS synapse set (o9_extract_intrinsic_connections.py)")
    ap.add_argument("--draws", type=int, default=1000); ap.add_argument("--proc", type=int, default=8)
    a = ap.parse_args()
    if a.conn is None:
        conn_path = os.path.join(CACHE, "banc_intrinsic_connections_dataverse.parquet"); synapse_set = "dataverse"
        print("WARNING: no --conn given -- using the DATAVERSE synapse set (155,247,357 rows), NOT the GCS set Figure 6a "
              "is built from (168,930,931 rows). Ratios are for the Dataverse set; pass --conn <GCS connection table> for the panel's.", flush=True)
        if not os.path.exists(conn_path): extract_dataverse(conn_path)
    else:
        conn_path = a.conn; synapse_set = "gcs"
        if not os.path.exists(conn_path): sys.exit(f"--conn {conn_path} ABSENT")
    meta = json.load(open(conn_path + ".meta.json"))
    br = pd.read_csv(BRACKETS, dtype=str)
    if meta["neurons"] != br.root_id.tolist() or meta["brackets"] != br.bracket.tolist():
        sys.exit(f"{conn_path} was built from a different bracket table than {BRACKETS} -- refusing to mix vintages")
    bcode = br.bracket.map({b: i for i, b in enumerate(ORDER)}).to_numpy(); assert not np.isnan(bcode.astype(float)).any()
    bcode = bcode.astype(np.int64)
    ann = pd.read_feather(ANN, columns=["root_id", "super_class", "cell_class", "hemilineage", "flow"])
    ann["root_id"] = ann.root_id.astype(str)
    assert not ann.root_id.duplicated().any()
    nd = ann.set_index("root_id").reindex(br.root_id)
    if nd.super_class.isna().any(): sys.exit(f"{int(nd.super_class.isna().sum())} bracketed neurons are missing from {ANN}")
    n_eff = int((nd.flow == "efferent").sum())
    assert n_eff == 0, f"{n_eff} efferent neurons in the bracket table: their presynapses must be excluded (rule 17b)"

    def code(col, drop=()):
        """Integer label per neuron, -1 where the annotation is missing, empty or in `drop`."""
        v = nd[col].astype("string"); ok = v.notna() & (v.str.len() > 0) & ~v.isin(list(drop))
        out = np.full(len(v), -1, np.int64); out[ok.to_numpy()] = pd.factorize(v[ok])[0]
        return out, int(ok.sum()), int(v[ok].nunique())
    sc, _, n_sc = code("super_class"); hl, n_hl, k_hl = code("hemilineage", NOT_A_LINEAGE)
    hlp, n_hlp, k_hlp = code("hemilineage"); cc, n_cc, k_cc = code("cell_class")
    nem = nd.super_class.isin(NEUROENDOCRINE_MOTOR).to_numpy()

    c = pd.read_parquet(conn_path)
    n_aut = int((c.pre == c.post).sum()); c = c[c.pre != c.post].reset_index(drop=True)
    pre = c.pre.to_numpy(); post = c.post.to_numpy(); N = int(c.w.sum())
    print(f"{synapse_set}: {N:,} synapses in {len(c):,} connections ({n_aut} autapse connections dropped); "
          f"{len(br):,} neurons; hemilineage on {n_hl:,} ({k_hl} lineages), cell class on {n_cc:,} ({k_cc})", flush=True)

    def pair(lab): return lab[pre] * (int(lab.max()) + 2) + lab[post]
    zero = np.zeros(len(c), np.int64); both = lambda lab: (lab[pre] >= 0) & (lab[post] >= 0)
    arms = [("published", np.ones(len(c), bool), zero, "neuropil"),
            ("super_class_pair", np.ones(len(c), bool), pair(sc), "neuropil x (source super class, target super class)"),
            ("same_super_class", sc[pre] == sc[post], pair(sc), "neuropil x super class pair; same-super-class synapses only"),
            ("different_super_class", sc[pre] != sc[post], pair(sc), "neuropil x super class pair; different-super-class synapses only"),
            ("hemilineage_annotated", both(hl), zero, "neuropil; source and target both carry a hemilineage"),
            ("hemilineage_pair", both(hl), pair(hl), "neuropil x (source hemilineage, target hemilineage)"),
            ("hemilineage_source", both(hl), hl[pre], "neuropil x source hemilineage; source and target both carry a hemilineage"),
            ("hemilineage_target", both(hl), hl[post], "neuropil x target hemilineage; source and target both carry a hemilineage"),
            ("hemilineage_pair_with_primary", both(hlp), pair(hlp), "as hemilineage_pair, keeping putative_primary / primary as labels"),
            ("cell_class_annotated", both(cc), zero, "neuropil; source and target both carry a cell class"),
            ("cell_class_pair", both(cc), pair(cc), "neuropil x (source cell class, target cell class)")]
    rows, summ = [], []
    for k, (name, mask, stratum, desc) in enumerate(arms):
        r, s = run_arm(name, c[mask], stratum[mask], bcode, a.draws, a.proc, SEED + 1000003 * k)
        s.update(stratum=desc, share_of_synapses=s["n_synapses"] / N); rows += r; summ.append(s)
    # share of each corner's synapses that join two neurons carrying the SAME label
    wv = c.w.to_numpy(); bpv = bcode[pre]; bqv = bcode[post]
    for name, lab in (("hemilineage_pair", hl), ("hemilineage_pair_with_primary", hlp), ("cell_class_pair", cc), ("super_class_pair", sc)):
        s = next(x for x in summ if x["arm"] == name); m = both(lab)
        for tag, i in (("top", NB - 1), ("bottom", 0)):
            k = m & (bpv == i) & (bqv == i); tot = wv[k].sum()
            s[f"{tag}_same_label_share"] = float(wv[k & (lab[pre] == lab[post])].sum() / tot) if tot > 0 else np.nan
    # calibration: the same strata sizes with the labels permuted among annotated neurons of each super class
    rng = np.random.default_rng(SEED); nplv = c.npl.to_numpy().astype(np.int64)
    for name, lab in (("hemilineage_pair", hl), ("cell_class_pair", cc)):
        m = both(lab); top, bot = [], []
        for _ in range(N_PLACEBO):
            pl = lab.copy()
            for k in np.unique(sc):
                i = np.flatnonzero((sc == k) & (lab >= 0)); pl[i] = lab[rng.permutation(i)]
            O, E, _, K = analytic(nplv[m], pair(pl)[m], bpv[m], bqv[m], wv[m])
            top.append(O[-1, -1] / E[-1, -1] if E[-1, -1] > 0 else np.nan); bot.append(O[0, 0] / E[0, 0] if E[0, 0] > 0 else np.nan)
        real = next(x for x in summ if x["arm"] == name)
        summ.append(dict(arm=name + "_labels_permuted", n_synapses=real["n_synapses"], n_connections=real["n_connections"], n_strata=K,
                         share_of_synapses=real["share_of_synapses"], top_observed=real["top_observed"], bottom_observed=real["bottom_observed"],
                         top_oe_analytic=float(np.mean(top)), top_oe_analytic_min=float(np.min(top)), top_oe_analytic_max=float(np.max(top)),
                         bottom_oe_analytic=float(np.nanmean(bot)) if np.isfinite(bot).any() else np.nan,
                         bottom_oe_analytic_min=float(np.nanmin(bot)) if np.isfinite(bot).any() else np.nan,
                         bottom_oe_analytic_max=float(np.nanmax(bot)) if np.isfinite(bot).any() else np.nan,
                         stratum=f"calibration: {name} with labels permuted among annotated neurons within super class; "
                                 f"analytic expectation, mean and range of {N_PLACEBO} permutations (n_strata is the last one's)"))
        print(f"  {name}_labels_permuted: top {np.mean(top):.3f} [{np.min(top):.3f}, {np.max(top):.3f}]; real analytic {real['top_oe_analytic']:.3f}", flush=True)
    # neuroendocrine and motor super classes: absent from the panel's neuron set, so the arm is `published`
    keep = ~(nem[pre] | nem[post])
    if not keep.all(): sys.exit(f"{int(nem.sum())} neuroendocrine/motor neurons ARE in the bracket table: run this arm, do not copy it")
    rows += [dict(r, arm="no_neuroendocrine_motor") for r in rows if r["arm"] == "published"]
    summ.append(dict(summ[0], arm="no_neuroendocrine_motor", stratum="neuropil; neuroendocrine and motor super classes removed "
                     "(0 neurons: the neuron set holds only the three intrinsic super classes, so this row repeats `published`)"))

    res = pd.DataFrame(rows); S = pd.DataFrame(summ)
    for df in (res, S):
        df.insert(1, "synapse_set", synapse_set)
    S["n_draws"] = a.draws; S["n_neurons_bracketed"] = len(br); S["n_efferent_excluded"] = n_eff
    S["n_neuroendocrine_motor_removed"] = int(nem.sum()); S["n_autapse_connections_dropped"] = n_aut
    S["hemilineage_neurons_without_share"] = 1 - n_hl / len(br); S["hemilineage_neurons_without_share_with_primary"] = 1 - n_hlp / len(br)
    S["cell_class_neurons_without_share"] = 1 - n_cc / len(br)
    for tag, i in (("top", NB - 1), ("bottom", 0)):
        b = bcode == i
        S[f"{tag}_bracket_neurons"] = int(b.sum()); S[f"{tag}_bracket_hemilineage_share"] = float((hl[b] >= 0).mean())
        S[f"{tag}_bracket_cell_class_share"] = float((cc[b] >= 0).mean())
    # the published values, read from the stored table (GCS set), beside every arm
    ref = pd.read_csv(STORED); dg = ref[ref.pre_bracket == ref.post_bracket].set_index(["null", "pre_bracket"]).oe
    S["top_oe_published_region"] = dg[("region", ">99")]; S["bottom_oe_published_region"] = dg[("region", "<1st")]
    S["top_oe_published_edge_neuropil"] = dg[("edge_neuropil", ">99")]; S["bottom_oe_published_edge_neuropil"] = dg[("edge_neuropil", "<1st")]
    p0 = S[S.arm == "published"].iloc[0]
    dev = max(abs(p0.top_oe_analytic / p0.top_oe_published_region - 1), abs(p0.bottom_oe_analytic / p0.bottom_oe_published_region - 1))
    print(f"`published` arm vs stored region expectation: top {p0.top_oe_analytic:.3f} vs {p0.top_oe_published_region:.3f}, "
          f"bottom {p0.bottom_oe_analytic:.3f} vs {p0.bottom_oe_published_region:.3f} (max departure {dev:.1%})", flush=True)
    if synapse_set == "gcs" and dev > 0.005: sys.exit("the GCS connection table does not reproduce the stored panel expectation -- refusing to write")
    if synapse_set != "gcs" and dev > 0.02:
        print(f"WARNING: the {synapse_set} synapse set departs from the panel's corners by {dev:.1%}", flush=True)
    out_dir = OUT_DIR if a.draws >= 100 else CACHE
    if out_dir == CACHE: print(f"WARNING: {a.draws} draws < 100 -- SMOKE TEST; tables go to {CACHE}, NOT data/derived/", flush=True)
    res.to_csv(os.path.join(out_dir, "assortativity_stratified.csv"), index=False)
    S.to_csv(os.path.join(out_dir, "assortativity_stratified_summary.csv"), index=False)
    cols = ["arm", "n_synapses", "top_observed", "top_oe_analytic", "top_oe_edge_w", "top_oe_edge_w_lo", "top_oe_edge_w_hi", "top_edge_w_mixable_share",
            "bottom_observed", "bottom_oe_analytic", "bottom_oe_edge_w", "bottom_oe_edge_w_lo", "bottom_oe_edge_w_hi", "bottom_edge_w_mixable_share"]
    print(S[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
