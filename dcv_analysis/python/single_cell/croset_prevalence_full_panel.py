"""Prevalence of every curated neuropeptide precursor (plus CG14075 and jeb) at a common sequencing depth, in three atlases.

Writes:  data/derived/single_cell/croset_prevalence_full_panel.csv (160 rows at the committed vintage: adult_central_brain 52 genes,
         pupal_nerve_cord 54, pupal_optic_lobe 54); columns region, gene, n_cells, pct_common_depth, classification,
         flag_reason. Also writes the two raw-count panel parquets that python/single_cell/croset_replication.py (load_optic,
         load_cord) and python/single_cell/trio_np_conjunction.py read: <panels_dir>/optic/optic_panel_full.parquet and
         <panels_dir>/cord_panel_full.parquet (default panels_dir /tmp, the readers' default; large, never committed).
Readers: python/single_cell/trio_np_conjunction.py (canonical gene list); python/single_cell/croset_replication.py names it.
Inputs (all public atlases, located through data/private/paths.csv keys):
  adult central brain  <allen_root>/allen_percell_brain.csv.gz, its `ds_` columns (already thinned to 1,071 UMI;
                       written by R/analysis/allen_brain_peptides.R), rows depth_matched & tissue == central_brain
  pupal nerve cord     <cachero_root>/VNC.neurons.loom (Cachero et al. 2026), raw counts + nUMI
  pupal optic lobe     <singlecell_root>/GSE156455_kurmangaliyev_2020_et_al/GSE156455_{features,barcodes,matrix}_main
                       (GEO GSE156455) + kurmangaliyev_percell_np.csv.gz (barcode, class, type, nUMI; written by
                       python/single_cell/optic_lobe_np_rich.py); neurons only (class == "N")
  gene panel           data/reference/np_gene_panel.csv `gene`, then CG14075 and jeb
Method:  optic lobe and cord are binomially thinned to 1,071 UMI with croset_replication.thin() (seed 20260921; cells
         shallower than 1,071 UMI are excluded); a gene's prevalence is the percent of retained cells with >= 1 count.
         FLAG marks the genes that are not canonical neuropeptide precursors (reasons in FLAG_WHY).
Run:     python3 python/single_cell/croset_prevalence_full_panel.py [--panels-dir DIR] [--write]
         Compares each region with the committed file. The CSV is written only if it is absent, or with --write.
         A region whose inputs are missing is reported and skipped (no write without --write); with --write its
         committed rows are carried over unchanged, so an incomplete run never drops a region.
Vintage: logic from the session cells that wrote the committed file (claude-science frame e328eadc, idx 196-204,
         2026-09-21). Re-run 2026-11-19 on the laptop: adult_central_brain 52/52 genes, n = 167,343, max |diff|
         1.8e-15; pupal_nerve_cord 54/54, n = 302,765, max |diff| 2.2e-16 (float summation order); pupal_optic_lobe
         54/54, n = 162,709, max |diff| 2.2e-16, from the public GEO GSE156455 _main files plus the per-cell table
         python/single_cell/optic_lobe_np_rich.py writes from them (that run also reproduced data/derived/optic_lobe/kurmangaliyev_np_rich.csv
         byte-identically). All three regions MATCH: the producer is exact.
"""
import os, sys, gzip, argparse, subprocess, tempfile
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import REPO, dcv_path  # noqa: E402
import croset_replication as CR      # noqa: E402  (thin(): seed 20260921, target 1,071 UMI)

OUT = os.path.join(REPO, "data/derived/single_cell/croset_prevalence_full_panel.csv")
PANEL = list(pd.read_csv(os.path.join(REPO, "data/reference/np_gene_panel.csv")).gene)
GENES = PANEL + ["CG14075", "jeb"]
FLAG = {"spab", "Nplp1", "Nplp2", "Nplp3", "Nplp4", "CG14075", "jeb"}
FLAG_WHY = {"spab": "secreted signalling protein? (ASB)", "Nplp1": "secreted signalling protein? (ASB)",
            "Nplp2": "Nplp family, same doubt", "Nplp3": "Nplp family, same doubt", "Nplp4": "Nplp family, same doubt",
            "CG14075": "marmite; secreted signalling protein? (ASB)", "jeb": "Alk ligand, not a neuropeptide"}
# genes kept in each panel parquet (as the session built them; the extra markers are for croset_replication.py)
OPTIC_WANT = sorted(set(PANEL) | {"CG14075", "amon", "Pal2", "7B2", "VAChT", "VGlut", "Gad1", "repo", "nrv2", "jeb"})
CORD_WANT = sorted(set(PANEL) | {"CG14075", "amon", "Pal2", "7B2", "jeb"})
N_OPTIC_CELLS = 193727


def usable(path):
    """A real file, not a 0-byte online-only Dropbox placeholder."""
    return os.path.isfile(path) and os.path.getsize(path) > 0


def build_cord_panel():
    import h5py
    loom = os.path.join(dcv_path("cachero_root"), "VNC.neurons.loom")
    if not usable(loom):
        print("WARNING: pupal_nerve_cord skipped: no usable", loom); return None
    with h5py.File(loom, "r") as f:
        gene_col = np.array([x.decode() if isinstance(x, bytes) else x for x in f["row_attrs/Gene"][:]])
        idx = {g: int(np.where(gene_col == g)[0][0]) for g in CORD_WANT if (gene_col == g).any()}
        missing = sorted(set(CORD_WANT) - set(idx))
        if missing: print("WARNING: cord loom lacks", missing)
        order = sorted(idx.items(), key=lambda kv: kv[1])
        counts = f["matrix"][[v for _, v in order], :]
        numi = f["col_attrs/nUMI"][:].astype(float)
    cord = pd.DataFrame(counts.T.astype(np.int32), columns=[k for k, _ in order])
    cord["nUMI"] = numi
    return cord


def build_optic_panel():
    d = os.path.join(dcv_path("singlecell_root"), "GSE156455_kurmangaliyev_2020_et_al")
    feats, bcs = os.path.join(d, "GSE156455_features_main.tsv.gz"), os.path.join(d, "GSE156455_barcodes_main.tsv.gz")
    mtx, percell = os.path.join(d, "GSE156455_matrix_main.mtx.gz"), os.path.join(d, "kurmangaliyev_percell_np.csv.gz")
    absent = [p for p in (feats, bcs, mtx, percell) if not usable(p)]
    if absent:
        print("WARNING: pupal_optic_lobe skipped: no usable", absent); return None
    features = pd.read_csv(feats, sep="\t", header=None, names=["fb", "sym", "t"])
    features["row"] = np.arange(1, len(features) + 1)          # 1-based MatrixMarket row
    hit = features[features.sym.isin(OPTIC_WANT)][["row", "sym"]]
    missing = sorted(set(OPTIC_WANT) - set(hit.sym))
    if missing: print("WARNING: GSE156455 features lack", missing)
    row_to_gene = dict(zip(hit.row, hit.sym))
    rows_sorted = sorted(row_to_gene)
    col_of_row = {r: i for i, r in enumerate(rows_sorted)}
    # stream the matrix once, keeping only the panel rows (awk is ~10x faster than python here)
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as tmp:
        tmp_path = tmp.name
    rows_arg = " ".join(str(r) for r in rows_sorted)
    subprocess.run(f"gzip -dc '{mtx}' | awk -v rows='{rows_arg}' 'BEGIN{{n=split(rows,a,\" \"); for(i=1;i<=n;i++) K[a[i]]=1}} "
                   f"NR>2 {{ if ($1 in K) print $1\"\\t\"$2\"\\t\"$3 }}' > '{tmp_path}'", shell=True, check=True)
    trip = pd.read_csv(tmp_path, sep="\t", header=None, names=["g", "c", "v"])
    os.remove(tmp_path)
    M = np.zeros((N_OPTIC_CELLS, len(rows_sorted)), dtype=np.int32)
    M[trip.c.values - 1, trip.g.map(col_of_row).values] = trip.v.values
    optic = pd.DataFrame(M, columns=[row_to_gene[r] for r in rows_sorted])
    optic["barcode"] = pd.read_csv(bcs, header=None, names=["barcode"]).barcode.values
    meta = pd.read_csv(percell, usecols=["barcode", "class", "type", "nUMI"])
    optic = meta.merge(optic, on="barcode", validate="1:1")     # row order = the per-cell table's
    print("optic panel", optic.shape, "| sNPF raw detection %.4f (published 0.2725)" % (optic.sNPF > 0).mean())
    return optic


def prevalence(df, region, mask=None):
    genes = [g for g in GENES if g in df.columns]
    det, deep = CR.thin(df[genes].to_numpy(np.int64), df.nUMI.to_numpy(float))
    sel = deep if mask is None else (mask & deep)
    return pd.DataFrame(dict(region=region, gene=genes, n_cells=int(sel.sum()), pct_common_depth=100 * det[sel].mean(0)))


def allen_prevalence():
    path = os.path.join(dcv_path("allen_root"), "allen_percell_brain.csv.gz")
    if not usable(path):
        print("WARNING: adult_central_brain skipped: no usable", path); return None
    A = pd.read_csv(path, usecols=lambda c: c in ("nUMI", "tissue", "depth_matched") or c.startswith("ds_"))
    A = A[(A.depth_matched) & (A.tissue == "central_brain")]
    ds_col = {c[3:]: c for c in A.columns if c.startswith("ds_")}
    genes = [g for g in GENES if g in ds_col]
    return pd.DataFrame(dict(region="adult_central_brain", gene=genes, n_cells=len(A),
                             pct_common_depth=100 * A[[ds_col[g] for g in genes]].to_numpy(bool).mean(0)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panels-dir", default="/tmp")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()

    parts = []
    optic = build_optic_panel()
    if optic is not None:
        os.makedirs(os.path.join(a.panels_dir, "optic"), exist_ok=True)
        optic.to_parquet(os.path.join(a.panels_dir, "optic", "optic_panel_full.parquet"))
        parts.append(prevalence(optic, "pupal_optic_lobe", (optic["class"] == "N").to_numpy()))
    cord = build_cord_panel()
    if cord is not None:
        os.makedirs(a.panels_dir, exist_ok=True)
        cord.to_parquet(os.path.join(a.panels_dir, "cord_panel_full.parquet"))
        parts.append(prevalence(cord, "pupal_nerve_cord"))
    allen = allen_prevalence()
    if allen is not None:
        parts.append(allen)
    new = pd.concat(parts, ignore_index=True)
    new["classification"] = np.where(new.gene.isin(FLAG), "not a canonical neuropeptide", "canonical precursor")
    new["flag_reason"] = new.gene.map(FLAG_WHY).fillna("")

    all_regions = {"pupal_optic_lobe", "pupal_nerve_cord", "adult_central_brain"}
    complete = set(new.region) == all_regions
    if os.path.exists(OUT):
        old = pd.read_csv(OUT, keep_default_na=False)
        identical = complete
        for region in ["pupal_optic_lobe", "pupal_nerve_cord", "adult_central_brain"]:
            o, n = old[old.region == region], new[new.region == region]
            if len(n) == 0:
                print(f"{region}: NOT RE-RUN (inputs missing) -- committed {len(o)} genes, n_cells {o.n_cells.iloc[0]}")
                continue
            m = o.merge(n, on="gene", how="outer", suffixes=("_c", "_r"), indicator=True)
            both = m[m._merge == "both"]
            maxdiff = float(np.abs(both.pct_common_depth_c - both.pct_common_depth_r).max())
            same = ((m._merge == "both").all() and o.gene.tolist() == n.gene.tolist()
                    and (both.n_cells_c == both.n_cells_r).all() and maxdiff < 1e-9
                    and (both.classification_c == both.classification_r).all())
            identical &= bool(same)
            print(f"{region}: genes committed {len(o)} rebuilt {len(n)}; only-one-side {m[m._merge != 'both'].gene.tolist()}; "
                  f"n_cells committed {o.n_cells.iloc[0]} rebuilt {n.n_cells.iloc[0]}; max |diff| pct {maxdiff:.2g}; "
                  f"{'MATCH' if same else 'DIFFERS'}")
        print("all three regions re-run and matching (to 1e-9):", identical)
        if a.write:
            # Never drop a region that was not re-run: carry its committed rows over, in the committed order
            # (review 2026-11-19; on the laptop the optic inputs are placeholders, so --write would lose 54 rows).
            missing = [r for r in old.region.unique() if r not in set(new.region)]
            if missing:
                print("WARNING: --write on an incomplete run: committed rows carried over for", missing)
                new = pd.concat([new, old[old.region.isin(missing)]], ignore_index=True)
            order = {r: i for i, r in enumerate(old.region.unique())}
            new = new.sort_values("region", key=lambda x: x.map(order), kind="stable")
            assert len(new) >= len(old), (len(new), len(old))
            new.to_csv(OUT, index=False); print("overwrote", OUT)
        else:
            print("not written (pass --write to overwrite the committed file)")
    elif complete:
        new.to_csv(OUT, index=False); print("wrote", OUT)
    else:
        print("WARNING: not written: regions missing", sorted(all_regions - set(new.region)))


if __name__ == "__main__":
    main()
