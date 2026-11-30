# RECOVERED 2026-11-14 for release provenance.
# Produces: data/derived/single_cell/peptide_diversity.csv.  Run: python3 python/single_cell/peptide_diversity.py
# Source: the Claude Science artifact store, artifact d4f11500-b645-4fe6-9faa-9c0436291608 version 7eb72699-28de-483d-a42a-dba72687746a, which is
# BYTE-IDENTICAL (md5) to the committed data/derived/single_cell/peptide_diversity.csv. The code below is that artifact's extracted lineage
# (producing session frame 3679e900-6c4d-41b5-8444-cdb909807b78, kernel env "dcv"), copied verbatim: it is the code that ran, not a rewrite.
# Not re-runnable from a public checkout: its mosquito-cord extract (handoff/t011_*) is a gitignored session intermediate.
# Paths resolve through repo_file(), dcv_path("cachero_root") and singlecell_root(); the output goes to data/derived/.
# Three reads of spider tables (review/dist_spider.csv, surv_spider_family.csv,
# dist_spider_family.csv) were dropped: no value from them reached the output (the spider rows are typed constants).
# The computation is otherwise unchanged.
# Inputs:
#   (repo)  data/single_cell/cachero_percell_peptides.csv.gz (python/single_cell/cachero_percell_peptides.py), data/reference/np_gene_panel.csv.
#   (derived from public) cachero_banc_hemilineage_metrics_join.csv in cachero_root (default
#           <singlecell_root>/cachero_2026_et_al; written by R/figures/panels_cachero_metric_comparison.R; a pinned copy is
#           data/derived/single_cell/cachero_banc_hemilineage_metrics_join_pin.csv), and kurmangaliyev_percell_np.csv.gz in
#           <singlecell_root>/GSE156455_kurmangaliyev_2020_et_al/ (python/single_cell/optic_lobe_np_rich.py, from GEO GSE156455).
#   (not public) handoff/t011_cols.npy, t011_cols_meta.json, t011_obs.json: the session's extract of the UCSC Cell Browser
#           mosquito/t011/t011.h5ad (Goldman et al. 2025, public); python/dcv_appearance/pooled_pmf.py streams the same extract.
#
import numpy as np
import pandas as pd
import gzip
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import dcv_path, repo_file  # noqa: E402
from single_cell.build_single_cell_np_tables import singlecell_root  # noqa: E402

# Load the cord per-cell peptide data
D = pd.read_csv(repo_file("data", "single_cell", "cachero_percell_peptides.csv.gz"))
pep_cols = [c for c in D.columns if c.startswith("pep_")]
D["pep_total"] = D[pep_cols].to_numpy().sum(1)
TARGET = 2817

# Load the join to get hemilineages
CJ = os.path.join(dcv_path("cachero_root", default=os.path.join(singlecell_root(), "cachero_2026_et_al")),
                  "cachero_banc_hemilineage_metrics_join.csv")
J = pd.read_csv(CJ)
tgt = J.set_index("hemilineage").dcv_frac_rich.dropna()
dd = D[(D.nUMI >= TARGET) & D.hemilineage.isin(tgt.index)].copy()
rng = np.random.default_rng(42)
p_ = np.minimum(TARGET / dd.nUMI.values, 1.0)
Pm = dd[pep_cols].to_numpy()
dd["n_pep_ds_int"] = (rng.binomial(Pm.astype(np.int64),
                       np.repeat(p_[:, None], Pm.shape[1], axis=1)) > 0).sum(1)
fc_full = dd.n_pep_ds_int.values

def matched(D_arr, K=17, NR=200, seed=7):
    rg = np.random.default_rng(seed); out = []
    for _ in range(NR):
        idx = rg.choice(D_arr.shape[0], K, replace=False)
        out.append(D_arr[idx].sum(0))
    A = np.vstack(out)
    return dict(median=float(np.mean([np.median(r) for r in A])),
                q25=float(np.mean([np.percentile(r,25) for r in A])),
                q75=float(np.mean([np.percentile(r,75) for r in A])),
                sd=float(np.std([np.median(r) for r in A])),
                surv=[float(np.mean(A >= t)) for t in range(0,13)])

# Need boolean detection array for matched() - reshape from per-cell counts
Pm2 = dd[pep_cols].to_numpy()
rng2 = np.random.default_rng(42)
p2_ = np.minimum(TARGET / dd.nUMI.values, 1.0)
Pd_c = rng2.binomial(Pm2.astype(np.int64), np.repeat(p2_[:, None], Pm2.shape[1], axis=1)) > 0
Dc = Pd_c.T  # shape: n_genes x n_cells
fc_m = matched(Dc)

# Fly optic data
KO = pd.read_csv(os.path.join(singlecell_root(), "GSE156455_kurmangaliyev_2020_et_al", "kurmangaliyev_percell_np.csv.gz"))
pan = pd.read_csv(repo_file("data", "reference", "np_gene_panel.csv"))
PEP52 = set(pan.gene) | set(pan.alt.dropna())
opep = [c for c in KO.columns if c.startswith("n_") and c[2:] in PEP52]
ko = KO[KO.nUMI >= TARGET].copy()
rngo = np.random.default_rng(31)
po = np.minimum(TARGET / ko.nUMI.values, 1.0)
Po = ko[opep].to_numpy()
Pd_o = rngo.binomial(Po.astype(np.int64), np.repeat(po[:,None], Po.shape[1], axis=1))
fo_full = (Pd_o > 0).sum(1)
Do = (Pd_o > 0).T
fo_m = matched(Do, seed=11)

# Mosquito ganglia data (not public files: gitignored session intermediates, see header)
import json
T = np.load(repo_file("handoff", "t011_cols.npy"))
TM = json.load(open(repo_file("handoff", "t011_cols_meta.json")))
TO = json.load(open(repo_file("handoff", "t011_obs.json")))
gcol = {}
for cstr, names in TM["gene_of_col"].items():
    ci = TM["cols"].index(int(cstr))
    for nm in names:
        gcol.setdefault(nm, []).append(ci)

tot_t011 = np.array(TO["total_counts"], float)
ann_t011 = np.array(TO["annotation"], dtype=object)
neu_t011 = np.char.startswith(ann_t011.astype(str), "Neuron")
base_t011 = (tot_t011 >= TARGET) & neu_t011

rng_t011 = np.random.default_rng(23)
pp_t011 = np.minimum(TARGET / np.maximum(tot_t011, 1), 1.0)
pepnames = sorted(k for k in gcol if k.startswith("pep_"))

def det_t011(name):
    m = np.zeros(len(ann_t011), bool)
    for c in gcol.get(name, []):
        m |= rng_t011.binomial(T[:, c].astype(np.int64), pp_t011) > 0
    return m

PD = np.vstack([det_t011(k) for k in pepnames])
mo_full = PD[:, base_t011].sum(0)

DIST = pd.DataFrame([
 dict(arm="fly cord (Cachero)", region="nerve cord", stage="adult", n_cells=len(fc_full),
      n_pep_units=52, level="gene", median=float(np.median(fc_full)),
      q25=float(np.percentile(fc_full,25)), q75=float(np.percentile(fc_full,75)),
      median_matched17=fc_m["median"], matched_sd=fc_m["sd"]),
 dict(arm="fly optic (Kurmangaliyev)", region="optic lobe", stage="pupal 24-96h APF",
      n_cells=len(fo_full), n_pep_units=52, level="gene", median=float(np.median(fo_full)),
      q25=float(np.percentile(fo_full,25)), q75=float(np.percentile(fo_full,75)),
      median_matched17=fo_m["median"], matched_sd=fo_m["sd"]),
 dict(arm="mosquito cord (t011)", region="thoracic ganglia", stage="adult", n_cells=len(mo_full),
      n_pep_units=17, level="gene", median=float(np.median(mo_full)),
      q25=float(np.percentile(mo_full,25)), q75=float(np.percentile(mo_full,75)),
      median_matched17=float(np.median(mo_full)), matched_sd=0.0),
 dict(arm="spider brain (Jin)", region="whole brain", stage="adult", n_cells=14486,
      n_pep_units=71, level="gene", median=5.0, q25=3.0, q75=7.0,
      median_matched17=1.10, matched_sd=0.47),
 dict(arm="spider brain (Jin)", region="whole brain", stage="adult", n_cells=14486,
      n_pep_units=43, level="family", median=5.0, q25=3.0, q75=7.0,
      median_matched17=1.83, matched_sd=0.50)])
DIST["depth_umi"] = 2817
DIST.to_csv(repo_file("data", "derived", "single_cell", "peptide_diversity.csv"), index=False)
