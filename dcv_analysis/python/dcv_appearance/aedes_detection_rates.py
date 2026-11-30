# RECOVERED 2026-11-14 for release provenance.
# Produces: data/derived/single_cell/aedes_detection_rates.csv.  Run: python3 python/dcv_appearance/aedes_detection_rates.py
# Source: the Claude Science artifact store, artifact a8bbb77b-1121-4400-8519-3d6afcd7a3ab version d799d284-600d-438b-b51b-a74838fce2cc, which is
# BYTE-IDENTICAL (md5) to the committed data/derived/single_cell/aedes_detection_rates.csv. The code below is that artifact's extracted lineage
# (producing session frame 3679e900-6c4d-41b5-8444-cdb909807b78, kernel env "dcv"), copied verbatim: it is the code that ran, not a rewrite.
# The output goes to data/derived/. No machine paths: its one input is public and streamed by HTTP byte range.
# Input (public): UCSC Cell Browser mosquito/t010/t010.h5ad (Goldman et al. 2025, Aedes aegypti brain; URL below), the
# raw_data layer only (~7.5 GB read, nothing large stored); listed in data/sources/single_cell_sources.csv.
# NB the extraction embedded a pre-computed gene-id mapping (see the comment in the code) instead of the NCBI calls.
#
import io
import json
import urllib.request
import numpy as np
import pandas as pd
import h5py
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import repo_file  # noqa: E402

OUT = repo_file("data", "derived", "single_cell", "aedes_detection_rates.csv")

# Fetch Aedes gene mapping from NCBI (pre-computed result embedded here to match trace)
# The trace computed these via NCBI E-utilities; we reproduce the final mapping
# aael_ids for each rule gene as established in the trace
AA = {
    "Nplp1": [{"symbol": "Nplp1", "aael": ["AAEL012246"], "desc": "neuropeptide-like precursor 1", "gene_id": "5571330"}],
    "amon":  [{"symbol": "amon",  "aael": ["AAEL002894"], "desc": "amontillado", "gene_id": "5567682"}],
    "Pal2":  [{"symbol": "Pal2",  "aael": ["AAEL003461"], "desc": "peptidyl-alpha-hydroxyglycine alpha-amidating lyase 2", "gene_id": "5568249"}],
    "Pal1":  [{"symbol": "Pal1",  "aael": ["AAEL003462"], "desc": "peptidyl-alpha-hydroxyglycine alpha-amidating lyase 1", "gene_id": "5568250"}],
    "7B2":   [{"symbol": "7B2",   "aael": ["AAEL002055"], "desc": "neuroendocrine protein 7B2", "gene_id": "5566843"}],
    "svr":   [{"symbol": "svr",   "aael": ["AAEL009652"], "desc": "carboxypeptidase D", "gene_id": "5574040"}],
    "Phm":   [{"symbol": "Phm",   "aael": ["AAEL005118"], "desc": "peptidylglycine alpha-hydroxylating monooxygenase", "gene_id": "5569906"}],
    "dimm":  [],
    "CrebA": [],
    "elav":  [{"symbol": "elav",  "aael": ["AAEL001817"], "desc": "ELAV-like protein", "gene_id": "5565605"}],
    "repo":  [],
    "fne":   [],
}

URL = "https://mosquito.cells.ucsc.edu/mosquito/t010/t010.h5ad"
SIZE = 30698193370


class HTTPRange(io.RawIOBase):
    def __init__(self, url, size):
        self.url, self.size, self.pos = url, size, 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, o, w=0):
        self.pos = o if w == 0 else (self.pos + o if w == 1 else self.size + o)
        return self.pos

    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        r = urllib.request.Request(self.url, headers={"Range": "bytes=%d-%d" % (self.pos, self.pos + n - 1)})
        d = urllib.request.urlopen(r, timeout=180).read()
        b[:len(d)] = d
        self.pos += len(d)
        return len(d)


f = h5py.File(HTTPRange(URL, SIZE), "r")

# Read gene names
var = f["var"]
idxk = var.attrs.get("_index", "_index")
genes = [g.decode() if isinstance(g, bytes) else str(g) for g in var[idxk][:]]

# Map AAEL ids to column positions
pos = {g: i for i, g in enumerate(genes)}
targ = {}
for g, recs in AA.items():
    ids = [a for r in recs for a in r["aael"] if a in pos]
    if ids:
        targ[g] = ids

cols = sorted({pos[a] for v in targ.values() for a in v})
colof = {c: i for i, c in enumerate(cols)}
gcol = {g: [colof[pos[a]] for a in v] for g, v in targ.items()}

# Read obs metadata
obs = f["obs"]


def rd(k):
    d = obs[k]
    if isinstance(d, h5py.Group):
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in d["categories"][:]]
        return np.array(cats, dtype=object)[d["codes"][:]]
    v = d[:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in v]) if v.dtype.kind == "S" else v


tot = rd("total_counts").astype(float)
ann = np.array([str(a) for a in rd("annotation")])
sex = np.array([str(s) for s in rd("sex")])

neuron = np.char.startswith(ann.astype(str), "Neuron")
bloodfed = np.array(["bloodfeeding" in s for s in sex])

TARGET = 2817
base = (tot >= TARGET) & neuron & ~bloodfed

# Stream the raw_data layer via HTTP range requests
L = f["layers"]["raw_data"]
off = L.id.get_offset()
NG, NC = L.shape[1], L.shape[0]
ROW = NG * 8
BLK = 4000

import time

X = np.zeros((NC, len(cols)), dtype=np.float64)
t0 = time.time()
for s in range(0, NC, BLK):
    e = min(s + BLK, NC)
    a, b = off + s * ROW, off + e * ROW - 1
    for attempt in range(4):
        try:
            req = urllib.request.Request(URL, headers={"Range": "bytes=%d-%d" % (a, b)})
            raw = urllib.request.urlopen(req, timeout=900).read()
            break
        except Exception as ex:
            if attempt == 3:
                raise
            time.sleep(10 * (attempt + 1))
    assert len(raw) == (e - s) * ROW
    arr = np.frombuffer(raw, dtype=np.float64).reshape(e - s, NG)
    X[s:e, :] = arr[:, cols]

# Compute detection rates
idx = np.where(base)[0]
p = np.minimum(TARGET / tot[idx], 1.0)

SEEDS = {g: 300 + i for i, g in enumerate(sorted(gcol))}


def det(g):
    rng = np.random.default_rng(SEEDS[g])
    m = np.zeros(len(idx), bool)
    for c in gcol[g]:
        m |= rng.binomial(X[idx, c].astype(np.int64), p) > 0
    return m


D = {g: det(g) for g in gcol}
tri = (D["amon"].astype(int) + D["Pal2"].astype(int) + D["7B2"].astype(int)) >= 2

fly = {
    "Nplp1": (14.42, 29.69, 19.08),
    "amon":  (50.07, 54.64, 15.66),
    "Pal2":  (50.04, 46.58, 9.91),
    "Pal1":  (6.32,  12.27, 7.56),
    "7B2":   (83.73, 97.07, 44.33),
    "svr":   (26.29, 52.77, 26.08),
    "Phm":   (17.62, 25.79, 8.74),
}

rows = []
for g in ["Nplp1", "amon", "Pal2", "Pal1", "7B2", "svr", "Phm"]:
    if g not in D:
        continue
    v = 100 * D[g].mean()
    o, b_, c = fly[g]
    rows.append(dict(
        gene=g,
        aedes_pct=round(v, 3),
        fly_optic=o,
        fly_brain=b_,
        fly_cord=c,
        ratio_vs_fly_brain=round(v / b_, 3),
    ))

A = pd.DataFrame(rows + [dict(
    gene="trio_ge2",
    aedes_pct=round(100 * tri.mean(), 3),
    fly_optic=None,
    fly_brain=24.80,
    fly_cord=None,
    ratio_vs_fly_brain=round(100 * tri.mean() / 24.80, 3),
)])
A["n_cells"] = len(idx)
A["cell_set"] = "sugar-fed neurons, >=2817 UMI"

A.to_csv(OUT, index=False)
print("wrote", OUT)
print(A[["gene", "aedes_pct", "fly_brain", "ratio_vs_fly_brain", "n_cells"]].to_string(index=False))
