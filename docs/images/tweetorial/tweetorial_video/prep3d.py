#!/usr/bin/env python3
"""Step 3: DNp32 assets for the 3D reconstruction.

    python3 prep3d.py

Reads  fetch/meshes/ (DNp32 and DNge075 meshes), fetch/sites.json, fetch/<stack>/meta.json, data/dnp32_banc_dcv_slim.parquet
Writes work/dnp32_dec.npz      DNp32 mesh simplified to <= 800k faces
       work/partner_dec.npz    DNge075 mesh
       work/dnp32_geo.npy      path distance (um) along the mesh surface from the soma to every vertex (drives the growth)
       work/dcv_pts.npz        DNp32 DCV centres (um) with the path distance of their nearest vertex (drives DCV appearance)
       work/dcv_2d.parquet     DCV rows for the fetched EM sections and the sections just above and below (2D overlays)
"""
import os, json, glob
import numpy as np, pandas as pd, fast_simplification as fs
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra, connected_components
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); os.makedirs('work', exist_ok=True)
DN, PARTNER = 720575941472733451, 720575941537495322

d = np.load(f'fetch/meshes/dnp32_{DN}.npz'); v, f = d['v'].astype(np.float32), d['f'].astype(np.int64)
if len(f) > 800000: v, f = fs.simplify(v, f, target_reduction=1 - 800000 / len(f))
np.savez('work/dnp32_dec.npz', v=v.astype(np.float32), f=f.astype(np.int32)); print('DNp32 mesh', len(v), 'vertices', len(f), 'faces')
p = np.load(f'fetch/meshes/partner_{PARTNER}.npz'); np.savez('work/partner_dec.npz', v=p['v'], f=p['f'])

# surface graph; join stray mesh pieces to the main piece at their closest vertex
v = v.astype(np.float64); e = np.vstack([f[:, [0, 1]], f[:, [1, 2]], f[:, [0, 2]]]); e = np.unique(np.sort(e, 1), axis=0)
w = np.linalg.norm(v[e[:, 0]] - v[e[:, 1]], axis=1); n = len(v); G = coo_matrix((w, (e[:, 0], e[:, 1])), shape=(n, n)).tocsr()
nc, lab = connected_components(G, directed=False); sizes = np.bincount(lab); main = sizes.argmax(); print('mesh pieces', nc)
midx = np.nonzero(lab == main)[0]; tree = cKDTree(v[midx]); ex = []
for c in np.argsort(-sizes):
    if c == main: continue
    idx = np.nonzero(lab == c)[0]; dd, j = tree.query(v[idx]); k = dd.argmin(); ex.append((idx[k], midx[j[k]], max(dd[k], 0.01)))
if ex:
    ex = np.array(ex); G = G + coo_matrix((ex[:, 2], (ex[:, 0].astype(int), ex[:, 1].astype(int))), shape=(n, n)).tocsr()
soma = np.array(json.load(open('fetch/sites.json'))['soma']) / 1000
s0 = np.linalg.norm(v - soma, axis=1).argmin(); dist = dijkstra(G, directed=False, indices=s0)
print('longest path from soma (um)', round(float(dist.max()))); np.save('work/dnp32_geo.npy', dist.astype(np.float32))

dc = pd.read_parquet('data/dnp32_banc_dcv_slim.parquet'); dc = dc[dc.root_id == DN]
rep = dc[dc.is_rep & ~dc.low_purity]
P = rep[['global_x_nm', 'global_y_nm', 'global_z_nm']].to_numpy(np.float32) / 1000
dd, j = cKDTree(v).query(P); print('DCV to mesh distance (um): median', round(float(np.median(dd)), 2))
np.savez('work/dcv_pts.npz', p=P, geo=dist[j].astype(np.float32))

zs = set()
for m in glob.glob('fetch/*/meta.json'): zs |= {z + k for z in json.load(open(m))['z'] for k in (-1, 0, 1)}   # +-1: dashed outlines
zi = np.round(dc.global_z_nm / 45).astype(int)
dc[zi.isin(zs)].to_parquet('work/dcv_2d.parquet'); print('2D DCV rows', int(zi.isin(zs).sum()))
