#!/usr/bin/env python3
"""Step 4: scene assets for the cluster and whole-CNS views.

    python3 prep_scene_assets.py

Reads  fetch/cluster_gallery_neurons.csv and fetch/cluster_meshes/<root_id>.npz   (from fetch_banc.py)
Writes work/banc_cns_mesh.npz          BANC brain-and-cord surface (flybrains package, flybrains.BANC.mesh), um
       work/cluster_small/<id>.npz     each gallery neuron simplified to ~6,000 faces
       work/clusters/<C>.npz           one merged mesh per Figure 6d cluster; per-vertex flag `dnp32` marks DNp32
Safe to re-run: finished files are skipped.
"""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
F, W = os.path.join(HERE, 'fetch'), os.path.join(HERE, 'work')
DNP32 = 720575941472733451
FACES = 6000


def cns_mesh():
    """flybrains.BANC.mesh (brain + nerve cord surfaces), read straight from the flybrains package's mesh files so
    that navis (which flybrains imports, and which can clash with NumPy 2) is not needed."""
    p = os.path.join(W, 'banc_cns_mesh.npz')
    if os.path.exists(p):
        print('CNS surface: already done'); return
    import importlib.util, trimesh
    spec = importlib.util.find_spec('flybrains')
    if spec is None:
        raise SystemExit('flybrains is not installed: pip3 install flybrains')
    md = os.path.join(list(spec.submodule_search_locations)[0], 'meshes')
    m = trimesh.util.concatenate([trimesh.load_mesh(os.path.join(md, f'BANC_{k}.ply')) for k in ('brain', 'vnc')])
    np.savez(p, v=(np.asarray(m.vertices) / 1000).astype(np.float32), f=np.asarray(m.faces, np.int32))
    print('CNS surface', len(m.vertices), 'vertices')


def small(rid):
    p = os.path.join(W, 'cluster_small', f'{rid}.npz')
    if not os.path.exists(p):
        import fast_simplification as fs
        d = np.load(os.path.join(F, 'cluster_meshes', f'{rid}.npz')); v, f = d['v'].astype(np.float32), d['f'].astype(np.int64)
        if len(f) > FACES:
            v, f = fs.simplify(v, f, target_reduction=1 - FACES / len(f))
        np.savez(p, v=np.asarray(v, np.float32), f=np.asarray(f, np.int32))
    d = np.load(p); return d['v'], d['f']


def clusters():
    os.makedirs(os.path.join(W, 'cluster_small'), exist_ok=True); os.makedirs(os.path.join(W, 'clusters'), exist_ok=True)
    g = pd.read_csv(os.path.join(F, 'cluster_gallery_neurons.csv')); skipped = []
    for c, grp in g.groupby('cluster', sort=False):
        out = os.path.join(W, 'clusters', f'{c}.npz')
        if os.path.exists(out):
            skipped.append(c); continue
        V, Fs, flag, n = [], [], [], 0
        for rid in grp.root_id:
            if not os.path.exists(os.path.join(F, 'cluster_meshes', f'{rid}.npz')) and \
               not os.path.exists(os.path.join(W, 'cluster_small', f'{rid}.npz')):
                print('  missing mesh', rid, '(re-run fetch_banc.py)'); continue
            v, f = small(rid)
            V.append(v); Fs.append(f + n); flag.append(np.full(len(v), rid == DNP32)); n += len(v)
        np.savez(out, v=np.concatenate(V), f=np.concatenate(Fs).astype(np.int32), dnp32=np.concatenate(flag))
        print(c, len(grp), 'neurons,', n, 'vertices')
    if skipped: print('already done:', ' '.join(skipped))
    done = len([f for f in os.listdir(os.path.join(W, 'clusters')) if f.endswith('.npz')])
    print(f'{done} of {g.cluster.nunique()} clusters ready')


if __name__ == '__main__':
    os.makedirs(W, exist_ok=True)
    cns_mesh(); clusters()
