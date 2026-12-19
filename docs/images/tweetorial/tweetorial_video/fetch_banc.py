#!/usr/bin/env python3
"""Step 1: one-time fetch for the DNp32 DCV video (BANC):

    cd tweetorial_video
    pip3 install cloud-volume caveclient fast-simplification pandas pyarrow scipy pillow
    python3 fetch_banc.py            # safe to re-run: finished pieces are skipped

Writes to ./fetch/ (~1 GB). Steps, each reported as it goes:
  1. BANC 888 meta (public) and DNp32's synapses (local copy if you have one, else the public file, else CAVE).
  2. Top partners of DNp32 (720575941472733451, the BANC DNp32 with more DCVs); is PLP095 still the top downstream?
  3. Meshes: DNp32 + top partners (fine), and one neuron per cell type per side for all 35 Figure 6d clusters
     (2,779 neurons, coarse; parallel, ~20-60 min). Needs your BANC CAVE token in ~/.cloudvolume/secrets/.
  4. BANC EM (first public source that answers): soma stack, DCV-dense sites, DNp32 -> partner synapse sites,
     one wide section at the soma.
Anything that failed is listed at the end; re-run to retry.
"""
import io, json, os, sys, time, urllib.request, traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np, pandas as pd, pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'fetch'); os.makedirs(OUT, exist_ok=True)
DNP32 = 720575941472733451
VER = 888
PUB = 'https://storage.googleapis.com/lee-lab_brain-and-nerve-cord-fly-connectome/compiled_data/banc_888/'
META_URL = PUB + 'banc_888_meta.feather'
SYN_URLS = [PUB + 'banc_888_synapses_v2_enriched.parquet', PUB + 'banc_888_synapses_v3_enriched.parquet',
            'https://dataverse.harvard.edu/api/access/datafile/13992860']          # v3 on Dataverse
SEG = 'graphene://https://data.proofreading.zetta.ai/segmentation/table/wclee_fly_cns_001'
EM_SOURCES = ['precomputed://gs://zetta_lee_fly_cns_001_alignment/aligned/v0',
              'precomputed://gs://seunglab_lee_fly_cns_001_alignment/aligned/v0',
              'precomputed://gs://lee-lab_brain-and-nerve-cord-fly-connectome/volumes/em',
              'precomputed://gs://zetta_lee_fly_cns_001_alignment_temp/aligned/v1']
DATA = os.path.join(HERE, 'data')
FAILED = []


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


# ------------------------------------------------------------------ ranged HTTPS file (no gcsfs needed)
class HttpRangeFile(io.RawIOBase):
    BLOCK = 8 * 2**20

    def __init__(self, url):
        self.url, self.pos, self.cache = url, 0, {}
        req = urllib.request.Request(url, headers={'Range': 'bytes=0-0'})
        r = urllib.request.urlopen(req, timeout=60)
        cr = r.headers.get('Content-Range')
        self.size = int(cr.split('/')[-1]) if cr else int(r.headers['Content-Length'])
        self.url = r.geturl() if 'dataverse' in url else url     # follow Dataverse's redirect once

    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def _block(self, b):
        if b not in self.cache:
            lo, hi = b * self.BLOCK, min(self.size, (b + 1) * self.BLOCK) - 1
            for attempt in range(5):
                try:
                    req = urllib.request.Request(self.url, headers={'Range': f'bytes={lo}-{hi}'})
                    self.cache[b] = urllib.request.urlopen(req, timeout=120).read(); break
                except Exception as ex:
                    if attempt == 4: raise
                    log(f'  retry block {b}: {ex}'); time.sleep(3 * (attempt + 1))
            if len(self.cache) > 48:
                self.cache.pop(next(iter(self.cache)))
        return self.cache[b]

    def read(self, n=-1):
        if n is None or n < 0: n = self.size - self.pos
        n = max(0, min(n, self.size - self.pos)); out = bytearray()
        while n > 0:
            b, o = divmod(self.pos, self.BLOCK)
            chunk = self._block(b)[o:o + n]
            out += chunk; self.pos += len(chunk); n -= len(chunk)
        return bytes(out)

    def readinto(self, buf):
        d = self.read(len(buf)); buf[:len(d)] = d; return len(d)


# ------------------------------------------------------------------ 1. meta + synapses
def get_meta():
    p = os.path.join(OUT, 'banc_888_meta.feather')
    if not os.path.exists(p):
        log('downloading BANC meta'); urllib.request.urlretrieve(META_URL, p)
    return pd.read_feather(p)


def _local_synapse_files():
    roots = []
    for repo in ['dcv', 'drosophila_dense_core_vesicles/dcv_analysis']:
        cfg = os.path.join(HERE, '..', repo, 'data', 'private', 'paths.csv')
        if os.path.exists(cfg):
            for row in pd.read_csv(cfg, comment='#').itertuples():
                if str(row.key).strip() == 'data_root':
                    roots.append(str(row.path).strip())
        roots.append(os.path.join(HERE, '..', repo, 'data'))
    out = []
    for r in roots:
        for sub in ['banc', 'banc/banc_888', 'banc_888', '']:
            for nm in ['banc_888_synapses_v3_enriched.parquet', 'banc_888_synapses_v2_enriched.parquet']:
                p = os.path.join(r, sub, nm)
                if os.path.exists(p): out.append(p)
    return out


def _scan(fobj, label):
    f = pq.ParquetFile(fobj); names = f.schema_arrow.names
    log(f'  {label}: {f.metadata.num_row_groups} row groups; columns {names[:30]}')
    pre = next(c for c in names if c.lower() in ('pre', 'pre_id', 'pre_root_id', 'pre_pt_root_id', 'pre_root'))
    post = next(c for c in names if c.lower() in ('post', 'post_id', 'post_root_id', 'post_pt_root_id', 'post_root'))
    keep = []
    for i in range(f.metadata.num_row_groups):
        ids = f.read_row_group(i, columns=[pre, post]).to_pandas()
        m = (ids[pre].astype('uint64') == DNP32) | (ids[post].astype('uint64') == DNP32)
        if m.any():
            keep.append(f.read_row_group(i).to_pandas()[m.values])
        if i % 50 == 0:
            log(f'    row group {i}/{f.metadata.num_row_groups}, kept {sum(len(k) for k in keep)}')
    s = pd.concat(keep, ignore_index=True) if keep else pd.DataFrame()
    return s.rename(columns={pre: 'pre', post: 'post'})


def _cave():
    from caveclient import CAVEclient
    c = CAVEclient('brain_and_nerve_cord')
    vers = c.materialize.get_versions(); v = VER if VER in vers else None
    t = c.materialize.synapse_table
    log(f'  CAVE brain_and_nerve_cord: synapse table {t}, version {v} (available {vers[-5:]})')
    kw = dict(desired_resolution=[1, 1, 1], split_positions=True)
    if v: kw['materialization_version'] = v
    s = pd.concat([c.materialize.synapse_query(pre_ids=[DNP32], **kw), c.materialize.synapse_query(post_ids=[DNP32], **kw)])
    return s.rename(columns={'pre_pt_root_id': 'pre', 'post_pt_root_id': 'post', 'pre_pt_position_x': 'x',
                             'pre_pt_position_y': 'y', 'pre_pt_position_z': 'z'})


def get_synapses():
    p = os.path.join(OUT, 'dnp32_banc_synapses.parquet')
    if os.path.exists(p):
        return pd.read_parquet(p)
    s = None
    for lf in _local_synapse_files():
        try:
            log('synapses: local', lf); s = _scan(open(lf, 'rb'), lf); break
        except Exception as ex:
            log('  failed:', ex)
    if s is None or len(s) < 200:
        for u in SYN_URLS:
            try:
                log('synapses: ranged read', u); s = _scan(HttpRangeFile(u), u)
                if len(s) >= 200: break
            except Exception as ex:
                log('  failed:', type(ex).__name__, str(ex)[:150])
    if s is None or len(s) < 200:
        try:
            log('synapses: CAVE'); s = _cave()
        except Exception as ex:
            log('  CAVE failed:', type(ex).__name__, str(ex)[:200])
    if s is None or len(s) == 0:
        raise SystemExit('No BANC synapse source answered; paste this output to Claude.')
    s['pre'] = s.pre.astype('uint64'); s['post'] = s.post.astype('uint64')
    s.to_parquet(p); log(f'synapses: {(s.pre == DNP32).sum()} out, {(s.post == DNP32).sum()} in; columns {list(s.columns)}')
    return s


def syn_xyz_nm(s):
    for c in [('x', 'y', 'z'), ('pre_x', 'pre_y', 'pre_z'), ('pre_pt_position_x', 'pre_pt_position_y', 'pre_pt_position_z'),
              ('connector_x', 'connector_y', 'connector_z')]:
        if all(k in s.columns for k in c):
            xyz = s[list(c)].to_numpy(float)
            if np.nanmedian(xyz[:, 2]) < 15000: xyz = xyz * np.array([4, 4, 45.0])      # BANC voxels
            return xyz
    raise SystemExit(f'no coordinate columns in synapses: {list(s.columns)}')


# ------------------------------------------------------------------ meshes
import threading
_TL = threading.local()


_SEG_URL = {}


def seg_url():
    """Find a BANC segmentation address this machine's cloud-volume accepts: CAVE's own, then known variants."""
    if 'u' in _SEG_URL:
        return _SEG_URL['u']
    from cloudvolume import CloudVolume
    cands = []
    try:
        from caveclient import CAVEclient
        src = CAVEclient('brain_and_nerve_cord').info.segmentation_source()
        log('  CAVE segmentation source:', src); cands += [src, src.replace('middleauth+', '')]
    except Exception as ex:
        log('  CAVE info lookup failed:', type(ex).__name__, str(ex)[:150])
    cands += ['graphene://middleauth+https://data.proofreading.zetta.ai/segmentation/table/wclee_fly_cns_001',
              'graphene://https://data.proofreading.zetta.ai/segmentation/api/v1/table/wclee_fly_cns_001',
              'graphene://middleauth+https://data.proofreading.zetta.ai/segmentation/api/v1/table/wclee_fly_cns_001',
              SEG]
    for u in dict.fromkeys(cands):
        try:
            cv = CloudVolume(u, use_https=True, progress=False)
            m = cv.mesh.get(DNP32); m = m[DNP32] if isinstance(m, dict) else m
            log(f'  segmentation OK: {u} (DNp32 mesh {len(m.vertices)} vertices)')
            _SEG_URL['u'] = u; return u
        except Exception as ex:
            log(f'  {u}: {type(ex).__name__}: {str(ex)[:160]}')
    raise SystemExit('No BANC segmentation address worked. Try: pip3 install -U cloud-volume caveclient, then re-run; '
                     'paste the lines above to Claude if it still fails.')


def seg():
    """One CloudVolume per worker thread."""
    if not hasattr(_TL, 'cv'):
        from cloudvolume import CloudVolume
        _TL.cv = CloudVolume(seg_url(), use_https=True, progress=False)
    return _TL.cv


def get_mesh(rid, path, faces):
    if os.path.exists(path):
        return 'skip'
    import fast_simplification as fs
    for attempt in range(3):
        try:
            m = seg().mesh.get(int(rid)); m = m[int(rid)] if isinstance(m, dict) else m
            v = np.asarray(m.vertices, np.float32); f = np.asarray(m.faces, np.int64).reshape(-1, 3)
            if len(f) > faces:
                v, f = fs.simplify(v, f, target_reduction=1 - faces / len(f))
            np.savez_compressed(path, v=(v / 1000).astype(np.float32), f=f.astype(np.int32))   # um
            return 'ok'
        except Exception as ex:
            err = ex; time.sleep(2 * (attempt + 1))
    FAILED.append((rid, str(err)[:120]))
    if len(FAILED) <= 3:
        log(f'  mesh {rid} failed: {type(err).__name__}: {str(err)[:300]}')
    if len(FAILED) >= 25 and len(FAILED) == len(FAILED):
        pass
    return f'FAILED {err}'


# ------------------------------------------------------------------ EM
def em_source():
    from cloudvolume import CloudVolume
    p = os.path.join(OUT, 'em_source.json')
    if os.path.exists(p):
        return json.load(open(p))
    n = pd.read_csv(os.path.join(DATA, 'dnp32_banc_nuclei.csv')); c = n[n.pt_root_id == DNP32].iloc[0]
    for src in EM_SOURCES:
        try:
            cv = CloudVolume(src, use_https=True, fill_missing=True, progress=False)
            for mip in range(len(cv.scales)):
                r = np.array(cv.scales[mip]['resolution'], float)
                if abs(r[0] - 8) < 0.6:
                    cv.mip = mip
                    x, y, z = int(c.x_nm / r[0]), int(c.y_nm / r[1]), int(c.z_nm / r[2])
                    a = np.asarray(cv[x - 128:x + 128, y - 128:y + 128, z:z + 1])
                    log(f'  EM {src} mip {mip} res {r.tolist()}: mean {a.mean():.1f}')
                    if a.mean() > 5:
                        info = dict(src=src, mip8=mip, res8=r.tolist(),
                                    mip64=min(range(len(cv.scales)), key=lambda k: abs(cv.scales[k]['resolution'][0] - 64)))
                        json.dump(info, open(p, 'w')); return info
        except Exception as ex:
            log(f'  EM {src}: {type(ex).__name__} {str(ex)[:120]}')
    raise SystemExit('No BANC EM source answered; paste this output to Claude.')


def fetch_stack(name, centre_nm, half_xy_nm, half_z, zstep, mip_key='mip8'):
    from cloudvolume import CloudVolume
    from PIL import Image
    info = em_source(); d = os.path.join(OUT, name); os.makedirs(d, exist_ok=True)
    cv = CloudVolume(info['src'], mip=info[mip_key], use_https=True, fill_missing=True, progress=False)
    r = np.array(cv.resolution, float); zc = int(round(centre_nm[2] / r[2]))
    zs = list(range(zc - half_z, zc + half_z + 1, zstep))
    json.dump(dict(name=name, centre_nm=list(map(float, centre_nm)), half_xy_nm=float(half_xy_nm), em_res=r.tolist(), z=zs),
              open(os.path.join(d, 'meta.json'), 'w'), indent=1)
    x0, y0 = int((centre_nm[0] - half_xy_nm) / r[0]), int((centre_nm[1] - half_xy_nm) / r[1]); w = int(2 * half_xy_nm / r[0])
    for z in zs:
        pe = os.path.join(d, f'em_{z}.jpg')
        if os.path.exists(pe): continue
        img = np.squeeze(np.asarray(cv[x0:x0 + w, y0:y0 + w, z:z + 1])).T
        Image.fromarray(img.astype(np.uint8)).save(pe, quality=93)
    log(f'  stack {name}: {len(zs)} sections at {r.tolist()} nm')


def pick_sites(xyz, w, n, sep_um, excl=None, excl_r=0):
    out = []
    for i in np.argsort(-w):
        p = xyz[i]
        if excl is not None and np.linalg.norm(p - excl) < excl_r: continue
        if all(np.linalg.norm(p - q) > sep_um * 1000 for q in out): out.append(p)
        if len(out) == n: break
    return out


# DNp32's DCV detections (27 MB) live in the paper's Harvard Dataverse deposit, not in git:
# doi:10.7910/DVN/AJTJKJ, preprint_announcement_video/dnp32_banc_dcv_slim.parquet
DCV_FILE = os.path.join(DATA, 'dnp32_banc_dcv_slim.parquet')
DCV_URL = 'https://dataverse.harvard.edu/api/access/datafile/14567040'
DCV_MD5 = 'fa3d320c3edbbd763f7284f50e996146'


def get_dcv_file():
    if os.path.exists(DCV_FILE): return
    import hashlib
    log('downloading', DCV_URL, '->', DCV_FILE)
    tmp = DCV_FILE + '.part'
    urllib.request.urlretrieve(DCV_URL, tmp)
    md5 = hashlib.md5(open(tmp, 'rb').read()).hexdigest()
    if md5 != DCV_MD5: sys.exit(f'{tmp}: md5 {md5}, expected {DCV_MD5}')
    os.replace(tmp, DCV_FILE)


def main():
    t0 = time.time()
    get_dcv_file()
    dcv = pd.read_parquet(DCV_FILE)
    dcv = dcv[(dcv.root_id == DNP32) & dcv.is_rep & ~dcv.low_purity]
    log('DNp32 (BANC) DCVs:', len(dcv))
    meta = get_meta()
    idc = next(c for c in meta.columns if c.lower() in ('banc_888_id', 'root_888', 'root_id', 'id', 'pt_root_id'))
    tyc = next(c for c in meta.columns if c.lower() in ('cell_type', 'type', 'primary_type'))
    ty = dict(zip(meta[idc].astype('uint64'), meta[tyc].astype(str)))
    syn = get_synapses()
    down = syn[syn.pre == DNP32].post.value_counts(); up = syn[syn.post == DNP32].pre.value_counts()
    down, up = down[down.index != 0], up[up.index != 0]
    part = {'downstream': [(int(r), int(n), ty.get(r, '')) for r, n in down.head(10).items()],
            'upstream': [(int(r), int(n), ty.get(r, '')) for r, n in up.head(10).items()]}
    json.dump(part, open(os.path.join(OUT, 'partners.json'), 'w'), indent=1)
    log('top downstream:', part['downstream'][:5]); log('top upstream:', part['upstream'][:3])
    plp = [p for p in part['downstream'] if 'PLP095' in p[2]]
    log('PLP095 among downstream partners:', plp if plp else 'NO')
    partner = part['downstream'][0][0]
    if len(sys.argv) > 1:                                   # python3 fetch_banc.py <partner root id>
        partner = int(sys.argv[1]); log('partner override:', partner, ty.get(partner, ''))
    ptag = ty.get(partner, str(partner)).replace('/', '_')

    # meshes: DNp32 + partners (fine), cluster gallery (coarse)
    md = os.path.join(OUT, 'meshes'); os.makedirs(md, exist_ok=True)
    jobs = [(DNP32, os.path.join(md, f'dnp32_{DNP32}.npz'), 900000)]
    for r in {partner} | {r for r, n, t in part['downstream'][:3] + part['upstream'][:1]}:
        jobs.append((r, os.path.join(md, f'partner_{r}.npz'), 250000))
    cl = pd.read_csv(os.path.join(DATA, 'banc_neuron_clusters.csv'))
    cl['is_dnp32'] = cl.root_id == DNP32
    one = cl.sort_values(['is_dnp32', 'root_id'], ascending=[False, True]).drop_duplicates(['cluster', 'cell_type', 'side'])
    one[['root_id', 'cluster', 'cell_type', 'side', 'super_class']].to_csv(os.path.join(OUT, 'cluster_gallery_neurons.csv'), index=False)
    cd = os.path.join(OUT, 'cluster_meshes'); os.makedirs(cd, exist_ok=True)
    jobs += [(r, os.path.join(cd, f'{r}.npz'), 6000) for r in one.root_id]
    log(f'meshes: {len(jobs)} ({len(one)} cluster neurons)')
    seg_url()                                   # resolve (and test) the address once, before the threads start
    done = 0
    with ThreadPoolExecutor(6) as ex:
        futs = [ex.submit(get_mesh, *j) for j in jobs]
        for f in as_completed(futs):
            done += 1
            if done % 100 == 0 or done == len(jobs):
                log(f'  meshes {done}/{len(jobs)}, failed {len(FAILED)}')

    # EM: soma, DCV hotspots, synapse sites
    n = pd.read_csv(os.path.join(DATA, 'dnp32_banc_nuclei.csv')); c = n[n.pt_root_id == DNP32].iloc[0]
    soma = np.array([c.x_nm, c.y_nm, c.z_nm], float)
    xyz = dcv[['global_x_nm', 'global_y_nm', 'global_z_nm']].to_numpy(float)
    key = np.floor(xyz / np.array([4000, 4000, 900.])).astype(np.int64)
    k, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    cen = np.zeros((len(k), 3)); np.add.at(cen, inv.ravel(), xyz); cen /= cnt[:, None]
    dsites = pick_sites(cen, cnt.astype(float), 3, 20, soma, 20000)
    s = syn[(syn.pre == DNP32) & (syn.post == partner)]
    sx = syn_xyz_nm(s)
    # DCVs near each synapse (2 um, z weighted x5); plain numpy, no scipy needed
    w = np.array([1, 1, 5.0]); xw = xyz * w
    nd = np.array([int((np.sum((xw - p * w) ** 2, axis=1) < 2000.0 ** 2).sum()) for p in sx])
    ssites = pick_sites(sx, nd.astype(float), 3, 8)
    sites = dict(soma=soma.tolist(), partner=partner, partner_type=ptag, dcv=[p.tolist() for p in dsites], syn=[p.tolist() for p in ssites])
    json.dump(sites, open(os.path.join(OUT, f'sites_{ptag}.json'), 'w'), indent=1)
    json.dump(sites, open(os.path.join(OUT, 'sites.json'), 'w'), indent=1); log('sites:', json.dumps(sites))
    em_source()
    zr = em_source()['res8'][2]
    fetch_stack('soma', soma, 12000, int(9000 / zr), 3)
    for i, p in enumerate(dsites): fetch_stack(f'dcv_{i + 1}', p, 6000, 20, 1)
    for i, p in enumerate(ssites): fetch_stack(f'syn_{ptag}_{i + 1}', p, 6000, 20, 1)
    if not os.path.exists(os.path.join(OUT, 'wide_soma', 'meta.json')) or len(os.listdir(os.path.join(OUT, 'wide_soma'))) < 2:
        fetch_stack('wide_soma', soma, 120000, 0, 1, mip_key='mip64')
    log(f'ALL DONE in {(time.time() - t0) / 60:.1f} min -> {OUT}')
    if FAILED:
        log(f'{len(FAILED)} meshes failed (re-run to retry): {FAILED[:5]}')


if __name__ == '__main__':
    main()
