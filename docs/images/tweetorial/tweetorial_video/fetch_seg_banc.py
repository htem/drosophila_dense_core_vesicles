#!/usr/bin/env python3
"""Step 2: BANC segmentation masks (DNp32 = 1, DNge075 = 2) for the EM sections the video uses.

    cd tweetorial_video
    python3 fetch_seg_banc.py        # ~10-30 min; safe to re-run

For every EM stack in ./fetch it writes lab_<z>.png next to em_<z>.jpg, for the central sections only (the soma scan
and the one or two sections each close-up shows). Segment IDs are resolved at the timestamp of BANC materialization 888,
so they match the root IDs in the DCV table.
"""
import json, os, sys, time
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'fetch')
DNP32, PARTNER, VER = 720575941472733451, 720575941537495322, 888
N_CENTRAL = {'soma': 12}          # stack images either side of the middle (soma scan uses +-10)
N_SITE = 3                        # sections either side of a close-up's middle


def log(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)


# ---- DNS fallback: this Mac's resolver intermittently fails for Python (curl still works). When the normal lookup
# fails, ask macOS (dscacheutil), then a public resolver (dig @8.8.8.8), and connect to that address. Same servers.
import socket, subprocess
_orig_gai = socket.getaddrinfo
_IP = {}


def _resolve(host):
    if host in _IP:
        return _IP[host]
    for cmd in (['dscacheutil', '-q', 'host', '-a', 'name', host], ['dig', '+short', host, '@8.8.8.8'],
                ['dig', '+short', host, '@1.1.1.1']):
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=10).stdout
        except Exception:
            continue
        for tok in out.replace('ip_address:', ' ').split():
            parts = tok.split('.')
            if len(parts) == 4 and all(p.isdigit() for p in parts):
                _IP[host] = tok; log(f'  (resolved {host} -> {tok} via {cmd[0]})'); return tok
    return None


def _gai(host, *args, **kw):
    try:
        return _orig_gai(host, *args, **kw)
    except socket.gaierror:
        ip = _resolve(host) if isinstance(host, str) else None
        if ip is None:
            raise
        return _orig_gai(ip, *args, **kw)


socket.getaddrinfo = _gai


def main():
    from cloudvolume import CloudVolume
    import requests, datetime
    # Straight to BANC's own server (the CAVE directory, global.daf-apis.com, is unreachable from this Mac).
    src = 'graphene://https://cave.fanc-fly.com/segmentation/table/wclee_fly_cns_001'
    tok = None
    sd = os.path.expanduser('~/.cloudvolume/secrets')
    for nm in ['cave.fanc-fly.com-cave-secret.json', 'global.daf-apis.com-cave-secret.json', 'cave-secret.json',
               'data.proofreading.zetta.ai-cave-secret.json']:
        p = os.path.join(sd, nm)
        if os.path.exists(p):
            j = json.load(open(p)); tok = j.get('token') or j.get('access_token')
            if tok: break
    ts = None
    for attempt in range(8):
        try:
            r = requests.get(f'https://cave.fanc-fly.com/materialize/api/v3/datastack/brain_and_nerve_cord/version/{VER}',
                             headers={'Authorization': f'Bearer {tok}'} if tok else {}, timeout=60)
            r.raise_for_status(); ts = datetime.datetime.fromisoformat(r.json()['time_stamp'].replace('Z', '+00:00'))
            if ts.tzinfo is None: ts = ts.replace(tzinfo=datetime.timezone.utc)
            break
        except Exception as ex:
            if attempt == 7: raise
            log(f'  version {VER} lookup attempt {attempt + 1} failed ({type(ex).__name__}: {str(ex)[:120]}); retrying in 15 s')
            time.sleep(15)
    cv = CloudVolume(src, use_https=True, progress=False, agglomerate=True, fill_missing=True)   # same as the mesh fetch
    log('segmentation', src, 'at', ts)
    mip = min(range(len(cv.scales)), key=lambda k: abs(cv.scales[k]['resolution'][0] - 16))
    cv.mip = mip; r = np.array(cv.resolution, float); log('seg mip', mip, 'resolution', r.tolist())
    stacks = sorted(d for d in os.listdir(OUT) if os.path.exists(os.path.join(OUT, d, 'meta.json')) and not d.startswith('wide'))
    for name in stacks:
        m = json.load(open(os.path.join(OUT, name, 'meta.json'))); zs = m['z']
        zc = int(round(m['centre_nm'][2] / m['em_res'][2])); i0 = min(range(len(zs)), key=lambda i: abs(zs[i] - zc))
        k = N_CENTRAL.get(name, N_SITE); want = zs[max(0, i0 - k): i0 + k + 1]
        c0, h = m['centre_nm'], m['half_xy_nm']
        x0, y0 = int((c0[0] - h) / r[0]), int((c0[1] - h) / r[1]); w = int(2 * h / r[0])
        z_scale = m['em_res'][2] / r[2]
        n = 0
        for z in want:
            p = os.path.join(OUT, name, f'lab_{z}.png')
            if os.path.exists(p): continue
            zz = int(round(z * z_scale))
            for attempt in range(8):
                try:
                    s = np.squeeze(np.asarray(cv.download([slice(x0, x0 + w), slice(y0, y0 + w), slice(zz, zz + 1)],
                                                          agglomerate=True, timestamp=ts))).T
                    break
                except Exception as ex:
                    if attempt == 7: raise
                    log(f'  retry {name} {z}: {type(ex).__name__} {str(ex)[:120]}'); time.sleep(10)
            lab = np.zeros(s.shape, np.uint8); lab[s == DNP32] = 1; lab[s == PARTNER] = 2
            Image.fromarray(lab).save(p); n += 1
        log(f'  {name}: {n} new masks ({len(want)} sections), DNp32 px in last: {int((lab == 1).sum()) if n else "-"}')
    log('ALL DONE')


if __name__ == '__main__':
    main()
