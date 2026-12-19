"""DNp32 DCV video, BANC version: every frame is a function of time t (seconds). Used for the storyboard and the final render.

2D scenes are composited straight from the EM (sharper than textures); 3D scenes use pyvista (offscreen EGL).
Colours: DNp32 orange, PLP095 green, DCVs yellow, synaptic signal white-cyan.
"""
import json, os, sys, math
import numpy as np, pandas as pd, cv2
from PIL import Image, ImageDraw, ImageFont
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common import DNP32, PLP095, site, dcv, syn, ROOT, ZRES
# DNp32 blue, DCVs yellow (complementary, so vesicles pop), PLP095 magenta, synaptic signal white.
ORANGE = np.array([64, 156, 255.]); GREEN = np.array([255, 80, 200.]); YELLOW = np.array([255, 214, 10.])
MESH_BLUE = np.array([40, 120, 235.]); SIGNAL = np.array([255, 255, 255.]); BRAIN_C = np.array([495.0, 530.0, 155.0])   # BANC brain-and-cord centre, um
FONT = os.path.join(HERE, 'fonts', 'DejaVuSans.ttf')
FONTB = os.path.join(HERE, 'fonts', 'DejaVuSans-Bold.ttf')
S = json.load(open(f'{ROOT}/fetch/sites_video.json'))
SOMA = np.array(S['soma']['centre']) / 1000.0
SITE_A = ('dcv_3', 2210)
SITE_D = ('syn_DNge075_3', 2000)   # user's choice: DNge075's thin process along the bouton's top-left edge

# ------------------------------------------------------------------ timeline (seconds)
T = dict(
    soma_em=(0, 5),         # plain soma EM, slow push in
    soma_seg=(6, 9),        # DNp32 highlighted
    soma_dcv=(9, 14),       # DCV ellipses appear in the soma
    soma_scan=(14, 19),     # scroll through soma sections
    to3d=(19, 23),          # lift off into 3D, soma mesh appears from the slice
    grow=(23, 37),          # reconstruction grows soma -> arbors, DCVs trafficked behind the front
    full=(37, 43),          # whole neuron turns, count label
    partner=(43, 49),       # PLP095 + synapses
    syn_dive=(49, 51.5),    # camera dives to synapse D
    syn_em=(51.5, 58),      # EM at synapse D, signal crosses at the T-bar
    dcv_em=(58, 65),        # EM at bouton A, DCV predictions appear
    outro=(65, 70),         # pull back to a frontal view of the brain and nerve cord
    c19=(70, 75.5),         # DNp32's own cluster over the whole CNS, then the camera closes in on the brain
    clusters=(75.5, 105.1), # 28 brain clusters (brain view), move to the cord, 6 cord clusters (cord view), pull back
    banc_heat=(105.1, 111.4),  # all DCVs across BANC, binned (as figure 1c)
    side=(111.4, 118.4),    # BANC slides left, FAFB comes in beside it
    card=(118.4, 122.4),
)
DURATION = 122.4


def ease(x):
    x = min(max(x, 0.0), 1.0); return x * x * (3 - 2 * x)


def phase(t, key):
    a, b = T[key]; return (t - a) / (b - a)


# ------------------------------------------------------------------ text
def caption(img, text, sub=None, alpha=1.0, pos='bl', xfrac=None):
    if alpha <= 0 or not text:
        return img
    W, H = img.size; s = W / 1920
    im = img.convert('RGBA'); ov = Image.new('RGBA', im.size, (0, 0, 0, 0)); d = ImageDraw.Draw(ov)
    band = np.zeros((H, W, 4), np.uint8); yy = np.linspace(0, 1, int(260 * s))
    if pos == 'bl':
        band[H - len(yy):, :, 3] = (np.clip(yy, 0, 1) ** 1.5 * 150 * alpha).astype(np.uint8)[:, None]
    im = Image.alpha_composite(im, Image.fromarray(band, 'RGBA'))
    f1 = ImageFont.truetype(FONTB, int(46 * s)); f2 = ImageFont.truetype(FONT, int(30 * s))
    x = int(80 * s) if xfrac is None else int(W * xfrac)
    y = int(H - 170 * s) if pos == 'bl' else int(H * 0.58) if pos == 'mid' else int(80 * s)
    a = int(255 * alpha)
    for dx, dy in [(2, 2)]:
        d.text((x + dx * s, y + dy * s), text, font=f1, fill=(0, 0, 0, int(a * 0.7)))
    nl = text.count('\n')
    d.multiline_text((x, y), text, font=f1, fill=(255, 255, 255, a), spacing=int(10 * s))
    if sub:
        dy = (62 + 56 * nl) * s
        d.text((x + 2 * s, y + dy + 2 * s), sub, font=f2, fill=(0, 0, 0, int(a * 0.7)))
        d.text((x, y + dy), sub, font=f2, fill=(225, 225, 225, a))
    return Image.alpha_composite(im, ov).convert('RGB')


def fade_win(t, a, b, r=0.6):
    return ease((t - a) / r) * ease((b - t) / r)


# ------------------------------------------------------------------ 2D EM compositor
_cache = {}


def em_section(name, z):
    k = (name, z)
    if k not in _cache:
        m = site(name)
        e = np.asarray(Image.open(f'{ROOT}/fetch/{name}/em_{z}.jpg')).astype(np.float32)
        lp = f'{ROOT}/fetch/{name}/lab_{z}.png'
        l = np.asarray(Image.open(lp)) if os.path.exists(lp) else np.zeros((8, 8), np.uint8)
        l = cv2.resize(l, e.shape[::-1], interpolation=cv2.INTER_NEAREST)
        if len(_cache) > 40:
            _cache.clear()
        _cache[k] = (e, l, m)
    return _cache[k]


def em_frame(name, z, cx, cy, field_px, W, H, seg_a=0.0, partner_a=0.0, dcv_a=0.0, dcv_pop=None, extra=None):
    """Render EM section `z` of stack `name`, centred at (cx, cy) EM px, showing `field_px` EM px across."""
    e, l, m = em_section(name, z)
    s = W / field_px
    M = np.array([[s, 0, W / 2 - s * cx], [0, s, H / 2 - s * cy]], np.float32)
    if s < 0.95:                       # shrinking: low-pass first, so fine EM texture doesn't shimmer while zooming
        g = cv2.warpAffine(cv2.GaussianBlur(e, (0, 0), 0.5 / s), M, (W, H), flags=cv2.INTER_LINEAR, borderValue=0)
    else:
        g = cv2.warpAffine(e, M, (W, H), flags=cv2.INTER_CUBIC, borderValue=0)
    # gentle contrast stretch, slightly cool tone like the reference
    lo, hi = np.percentile(e, 1), np.percentile(e, 99.5)
    g = np.clip((g - lo) / (hi - lo), 0, 1) * 235 + 10
    rgb = np.stack([g * 0.96, g * 0.99, g * 1.03], -1)
    lw = max(2, int(round(W / 640)))
    for k, col, a in [(1, ORANGE, seg_a), (2, GREEN, partner_a)]:
        if a <= 0:
            continue
        mk = cv2.warpAffine((l == k).astype(np.float32), M, (W, H), flags=cv2.INTER_LINEAR)
        mk = cv2.GaussianBlur(mk, (0, 0), max(1.0, s * 2.2))      # 16 nm seg on 8 nm EM: smooth the staircase
        tint = (mk > 0.5).astype(np.float32)[..., None]
        rgb = rgb * (1 - 0.12 * a * tint) + col * 0.12 * a * tint
        edge = np.zeros((H, W), np.uint8)
        cs, _ = cv2.findContours((mk > 0.5).astype(np.uint8), cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
        cv2.drawContours(edge, cs, -1, 255, lw, cv2.LINE_AA)
        ea = (edge.astype(np.float32) / 255 * a)[..., None]
        rgb = rgb * (1 - ea) + col * ea
    if dcv_a > 0:
        # Detections on the shown section: solid rings. On the sections just above and below: dotted rings, as in the
        # paper's EM panels; a vesicle already ringed on this section (same group_id) is not ringed again.
        d = dcv(); zz = (d.global_z_nm / ZRES).round()
        c = m['centre_nm']; half = m['half_xy_nm']; er = m['em_res'][0]
        cur = d[zz == z]; adj = d[((zz == z - 1) | (zz == z + 1)) & ~d.group_id.isin(set(cur.group_id))]
        adj = adj.drop_duplicates('group_id')
        # Figure 1f style: this section = translucent amber fill (0.40) + thin amber edge; sections +-1 = dashed amber
        # outline, no fill; both over a faint white halo. Circles of each detection's measured diameter (the instance
        # masks the figure draws live on O2 only).
        fill = np.zeros((H, W), np.float32); edge = np.zeros((H, W), np.float32); th = max(1, int(round(W / 1900)))
        for sl, dotted in [(adj, True), (cur, False)]:
            px = (sl.global_x_nm.values - (c[0] - half)) / er; py = (sl.global_y_nm.values - (c[1] - half)) / er
            X = px * s + M[0, 2]; Y = py * s + M[1, 2]
            r = sl.equivalent_diameter_area.values * 8 / 2 / er * s       # 8 nm px (calibrated against the EM)
            ok = (X > -20) & (Y > -20) & (X < W + 20) & (Y < H + 20)
            order = np.argsort(np.hypot(X - W / 2, Y - H / 2))
            rank = np.empty(len(order)); rank[order] = np.linspace(0, 1, len(order)) if len(order) else 0
            for x, y, rr, rk, o in zip(X, Y, r, rank, ok):
                if not o:
                    continue
                a_i = 1.0 if dcv_pop is None else ease((dcv_pop - rk * 0.75) / 0.25)
                if a_i <= 0:
                    continue
                R = int(max(rr * (0.6 + 0.4 * a_i), 2) * 4); C = (int(x * 4), int(y * 4))
                if not dotted:
                    cv2.circle(fill, C, R, a_i, -1, cv2.LINE_AA, shift=2)
                    cv2.circle(edge, C, R, a_i, th, cv2.LINE_AA, shift=2)
                else:                                   # dash 2.4 : gap 1.6, as ADJACENT_DASH
                    n = max(6, int(2 * math.pi * R / 4 / (4.0 * th)))
                    for k in range(n):
                        a0 = 360 * k / n; cv2.ellipse(edge, C, (R, R), 0, a0, a0 + 0.6 * 360 / n, a_i, th, cv2.LINE_AA, shift=2)
        halo = cv2.dilate(edge, np.ones((3, 3), np.uint8))
        for lay, colr, op in [(halo, np.array([255, 255, 255.]), 0.55), (fill, YELLOW, 0.40), (edge, YELLOW, 0.95)]:
            L = np.clip(lay, 0, 1)[..., None] * op * dcv_a
            rgb = rgb * (1 - L) + colr * L
    if extra is not None:
        rgb = extra(rgb, M, s)
    return Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8))


def plane_key(img, alpha):
    """Figure 1f's key, bottom right: a filled disc = this section, a dashed ring = sections +-1."""
    if alpha <= 0:
        return img
    W, H = img.size; s = W / 1920; im = img.convert('RGBA'); ov = Image.new('RGBA', im.size, (0, 0, 0, 0)); d = ImageDraw.Draw(ov)
    f = ImageFont.truetype(FONT, int(26 * s)); a = int(255 * alpha); col = tuple(int(c) for c in YELLOW)
    r = int(12 * s); y = H - int(62 * s); x = W - int(560 * s)
    d.rounded_rectangle([x - 20 * s, y - 24 * s, W - 40 * s, y + 24 * s], radius=int(8 * s), fill=(0, 0, 0, int(140 * alpha)))
    d.ellipse([x, y - r, x + 2 * r, y + r], fill=col + (int(0.9 * a),), outline=col + (a,))
    d.text((x + 2 * r + 12 * s, y - 16 * s), 'this section', font=f, fill=(240, 240, 240, a))
    x2 = x + int(250 * s)
    for k in range(8):
        d.arc([x2, y - r, x2 + 2 * r, y + r], k * 45, k * 45 + 27, fill=col + (a,), width=max(2, int(2.5 * s)))
    d.text((x2 + 2 * r + 12 * s, y - 16 * s), 'sections ±1', font=f, fill=(240, 240, 240, a))
    return Image.alpha_composite(im, ov).convert('RGB')


def bbox_centre(name, z, k=1):
    e, l, m = em_section(name, z); ys, xs = np.nonzero(l == k)
    if len(xs) == 0:                                           # no segmentation yet: fall back to the DCVs / the centre
        d = dcv(); sl = d[(d.global_z_nm / ZRES).round() == z]; c = m['centre_nm']; h = m['half_xy_nm']; er = m['em_res'][0]
        px = (sl.global_x_nm - (c[0] - h)) / er; py = (sl.global_y_nm - (c[1] - h)) / er
        ok = (px > 0) & (py > 0) & (px < e.shape[1]) & (py < e.shape[0])
        if k == 1 and ok.sum() > 5:
            return float(px[ok].median()), float(py[ok].median())
        return e.shape[1] / 2, e.shape[0] / 2
    return float(np.median(xs)), float(np.median(ys))


# ------------------------------------------------------------------ 3D
_3d = {}


def load3d():
    if _3d:
        return _3d
    import pyvista as pv
    pv.OFF_SCREEN = True
    d = np.load(f'{ROOT}/work/dnp32_dec.npz'); v, f = d['v'], d['f']
    geo = np.load(f'{ROOT}/work/dnp32_geo.npy')
    fg = geo[f].max(1); order = np.argsort(fg)
    _3d.update(v=v, f=f[order], fgeo=fg[order], geo=geo)
    p = np.load(f'{ROOT}/work/partner_dec.npz'); _3d.update(pv_=p['v'], pf=p['f'])
    dc = np.load(f'{ROOT}/work/dcv_pts.npz'); rng = np.random.default_rng(0)
    idx = rng.choice(len(dc['p']), 90000, replace=False); o = np.argsort(dc['geo'][idx]); idx = idx[o]
    _3d.update(dp=dc['p'][idx], dgeo=dc['geo'][idx])
    s = syn(); s = s[(s.pre == DNP32) & (s.post == PLP095)]
    _3d['syn'] = s[['x', 'y', 'z']].to_numpy(float) / 1000
    for nm in ['wide_soma']:
        m = json.load(open(f'{ROOT}/fetch/{nm}/meta.json'))
        _3d[nm] = (np.asarray(Image.open(f'{ROOT}/fetch/{nm}/em_{m["z"][0]}.jpg')), m)
    m = json.load(open(f'{ROOT}/fetch/soma/meta.json')); zc = min(m['z'], key=lambda z: abs(z * ZRES - S['soma']['centre'][2]))
    _3d['soma_sec'] = (np.asarray(Image.open(f'{ROOT}/fetch/soma/em_{zc}.jpg')), m, zc)
    return _3d


def tex_plane(img, c, h, zz, vignette=True):
    import pyvista as pv
    a = (img > 8).astype(np.float32)
    a = cv2.erode(a, np.ones((9, 9), np.uint8)); a = cv2.GaussianBlur(a, (0, 0), img.shape[0] / 300)
    if vignette:
        yy, xx = np.mgrid[-1:1:img.shape[0] * 1j, -1:1:img.shape[1] * 1j]
        a *= np.clip((0.72 - np.hypot(xx, yy)) / 0.3, 0, 1)
    pm = (img.astype(np.float32) * a).astype(np.uint8)          # premultiplied onto the black background
    rgba = np.dstack([pm, pm, pm]).astype(np.uint8)
    pts = np.array([[c[0] - h, c[1] - h, zz], [c[0] + h, c[1] - h, zz], [c[0] + h, c[1] + h, zz], [c[0] - h, c[1] + h, zz]])
    pl = pv.PolyData(pts, [4, 0, 1, 2, 3]); pl.active_texture_coordinates = np.array([[0, 1], [1, 1], [1, 0], [0, 0]], float)
    return pl, pv.Texture(rgba)


_PLOTTER = {}


def _get_plotter(W, H, fresh=False):
    """One offscreen plotter per process, reused for every frame (creating a 4K GL window per frame leaks contexts on macOS)."""
    import pyvista as pv
    p = _PLOTTER.get((W, H))
    if p is not None and fresh:
        try:
            p.close()
        except Exception:
            pass
        p = None
    if p is None:
        p = pv.Plotter(off_screen=True, window_size=(W, H)); p.set_background((0.0, 0.0, 0.0))
        p.enable_anti_aliasing('ssaa') if W <= 2000 else p.enable_anti_aliasing('fxaa')
        p.enable_depth_peeling(number_of_peels=6)
        _PLOTTER[(W, H)] = p
    else:
        p.clear_actors()
    return p


def render3d(*args, **kw):
    """Retry wrapper: if the GL window breaks, rebuild the plotter and try again."""
    import time as _t
    from pyvista.plotting.errors import RenderWindowUnavailable
    for attempt in range(4):
        try:
            return _render3d(*args, fresh=attempt > 0, **kw)
        except RenderWindowUnavailable:
            _t.sleep(1.0 * (attempt + 1))
    return _render3d(*args, fresh=True, **kw)


def _render3d(W, H, cam, front=None, dcv_lag=12.0, dcv_a=1.0, mesh_op=1.0, partner_a=0.0, syn_a=0.0, plane_a=1.0,
             soma_plane_a=0.0, glow=True, dcv_size=1.0, signal=None, syn_phase=0.0, brain_a=0.0, heat_a=0.0, cluster=None, cluster_a=1.0, fresh=False, cord_a=1.0):
    import pyvista as pv
    D = load3d()
    p = _get_plotter(W, H, fresh)
    zplane = S['soma']['centre'][2] / 1000.0
    if plane_a > 0:
        img, m = D['wide_soma']; pl, tx = tex_plane(img, np.array(m['centre_nm']) / 1000, m['half_xy_nm'] / 1000, zplane + 0.05)
        p.add_mesh(pl, texture=tx, lighting=False, opacity=plane_a)
    if soma_plane_a > 0:
        img, m, zc = D['soma_sec']; pl, tx = tex_plane(img, np.array(m['centre_nm']) / 1000, m['half_xy_nm'] / 1000, zplane - 0.02, vignette=False)
        p.add_mesh(pl, texture=tx, lighting=False, opacity=soma_plane_a)
    fr = 1e9 if front is None else front
    k = int(np.searchsorted(D['fgeo'], fr))
    if k > 10 and mesh_op > 0:
        f = D['f'][:k]; used = np.unique(f); remap = -np.ones(len(D['v']), np.int64); remap[used] = np.arange(len(used))
        mesh = pv.PolyData(D['v'][used], np.c_[np.full(k, 3), remap[f]].ravel())
        g = D['geo'][used]
        col = np.tile(MESH_BLUE / 255, (len(used), 1))
        if glow and front is not None:
            w = 0.75 * np.exp(-np.clip(fr - g, 0, None) / 6.0)[:, None]
            col = col * (1 - w) + np.array([0.85, 0.95, 1.0]) * w
        if signal is not None:                       # signal pulse travelling along the neuron: (centre_geo, width)
            w = np.exp(-((g - signal[0]) / signal[1]) ** 2)[:, None]
            col = col * (1 - w) + SIGNAL / 255 * w
        mesh.point_data['rgb'] = (col * 255).astype(np.uint8)
        for part, op in split_cord(mesh, cord_a, mesh_op):
            p.add_mesh(part, scalars='rgb', rgb=True, smooth_shading=True, specular=0.35, specular_power=20, ambient=0.15,
                       diffuse=0.85, opacity=op)
    if dcv_a > 0:
        n = int(np.searchsorted(D['dgeo'], fr - dcv_lag))
        ns = int(np.searchsorted(D['dgeo'], 15.0))          # soma + primary neurite: dense, so keep them faint
        for a0, a1, op, stride in [(0, min(n, ns), 0.22, 3), (ns, n, 0.85, 1)]:
            if a1 > a0:
                pts = pv.PolyData(D['dp'][a0:a1:stride])
                p.add_mesh(pts, color=tuple(YELLOW / 255), point_size=max(1.5, 1.8 * W / 1920 * dcv_size),
                           render_points_as_spheres=True, opacity=op * dcv_a, lighting=False)
    if cluster is not None and cluster_a > 0:
        for part, op in split_cord(cluster_mesh(cluster), cord_a, cluster_a, key=('cl', cluster)):
            p.add_mesh(part, color=(1.0, 1.0, 1.0), smooth_shading=False, specular=0.1, ambient=0.75,
                       diffuse=0.4, opacity=op)
    if heat_a > 0:
        hm = heat_texture()
        p.add_mesh(hm['plane'], texture=hm['tex'], lighting=False, opacity=heat_a)
    if brain_a > 0:
        for part, op in split_cord(brain_mesh(), cord_a, brain_a, key=('brain',)):
            p.add_mesh(part, color=(0.78, 0.84, 0.95), smooth_shading=True, specular=0.5, specular_power=30, ambient=0.25,
                       diffuse=0.6, opacity=op)
    if partner_a > 0:
        mp = pv.PolyData(D['pv_'], np.c_[np.full(len(D['pf']), 3), D['pf']].ravel())
        p.add_mesh(mp, color=tuple(GREEN / 255), smooth_shading=True, specular=0.3, opacity=partner_a)
    if syn_a > 0:
        sp = pv.PolyData(D['syn']); pulse = 1 + 0.35 * math.sin(syn_phase * 2 * math.pi * 1.5)
        p.add_mesh(sp, color=(1.0, 1.0, 1.0), point_size=max(8.0, 16 * W / 1920 * pulse), render_points_as_spheres=True,
                   opacity=syn_a, lighting=False)
        p.add_mesh(pv.PolyData(D['syn']), color=(0.75, 0.95, 1.0), point_size=max(16.0, 40 * W / 1920 * pulse),
                   render_points_as_spheres=True, opacity=0.25 * syn_a, lighting=False)
    p.camera.focal_point = tuple(cam['focal']); p.camera.position = tuple(cam['pos']); p.camera.up = tuple(cam.get('up', (0, -1, 0)))
    p.camera.view_angle = cam.get('fov', 30); p.reset_camera_clipping_range()
    p.render(); img = p.screenshot(return_img=True)
    return Image.fromarray(img)


_BRAIN = {}


def brain_mesh():
    import pyvista as pv
    if 'm' not in _BRAIN:
        d = np.load(f'{ROOT}/work/banc_cns_mesh.npz')      # BANC brain-and-cord surface (flybrains), um
        _BRAIN['m'] = pv.PolyData(d['v'], np.c_[np.full(len(d['f']), 3), d['f']].ravel())
    return _BRAIN['m']


Y_NECK = 312.0      # um: above this (smaller y) is the brain; below it the neck connective and nerve cord
_SPLIT = {}


def split_cord(mesh, cord_a, op, key=None):
    """[(part, opacity)]: the whole mesh when cord_a == 1, otherwise the brain part at `op` and the
    neck/cord part at op * cord_a (dropped when 0), so brain-only views can fade the cord away."""
    if cord_a >= 0.999:
        return [(mesh, op)]
    if key is None or key not in _SPLIT:
        cy = mesh.cell_centers().points[:, 1]
        b = mesh.extract_cells(np.where(cy < Y_NECK)[0]); c = mesh.extract_cells(np.where(cy >= Y_NECK)[0])
        if key is not None:
            if len(_SPLIT) > 8:
                _SPLIT.pop(next(iter(_SPLIT)))
            _SPLIT[key] = (b, c)
    else:
        b, c = _SPLIT[key]
    out = [(b, op)] if b.n_cells else []
    if cord_a > 0.01 and c.n_cells:
        out.append((c, op * cord_a))
    return out


_CL = {}
CLUSTER_ORDER = ['C1', 'C2', 'C3', 'C6', 'C7', 'C12', 'C13', 'C14', 'C15', 'C16', 'C17', 'C18', 'C20', 'C21', 'C22', 'C23',
                 'C24', 'C25', 'C26', 'C27', 'C28', 'C29', 'C30', 'C31', 'C32', 'C33', 'C34', 'C35',
                 'C9', 'C4', 'C5', 'C8', 'C10', 'C11']          # figure 6d order: brain clusters, then cord; C19 shown first


BRAIN_VIEW = (np.array([494.5, 193.0, 150.0]), 1120.0)    # brain only (y 45-306 um), a little room above for the title
BRAIN_EL = 35.0                                            # brain views tilted forward (as in Figure 6d)
VNC_VIEW = (np.array([496.0, 770.0, 185.0]), 1030.0)      # nerve cord only (y 550-1018 um)
VNC_CLUSTERS = ['C9', 'C4', 'C5', 'C8', 'C10', 'C11']      # drawn in the cord, as in Figure 6d / the tweetorial
PER, MOVE, BACK = 0.8, 1.2, 1.2                            # per cluster; brain -> cord move; cord -> whole-CNS pull-back


def view_cam(v):
    return orbit(v[0], v[1], 0, BRAIN_EL if v is BRAIN_VIEW else 0)


def cluster_schedule():
    """[(start, end, kind, payload)]: kind 'c' = one cluster in a view, 'move' = brain->cord, 'back' = cord->CNS."""
    t = T['clusters'][0]; out = []
    brain = [c for c in CLUSTER_ORDER if c not in VNC_CLUSTERS]; cord = [c for c in CLUSTER_ORDER if c in VNC_CLUSTERS]
    for c in brain: out.append((t, t + PER, 'c', (c, BRAIN_VIEW))); t += PER
    out.append((t, t + MOVE, 'move', (brain[-1], cord[0]))); t += MOVE
    for c in cord: out.append((t, t + PER, 'c', (c, VNC_VIEW))); t += PER
    out.append((t, t + BACK, 'back', cord[-1])); t += BACK
    return out


def cluster_mesh(c):
    import pyvista as pv
    if c not in _CL:
        if len(_CL) > 3:
            _CL.pop(next(iter(_CL)))
        d = np.load(f'{ROOT}/work/clusters/{c}.npz'); f = d['f']
        if c == 'C19':                                        # DNp32 is drawn from its own fine mesh, in blue
            keep = ~d['dnp32'][f].any(1); f = f[keep]
        _CL[c] = pv.PolyData(d['v'], np.c_[np.full(len(f), 3), f].ravel())
    return _CL[c]


_NAMES = {}


def cluster_name(c):
    if not _NAMES:
        n = pd.read_csv(f'{ROOT}/data/cluster_names.csv'); _NAMES.update(zip(n.cluster, n.cluster_name))
    return _NAMES.get(c, '')


def title_top(img, num, name, alpha):
    """Cluster title beside the neck connective (left of it, right-aligned), clear of the brain and the cord.
    Names wider than the free space wrap onto a second line; the number sits above the name, in grey."""
    if alpha <= 0:
        return img
    W, H = img.size; s = W / 1920
    im = img.convert('RGBA'); ov = Image.new('RGBA', im.size, (0, 0, 0, 0)); d = ImageDraw.Draw(ov)
    f1 = ImageFont.truetype(FONTB, int(42 * s)); f2 = ImageFont.truetype(FONT, int(30 * s)); a = int(255 * alpha)
    left = 80 * s; maxw = 0.40 * W
    words = name.split(); lines = [name]
    if d.textlength(name, font=f1) > maxw:                       # balanced two-line wrap
        best = None
        for k in range(1, len(words)):
            l1, l2 = ' '.join(words[:k]), ' '.join(words[k:])
            w = max(d.textlength(l1, font=f1), d.textlength(l2, font=f1))
            if best is None or w < best[0]: best = (w, [l1, l2])
        lines = best[1]
    lh = 52 * s; y = 55 * s
    d.text((left, y), num, font=f2, fill=(160, 160, 170, a)); y += 40 * s
    for ln in lines:
        d.text((left, y), ln, font=f1, fill=(255, 255, 255, a)); y += lh
    return Image.alpha_composite(im, ov).convert('RGB')


# ---- 2D heatmaps (figure 1c/1e bins, magma on each dataset's own percentile)
_H2 = {}


def heat_rgba(ds):
    if ds not in _H2:
        b = pd.read_csv(f'{ROOT}/data/cell_dcv_map_bins.csv'); t = pd.read_csv(f'{ROOT}/data/cell_dcv_map_totals.csv').set_index('dataset')
        b = b[(b.dataset == ds) & (b.n > 0)].copy(); bin_um = float(t.loc[ds, 'bin_um'])
        b['pct'] = 100 * b.n.rank(method='average') / len(b)
        x0, y0 = b.x_um.min() - bin_um, b.y_um.min() - bin_um
        ix = np.round((b.x_um - x0) / bin_um).astype(int).to_numpy(); iy = np.round((b.y_um - y0) / bin_um).astype(int).to_numpy()
        img = np.zeros((iy.max() + 2, ix.max() + 2, 4), np.uint8); ramp = magma_ramp()
        img[iy, ix, :3] = ramp[np.clip((b.pct.to_numpy() / 100 * 255).astype(int), 0, 255)]; img[iy, ix, 3] = 255
        _H2[ds] = (img, x0, y0, bin_um)
    return _H2[ds]


def place_heat(canvas, ds, ox, oy, s, alpha=1.0):
    """Draw dataset `ds` so that world (um) point (x, y) lands at pixel (ox + s*x, oy + s*y)."""
    if alpha <= 0:
        return
    img, x0, y0, b = heat_rgba(ds); h, w = img.shape[:2]
    W2, H2 = max(1, int(w * b * s)), max(1, int(h * b * s))
    im = cv2.resize(img, (W2, H2), interpolation=cv2.INTER_NEAREST).astype(np.float32)
    X, Y = int(round(ox + s * x0)), int(round(oy + s * y0)); Hc, Wc = canvas.shape[:2]
    xa, ya, xb, yb = max(0, X), max(0, Y), min(Wc, X + W2), min(Hc, Y + H2)
    if xb <= xa or yb <= ya:
        return
    sub = im[ya - Y:yb - Y, xa - X:xb - X]; a = sub[..., 3:4] / 255 * alpha
    canvas[ya:yb, xa:xb] = canvas[ya:yb, xa:xb] * (1 - a) + sub[..., :3] * a


def label_at(img, x, y, text, alpha, size=40):
    if alpha <= 0:
        return img
    s = img.size[0] / 1920; im = img.convert('RGBA'); ov = Image.new('RGBA', im.size, (0, 0, 0, 0)); d = ImageDraw.Draw(ov)
    f = ImageFont.truetype(FONTB, int(size * s)); w = d.textlength(text, font=f)
    d.text((x - w / 2, y), text, font=f, fill=(235, 235, 235, int(255 * alpha)))
    return Image.alpha_composite(im, ov).convert('RGB')


def magma_ramp(n=256, floor=0.10):
    from matplotlib import colormaps
    c = colormaps['magma'](np.linspace(floor, 1.0, n))[:, :3]
    return (c * 255).astype(np.uint8)


_HEAT = {}


def heat_bins():
    """Figure 1e's FAFB whole-cell map bins: 2.6 um cubes, max along the viewing axis; colour = percentile."""
    if 'b' not in _HEAT:
        b = pd.read_csv(f'{ROOT}/work/fafb_cell_map_bins.csv'); b = b[b.n > 0]
        r = b.n.rank(method='average').to_numpy(); b['pct'] = 100 * r / len(r)
        _HEAT['b'] = b
    return _HEAT['b']


def heat_texture():
    import pyvista as pv
    if 'tex' not in _HEAT:
        b = heat_bins(); bin_um = 2.5981
        x0, y0 = b.x_um.min() - bin_um, b.y_um.min() - bin_um
        ix = np.round((b.x_um - x0) / bin_um).astype(int).to_numpy(); iy = np.round((b.y_um - y0) / bin_um).astype(int).to_numpy()
        Wb, Hb = ix.max() + 2, iy.max() + 2
        ramp = magma_ramp()
        img = np.zeros((Hb, Wb, 3), np.uint8)
        img[iy, ix] = ramp[np.clip((b.pct.to_numpy() / 100 * 255).astype(int), 0, 255)]
        img = cv2.resize(img, (Wb * 4, Hb * 4), interpolation=cv2.INTER_NEAREST)
        x1, y1 = x0 + Wb * bin_um, y0 + Hb * bin_um
        zz = float(BRAIN_C[2])                                # mid-depth of the brain, so it registers with the mesh
        pts = np.array([[x0, y0, zz], [x1, y0, zz], [x1, y1, zz], [x0, y1, zz]])
        pl = pv.PolyData(pts, [4, 0, 1, 2, 3]); pl.active_texture_coordinates = np.array([[0, 1], [1, 1], [1, 0], [0, 0]], float)
        _HEAT.update(plane=pl, tex=pv.Texture(img))
    return _HEAT


def heat_key(img, alpha):
    """Colour key, bottom right: 'detections per bin (percentile)', 0 50 100 (as figure 1)."""
    if alpha <= 0:
        return img
    W, H = img.size; s = W / 1920
    im = img.convert('RGBA'); ov = Image.new('RGBA', im.size, (0, 0, 0, 0)); d = ImageDraw.Draw(ov)
    bw, bh = int(360 * s), int(22 * s); x0, y0 = W - bw - int(90 * s), H - int(120 * s)
    ramp = magma_ramp(bw); a = int(255 * alpha)
    for i in range(bw):
        d.line([(x0 + i, y0), (x0 + i, y0 + bh)], fill=tuple(int(c) for c in ramp[i]) + (a,))
    f = ImageFont.truetype(FONT, int(24 * s))
    d.text((x0, y0 - int(66 * s)), 'detections per bin', font=f, fill=(230, 230, 230, a))
    d.text((x0, y0 - int(36 * s)), '(percentile within each dataset)', font=f, fill=(190, 190, 190, a))
    for v, lab in [(0, '0'), (0.5, '50'), (1, '100')]:
        tw = d.textlength(lab, font=f); d.text((x0 + v * bw - tw / 2, y0 + bh + int(6 * s)), lab, font=f, fill=(230, 230, 230, a))
    return Image.alpha_composite(im, ov).convert('RGB')


ROLL_SIGN = 1.0


def orbit(focal, dist, az, el, roll=0.0, fov=30):
    """Camera around `focal` (um). az=0 looks from anterior (-z) with dorsal up; el tilts toward dorsal (-y);
    roll (deg) turns the picture about the view axis (90 = brain and cord lying sideways across the frame)."""
    a, e = math.radians(az), math.radians(el)
    off = np.array([math.sin(a) * math.cos(e), -math.sin(e), -math.cos(a) * math.cos(e)]) * dist
    v = -off / np.linalg.norm(off); u0 = np.array([0, -1.0, 0]); u0 = u0 - v * (u0 @ v); u0 /= np.linalg.norm(u0)
    r = math.radians(roll) * ROLL_SIGN; up = u0 * math.cos(r) + np.cross(v, u0) * math.sin(r)
    return dict(focal=np.asarray(focal, float), pos=np.asarray(focal, float) + off, up=tuple(up), fov=fov)


def lerp(a, b, x):
    return np.asarray(a, float) * (1 - x) + np.asarray(b, float) * x


def orbit_lerp(o1, o2, x):
    """Interpolate orbit parameters (focal, dist, az, el) rather than camera positions, so the camera swings round."""
    f = lerp(o1[0], o2[0], x); d = float(np.exp(lerp(np.log(o1[1]), np.log(o2[1]), x)))
    r1 = o1[4] if len(o1) > 4 else 0.0; r2 = o2[4] if len(o2) > 4 else 0.0
    return orbit(f, d, float(lerp(o1[2], o2[2], x)), float(lerp(o1[3], o2[3], x)), float(lerp(r1, r2, x)))


def cam_lerp(c1, c2, x):
    u = lerp(c1.get('up', (0, -1, 0)), c2.get('up', (0, -1, 0)), x); u = u / max(1e-9, np.linalg.norm(u))
    return dict(focal=lerp(c1['focal'], c2['focal'], x), pos=lerp(c1['pos'], c2['pos'], x), up=tuple(u),
                fov=float(lerp(c1['fov'], c2['fov'], x)))


# ------------------------------------------------------------------ frame(t)
NEURON_C = np.array([451.0, 490.0, 150.0])   # BANC DNp32 bounding-box centre, brain to cord
CNS_C = np.array([495.0, 531.0, 156.0])      # BANC brain-and-cord surface centre
D_NEURON, D_CNS = 1250.0, 2150.0             # D_NEURON for the sideways neuron views; D_CNS for the upright frontal ones
D_SIDE_CNS = 1780.0                          # sideways whole CNS (cord lying across the 16:9 frame)


_GF = {}


def grown_frame(front):
    """Centre and camera distance that frame the part of DNp32 within `front` um (path) of the soma, smoothly."""
    if 'g' not in _GF:
        D = load3d(); v = D['v']; g = D['geo']; o = np.argsort(g); gs = g[o]; vs = v[o]
        lo = np.minimum.accumulate(vs, axis=0); hi = np.maximum.accumulate(vs, axis=0); _GF['g'] = (gs, lo, hi)
    gs, lo, hi = _GF['g']; i = max(0, min(len(gs) - 1, int(np.searchsorted(gs, front)) - 1))
    a, b = lo[i], hi[i]; cen = (a + b) / 2
    ext_v = (b[1] - a[1]) / 2 / math.tan(math.radians(15)); ext_h = (b[0] - a[0]) / 2 / math.tan(math.radians(25.5))
    return cen, 1.25 * max(ext_v, ext_h) + 20


_GP = {}
SIDE = 90.0                                   # roll for the sideways whole-CNS views


def grow_params(t):
    """Smooth camera (focal, dist, az, el, roll) for the growth scene: follows the grown part of DNp32 through a
    precomputed, monotone, time-smoothed envelope (no jitter when new branches appear), starting exactly where the
    lift-into-3D ends and finishing on the sideways whole-CNS view."""
    def gaussian_filter1d(y, sig, mode='nearest'):          # numpy only (SciPy is broken by numpy 2 on some Macs)
        k = np.exp(-0.5 * (np.arange(-4 * sig, 4 * sig + 1) / sig) ** 2); k /= k.sum()
        yp = np.pad(np.asarray(y, float), (len(k) // 2, len(k) // 2), mode='edge')
        return np.convolve(yp, k, mode='valid')
    a, b = T['grow']
    if 'ts' not in _GP:
        ts = np.linspace(a, b, 561); fr = [14 + (1245 - 14) * (ease((u - a) / (b - a)) ** 1.6) for u in ts]
        cd = [grown_frame(f) for f in fr]
        cen = np.array([c for c, _ in cd]); dist = np.maximum.accumulate(np.array([max(120.0, d) for _, d in cd]))
        sig = 40                                                  # ~1 s of smoothing
        cen_s = np.stack([gaussian_filter1d(cen[:, i], sig, mode='nearest') for i in range(3)], 1)
        dist_s = np.exp(gaussian_filter1d(np.log(dist), sig, mode='nearest'))
        _GP.update(ts=ts, cen=cen_s, dist=dist_s)
    ts = _GP['ts']; i = np.clip(np.interp(t, ts, np.arange(len(ts))), 0, len(ts) - 1)
    i0 = int(i); i1 = min(i0 + 1, len(ts) - 1); w = i - i0
    cen = lerp(_GP['cen'][i0], _GP['cen'][i1], w); dist = float(lerp(_GP['dist'][i0], _GP['dist'][i1], w))
    x = (t - a) / (b - a)
    follow = (cen, dist, lerp(-25, 15, ease(x)), lerp(35, 4, ease(x)), 0.0)
    w_in = ease(min(1, (t - a) / 1.5))                            # hand over from the lift's last camera
    o = tuple(lerp(np.atleast_1d(p0), np.atleast_1d(p1), w_in) if np.ndim(p0) else float(lerp(p0, p1, w_in))
              for p0, p1 in zip((SOMA, 120.0, -25.0, 35.0, 0.0), follow))
    end = (CNS_C, D_SIDE_CNS, 15.0, 4.0, SIDE)
    w_out = ease((t - (b - 3.2)) / 3.2)                           # last 3.2 s: settle on the sideways whole CNS
    return tuple(lerp(np.atleast_1d(p0), np.atleast_1d(p1), w_out) if np.ndim(p0) else float(lerp(p0, p1, w_out))
                 for p0, p1 in zip(o, end))


def soma_view_cam():
    """3D camera whose view matches the 2D soma section (24 um field, looking along +z)."""
    D = load3d(); img, m, zc = D['soma_sec']
    c = np.array(m['centre_nm']) / 1000; c[2] = S['soma']['centre'][2] / 1000
    fov = 30; dist = (1850 * 8 / 1000 * 9 / 16 / 2) / math.tan(math.radians(fov / 2))   # same field as the last 2D frame
    return dict(focal=c, pos=c + np.array([0, 0, -dist]), up=(0, -1, 0), fov=fov)


def frame(t, W=1920, H=1080):
    sm = site('soma'); zs = sm['z']; zmid = min(zs, key=lambda z: abs(z * ZRES - S['soma']['centre'][2]))
    cx0, cy0 = sm['half_xy_nm'] / sm['em_res'][0], sm['half_xy_nm'] / sm['em_res'][0]
    if t < T['soma_scan'][0]:
        if t < 6:
            field_um = float(np.exp(lerp(np.log(110), np.log(24), ease(t / 6))))
        else:
            field_um = float(lerp(24, 14.8, ease((t - 6) / 8)))   # ends at the scan's 1850 px x 8 nm
        seg = ease(phase(t, 'soma_seg')); dc = ease(phase(t, 'soma_dcv') * 1.4)
        wm = site('wide_soma'); wz = wm['z'][0]; wc = wm['half_xy_nm'] / wm['em_res'][0]
        xf = ease((t - 4.8) / 1.2)                    # crossfade 64 nm overview -> 8 nm soma stack
        img = None
        if xf < 1:
            img = em_frame('wide_soma', wz, wc, wc, field_um * 1000 / wm['em_res'][0], W, H)
        if xf > 0:
            hi = em_frame('soma', zmid, cx0, cy0, field_um * 1000 / sm['em_res'][0], W, H, seg_a=seg,
                          dcv_a=1.0 if dc > 0 else 0, dcv_pop=dc)
            img = hi if img is None else Image.blend(img, hi, xf)
        img = caption(img, 'DNp32', 'a descending neuron, from brain to nerve cord', fade_win(t, 1.0, 8.6))
        img = caption(img, 'Dense core vesicles', 'neuropeptide-containing organelles made in the cell body', fade_win(t, 9.6, 14.0))
        img = plane_key(img, ease((t - 10.5) / 0.6))
        return img
    if t < T['to3d'][0]:
        # Out and back over +-10 stack images (+-30 sections, 1.35 um) at a steady pace, cross-fading between
        # neighbouring images so the scroll glides instead of jumping several sections per frame.
        x = phase(t, 'soma_scan'); i0 = zs.index(zmid)
        fi = min(max(i0 + 10 * math.sin(math.pi * x), 0), len(zs) - 1)
        ia = int(math.floor(fi)); ib = min(ia + 1, len(zs) - 1); w = fi - ia
        img = em_frame('soma', zs[ia], cx0, cy0, 1850, W, H, seg_a=1, dcv_a=1)
        if w > 0.02 and ib != ia:
            img = Image.blend(img, em_frame('soma', zs[ib], cx0, cy0, 1850, W, H, seg_a=1, dcv_a=1), w)
        img = plane_key(img, 1.0 - ease((t - 18.4) / 0.6))
        return caption(img, 'Section by section', 'electron microscopy, BANC', fade_win(t, 14.3, 18.7))
    if t < T['grow'][0]:
        x = ease(phase(t, 'to3d'))
        c0 = soma_view_cam(); c1 = orbit(SOMA, 120, -25, 35)
        cam = cam_lerp(c0, c1, x)
        ph = phase(t, 'to3d')
        img3 = render3d(W, H, cam, front=lerp(0.5, 14, x), soma_plane_a=1 - ease((ph - 0.5) / 0.5),
                        plane_a=ease((ph - 0.25) / 0.5), dcv_a=0.0)
        if ph < 0.15:                      # dissolve from the last 2D frame (with overlays) into the 3D slice
            img2 = em_frame('soma', zmid, cx0, cy0, 1850, W, H, seg_a=1, dcv_a=1)
            img3 = Image.blend(img2, img3, ease(ph / 0.15))
        return img3
    if t < T['full'][0]:
        x = phase(t, 'grow')
        front = 14 + (1245 - 14) * (ease(x) ** 1.6)
        f_, d_, az_, el_, ro_ = grow_params(t); cam = orbit(f_, d_, az_, el_, ro_)
        img = render3d(W, H, cam, front=front, plane_a=1 - ease((x - 0.25) / 0.4), dcv_a=1.0,
                       brain_a=0.11 * ease((x - 0.45) / 0.3))
        img = caption(img, 'Reconstruction from the soma', 'DCVs are trafficked out into the arbor', fade_win(t, 24, 36))
        return img
    if t < T['partner'][0]:
        x = phase(t, 'full')
        cam = orbit_lerp((CNS_C, D_SIDE_CNS, 15, 4, SIDE), (NEURON_C, D_NEURON, 80, 4, SIDE), ease(x))
        img = render3d(W, H, cam, front=None, plane_a=0, dcv_a=0.8, glow=False, dcv_size=0.75, brain_a=0.11 * (1 - ease((x - 0.4) / 0.6)))
        return caption(img, '891,228 dense core vesicles', 'predicted across one DNp32, brain to nerve cord', fade_win(t, 37.5, 42.8))
    if t < T['syn_dive'][0]:
        x = phase(t, 'partner'); cam = orbit(NEURON_C, D_NEURON, 80 + 30 * ease(x), 4, SIDE)
        img = render3d(W, H, cam, front=None, plane_a=0, dcv_a=lerp(1, 0.35, ease(x)), glow=False, mesh_op=lerp(1, 0.55, ease(x)),
                       partner_a=ease(x * 2), syn_a=ease((x - 0.4) * 2.5), syn_phase=t)
        return caption(img, 'Fast small-molecule transmission', 'DNp32 → DNge075, its top downstream partner', fade_win(t, 44, 48.8))
    if t < T['syn_em'][0]:
        x = ease(phase(t, 'syn_dive'))
        D = load3d(); m = site(SITE_D[0]); tgt = np.array(m['centre_nm']) / 1000
        d = float(np.exp(lerp(np.log(D_NEURON), np.log(6.0), x)))          # log-distance zoom, eased
        f = tgt + (NEURON_C - tgt) * (d - 6.0) / (D_NEURON - 6.0)            # aim converges in step with the zoom
        cam = orbit(f, d, 110, 4, SIDE)
        return render3d(W, H, cam, front=None, plane_a=0, dcv_a=0.35, glow=False, mesh_op=0.55, partner_a=1, syn_a=1, syn_phase=t)
    if t < T['dcv_em'][0]:
        return syn_scene(t, W, H)
    if t < T['outro'][0]:
        x = phase(t, 'dcv_em'); n, z = SITE_A; cx, cy = bbox_centre(n, z)
        field = lerp(900, 520, ease(x))
        img = em_frame(n, z, cx, cy, field, W, H, seg_a=ease(x * 4), dcv_a=1.0 if x > 0.3 else 0, dcv_pop=ease((x - 0.3) / 0.45))
        img = plane_key(img, ease((x - 0.45) / 0.15) * ease((1 - x) / 0.1))
        img = caption(img, 'Slow neuropeptide modulation', 'DCVs release neuropeptides that act beyond the synapse', fade_win(t, 59.5, 64.8))
        return img
    if t < T['c19'][0]:
        x = ease(phase(t, 'outro'))
        cam = orbit_lerp((NEURON_C, D_NEURON, 140, 4, SIDE), (BRAIN_C, D_CNS, 360, 0, 0.0), x)
        return render3d(W, H, cam, front=None, plane_a=0, dcv_a=1.0, glow=False, mesh_op=lerp(0.6, 0.9, x), dcv_size=1.2,
                        brain_a=0.11 * ease((phase(t, 'outro') - 0.35) / 0.5))
    if t < T['clusters'][0]:
        x = phase(t, 'c19')
        z = ease((t - (T['c19'][1] - 1.8)) / 1.8)                 # last 1.8 s: close in on the brain
        c0 = view_cam((BRAIN_C, D_CNS)); c1 = view_cam(BRAIN_VIEW)
        cam = orbit_lerp((BRAIN_C, D_CNS, 0, 0), (BRAIN_VIEW[0], BRAIN_VIEW[1], 0, BRAIN_EL), z)
        img = render3d(W, H, cam, front=None, plane_a=0, dcv_a=1 - ease(x / 0.2), glow=False, brain_a=0.08,
                       cluster='C19', cluster_a=ease((x - 0.08) / 0.25), cord_a=1 - ease(z / 0.7))
        img = title_top(img, 'C19', cluster_name('C19'), ease((z - 0.5) / 0.5))   # once on the brain (the caption names it before)
        return caption(img, "DNp32's cluster: C19 lateral horn centrifugal", 'DCV-rich cell types with similar connectivity',
                       fade_win(t, T['c19'][0] + 0.6, T['c19'][1] - 1.4))
    if t < T['banc_heat'][0]:
        sch = cluster_schedule(); a0, b0 = T['clusters']
        seg = next((g for g in sch if g[0] <= t < g[1]), sch[-1]); u = (t - seg[0]) / (seg[1] - seg[0])
        def r(cam, c=None, dn=False, ca=1.0):
            return render3d(W, H, cam, front=None, plane_a=0, dcv_a=0, mesh_op=1.0 if dn else 0, glow=False,
                            brain_a=0.08, cluster=c, cord_a=ca)
        kind = seg[2]
        if kind == 'c':
            c, v = seg[3]; cam = view_cam(v); idx = sch.index(seg); ca = 0.0 if v is BRAIN_VIEW else 1.0
            img = r(cam, c, ca=ca); ta = 1.0
            if idx == 0 and u < 0.35:                            # dissolve from C19 (with DNp32) into C1
                w = ease(u / 0.35); img = Image.blend(r(cam, 'C19', dn=True, ca=ca), img, w)
                img = title_top(img, 'C19', cluster_name('C19'), 1 - ease(w / 0.5)); ta = ease((w - 0.5) / 0.5)
            elif u > 0.8 and idx + 1 < len(sch) and sch[idx + 1][2] == 'c':     # quick dissolve to the next cluster
                nxt = sch[idx + 1][3][0]; w = ease((u - 0.8) / 0.2); img = Image.blend(img, r(cam, nxt, ca=ca), w)
                img = title_top(img, nxt, cluster_name(nxt), ease((w - 0.5) / 0.5)); ta = 1 - ease(w / 0.5)
            img = title_top(img, c, cluster_name(c), ta)
        elif kind == 'move':                                     # camera glides from the brain down to the cord
            c_out, c_in = seg[3]; w = ease(u)
            cam = orbit_lerp((BRAIN_VIEW[0], BRAIN_VIEW[1], 0, BRAIN_EL), (VNC_VIEW[0], VNC_VIEW[1], 0, 0), w)
            ca = ease(u / 0.5)
            img = Image.blend(r(cam, c_out, ca=ca), r(cam, c_in, ca=ca), ease((u - 0.3) / 0.4))
            img = title_top(img, c_out, cluster_name(c_out), 1 - ease(u / 0.35))
            img = title_top(img, c_in, cluster_name(c_in), ease((u - 0.65) / 0.35))
        else:                                                    # pull back to the whole CNS for the heatmap
            c = seg[3]; w = ease(u)
            cam = orbit_lerp((VNC_VIEW[0], VNC_VIEW[1], 0, 0), (BRAIN_C, D_CNS, 0, 0), w)
            img = Image.blend(r(cam, c), r(cam), ease(u / 0.6))
            img = title_top(img, c, cluster_name(c), 1 - ease(u / 0.4))
        return caption(img, '35 connectivity clusters', 'of DCV-rich cell types', fade_win(t, a0 + 0.3, b0 - BACK))
    # ---- heatmaps (2D). World -> screen as in the frontal 3D view, so the cut from the outline lines up.
    s3 = H / (2 * D_CNS * math.tan(math.radians(15)))
    def banc_xform():                                   # BANC bins span x 81-962, y 37-1123 um: centre them, 90% of the height
        sc = 0.90 * H / (1123 - 37)
        return W / 2 - sc * (81 + 962) / 2, H / 2 - sc * (37 + 1123) / 2, sc
    # side by side: one scale fitting BANC (881 um wide, ~1090 tall) and FAFB (830 wide) with a gap
    ss = min(0.90 * W / (881 + 830 + 90), 0.80 * H / 1090)
    left = (W - ss * (881 + 830 + 90)) / 2; top = 0.13 * H
    bx_side = (left - ss * 81, top - ss * 37, ss)                            # BANC bins start at x 81, y 37 um
    fx_side = (left + ss * (881 + 90) - ss * 83, top - ss * 35, ss)         # FAFB bins start at x 83, y 35 um
    if t < T['side'][0]:
        x = phase(t, 'banc_heat'); c = np.zeros((H, W, 3), np.float32)
        ox, oy, sc = banc_xform(); place_heat(c, 'banc', ox, oy, sc, ease(x / 0.25))
        img = Image.fromarray(c.astype(np.uint8))
        if x < 0.25:                                                         # dissolve from the 3D outline
            out = render3d(W, H, orbit(BRAIN_C, D_CNS, 0, 0), front=None, plane_a=0, dcv_a=0, mesh_op=0, glow=False, brain_a=0.08)
            img = Image.blend(out, img, ease(x / 0.25))
        img = heat_key(img, ease((x - 0.2) / 0.2))
        return caption(img, 'Dense core vesicles across\nthe brain and nerve cord', '225 million predicted DCVs, BANC',
                       fade_win(t, T['banc_heat'][0] + 1.0, T['banc_heat'][1] - 0.2), pos='mid', xfrac=0.03)
    if t < T['card'][0]:
        x = phase(t, 'side'); m = ease(min(1, x / 0.45)); c = np.zeros((H, W, 3), np.float32)
        b0 = banc_xform(); ob = [lerp(b0[i], bx_side[i], m) for i in range(3)]
        place_heat(c, 'banc', *ob)
        fa = ease((x - 0.25) / 0.35); slide = (1 - fa) * 0.25 * W
        place_heat(c, 'fafb', fx_side[0] + slide, fx_side[1], fx_side[2], fa)
        img = Image.fromarray(c.astype(np.uint8))
        img = label_at(img, left + ss * 881 / 2, top - 0.075 * H, 'BANC', ease((x - 0.45) / 0.15))
        img = label_at(img, left + ss * (881 + 90 + 830 / 2), top - 0.075 * H, 'FAFB', ease((x - 0.45) / 0.15))
        img = heat_key(img, ease((1 - x) / 0.06))
        return caption(img, 'Comprehensive DCV detections\nacross two connectomes', '225 million (BANC) and 211 million (FAFB) predicted DCVs',
                       fade_win(t, T['side'][0] + 3.2, T['side'][1] - 0.2), pos='mid', xfrac=0.53)
    return end_card(t, W, H)


def syn_scene(t, W, H):
    """EM at synapse D: DNp32 (orange) and PLP095 (green) outlined; a signal travels to the T-bar and crosses."""
    x = phase(t, 'syn_em'); n, z = SITE_D; m = site(n)
    s = syn(); s = s[(s.pre == DNP32) & (s.post == PLP095)]; r = s.iloc[((s.z / ZRES - z).abs()).argsort()[:1]]
    er = m['em_res'][0]; c = m['centre_nm']; half = m['half_xy_nm']
    sx, sy = (r.x.values[0] - (c[0] - half)) / er, (r.y.values[0] - (c[1] - half)) / er
    qx, qy = (r.post_pt_position_x.values[0] - (c[0] - half)) / er, (r.post_pt_position_y.values[0] - (c[1] - half)) / er
    bx, by = bbox_centre(n, z, 1)
    # Anchor on the annotated synapse (table pre point = T-bar side). The signal runs from inside the DNp32 bouton to
    # it, then into the piece of DNge075 nearest the postsynaptic point on this section.
    e_, l_, _ = em_section(n, z)
    A = (l_ == 1).astype(np.uint8); B = (l_ == 2).astype(np.uint8)
    nb, lab, st, cen = cv2.connectedComponentsWithStats(B)
    if nb > 1:
        ys, xs = np.nonzero(B); j = int(np.argmin((xs - qx) ** 2 + (ys - qy) ** 2))
        kB = lab[ys[j], xs[j]]; py_, px_ = np.nonzero(lab == kB)
        qx, qy = float(np.median(px_)), float(np.median(py_))
        if math.hypot(qx - sx, qy - sy) > 150: qx, qy = lerp((sx, sy), (qx, qy), 150 / math.hypot(qx - sx, qy - sy))
        # Crossing point = middle of the contact between the DNp32 bouton and that DNge075 process (user's mark on 2000)
        Bk = (lab == kB).astype(np.uint8); cont = cv2.dilate(A, np.ones((7, 7), np.uint8)) & cv2.dilate(Bk, np.ones((7, 7), np.uint8))
        cy_, cx_ = np.nonzero(cont)
        if len(cx_) > 10:
            sx, sy = float(np.median(cx_)), float(np.median(cy_))
            d_ = np.array([qx - sx, qy - sy]); d_ = d_ / max(1e-6, np.linalg.norm(d_))
            qx, qy = sx + 45 * d_[0], sy + 45 * d_[1]                     # just inside the process
    ya, xa = np.nonzero(A & (cv2.dilate((np.hypot(*np.mgrid[:A.shape[0], :A.shape[1]][::-1] - np.array([sx, sy])[:, None, None]) < 160).astype(np.uint8), np.ones((3, 3), np.uint8)) > 0))
    if len(xa): bx, by = float(np.median(xa)), float(np.median(ya))   # DNp32 bouton just behind the synapse
    cx, cy = lerp((bx, by), (sx, sy), 0.5)
    field = lerp(1100, 560, ease(x * 1.6))

    def extra(rgb, M, sc):
        Hh, Ww = rgb.shape[:2]
        P = lambda u, v: (u * sc + M[0, 2], v * sc + M[1, 2])
        # pulse: from inside the bouton to the T-bar (0.35-0.6), then a flash crossing into PLP095 (0.6-0.8), repeat once
        pre = np.zeros((Hh, Ww), np.float32); post = np.zeros((Hh, Ww), np.float32)
        for k0 in (0.32, 0.66):
            u = (x - k0) / 0.22
            if 0 <= u <= 1.25:
                if u <= 0.7:                                    # travels through the DNp32 bouton to the T-bar
                    w = u / 0.7; px_, py_ = P(*lerp((bx, by), (sx, sy), ease(w)))
                    cv2.circle(pre, (int(px_), int(py_)), int(26 * sc), 1.0, -1, cv2.LINE_AA)
                else:                                           # flashes across into DNge075, confined to its profile
                    w = (u - 0.7) / 0.55; px_, py_ = P(*lerp((sx, sy), (qx, qy), w))
                    cv2.circle(post, (int(px_), int(py_)), int((20 + 70 * w) * sc), float(1 - w * 0.5), -1, cv2.LINE_AA)
        pre = cv2.GaussianBlur(pre, (0, 0), 10 * sc)
        post = cv2.GaussianBlur(post, (0, 0), 8 * sc)
        if post.max() > 0:
            pm = cv2.warpAffine((l_ == 2).astype(np.float32), M, (Ww, Hh), flags=cv2.INTER_LINEAR)
            pm = cv2.GaussianBlur(pm, (0, 0), 2 * sc); post = post * pm
        lay = np.clip(np.maximum(pre, post)[..., None] * 1.6, 0, 1)
        return rgb * (1 - 0.75 * lay) + SIGNAL * 0.75 * lay

    img = em_frame(n, z, cx, cy, field, W, H, seg_a=ease(x * 5), partner_a=ease(x * 5 - 0.5), dcv_a=0, extra=extra)
    img = caption(img, 'Fast, point-to-point', 'a T-bar active zone passes the signal to DNge075', fade_win(t, 52.5, 57.8))
    return img


def end_card(t, W, H):
    x = phase(t, 'card'); s = W / 1920
    im = Image.new('RGB', (W, H), (0, 0, 0)); d = ImageDraw.Draw(im)
    a = int(255 * ease(x * 3) * ease((1 - x) * 4))
    f1 = ImageFont.truetype(FONTB, int(84 * s)); f2 = ImageFont.truetype(FONT, int(38 * s)); f3 = ImageFont.truetype(FONT, int(26 * s))
    def ctext(y, txt, f, col):
        w = d.textlength(txt, font=f); d.text(((W - w) / 2, y), txt, font=f, fill=tuple(int(c * a / 255) for c in col))
    # one centred line, the two channels in their video colours: synaptic (white, as the synaptic signal), neuropeptide (DCV yellow)
    fh = ImageFont.truetype(FONTB, int(72 * s))
    parts = [('Neurotransmission, ', (235, 235, 235)), ('Fast', (255, 255, 255)), (' and ', (235, 235, 235)),
             ('Slow', (255, 214, 10))]                       # Slow in the DCV yellow: the neuropeptide side
    x0 = (W - sum(d.textlength(p, font=fh) for p, _ in parts)) / 2; y = H * 0.44
    for p, col in parts:
        d.text((x0, y), p, font=fh, fill=tuple(int(c * a / 255) for c in col)); x0 += d.textlength(p, font=fh)
    ctext(H * 0.80, 'Azatian and Delgado et al. (2026) Dense core vesicles map neuropeptide signaling across the fly brain-and-cord',
          f3, (200, 200, 200))
    ctext(H * 0.80 + 42 * s, 'EM: BANC (brain and nerve cord) · FAFB / FlyWire 783', f3, (160, 160, 160))
    return im


if __name__ == '__main__':
    ts = [float(a) for a in sys.argv[1:]] or [2]
    for tt in ts:
        frame(tt).save(os.path.join('/tmp', f'sb_{tt:05.1f}.png')); print('frame', tt, flush=True)
