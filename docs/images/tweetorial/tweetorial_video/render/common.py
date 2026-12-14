"""BANC data access for the DNp32 video (same interface as the FAFB version's common.py)."""
import json, os, numpy as np, pandas as pd
from PIL import Image
ROOT = os.environ.get('DNP32_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
F = os.path.join(ROOT, 'fetch')
DNP32 = 720575941472733451
PLP095 = PARTNER = 720575941537495322      # DNge075, DNp32's top downstream partner in BANC (name kept for the scene code)
ZRES = 45.0                                # BANC section thickness, nm
_dcv = None


def dcv():
    global _dcv
    if _dcv is None:
        p2 = os.path.join(ROOT, 'work', 'dcv_2d.parquet')
        d = pd.read_parquet(p2) if os.path.exists(p2) else pd.read_parquet(os.path.join(ROOT, 'data', 'dnp32_banc_dcv_slim.parquet'))
        _dcv = d[(d.root_id == DNP32) & ~d.low_purity]
    return _dcv


def syn():
    """DNp32 synapses; x, y, z = presynaptic point (nm), post_pt_position_* = postsynaptic point."""
    s = pd.read_parquet(os.path.join(F, 'dnp32_banc_synapses.parquet'))
    s['pre'] = s.pre.astype('uint64'); s['post'] = s.post.astype('uint64')
    return s.rename(columns={'pre_x': 'x', 'pre_y': 'y', 'pre_z': 'z', 'post_x': 'post_pt_position_x',
                             'post_y': 'post_pt_position_y', 'post_z': 'post_pt_position_z'})


def site(name):
    return json.load(open(os.path.join(F, name, 'meta.json')))
