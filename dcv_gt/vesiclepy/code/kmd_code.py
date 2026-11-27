"""kmd_code.py -- load KMD's own scoring and instancing functions, verbatim, read-only (ROADMAP §766).

Why this exists: KMD's eval/scripts/evaluate_model.py imports train/models.py and
inference/pipeline/utils.py, and those import packages our O2 venv lacks (caveclient,
trimesh, meshparty, torchio) for code the scorer never calls. Rather than reimplement his
functions (and risk drift from the numbers he published), we parse his files with `ast`,
pull out only the top-level definitions the scorer needs, and execute THEIR SOURCE TEXT
unchanged in one namespace. KMD's tree is never written to.

Functions provided (names exactly as in KMD's files):
  from evaluate_model.py : read_lst, load_model, predict_slice, pipeline_instance_labels,
                           gt_instance_labels, apparent_diameters, instance_metrics, prf
  from pipeline/utils.py : _process_single_slice, stitch_2d_labels_to_3d, seed_params
  from train/models.py   : UNet

Usage:
    from kmd_code import load_kmd_namespace
    kmd = load_kmd_namespace("/n/data3_vast/.../kd193/banc_dcv")
    labels = kmd["pipeline_instance_labels"](prob, 0.8, 8.0)
"""
import ast
import os
import re
import sys

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
import zarr
from scipy import ndimage as ndi
from skimage.feature import peak_local_max
from skimage.measure import label as sk_label
from skimage.morphology import disk
from skimage.segmentation import watershed

# top-level names to lift from each of KMD's files (relative to his repo root)
NAMES_BY_FILE = {
    "inference/pipeline/utils.py": [
        "SEED_MIN_DISTANCE_NM", "SEED_SMOOTH_SIGMA_NM", "GRID_NM", "seed_params",
        "SEED_MIN_DISTANCE", "_process_single_slice", "UnionFind", "stitch_2d_labels_to_3d",
    ],
    "train/models.py": ["UNet"],
    "eval/scripts/evaluate_model.py": [
        "PIPELINE_IOU_THRESH", "PIPELINE_MIN_OVERLAP_PX", "pipeline_instance_labels",
        "_LST_LINE", "read_lst", "load_model", "predict_slice", "gt_instance_labels",
        "_keep_whole_by_roi", "apparent_diameters", "instance_metrics", "prf",
    ],
}


def _lift(source_path, names):
    """Return the source text of the named top-level statements, in file order."""
    with open(source_path) as handle:
        source_text = handle.read()
    tree = ast.parse(source_text)
    wanted = set(names)
    found = set()
    chunks = []
    for node in tree.body:
        node_names = set()
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            node_names = {node.name}
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    node_names.add(target.id)
                elif isinstance(target, ast.Tuple):
                    node_names.update(t.id for t in target.elts if isinstance(t, ast.Name))
        hit = node_names & wanted
        if hit:
            # keep decorators (e.g. @torch.no_grad()) by starting at the first decorator line
            start = min([node.lineno] + [d.lineno for d in getattr(node, "decorator_list", [])])
            chunks.append("\n".join(source_text.splitlines()[start - 1:node.end_lineno]))
            found |= hit
    missing = wanted - found
    if missing:
        # never fall back silently: a renamed function upstream means we no longer
        # reproduce KMD's scoring, and every number downstream would be suspect
        raise RuntimeError(f"{source_path}: could not find {sorted(missing)} -- KMD's code "
                           "changed; re-check kmd_code.NAMES_BY_FILE before scoring anything")
    return "\n\n".join(chunks)


def load_kmd_namespace(kmd_repo):
    """Execute the lifted KMD source in one namespace and return it (a dict)."""
    namespace = dict(
        np=np, torch=torch, nn=nn, F=F, zarr=zarr, ndi=ndi, os=os, re=re, sys=sys,
        peak_local_max=peak_local_max, sk_label=sk_label, disk=disk, watershed=watershed,
        HAVE_PIPELINE_POSTPROC=True,
    )
    for relative_path, names in NAMES_BY_FILE.items():
        code_text = _lift(os.path.join(kmd_repo, relative_path), names)
        exec(compile(code_text, f"<kmd:{relative_path}>", "exec"), namespace)
    return namespace
