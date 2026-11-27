"""
fetch_vesiclepy.py

Download VesiclePy's labelled large-vesicle data (Hydra vulgaris, high-pressure frozen,
serial-section SEM; files tagged 30-8-8 = 30 x 8 x 8 nm, z y x) at a pinned commit, check
the files, and convert them to the zarr layout eval/scripts/evaluate_model.py reads
(volumes/em, volumes/dcv_annot, volumes/cell_seg).

Source: https://github.com/PytorchConnectomics/VesiclePy @ d5d65fa (MIT licence; the notice
is copied next to the data as LICENSE-VesiclePy.txt). Paper: Adhinarta et al., VesiclePy,
PLoS Comput Biol (doi:10.1371/journal.pcbi.1013499).

What VesiclePy ships with labels (inventory, checked 2026-11-19):
  7-13  one volume, 80 x 1000 x 1000 voxels (2.4 x 8 x 8 um): EM (already CLAHE-enhanced;
        md5-identical to ves_seg/sample/7-13_clahe.h5; the raw EM is not shipped), the
        large-vesicle segmentation ground truth (vesicle_big = ves_seg/sample/7-13_ves.h5)
        and a neuron mask (ids 2 and 62).
        TWO DEFECTS, so 7-13 is used as BINARY large-vesicle ground truth only:
        (a) vesicle_big is uint8 and its ids have wrapped: 211 of its 254 ids are 2-20
            separate objects (507 26-connected objects in all);
        (b) 7-13_lv_label.txt (1 CV 169, 2 DV 43, 3 DVH 42) is NOT human labelling: its id
            sets equal ves_cls/results/7-13/{CV,DV,DVH} (the classifier's predict output),
            computed on patches centred on the merged ids' bounding boxes.
  SHL55 2,768 per-vesicle patches (5 x 31 x 31 voxels, z y x, the vesicle's own mask) with
        HUMAN class labels (label.h5, aligned by position as ves_cls does: 652 CV,
        2,156 DV, 34 DVH and 11 unlabelled among the first 2,768 entries). No full volume.
        VesiclePy's classifier reproduces its paper's 83.6% accuracy on these labels.
  11-5  240 patches, no label file.

Labels: CV = clear vesicle; DV = dense-core vesicle; DVH = dense-core vesicle with a halo
(the paper's DCV and DCVH). Only LARGE vesicles are labelled (the paper sets small vesicles
at < 80 nm diameter; those are not in vesicle_big). Outputs:

  vesiclepy_7-13_large.zarr   volumes/em, volumes/dcv_annot (= all large vesicles, any
                              class), volumes/cell_seg (= the neuron mask), and
                              volumes/vesicle_ids (26-connected re-labelling; evaluate_model
                              ignores it). List: vesiclepy_large.lst
  shl55_patches.npz           im, mask (n, 5, 31, 31) and label (n,) for score_shl55_patches.py

Usage (from eval/):
    python external/vesiclepy/fetch_vesiclepy.py --out external/vesiclepy/data
    python external/vesiclepy/fetch_vesiclepy.py --out ... --vesiclepy-dir /path/to/VesiclePy  # a clone at d5d65fa
"""

import argparse
import hashlib
import shutil
import sys
import urllib.request
from pathlib import Path

import h5py
import numpy as np
import zarr
from scipy import ndimage as ndi

COMMIT = "d5d65fa104a4e3e7496606bdd455b8539b274bbf"
RAW = f"https://raw.githubusercontent.com/PytorchConnectomics/VesiclePy/{COMMIT}/"
FILES = {  # path in the repo -> md5
    "LICENSE": "253d7fb5a0c78591f9cc1ed6923d16dd",
    "data/sample/vesicle_im_7-13_30-8-8.h5": "1ae98c7ee105ce4dcbc9aab86720217e",
    "data/sample/vesicle_big_7-13_30-8-8.h5": "7602fac394ede8a25b4eb06eae92e942",
    "ves_analysis/sample/sample_data/7-13_mask.h5": "9a67b3880f5c4be9b6d5a434f2a16db7",
    "ves_cls/data/SHL55/im.h5": "477739526a6a0446533b54eab1356f8e",
    "ves_cls/data/SHL55/mask.h5": "4b601e5058393d266dc9412b3d56ba0f",
    "ves_cls/data/SHL55/label.h5": "233df88f0cf6ff9549931f51b76712c9",
}
VOXEL_SIZE_NM = (30, 8, 8)
CLASSES = {1: "CV", 2: "DV", 3: "DVH"}


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def get_files(raw_dir, clone):
    raw_dir.mkdir(parents=True, exist_ok=True)
    for rel, want in FILES.items():
        dst = raw_dir / rel
        if not dst.exists():
            dst.parent.mkdir(parents=True, exist_ok=True)
            if clone is not None:
                shutil.copyfile(clone / rel, dst)
            else:
                print(f"  downloading {rel}")
                urllib.request.urlretrieve(RAW + rel, dst)
        got = md5(dst)
        if got != want:
            raise SystemExit(f"{rel}: md5 {got}, expected {want} (wrong commit or a damaged download)")
    print(f"  {len(FILES)} files present, md5 checked (VesiclePy @ {COMMIT[:7]})")


def write_zarr(path, arrays, attrs):
    """Zarr v2 on disk (what the ground-truth zarrs use), with zarr-python 2 or 3."""
    if path.exists():
        shutil.rmtree(path)
    v3 = int(zarr.__version__.split(".")[0]) >= 3
    root = zarr.open_group(str(path), mode="w", **({"zarr_format": 2} if v3 else {}))
    vols = root.create_group("volumes")
    for name, arr in arrays.items():
        make = vols.create_array if v3 else vols.create_dataset
        a = make(name, shape=arr.shape, dtype=arr.dtype, chunks=(16, 256, 256))
        a[:] = arr
        a.attrs["resolution"] = list(VOXEL_SIZE_NM)
    root.attrs.update(attrs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, type=Path, help="output directory (raw/ and the zarrs)")
    ap.add_argument("--vesiclepy-dir", type=Path, default=None, help="copy from a local clone instead of downloading")
    a = ap.parse_args()

    raw = a.out / "raw"
    get_files(raw, a.vesiclepy_dir)
    shutil.copyfile(raw / "LICENSE", a.out / "LICENSE-VesiclePy.txt")

    def h5(rel):
        with h5py.File(raw / rel, "r") as f:
            return f["main"][:]

    em = h5("data/sample/vesicle_im_7-13_30-8-8.h5")
    big = h5("data/sample/vesicle_big_7-13_30-8-8.h5")
    cell = (h5("ves_analysis/sample/sample_data/7-13_mask.h5") > 0).astype(np.uint8)
    ids, n = ndi.label(big > 0, structure=np.ones((3, 3, 3)))
    print(f"  7-13: em {em.shape} {em.dtype}; {len(np.unique(big)) - 1} shipped ids -> {n} "
          f"26-connected large vesicles; neuron mask {int(cell.sum()):,} voxels")
    attrs = dict(
        source="VesiclePy (github.com/PytorchConnectomics/VesiclePy)",
        commit=COMMIT,
        licence="MIT, see LICENSE-VesiclePy.txt",
        organism="Hydra vulgaris (high-pressure frozen, serial-section SEM)",
        voxel_size_nm=list(VOXEL_SIZE_NM),
        em_note="EM as shipped: already CLAHE-enhanced (clip 2.0, 7x7 tiles); raw EM not released",
        dcv_annot="ALL labelled large vesicles (any class): no human class labels exist for 7-13",
        labelled="large vesicles only (small vesicles < 80 nm are not in vesicle_big)",
    )
    path = (a.out / "vesiclepy_7-13_large.zarr").resolve()
    write_zarr(path, dict(em=em, dcv_annot=(big > 0).astype(np.uint8), cell_seg=cell,
                          vesicle_ids=ids.astype(np.uint16)), attrs)
    (a.out / "vesiclepy_large.lst").write_text(f"'{path}'\n")
    print(f"  wrote {path.name} and vesiclepy_large.lst")

    im, mk = h5("ves_cls/data/SHL55/im.h5"), h5("ves_cls/data/SHL55/mask.h5")
    lab = h5("ves_cls/data/SHL55/label.h5")[: len(im)]  # ves_cls pairs labels with patches by position
    np.savez_compressed(a.out / "shl55_patches.npz", im=im, mask=mk, label=lab)
    counts = {CLASSES[c]: int((lab == c).sum()) for c in CLASSES}
    print(f"  wrote shl55_patches.npz: {len(im)} patches {counts}, {int((lab == 0).sum())} unlabelled")


if __name__ == "__main__":
    sys.exit(main())
