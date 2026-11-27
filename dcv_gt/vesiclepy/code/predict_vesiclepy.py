"""predict_vesiclepy.py -- VesiclePy zero-shot network output on the painted soma GT (ROADMAP §766).

Steps per cutout, as VesiclePy's README and tools/ describe them:
  1. Input = em_zctx (the 6 GT sections plus one real section each side, 8 x Y x X, uint8).
     The cutouts are ALREADY 8 nm in xy (FAFB cut from the 8 nm mip, BANC decimated from
     4 nm), which is VesiclePy's xy resolution, so NO xy resampling is done and the network
     output lies on the GT grid voxel for voxel: no interpolation back is needed.
     z is kept native (FAFB 40 nm, BANC 45 nm; VesiclePy was trained at 30 nm). This is a
     known mismatch, stated in every record.
  2. CLAHE per section with VesiclePy's own settings (ves_seg/tools/clahe.py:
     cv2.createCLAHE(clipLimit=2.0, tileGridSize=(7, 7))).
  3. VesiclePy's network input is 9 sections; 8 is too few, so ONE section is reflected onto
     each end (10 sections). Those two padded sections are dropped from the output.
  4. Inference through VesiclePy's own entry point (ves_seg/scripts/main.py --inference) with
     its configs (03_base.yaml + bcd_config.yaml: stride [4, 32, 32], gaussian blending,
     4-fold test-time augmentation, 'mean') and released checkpoint_1000000.pth.tar, built
     the way tools/process.py:do_inference builds it, except that the distance target string
     gets a sixth field (erosion 0) for the legacy PyTC parser (see run_vesiclepy). No watershed here: vpy_postproc.py
     runs bcd_watershed so its thresholds can be swept.

Outputs:
  <out_dir>/inputs/<dataset>/<cutout>_clahe.h5  (10, Y, X) uint8, the network input
  <out_dir>/preds/vpy/<dataset>/<cutout>.npy    (3, 8, Y, X) uint8: [foreground, contour,
                                                 distance] over the 8 real em_zctx sections
                                                 (index 1..6 = the 6 GT sections)

    python predict_vesiclepy.py --kmd-repo KD --vesiclepy VPY --cmp CMP --dataset fafb [--only NAME]
    fine-tuned fold model:  ... --checkpoint <cmp>/ft/ft/fafb/f0/chosen.pth.tar --pred-name vpyft --fold 0
"""
import argparse
import os
import shutil
import subprocess
import sys
import time

import cv2
import h5py
import numpy as np
import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpy_common import cv_test_cutouts, load_cutout  # noqa: E402

CLAHE_CLIP_LIMIT = 2.0        # ves_seg/tools/clahe.py defaults
CLAHE_TILE_GRID = (7, 7)
Z_PAD = 1                     # sections reflected onto each end to reach the 9-section input
BATCH_SIZE = 128              # inference batch; does not change the output


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kmd-repo", required=True)
    parser.add_argument("--vesiclepy", required=True, help="VesiclePy repo checkout")
    parser.add_argument("--cmp", required=True, help="comparison working directory on data1")
    parser.add_argument("--dataset", required=True, choices=["fafb", "banc"])
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--only", default=None)
    parser.add_argument("--checkpoint", default=None,
                        help="model checkpoint (default: VesiclePy's released checkpoint_1000000)")
    parser.add_argument("--pred-name", default="vpy",
                        help="output set: <cmp>/preds/<pred-name>/<dataset>/ (fine-tuned: vpyft)")
    parser.add_argument("--fold", type=int, default=None,
                        help="only the cutouts of this CV test fold (a fine-tuned fold model)")
    return parser.parse_args()


def clahe_volume(volume):
    clahe = cv2.createCLAHE(clipLimit=CLAHE_CLIP_LIMIT, tileGridSize=CLAHE_TILE_GRID)
    return np.stack([clahe.apply(np.ascontiguousarray(section)) for section in volume])


def run_vesiclepy(args, input_h5, work_dir, output_name):
    """VesiclePy tools/process.py:do_inference, minus the watershed."""
    seg_dir = os.path.join(args.vesiclepy, "ves_seg")
    with open(os.path.join(seg_dir, "configs", "03_base.yaml")) as handle:
        config_base = yaml.safe_load(handle)
    config_base["INFERENCE"]["INPUT_PATH"] = os.path.dirname(input_h5)
    config_base["INFERENCE"]["IMAGE_NAME"] = os.path.basename(input_h5)
    config_base["INFERENCE"]["OUTPUT_PATH"] = work_dir
    config_base["INFERENCE"]["OUTPUT_NAME"] = output_name
    config_base["INFERENCE"]["SAMPLES_PER_BATCH"] = BATCH_SIZE
    # the training-data paths in 03_base.yaml point at the authors' cluster; inference never
    # reads them, but main.py creates DATASET.OUTPUT_PATH, so point it at our work dir
    config_base["DATASET"]["OUTPUT_PATH"] = work_dir
    with open(os.path.join(work_dir, "base.yaml"), "w") as handle:
        handle.write(yaml.dump(config_base))
    with open(os.path.join(seg_dir, "configs", "bcd_config.yaml")) as handle:
        config_extra = yaml.safe_load(handle)
    # VesiclePy's distance target string '5-3d-1-0-1.0' has 5 fields; the legacy PyTC pinned
    # here (8f242a5a) parses 6 (it added an 'erosion' field, commit d78e7500) and raises on 5.
    # At inference the string only sets the channel split (quant 0 -> 1 channel), so we append
    # erosion 0 (none). Training targets are never built here. Stated in the record.
    target_opt = config_extra["MODEL"]["TARGET_OPT"]
    patched = [t + "-0" if t.startswith("5-") and len(t.split("-")) == 5 else t for t in target_opt]
    if patched != target_opt:
        print(f"WARNING: TARGET_OPT {target_opt} -> {patched} (legacy PyTC 6-field parser)",
              file=sys.stderr, flush=True)
    config_extra["MODEL"]["TARGET_OPT"] = patched
    with open(os.path.join(work_dir, "extra.yaml"), "w") as handle:
        handle.write(yaml.dump(config_extra))
    checkpoint = args.checkpoint or os.path.join(seg_dir, "outputs", "checkpoint_1000000.pth.tar")
    cmd = [args.python, "scripts/main.py",
           "--config-base", os.path.join(work_dir, "base.yaml"),
           "--config-file", os.path.join(work_dir, "extra.yaml"),
           "--checkpoint", checkpoint, "--inference",
           "SYSTEM.NUM_CPUS", "2", "SYSTEM.NUM_GPUS", "1",
           "SYSTEM.DISTRIBUTED", "False", "SYSTEM.PARALLEL", "DP"]
    log_path = os.path.join(work_dir, "inference.log")
    with open(log_path, "w") as log:
        result = subprocess.run(cmd, cwd=seg_dir, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        raise RuntimeError(f"VesiclePy inference failed (rc {result.returncode}); see {log_path}")
    output_path = os.path.join(work_dir, output_name)
    if not os.path.exists(output_path):
        # the legacy PyTC inference appends its test-augmentation tag to OUTPUT_NAME
        # (pilot 60163432 wrote <name>_pred_xy.h5 for <name>_pred.h5). Accept exactly one
        # such file and say so; anything else is an error.
        stem = os.path.splitext(output_name)[0]
        candidates = sorted(f for f in os.listdir(work_dir)
                            if f.startswith(stem + "_") and f.endswith(".h5"))
        if len(candidates) != 1:
            raise RuntimeError(f"VesiclePy wrote no {output_name} in {work_dir}; "
                               f"candidates {candidates} (see {log_path})")
        print(f"WARNING: VesiclePy output is {candidates[0]}, not {output_name} "
              "(legacy PyTC suffix); reading it", file=sys.stderr, flush=True)
        output_path = os.path.join(work_dir, candidates[0])
    with h5py.File(output_path, "r") as handle:
        return handle[list(handle.keys())[0]][:]


def main():
    args = parse_args()
    input_dir = os.path.join(args.cmp, "inputs", args.dataset)
    pred_dir = os.path.join(args.cmp, "preds", args.pred_name, args.dataset)
    work_root = os.path.join(args.cmp, "tmp", f"{args.pred_name}_infer", args.dataset)
    for d in (input_dir, pred_dir, work_root):
        os.makedirs(d, exist_ok=True)

    cutouts = cv_test_cutouts(args.kmd_repo, args.dataset)
    if args.only:
        cutouts = [c for c in cutouts if c[1] == args.only]
        if not cutouts:
            raise RuntimeError(f"--only {args.only}: not in any {args.dataset} CV test list")
    if args.fold is not None:
        cutouts = [c for c in cutouts if c[0] == args.fold]
    print(f"checkpoint {args.checkpoint or 'released checkpoint_1000000'}; {len(cutouts)} cutouts "
          f"-> {pred_dir}", flush=True)

    for fold, name, zarr_path in cutouts:
        out_path = os.path.join(pred_dir, f"{name}.npy")
        if os.path.exists(out_path):
            print(f"  {name}: exists, skipped", flush=True)
            continue
        start = time.time()
        cutout = load_cutout(zarr_path)
        enhanced = clahe_volume(cutout["em_zctx"])                       # (8, Y, X)
        padded = np.pad(enhanced, ((Z_PAD, Z_PAD), (0, 0), (0, 0)), mode="reflect")
        input_h5 = os.path.join(input_dir, f"{name}_clahe.h5")
        if os.path.exists(input_h5):
            # the zero-shot run wrote it and the fine-tune trained on it: never rewrite, only check
            with h5py.File(input_h5, "r") as handle:
                if not np.array_equal(handle["main"][:], padded):
                    raise RuntimeError(f"{input_h5} differs from the CLAHE input computed now")
        else:
            with h5py.File(input_h5, "w") as handle:
                handle.create_dataset("main", data=padded, compression="gzip")
        work_dir = os.path.join(work_root, name)
        os.makedirs(work_dir, exist_ok=True)
        output = run_vesiclepy(args, input_h5, work_dir, f"{name}_pred.h5")
        expected = (3,) + padded.shape
        if output.shape != expected or output.dtype != np.uint8:
            raise RuntimeError(f"{name}: VesiclePy output {output.shape} {output.dtype}, "
                               f"expected {expected} uint8")
        output = output[:, Z_PAD:output.shape[1] - Z_PAD]              # drop padded sections
        np.save(out_path, output)
        shutil.rmtree(work_dir)
        fg = output[0, 1:-1]
        print(f"  {name} fold {fold}: {output.shape}, foreground channel on GT sections: "
              f"mean {fg.mean() / 255:.3f}, >0.5 in {np.mean(fg > 127):.4f} of voxels "
              f"({time.time() - start:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
