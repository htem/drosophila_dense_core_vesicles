"""pilot_load_checkpoint.py -- does VesiclePy's released checkpoint load and predict? (ROADMAP §766)

Run inside the GPU pilot job (pilot_gpu.sbatch), never on the login node.

What it checks, in order:
  1. The legacy PyTorch Connectomics config (03_base.yaml + bcd_config.yaml) builds the model.
  2. outputs/checkpoint_1000000.pth.tar loads with strict=True. PyTC's own Trainer loader
     silently SKIPS any weight whose shape does not match, so a wrong config would still "load"
     there and predict noise. Strict loading is the real test.
  3. One forward pass on the repo's own sample (ves_seg/sample/7-13_clahe.h5, a mouse soma, with
     its ground truth 7-13_ves.h5): voxel precision/recall of the binary channel on a crop. A model
     that loaded correctly should recover the sample's own vesicles; near-zero recall here means
     the harness is wrong (input scaling, axis order), not the model (rule 32).

    python pilot_load_checkpoint.py <VesiclePy repo dir>
"""
import sys
import os
import warnings

import h5py
import numpy as np
import torch

vesiclepy_dir = sys.argv[1]
seg_dir = os.path.join(vesiclepy_dir, "ves_seg")
config_base = os.path.join(seg_dir, "configs", "03_base.yaml")
config_bcd = os.path.join(seg_dir, "configs", "bcd_config.yaml")
checkpoint_path = os.path.join(seg_dir, "outputs", "checkpoint_1000000.pth.tar")

from connectomics.config import get_cfg_defaults
from connectomics.model import build_model

print("torch", torch.__version__, "cuda available", torch.cuda.is_available(), flush=True)
if not torch.cuda.is_available():
    warnings.warn("NO GPU VISIBLE -- falling back to CPU; this pilot is meant to prove the GPU path")
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

# 1. config -> model (inference settings as tools/process.py runs them: 1 GPU, no DDP)
cfg = get_cfg_defaults()
cfg.merge_from_file(config_base)
cfg.merge_from_file(config_bcd)
cfg.merge_from_list(["SYSTEM.NUM_GPUS", 1, "SYSTEM.DISTRIBUTED", False, "SYSTEM.PARALLEL", "DP"])
model = build_model(cfg, device)      # PyTC wraps it in nn.DataParallel
net = model.module if hasattr(model, "module") else model
n_params = sum(p.numel() for p in net.parameters())
print(f"model {cfg.MODEL.ARCHITECTURE} / {cfg.MODEL.BLOCK_TYPE}, {n_params:,} parameters, "
      f"input {list(cfg.MODEL.INPUT_SIZE)}, out planes {cfg.MODEL.OUT_PLANES}", flush=True)

# 2. strict checkpoint load
checkpoint = torch.load(checkpoint_path, map_location=device)
print("checkpoint keys:", list(checkpoint.keys()), "iteration:", checkpoint.get("iteration"), flush=True)
state_dict = checkpoint["state_dict"]
state_dict = {k[len("module."):] if k.startswith("module.") else k: v for k, v in state_dict.items()}
result = net.load_state_dict(state_dict, strict=True)
print("strict load OK:", result, flush=True)

# 3. forward on the bundled sample
with h5py.File(os.path.join(seg_dir, "sample", "7-13_clahe.h5"), "r") as f:
    key = list(f.keys())[0]
    image = f[key][:]
with h5py.File(os.path.join(seg_dir, "sample", "7-13_ves.h5"), "r") as f:
    gt = f[list(f.keys())[0]][:]
print(f"sample image {image.shape} {image.dtype} range {image.min()}-{image.max()}; "
      f"gt {gt.shape} {gt.dtype}, {np.unique(gt).size - 1} labelled ids", flush=True)
assert image.shape == gt.shape, "sample image and gt shapes differ -- axis order?"

# crop a block around the densest GT region (z, y, x); PyTC normalises uint8 by /255
z_dim, y_dim, x_dim = image.shape
crop_z, crop_xy = min(9 * 2, z_dim), 65 * 4
zz, yy, xx = np.nonzero(gt)
cz = int(np.clip(np.median(zz), crop_z // 2, z_dim - crop_z // 2))
cy = int(np.clip(np.median(yy), crop_xy // 2, y_dim - crop_xy // 2))
cx = int(np.clip(np.median(xx), crop_xy // 2, x_dim - crop_xy // 2))
sl = (slice(cz - crop_z // 2, cz - crop_z // 2 + crop_z),
      slice(cy - crop_xy // 2, cy + crop_xy // 2),
      slice(cx - crop_xy // 2, cx + crop_xy // 2))
# PyTC's dataset_volume.py: uint8 -> [0, 1], then (x - DATASET.MEAN) / DATASET.STD
print(f"normalisation: mean {cfg.DATASET.MEAN}, std {cfg.DATASET.STD}, "
      f"match_act {cfg.DATASET.MATCH_ACT}", flush=True)
if cfg.DATASET.MATCH_ACT != "none":
    warnings.warn(f"MATCH_ACT is {cfg.DATASET.MATCH_ACT}, not 'none': this pilot's normalisation "
                  "does not reproduce PyTC's for that case")
image_crop = (image[sl].astype(np.float32) / 255.0 - cfg.DATASET.MEAN) / cfg.DATASET.STD
gt_crop = gt[sl] > 0

# sliding windows of [9, 65, 65], stride [9, 65, 65] for the pilot (no overlap, no TTA)
net.eval()
prob = np.zeros((3,) + image_crop.shape, dtype=np.float32)
with torch.no_grad():
    for z0 in range(0, image_crop.shape[0] - 8, 9):
        for y0 in range(0, crop_xy - 64, 65):
            for x0 in range(0, crop_xy - 64, 65):
                block = image_crop[z0:z0 + 9, y0:y0 + 65, x0:x0 + 65]
                out = net(torch.from_numpy(block)[None, None].to(device))
                if isinstance(out, dict):
                    out = out["output"]
                out = out[0].float().cpu().numpy()
                out[0] = 1 / (1 + np.exp(-out[0]))
                out[1] = 1 / (1 + np.exp(-out[1]))
                out[2] = np.tanh(out[2])
                prob[:, z0:z0 + 9, y0:y0 + 65, x0:x0 + 65] = out

covered = prob[0] > 0
binary = (prob[0] > 0.5) & covered
tp = int((binary & gt_crop).sum())
fp = int((binary & ~gt_crop & covered).sum())
fn = int((~binary & gt_crop & covered).sum())
print(f"crop {image_crop.shape}, GT voxels {int(gt_crop.sum())}, foreground prob mean "
      f"{prob[0][covered].mean():.3f}", flush=True)
print(f"PILOT voxel precision {tp / max(tp + fp, 1):.3f}  recall {tp / max(tp + fn, 1):.3f}  "
      f"(tp {tp}, fp {fp}, fn {fn}; sample is training-adjacent, a sanity check only)", flush=True)
print("PILOT OK", flush=True)
