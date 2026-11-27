"""train_ft.py -- fine-tune VesiclePy's ves_seg on our painted DCVs for one CV fold (ROADMAP §766),
or (--init random) train it FROM SCRATCH on the same data: the method-vs-method arm KMD asked for.

Decisions held: (1) VesiclePy is run BOTH zero-shot and fine-tuned (this is the fine-tuned
arm); (2) only the painted SOMA cutouts are used. KMD's whole-cell GT cutouts are never
presented as held out and are not used here (our detector's fold models DID also train on
them; that difference favours our detector and is stated in the record).

Recipe = VesiclePy's README "continue retraining from a checkpoint":
    python scripts/main.py --config-base <base> --config-file bcd_config.yaml
           --checkpoint checkpoint_1000000.pth.tar SOLVER.ITERATION_RESTART True
with its own 03_base.yaml (model, input [9, 65, 65], WarmupCosineLR, VALID_RATIO 0.1,
PyTC default augmentations) and bcd_config.yaml (targets binary / contour / distance and
their losses), changed only where stated:
  * data: the training cutouts of fold k = the cutouts of the OTHER four CV test lists,
    minus a validation slice (the first cutout, in list order, of each of those four lists);
    the held-out fold k is never read. Image (the zero-shot CLAHE input, reflect-padded to 14
    sections), label and valid mask from prep_ft_data.py.
  * target '5-3d-1-0-1.0' gets erosion 0 appended (the legacy PyTC parser needs 6 fields).
  * AUGMENTOR.ADDITIONAL_TARGETS adds 'valid_mask' (PyTC asserts it with partial annotation).
  * solver: BASE_LR, ITERATION_TOTAL, batch size and warm-up from the command line (fine-tune
    scale, not their 1M-iteration from-scratch run); a checkpoint AND PyTC's built-in
    validation loss on the validation slice every --save iterations.

From-scratch arm (--init random, tag 'scratch'): identical data, split, targets, validation and
checkpoint selection; the ONLY change is that the network starts from PyTC's random
initialisation (no --checkpoint, no ITERATION_RESTART). Solver values are VesiclePy's own
from-scratch ones from 03_base.yaml (BASE_LR 0.02, batch 96, WarmupCosineLR, PyTC's default
warm-up 1000) except the length: their 1,000,000 iterations are replaced by our v2 detector's
from-scratch budget (24,000 steps), set on the command line.

The checkpoint used for inference (chosen.pth.tar) is the saved one with the lowest
validation loss, read from PyTC's TensorBoard log (choose_checkpoint). If no validation loss
can be matched to a checkpoint, the last checkpoint is used with a WARNING.

    python train_ft.py --kmd-repo KD --vesiclepy VPY --cmp CMP --dataset fafb --fold 0 \
        --iterations 20000 --lr 0.002 --batch 32
"""
import argparse
import glob
import json
import math
import os
import shutil
import subprocess
import sys
import time

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpy_common import N_FOLDS, cv_test_cutouts  # noqa: E402


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kmd-repo", required=True)
    parser.add_argument("--vesiclepy", required=True)
    parser.add_argument("--cmp", required=True)
    parser.add_argument("--dataset", required=True, choices=["fafb", "banc"])
    parser.add_argument("--fold", required=True, type=int)
    parser.add_argument("--iterations", type=int, default=20000)
    parser.add_argument("--lr", type=float, default=0.002)
    parser.add_argument("--batch", type=int, default=32)
    parser.add_argument("--warmup", type=int, default=500)
    parser.add_argument("--save", type=int, default=1000,
                        help="checkpoint AND validation interval (validation runs at every save)")
    parser.add_argument("--cpus", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 4)))
    parser.add_argument("--init", default="released", choices=["released", "random"],
                        help="released = fine-tune from checkpoint_1000000; random = train from scratch")
    parser.add_argument("--tag", default="ft", help="run tag; output in <cmp>/ft/<tag>/<ds>/f<k>")
    parser.add_argument("--python", default=sys.executable)
    return parser.parse_args()


def split_fold(kmd_repo, dataset, fold):
    """-> (train names, validation names) for test fold `fold`; the test fold is excluded."""
    cutouts = cv_test_cutouts(kmd_repo, dataset)
    train, val = [], []
    for other in range(N_FOLDS):
        if other == fold:
            continue
        names = [c[1] for c in cutouts if c[0] == other]
        val.append(names[0])
        train.extend(names[1:])
    test = {c[1] for c in cutouts if c[0] == fold}
    if test & (set(train) | set(val)):
        raise RuntimeError(f"fold {fold}: a test cutout is in the training or validation slice")
    return train, val


def names_to_paths(dataset, names, kind):
    """kind: 'im' (training image), 'lab', 'mask' -- all written by prep_ft_data.py."""
    return "@".join(f"ft_data/{dataset}/{n}_{kind}.h5" for n in names)


def read_curves(run_dir):
    """All TensorBoard scalars PyTC's monitor wrote under run_dir -> {tag: [(step, value)]}."""
    from tensorboard.backend.event_processing.event_accumulator import EventAccumulator
    curves = {}
    for event_file in sorted(glob.glob(os.path.join(run_dir, "**", "events.out.tfevents.*"), recursive=True)):
        accumulator = EventAccumulator(event_file, size_guidance={"scalars": 0})
        accumulator.Reload()
        for tag in accumulator.Tags()["scalars"]:
            curves.setdefault(tag, []).extend((e.step, e.value) for e in accumulator.Scalars(tag))
    return curves


def choose_checkpoint(run_dir, save_every):
    """Copy the saved checkpoint at the lowest validation loss to chosen.pth.tar.

    PyTC's own checkpoint_best.pth.tar is NOT used: it is written only when a validation loss
    beats the FIRST one, so a run whose first validation is its best has none. Validation
    runs at every save (--val == --save), so each validation step has a checkpoint
    (checkpoint_<step + 1>). Writes curves.csv (every scalar) for the record.
    """
    curves = read_curves(run_dir)
    with open(os.path.join(run_dir, "curves.csv"), "w") as handle:
        handle.write("tag,step,value\n")
        for tag, points in curves.items():
            for step, value in points:
                handle.write(f"{tag},{step},{value}\n")
    val = sorted(curves.get("Validation_Loss", []))
    nan_steps = [step + 1 for step, value in val if not math.isfinite(value)]
    if nan_steps:
        raise RuntimeError(f"validation loss is not finite at iterations {nan_steps}: no checkpoint can be "
                           "chosen by validation (check the labels and valid masks of the validation slice)")
    saved = {int(os.path.basename(p)[11:16]): p
             for p in glob.glob(os.path.join(run_dir, "checkpoint_[0-9][0-9][0-9][0-9][0-9].pth.tar"))}
    usable = [(value, step) for step, value in val if step + 1 in saved]
    if usable:
        value, step = min(usable)
        source = saved[step + 1]
        print(f"chosen checkpoint: {os.path.basename(source)} (validation loss {value:.4f}, lowest of "
              f"{len(usable)}: " + ", ".join(f"{s + 1}:{v:.4f}" for s, v in val) + ")", flush=True)
    else:
        if not saved:
            raise RuntimeError(f"no checkpoint written in {run_dir}")
        source = saved[max(saved)]
        print(f"WARNING: no validation loss matched a saved checkpoint (tags {sorted(curves)}); falling "
              f"back to the LAST checkpoint {os.path.basename(source)}", file=sys.stderr, flush=True)
    shutil.copyfile(source, os.path.join(run_dir, "chosen.pth.tar"))
    with open(os.path.join(run_dir, "chosen.txt"), "w") as handle:
        handle.write(os.path.basename(source) + "\n")


def main():
    args = parse_args()
    seg_dir = os.path.join(args.vesiclepy, "ves_seg")
    run_dir = os.path.join(args.cmp, "ft", args.tag, args.dataset, f"f{args.fold}")
    os.makedirs(run_dir, exist_ok=True)
    train, val = split_fold(args.kmd_repo, args.dataset, args.fold)
    for name in train + val:
        for path in (os.path.join(args.cmp, names_to_paths(args.dataset, [name], k)) for k in ("im", "lab", "mask")):
            if not os.path.exists(path):
                raise RuntimeError(f"missing training file {path} (run prep_ft_data.py)")

    with open(os.path.join(seg_dir, "configs", "03_base.yaml")) as handle:
        base = yaml.safe_load(handle)
    base["SYSTEM"].update(NUM_GPUS=1, NUM_CPUS=args.cpus, DISTRIBUTED=False, PARALLEL="DP")
    dataset_cfg = base["DATASET"]
    dataset_cfg.update(
        INPUT_PATH=args.cmp,
        IMAGE_NAME=names_to_paths(args.dataset, train, "im"),
        LABEL_NAME=names_to_paths(args.dataset, train, "lab"),
        VALID_MASK_NAME=names_to_paths(args.dataset, train, "mask"),
        VAL_IMAGE_NAME=names_to_paths(args.dataset, val, "im"),
        VAL_LABEL_NAME=names_to_paths(args.dataset, val, "lab"),
        VAL_VALID_MASK_NAME=names_to_paths(args.dataset, val, "mask"),
        OUTPUT_PATH=run_dir,
    )
    base["SOLVER"].update(BASE_LR=args.lr, ITERATION_TOTAL=args.iterations, ITERATION_SAVE=args.save,
                          ITERATION_VAL=args.save, SAMPLES_PER_BATCH=args.batch, WARMUP_ITERS=args.warmup)
    base["AUGMENTOR"] = dict(ADDITIONAL_TARGETS_NAME=["label", "valid_mask"],
                             ADDITIONAL_TARGETS_TYPE=["mask", "mask"])
    with open(os.path.join(seg_dir, "configs", "bcd_config.yaml")) as handle:
        extra = yaml.safe_load(handle)
    target_opt = extra["MODEL"]["TARGET_OPT"]
    patched = [t + "-0" if t.startswith("5-") and len(t.split("-")) == 5 else t for t in target_opt]
    if patched != target_opt:
        print(f"WARNING: TARGET_OPT {target_opt} -> {patched} (legacy PyTC 6-field parser; erosion 0)",
              file=sys.stderr, flush=True)
    extra["MODEL"]["TARGET_OPT"] = patched
    base_yaml, extra_yaml = os.path.join(run_dir, "base.yaml"), os.path.join(run_dir, "extra.yaml")
    with open(base_yaml, "w") as handle:
        handle.write(yaml.dump(base))
    with open(extra_yaml, "w") as handle:
        handle.write(yaml.dump(extra))
    with open(os.path.join(run_dir, "split.json"), "w") as handle:
        json.dump(dict(dataset=args.dataset, test_fold=args.fold, train=train, val=val,
                       iterations=args.iterations, lr=args.lr, batch=args.batch, warmup=args.warmup,
                       init=args.init), handle, indent=1)
    print(f"{args.dataset} fold {args.fold}: {len(train)} training cutouts, validation {val}", flush=True)

    cmd = [args.python, "scripts/main.py", "--config-base", base_yaml, "--config-file", extra_yaml]
    if args.init == "released":
        checkpoint = os.path.join(seg_dir, "outputs", "checkpoint_1000000.pth.tar")
        cmd += ["--checkpoint", checkpoint, "SOLVER.ITERATION_RESTART", "True"]
    else:
        print("init: RANDOM (from scratch; VesiclePy's released weights are not read)", flush=True)
    # GPU type, for the run record
    gpu = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"],
                         capture_output=True, text=True)
    with open(os.path.join(run_dir, "gpu.txt"), "w") as handle:
        handle.write(gpu.stdout.strip() or f"UNKNOWN (nvidia-smi rc {gpu.returncode})")
        handle.write("\n")
    start = time.time()
    log_path = os.path.join(run_dir, "train.log")
    with open(log_path, "w") as log:
        result = subprocess.run(cmd, cwd=seg_dir, stdout=log, stderr=subprocess.STDOUT)
    wall = time.time() - start
    print(f"training rc {result.returncode}, wall {wall / 3600:.2f} h; log {log_path}", flush=True)
    if result.returncode != 0:
        raise RuntimeError(f"training failed (rc {result.returncode}); see {log_path}")

    choose_checkpoint(run_dir, args.save)
    with open(os.path.join(run_dir, "train_wall_seconds.txt"), "w") as handle:
        handle.write(f"{wall:.0f}\n")


if __name__ == "__main__":
    main()
