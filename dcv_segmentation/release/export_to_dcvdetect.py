"""export_to_dcvdetect.py -- release a trained DCV checkpoint as a dcvdetect model.

KMD: this is the only file you need to run to put a new model in dcvdetect; see README
"Releasing a model to dcvdetect".

dcvdetect (github.com/htem/dcvdetect) is the pip-installable package that lets other people
run our DCV detector on their own EM. It does not import this repo: it ships verbatim copies
of the functions that define the detector (the U-Net, the tiled prediction, the watershed
instance segmentation, the per-section metrics) and a registry, models.json, with one entry
per released model. This script is the ONE way a new model gets from here into dcvdetect.

Given a checkpoint and its evaluation summaries, it

  1. checks that dcvdetect's vendored copies still match this repo's code (the sha256 of each
     lifted function; see dcvdetect/_upstream/lift.py). If the pipeline changed, it stops and
     says what changed: re-vendor dcvdetect first (tools/vendor_upstream.py) so the package
     users install runs the same code as the pipeline;
  2. loads the checkpoint into dcvdetect's network with strict key matching, and runs it once;
  3. writes a release weights file (the model weights plus a small metadata block; the
     optimiser state is dropped) and computes its sha256;
  4. builds the registry entry from the checkpoint's own metadata and the eval summaries:
     cross-validation pooled over the fold summaries, plus any held-out summaries;
  5. optionally runs dcvdetect's regression test with these weights (--run-regression);
  6. uploads the weights file as an asset of a GitHub release on htem/dcvdetect (created if
     missing; an existing asset of the same name is replaced);
  7. opens a pull request on dcvdetect that adds the entry to models.json (a new version for
     the same dataset becomes that dataset's default, because "latest" picks the newest
     release date), bumps the package version and adds a CHANGELOG line.

--dry-run does 1-4 (and 5 if asked), writes the weights file and the entry to --out-dir,
and prints what 6 and 7 would do, without touching GitHub or any git branch.

Example (the v2 FAFB model):

    python release/export_to_dcvdetect.py \\
        --checkpoint train/checkpoints/bancsyn/unet_20261019_0801_v2_fafbsoma_..._cosine/best_model.pt \\
        --dataset fafb --version 2.0.0 --release-date 2026-10-19 \\
        --cv-summaries "eval/results/cv_fafb/fafbcvf*_test_summary.json" \\
        --heldout-summary soma_test=eval/results/fafbFINAL_soma_test_summary.json \\
        --training-data "34 FAFB soma + 5 whole-cell cutouts (painted DCV masks), 8 nm" \\
        --dcvdetect-repo ../dcvdetect --release-tag v0.2.0 --dry-run

Needs: torch, numpy, a local clone of dcvdetect, and for the GitHub steps the gh CLI logged in
with write access to htem/dcvdetect.
"""
import argparse
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import date
from pathlib import Path

THIS_REPO = Path(__file__).resolve().parents[1]
DCVDETECT_GITHUB = "htem/dcvdetect"


# ---------------------------------------------------------------------------- arguments
def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--checkpoint", required=True, help="a train_v2.py checkpoint (best_model.pt)")
    p.add_argument("--checkpoint-source", default=None,
                   help="where the checkpoint lives canonically (e.g. its O2 path), recorded in "
                        "the entry when --checkpoint is a local copy")
    p.add_argument("--dataset", required=True, choices=["fafb", "banc"])
    p.add_argument("--version", required=True, help="model version, e.g. 2.0.0")
    p.add_argument("--release-date", default=date.today().isoformat(),
                   help="YYYY-MM-DD; 'latest' in dcvdetect picks the newest (default today)")
    p.add_argument("--name", default=None, help="registry name (default dcv-<dataset>-v<major>)")
    p.add_argument("--domains", nargs="+", default=["soma", "cell"], choices=["soma", "cell"],
                   help="domains the model serves (v2: one model for both)")
    p.add_argument("--role", default="production", choices=["production", "cross_validation_fold"],
                   help="fold models are listed for tests but never become a default")
    p.add_argument("--threshold", type=float, default=0.8, help="deployed probability threshold")
    p.add_argument("--threshold-rationale", default=(
        "chosen on size fidelity: at 0.8 the median predicted DCV diameter equals the median "
        "ground-truth diameter (eval/README.md)"))
    p.add_argument("--section-nm", type=float, default=None,
                   help="section thickness of the training EM (default FAFB 40, BANC 45)")
    p.add_argument("--training-data", required=True, help="one-line summary of the training data")
    p.add_argument("--description", default=None)
    p.add_argument("--cv-summaries", default=None,
                   help="glob of evaluate_model.py *_summary.json, one per CV fold")
    p.add_argument("--heldout-summary", action="append", default=[], metavar="LABEL=PATH",
                   help="a held-out evaluate_model.py summary (repeatable)")
    p.add_argument("--dcvdetect-repo", required=True, help="local clone of htem/dcvdetect")
    p.add_argument("--release-tag", required=True, help="GitHub release on dcvdetect, e.g. v0.2.0")
    p.add_argument("--out-dir", default=None, help="where the weights file and entry are written")
    p.add_argument("--run-regression", action="store_true",
                   help="run dcvdetect's tests (incl. the dcvsoma51 regression) with these weights")
    p.add_argument("--allow-source-drift", action="store_true",
                   help="release even though dcvdetect's vendored code differs from this repo "
                        "(NOT recommended: users would run different code from the pipeline)")
    p.add_argument("--dry-run", action="store_true",
                   help="no GitHub release, no branch, no pull request")
    return p.parse_args(argv)


# ---------------------------------------------------------------------------- helpers
def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def run(cmd, cwd=None, check=True):
    """Run a command, echo it, return stdout."""
    print("+", " ".join(str(c) for c in cmd), flush=True)
    result = subprocess.run([str(c) for c in cmd], cwd=cwd, capture_output=True, text=True)
    if check and result.returncode != 0:
        raise SystemExit(f"command failed ({result.returncode}): {' '.join(map(str, cmd))}\n"
                         f"{result.stdout}\n{result.stderr}")
    return result.stdout.strip()


def import_dcvdetect(repo):
    """Import dcvdetect from a clone, not from site-packages, so the check is of that clone."""
    sys.path.insert(0, str(Path(repo).resolve() / "src"))
    import dcvdetect
    from dcvdetect._upstream import lift
    if not str(Path(dcvdetect.__file__).resolve()).startswith(str(Path(repo).resolve())):
        raise SystemExit(f"imported dcvdetect from {dcvdetect.__file__}, not from {repo}; "
                         "uninstall the other copy or run in a clean environment")
    return dcvdetect, lift


def git_head(repo):
    return run(["git", "-C", repo, "rev-parse", "HEAD"], check=False) or None


# ---------------------------------------------------------------------------- steps
def check_vendored_code(lift, allow_drift):
    """Step 1: dcvdetect's copies of the pipeline functions must match this repo."""
    drift = lift.check_upstream(THIS_REPO)
    if drift:
        print("dcvdetect's vendored code differs from this repo:")
        for line in drift:
            print("   ", line)
        if not allow_drift:
            raise SystemExit("re-vendor dcvdetect first:  python tools/vendor_upstream.py "
                             f"--upstream {THIS_REPO}  (in the dcvdetect clone), review, commit; "
                             "then re-run this script")
        print("WARNING: --allow-source-drift given; releasing anyway", file=sys.stderr)
    else:
        print("vendored code matches this repo")
    return lift.source_fingerprint(), drift


def load_and_validate(checkpoint_path):
    """Step 2: load the checkpoint into dcvdetect's UNet (strict), run one forward pass."""
    import numpy as np
    import torch
    from dcvdetect._upstream.unet import UNet
    checkpoint = torch.load(checkpoint_path, map_location="cpu", weights_only=False)
    state = checkpoint.get("model", checkpoint)
    z_context = int(checkpoint.get("z_context", 1))
    out_channels = int(checkpoint.get("out_channels", 1 + int(checkpoint.get("predict_dist", False))))
    if out_channels != 1:
        raise SystemExit(f"checkpoint has {out_channels} output channels; dcvdetect supports 1")
    architecture = {"class": "UNet", "in_channels": z_context, "out_channels": 1, "depth": 4,
                    "initial_features": 16}
    network = UNet(in_channels=z_context, out_channels=1, depth=4, initial_features=16)
    network.load_state_dict(state, strict=True)       # raises on any missing / extra key
    network.eval()
    with torch.no_grad():
        probe = torch.from_numpy(np.full((1, z_context, 160, 160), 0.5, dtype=np.float32))
        out = torch.sigmoid(network(probe))
    if not torch.isfinite(out).all():
        raise SystemExit("the network produced non-finite output on a constant input")
    architecture["parameters"] = int(sum(p.numel() for p in network.parameters()))
    meta = {k: checkpoint[k] for k in ("epoch", "step", "max_steps", "select_on", "z_context",
                                       "crop_size", "loss_size", "datasets", "lr", "seed")
            if k in checkpoint}
    return state, architecture, meta


def write_weights(state, entry_meta, out_path):
    """Step 3: model weights + a small metadata block; no optimiser state."""
    import torch
    torch.save({"model": state, "dcvdetect": entry_meta}, out_path)
    return sha256_file(out_path), os.path.getsize(out_path)


def pooled_metrics(summary_paths, threshold):
    """Pool evaluate_model.py summaries at one threshold: sum TP/FP/FN, then P and R."""
    key = f"{threshold:g}"
    voxel = dict(tp=0, fp=0, fn=0)
    instance = dict(inst_tp=0, inst_fp=0, inst_fn=0, n_gt=0, n_pred=0)
    n_cutouts, settings = 0, None
    for path in summary_paths:
        with open(path) as handle:
            summary = json.load(handle)
        if key not in summary["voxel"]:
            raise SystemExit(f"{path} has no threshold {key}")
        for k in voxel:
            voxel[k] += summary["voxel"][key][k]
        for k in instance:
            instance[k] += summary["instance"][key][k]
        n_cutouts += summary["n_zarrs"]
        these = {k: summary.get(k) for k in ("mode", "margin", "inner", "quantize_uint8",
                                            "postproc", "gt_instances", "instance_xy_stride",
                                            "inst_overlap", "min_pred_diam", "score_margin",
                                            "seed_min_distance_nm", "seed_smooth_sigma_nm")}
        if settings is not None and these != settings:
            raise SystemExit(f"{path} was scored with different settings from the other summaries")
        settings = these
    if settings.get("score_margin") is None:
        # summaries written before 2026-10-29 do not record it; run_cv_eval.sh and
        # run_final_eval.sh both pass --score-margin 64 (eval/README.md)
        settings["score_margin"] = "64 (not recorded in the summary; per eval/README.md)"

    def ratio(a, b):
        return round(a / b, 4) if b else None
    return {
        "threshold": threshold,
        "n_cutouts": n_cutouts,
        "voxel_precision": ratio(voxel["tp"], voxel["tp"] + voxel["fp"]),
        "voxel_recall": ratio(voxel["tp"], voxel["tp"] + voxel["fn"]),
        # two object precisions exist in eval/: evaluate_model.py's summary (a predicted object
        # is a false positive only when it touches no ground truth) and pool_cv_results.py's
        # pooled CV table (detected GT objects / predicted objects), which eval/README.md
        # quotes for cross-validation. Both are kept, named.
        "object_precision": ratio(instance["inst_tp"], instance["inst_tp"] + instance["inst_fp"]),
        "object_precision_detected_over_predicted": ratio(instance["inst_tp"], instance["n_pred"]),
        "object_recall": ratio(instance["inst_tp"], instance["inst_tp"] + instance["inst_fn"]),
        "n_gt_objects": instance["n_gt"],
        "counts": {**voxel, **instance},
        "scoring": settings,
        "source": [os.path.relpath(p, THIS_REPO) if str(p).startswith(str(THIS_REPO)) else str(p)
                   for p in summary_paths],
    }


def build_entry(args, architecture, meta, checkpoint_sha, weights_sha, weights_size,
                fingerprint, upstream_commit, dcvdetect_upstream_commit):
    """Step 4: the registry entry (see dcvdetect's models.json for the schema)."""
    major = args.version.split(".")[0]
    name = args.name or f"dcv-{args.dataset}-v{major}"
    section_nm = args.section_nm or {"fafb": 40.0, "banc": 45.0}[args.dataset]
    filename = f"{name}.pt"
    metrics = {}
    if args.cv_summaries:
        paths = sorted(glob.glob(args.cv_summaries))
        if not paths:
            raise SystemExit(f"--cv-summaries {args.cv_summaries!r} matched nothing")
        metrics["cross_validation"] = pooled_metrics(paths, args.threshold)
        metrics["cross_validation"]["note"] = (
            "pooled over the folds: each cutout scored by a fold model trained and selected "
            "without it, so this measures the training recipe, not this checkpoint itself")
    for item in args.heldout_summary:
        label, path = item.split("=", 1)
        metrics[f"held_out_{label}"] = pooled_metrics([path], args.threshold)
    return {
        "name": name,
        "dataset": args.dataset,
        "domains": args.domains,
        "version": args.version,
        "release_date": args.release_date,
        "role": args.role,
        "description": args.description or (
            f"{args.dataset.upper()} DCV detector v{args.version}: 2.5D U-Net (3 sections in, "
            "centre section out), one model for soma and whole-cell DCVs"),
        "training_data": args.training_data,
        "voxel_size_nm": [section_nm, 8.0, 8.0],
        "z_context": architecture["in_channels"],
        "input": {
            "normalization": "uint8 EM / 255, no other normalisation; z neighbours replicated at the volume's edges",
            "downsample": "decimate" if args.dataset == "banc" else "mean",
            "em_source": ("BANC EM-4nm decimated [::2, ::2] to 8 nm" if args.dataset == "banc"
                          else "FAFB v14 8 nm mip (flywire/fafbv14 on BossDB)"),
        },
        "threshold": args.threshold,
        "threshold_rationale": args.threshold_rationale,
        "architecture": architecture,
        "inference": {"inner_px": 1024, "margin_px": 64, "quantization": "round"},
        "postprocess": {"seed_min_distance_nm": 32.0, "seed_smooth_sigma_nm": 8.0,
                        "stitch_iou": 0.15, "stitch_min_overlap_px": 3,
                        "min_diameter_nm": 50.0, "presets": ["production", "evaluation"]},
        "metrics": metrics,
        "source": {
            "checkpoint": args.checkpoint_source or (
                os.path.relpath(args.checkpoint, THIS_REPO)
                if str(Path(args.checkpoint).resolve()).startswith(str(THIS_REPO))
                else str(args.checkpoint)),
            "checkpoint_sha256": checkpoint_sha,
            "training": meta,
            "dcv_segmentation_commit": upstream_commit,
        },
        "weights": {
            "repo": DCVDETECT_GITHUB,
            "release_tag": args.release_tag,
            "filename": filename,
            "url": f"https://github.com/{DCVDETECT_GITHUB}/releases/download/{args.release_tag}/{filename}",
            "sha256": weights_sha,
            "size_bytes": weights_size,
        },
        "code": {"vendored_from_commit": dcvdetect_upstream_commit,
                 "source_fingerprint": fingerprint},
    }


def run_regression(dcvdetect_repo, weights_dir):
    """Step 5: dcvdetect's tests, with DCVDETECT_WEIGHTS pointing at the new file."""
    env = dict(os.environ, DCVDETECT_WEIGHTS=str(weights_dir))
    print("+ pytest (dcvdetect)", flush=True)
    result = subprocess.run([sys.executable, "-m", "pytest", "-q", "tests"], cwd=dcvdetect_repo,
                            env=env)
    if result.returncode != 0:
        raise SystemExit("dcvdetect's tests failed with these weights; not releasing")


def upload_asset(tag, path, dry_run):
    """Step 6: create the release if needed, then upload (replacing) the asset."""
    if dry_run:
        print(f"[dry-run] would upload {path} to {DCVDETECT_GITHUB} release {tag}")
        return
    exists = subprocess.run(["gh", "release", "view", tag, "-R", DCVDETECT_GITHUB],
                            capture_output=True).returncode == 0
    if not exists:
        run(["gh", "release", "create", tag, "-R", DCVDETECT_GITHUB, "--title", tag,
             "--notes", "Model weights for dcvdetect (see models.json for the entries)."])
    run(["gh", "release", "upload", tag, str(path), "-R", DCVDETECT_GITHUB, "--clobber"])


def bump_minor(version):
    major, minor, *_ = (version.split(".") + ["0", "0"])[:3]
    return f"{major}.{int(minor) + 1}.0"


def open_pull_request(repo, entry, dry_run):
    """Step 7: a branch on dcvdetect with the entry, a version bump and a CHANGELOG line."""
    repo = Path(repo)
    branch = f"model/{entry['name']}-{entry['version']}"
    title = f"Add model {entry['name']} {entry['version']} ({entry['dataset'].upper()})"
    if dry_run:
        print(f"[dry-run] would open a PR on {DCVDETECT_GITHUB}: {title!r} from branch {branch}, "
              "adding the entry to models.json and bumping the minor version")
        return None
    registry_path = repo / "src" / "dcvdetect" / "models.json"
    registry = json.loads(registry_path.read_text())
    registry["models"] = [m for m in registry["models"] if m["name"] != entry["name"]] + [entry]
    pyproject = (repo / "pyproject.toml").read_text()
    old_version = re.search(r'^version = "([^"]+)"', pyproject, re.M).group(1)
    new_version = bump_minor(old_version)
    changelog_line = (f"- Add {entry['name']} {entry['version']} "
                      f"({entry['dataset'].upper()}, released {entry['release_date']}); "
                      "it becomes the default for its dataset if it is the newest.")
    if run(["git", "-C", repo, "status", "--porcelain"]):
        raise SystemExit(f"{repo} has uncommitted changes; commit or stash them first")
    run(["git", "-C", repo, "fetch", "origin", "main"])
    run(["git", "-C", repo, "switch", "-c", branch, "origin/main"])
    registry_path.write_text(json.dumps(registry, indent=2) + "\n")
    (repo / "pyproject.toml").write_text(pyproject.replace(
        f'version = "{old_version}"', f'version = "{new_version}"', 1))
    init_path = repo / "src" / "dcvdetect" / "__init__.py"
    init_path.write_text(init_path.read_text().replace(
        f'__version__ = "{old_version}"', f'__version__ = "{new_version}"', 1))
    # Keep a Changelog: the new section goes above the newest existing "## [" heading
    changelog = repo / "CHANGELOG.md"
    text = changelog.read_text()
    section = f"## [{new_version}] - {date.today().isoformat()}\n\n### Added\n{changelog_line}\n\n"
    at = text.find("## [")
    changelog.write_text(text[:at] + section + text[at:] if at >= 0 else text + "\n" + section)
    citation = repo / "CITATION.cff"
    if citation.exists():
        citation.write_text(citation.read_text().replace(
            f"version: {old_version}", f"version: {new_version}", 1))
    files = ["src/dcvdetect/models.json", "pyproject.toml", "src/dcvdetect/__init__.py",
             "CHANGELOG.md", "CITATION.cff"]
    run(["git", "-C", repo, "add", "--", *files])
    run(["git", "-C", repo, "commit", "-m", title, "--", *files])
    run(["git", "-C", repo, "push", "-u", "origin", branch])
    body = (f"Adds `{entry['name']}` {entry['version']} to the registry and bumps dcvdetect to "
            f"{new_version}. Weights: {entry['weights']['url']} (sha256 "
            f"`{entry['weights']['sha256']}`).\n\nMade by dcv-segmentation "
            "release/export_to_dcvdetect.py.")
    url = run(["gh", "pr", "create", "-R", DCVDETECT_GITHUB, "--head", branch, "--base", "main",
               "--title", title, "--body", body])
    print("opened", url)
    return url


# ---------------------------------------------------------------------------- main
def main(argv=None):
    args = parse_args(argv)
    dcvdetect, lift = import_dcvdetect(args.dcvdetect_repo)
    fingerprint, _ = check_vendored_code(lift, args.allow_source_drift)
    vendored_commit = lift.read_manifest().get("upstream_commit")

    state, architecture, meta = load_and_validate(args.checkpoint)
    print(f"checkpoint loads into dcvdetect's UNet: {architecture}")

    out_dir = Path(args.out_dir or tempfile.mkdtemp(prefix="dcvdetect_release_"))
    out_dir.mkdir(parents=True, exist_ok=True)
    major = args.version.split(".")[0]
    name = args.name or f"dcv-{args.dataset}-v{major}"
    weights_path = out_dir / f"{name}.pt"
    weights_sha, weights_size = write_weights(
        state, {"name": name, "dataset": args.dataset, "version": args.version,
                "z_context": architecture["in_channels"]}, weights_path)
    entry = build_entry(args, architecture, meta, sha256_file(args.checkpoint), weights_sha,
                        weights_size, fingerprint, git_head(THIS_REPO), vendored_commit)
    entry_path = out_dir / f"{name}.entry.json"
    entry_path.write_text(json.dumps(entry, indent=2) + "\n")
    print(f"wrote {weights_path} (sha256 {weights_sha})\nwrote {entry_path}")

    if args.run_regression:
        run_regression(args.dcvdetect_repo, out_dir)
    upload_asset(args.release_tag, weights_path, args.dry_run)
    open_pull_request(args.dcvdetect_repo, entry, args.dry_run)
    return entry


if __name__ == "__main__":
    main()
