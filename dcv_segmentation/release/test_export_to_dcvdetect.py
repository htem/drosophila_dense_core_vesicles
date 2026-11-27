"""Short test of export_to_dcvdetect.py in --dry-run mode: a tiny random checkpoint and fake
evaluation summaries go in; a weights file and a registry entry come out; GitHub is not touched.

    DCVDETECT_REPO=../dcvdetect python -m pytest release/test_export_to_dcvdetect.py

Skipped when torch or a dcvdetect clone (DCVDETECT_REPO, default ../dcvdetect) is missing.
"""
import json
import os
import sys
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")
HERE = Path(__file__).resolve().parent
DCVDETECT_REPO = Path(os.environ.get("DCVDETECT_REPO", HERE.parents[1] / "dcvdetect"))
if not (DCVDETECT_REPO / "src" / "dcvdetect").exists():
    pytest.skip(f"no dcvdetect clone at {DCVDETECT_REPO}", allow_module_level=True)
sys.path.insert(0, str(HERE))
import export_to_dcvdetect as export  # noqa: E402


def fake_summary(path, tp=90, fp=10, fn=30):
    summary = {
        "n_zarrs": 2, "mode": "tiled", "margin": 64, "inner": 1024, "quantize_uint8": True,
        "postproc": "pipeline", "gt_instances": "pipeline", "instance_xy_stride": 1,
        "inst_overlap": 0.25, "min_pred_diam": 6.25, "score_margin": 64,
        "seed_min_distance_nm": 32.0, "seed_smooth_sigma_nm": 8.0,
        "voxel": {"0.8": {"tp": tp, "fp": fp, "fn": fn}},
        "instance": {"0.8": {"inst_tp": 8, "inst_fp": 2, "inst_fn": 2, "n_gt": 10, "n_pred": 11}},
    }
    path.write_text(json.dumps(summary))
    return path


def test_dry_run_builds_a_registry_entry(tmp_path):
    sys.path.insert(0, str(DCVDETECT_REPO / "src"))
    from dcvdetect._upstream.unet import UNet
    network = UNet(in_channels=3, out_channels=1, depth=4, initial_features=16)
    checkpoint = tmp_path / "best_model.pt"
    torch.save({"model": network.state_dict(), "z_context": 3, "epoch": 5, "step": 220,
                "opt": {"unused": 1}}, checkpoint)
    for k in range(2):
        fake_summary(tmp_path / f"cvf{k}_test_summary.json")
    entry = export.main([
        "--checkpoint", str(checkpoint), "--dataset", "banc", "--version", "9.0.0",
        "--release-date", "2030-01-01", "--training-data", "test", "--dcvdetect-repo",
        str(DCVDETECT_REPO), "--release-tag", "v9.9.9", "--out-dir", str(tmp_path / "out"),
        "--cv-summaries", str(tmp_path / "cvf*_test_summary.json"), "--dry-run",
        "--allow-source-drift",
    ])
    assert entry["name"] == "dcv-banc-v9" and entry["voxel_size_nm"] == [45.0, 8.0, 8.0]
    assert entry["architecture"]["in_channels"] == 3 and entry["architecture"]["parameters"] > 1e6
    cv = entry["metrics"]["cross_validation"]
    assert cv["voxel_precision"] == 0.9 and cv["voxel_recall"] == 0.75 and cv["n_cutouts"] == 4
    weights = tmp_path / "out" / "dcv-banc-v9.pt"
    assert export.sha256_file(weights) == entry["weights"]["sha256"]
    assert "opt" not in torch.load(weights, weights_only=True)          # optimiser state dropped
    assert entry["weights"]["url"].endswith("/releases/download/v9.9.9/dcv-banc-v9.pt")


def test_pooling_rejects_mixed_settings(tmp_path):
    a = fake_summary(tmp_path / "a.json")
    b = fake_summary(tmp_path / "b.json")
    data = json.loads(b.read_text())
    data["inner"] = 512
    b.write_text(json.dumps(data))
    with pytest.raises(SystemExit, match="different settings"):
        export.pooled_metrics([a, b], 0.8)
