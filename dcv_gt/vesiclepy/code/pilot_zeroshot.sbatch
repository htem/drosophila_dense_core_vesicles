#!/bin/bash
#SBATCH -J vpy_zs_pilot
#SBATCH -p gpu_connectomics
#SBATCH -A connectomics_contrib
#SBATCH --gres=gpu:1
#SBATCH -t 1:00:00
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# ROADMAP §766 zero-shot pilot on ONE cutout (FAFB dcvsoma51, CV fold 0): our held-out map,
# VesiclePy network output, default-setting scoring, and the by-eye overlay PNG.
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
PY=$CMP/venv/bin/python
S=$CMP/scripts
CUT=${CUT:-dcvsoma51}
DS=${DS:-fafb}
MAN_fafb=$KD/train/logs/cv_20261021_032415/manifest.tsv
MAN_banc=$KD/train/logs/cv_banc_20261028_070610/manifest.tsv
MAN=MAN_$DS
nvidia-smi --query-gpu=name,memory.total --format=csv
$PY $S/vpy_classify.py $CMP/VesiclePy
$PY $S/predict_ours.py --kmd-repo $KD --dataset $DS --manifest ${!MAN} --out-dir $CMP/preds/ours --only $CUT
$PY $S/predict_vesiclepy.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset $DS --python $PY --only $CUT
$PY $S/vpy_postproc.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset $DS --only $CUT --default-only --threads 4
mkdir -p $CMP/figures
$PY $S/render_overlay.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset $DS --only $CUT --out $CMP/figures/overlay_${DS}_${CUT}.png
cat $CMP/results/per_cutout/$DS/$CUT.csv
# KMD gate on this cutout: our re-inferred map must give KMD's per-zarr voxel P/R at 0.8
# (dcvsoma51: 0.9139 / 0.8129, n_gt 1785 in fafbcvf0_test_per_zarr.csv)
$PY - $CMP/results/per_cutout/$DS/$CUT.csv <<'PYEOF'
import sys, pandas as pd
r = pd.read_csv(sys.argv[1]).query("arm == 'ours'").iloc[0]
print(f"GATE ours voxel P {r.vox_tp / (r.vox_tp + r.vox_fp):.4f} R {r.vox_tp / (r.vox_tp + r.vox_fn):.4f}; "
      f"KMD instance n_gt {r.kmd_n_gt} n_pred {r.kmd_n_pred} inst_tp {r.kmd_inst_tp}")
PYEOF
