#!/bin/bash
#SBATCH -J vpy_zs_infer
#SBATCH -p gpu_connectomics
#SBATCH -A connectomics_contrib
#SBATCH --gres=gpu:1
#SBATCH -t 6:00:00
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# ROADMAP §766: held-out maps of OUR detector (each cutout by the CV fold model blind to it)
# and VesiclePy's zero-shot network output, for all 46 + 46 painted soma cutouts.
# Usage: DS=fafb sbatch infer_all.sbatch   (DS=fafb or banc)
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
PY=$CMP/venv/bin/python
S=$CMP/scripts
MAN_fafb=$KD/train/logs/cv_20261021_032415/manifest.tsv
MAN_banc=$KD/train/logs/cv_banc_20261028_070610/manifest.tsv
MAN=MAN_$DS
nvidia-smi --query-gpu=name,memory.total --format=csv
$PY $S/predict_ours.py --kmd-repo $KD --dataset $DS --manifest ${!MAN} --out-dir $CMP/preds/ours
$PY $S/predict_vesiclepy.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset $DS --python $PY
ls $CMP/preds/ours/$DS | wc -l
ls $CMP/preds/vpy/$DS | wc -l
