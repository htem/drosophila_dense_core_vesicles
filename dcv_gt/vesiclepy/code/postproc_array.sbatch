#!/bin/bash
#SBATCH -J vpy_zs_post
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 6:00:00
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH --array=0-91%200
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%A_%a.log
#
# ROADMAP §766: one painted cutout per element (0-45 FAFB, 46-91 BANC): our arm, and the
# VesiclePy watershed x dense-core-filter grid, scored by score_dcv_pr.py.
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
i=$SLURM_ARRAY_TASK_ID
if [ "$i" -lt 46 ]; then DS=fafb; IDX=$i; else DS=banc; IDX=$((i - 46)); fi
$CMP/venv/bin/python $CMP/scripts/vpy_postproc.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy \
  --cmp $CMP --dataset $DS --index $IDX --threads 4
