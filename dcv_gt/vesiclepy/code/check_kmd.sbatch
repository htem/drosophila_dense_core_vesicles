#!/bin/bash
#SBATCH -J vpy_kmdcheck
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 1:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# ROADMAP §766 gate: our saved held-out maps must reproduce KMD's pooled CV voxel P/R.
set -uo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
for DS in fafb banc; do
  $CMP/venv/bin/python $CMP/scripts/score_dcv_pr.py --check-kmd --kmd-repo $KD --cmp $CMP --dataset $DS
  echo "check $DS rc=$?"
done
