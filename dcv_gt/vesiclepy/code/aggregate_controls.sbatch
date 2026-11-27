#!/bin/bash
#SBATCH -J vpy_ctrl_agg
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 1:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
# ROADMAP §766 review controls: pool beside our arm (aggregate_controls.py).
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
$CMP/venv/bin/python $CMP/scripts/aggregate_controls.py --cmp $CMP
