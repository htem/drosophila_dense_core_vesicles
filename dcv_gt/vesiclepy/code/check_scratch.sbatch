#!/bin/bash
#SBATCH -J vpy_scratch_check
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:30:00
#SBATCH -c 1
#SBATCH --mem=12G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
# ROADMAP §766 from-scratch arm: rule-32 checks (check_scratch.py).
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
$CMP/venv/bin/python $CMP/scripts/check_scratch.py
