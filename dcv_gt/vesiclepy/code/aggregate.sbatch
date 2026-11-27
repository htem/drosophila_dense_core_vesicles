#!/bin/bash
#SBATCH -J vpy_zs_agg
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:30:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
$CMP/venv/bin/python $CMP/scripts/aggregate_vpy.py --cmp $CMP
