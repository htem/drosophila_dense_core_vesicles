#!/bin/bash
#SBATCH -J vpy_zs_ovl
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:30:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -o logs/%x_%j.log
#
# Re-pool (aggregate_vpy.py) and draw the by-eye overlay for one BANC cutout
# (the one with most GT vesicles), to check VesiclePy's low BANC recall by eye.
set -euo pipefail
CMP=${DCV_SSL_DATA1:-/path/to/dcv_ssl}/vesiclepy_cmp
KD=${DCV_DETECTOR_ROOT:-/path/to/banc_dcv}
PY=$CMP/venv/bin/python
S=$CMP/scripts
CUT=${CUT:-bancdcvsoma000}
$PY $S/aggregate_vpy.py --cmp $CMP > /dev/null
cat $CMP/results/summary/ours_kmd_instance_check.csv
$PY $S/render_overlay.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset banc --only $CUT \
  --out $CMP/figures/overlay_banc_${CUT}.png
