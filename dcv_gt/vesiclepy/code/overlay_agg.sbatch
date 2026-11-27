#!/bin/bash
#SBATCH -J vpy_zs_ovl
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:30:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# ROADMAP §766: re-pool (aggregate_vpy.py) and draw the by-eye overlay for one BANC cutout
# (the one with most GT vesicles), to check VesiclePy's low BANC recall by eye.
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
PY=$CMP/venv/bin/python
S=$CMP/scripts
CUT=${CUT:-bancdcvsoma000}
$PY $S/aggregate_vpy.py --cmp $CMP > /dev/null
cat $CMP/results/summary/ours_kmd_instance_check.csv
$PY $S/render_overlay.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset banc --only $CUT \
  --out $CMP/figures/overlay_banc_${CUT}.png
