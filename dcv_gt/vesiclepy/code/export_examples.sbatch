#!/bin/bash
#SBATCH -J vpy_examples
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:30:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# ROADMAP §766 page: export the two example crops (one FAFB, one BANC cutout; both held out in
# CV fold 0) drawn in panel (d) of the VesiclePy comparison page. Small csv.gz files only.
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
PY=$CMP/venv/bin/python
S=$CMP/scripts
mkdir -p $CMP/results/examples
$PY $S/export_example_crops.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset fafb \
  --only ${FAFB_CUT:-dcvsoma51} --out $CMP/results/examples/example_crop_fafb.csv.gz
$PY $S/export_example_crops.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy --cmp $CMP --dataset banc \
  --only ${BANC_CUT:-bancdcvsoma000} --out $CMP/results/examples/example_crop_banc.csv.gz
