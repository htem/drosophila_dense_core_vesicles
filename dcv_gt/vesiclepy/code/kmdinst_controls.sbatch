#!/bin/bash
#SBATCH -J vpy_kmdinst
#SBATCH -p priority
#SBATCH -A wilson
#SBATCH -t 1:30:00
#SBATCH -c 1
#SBATCH --mem=6G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# ROADMAP §766 review finding 2, fast path (one job, so it takes one of the two priority slots for
# < 1.5 h): KMD's instancing on VesiclePy's foreground channel for every cutout of both models and
# both datasets, then pooling. The full control array (postproc_controls_array.sbatch) writes the
# same kmdinst rows together with the extended watershed grid.
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
for spec in vpy:vesiclepy:fafb vpy:vesiclepy:banc vpyft:vesiclepy_ft:fafb vpyft:vesiclepy_ft:banc; do
  IFS=: read -r PRED ARM DS <<< "$spec"
  $CMP/venv/bin/python $CMP/scripts/vpy_postproc_controls.py --kmd-repo $KD --vesiclepy $CMP/VesiclePy \
    --cmp $CMP --dataset $DS --all --kmdinst-only --threads 1 --pred-name $PRED --arm $ARM
done
$CMP/venv/bin/python $CMP/scripts/aggregate_controls.py --cmp $CMP --sub per_cutout_controls_kmdinst
