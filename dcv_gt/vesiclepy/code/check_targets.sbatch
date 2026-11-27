#!/bin/bash
#SBATCH -J vpy_ft_tchk
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:20:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
# ROADMAP §766: re-render the fine-tune target checks from the files on disk (rule 32 by eye).
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
for pair in fafb:dcvsoma34 fafb:dcvsoma51 banc:bancdcvsoma001 banc:bancdcvsoma000; do
  $CMP/venv/bin/python $CMP/scripts/prep_ft_data.py --kmd-repo $KD --cmp $CMP --dataset ${pair%%:*} --check-only ${pair##*:} 2>&1 | grep -v "Warning\|remove_small_holes"
done
