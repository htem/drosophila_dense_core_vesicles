#!/bin/bash
#SBATCH -J vpy_ft_prep
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 1:00:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# ROADMAP §766 fine-tuned arm: instance labels + valid masks for all 46 + 46 painted soma
# cutouts, and one target-check PNG per dataset (prep_ft_data.py).
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
for DS in fafb banc; do
  $CMP/venv/bin/python $CMP/scripts/prep_ft_data.py --kmd-repo $KD --cmp $CMP --dataset $DS
done
