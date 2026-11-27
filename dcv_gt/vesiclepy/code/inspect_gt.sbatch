#!/bin/bash
#SBATCH -J vpy_gtinv
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:30:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
# Inventory of the 92 cross-validated soma GT cutouts (ROADMAP §766). Read-only on KMD's tree.
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
/home/ab714/.conda/envs/dcvssl/bin/python "$CMP/scripts/inspect_gt.py" \
  /n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv "$CMP/gt_inventory.csv"
