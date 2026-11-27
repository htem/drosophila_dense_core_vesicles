#!/bin/bash
#SBATCH -J vpy_pilot
#SBATCH -p gpu_connectomics
#SBATCH -A connectomics_contrib
#SBATCH --gres=gpu:1
#SBATCH -t 0:20:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# GPU pilot for ROADMAP §766: VesiclePy's released checkpoint loads (strict) and predicts the
# repo's own sample. Needs the venv from setup_env.sbatch.
set -euo pipefail
CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
nvidia-smi --query-gpu=name,memory.total --format=csv
"$CMP/venv/bin/python" "$CMP/scripts/pilot_load_checkpoint.py" "$CMP/VesiclePy"
