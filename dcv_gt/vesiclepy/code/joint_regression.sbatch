#!/bin/bash
#SBATCH -J vpy_joint_regression
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o logs/%x_%j.log
#
# Gate before the joint arm is scored: dcvdetect's regression test of the joint fold-0 model
# (joint_fafb_banc_v1-cvf0) on dcvsoma51, run natively by dcvdetect, must give the score the
# cross-validation recorded for nnU-Net's own prediction (threshold 0.4: voxel TP / FP / FN
# 205848 / 54563 / 17388). Runs only the dcvdetect test, from its checkout and its venv.
set -euo pipefail
R=${DCVDETECT_ROOT:-/path/to/dcvdetect_release}   # dcvdetect checkout (dcvdetect_main/ with .venv), weights, test data
export DCVDETECT_CACHE=$R/dcvdetect_cache DCVDETECT_TEST_DATA=$R/testdata
W=$R/weights_main
export DCVDETECT_WEIGHTS=$W
ls -la $W $R/testdata
unset PYTHONPATH
cd $R/dcvdetect_main
git log --oneline -1
.venv/bin/python -m pytest -m regression tests/test_regression.py -v -rs -p no:cacheprovider -o addopts="" -W ignore \
    -k "joint_cvf0 or kmd_published"
