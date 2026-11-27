#!/bin/bash
#SBATCH -J xeval_dcv
#SBATCH -p gpu_connectomics
#SBATCH -A connectomics_contrib
#SBATCH --gres=gpu:1
#SBATCH -t 4:00:00
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/cross_dataset_eval/logs/%x_%j.log
#
# Cross-dataset transfer of the production v2 soma models (dcv-laptop2, 2026-11-19).
# KMD's eval/scripts/evaluate_model.py, read-only, with the run_cv_eval.sh settings verbatim.
# Run 2: run_kmd_eval.py stubs modules the venv lacks (torchio ...) that the scorer never calls;
# run 1 (60192851) died on "No module named torchio"; run 2 (60193783) on a probe order that
# half-imported torch (fixed: torch imported first). Tensor hashes were written by run 2. GT/ckpt check already done by run 1.
# Env: the vesiclepy_cmp venv that reproduced KMD's CV exactly (ROADMAP §766 zero-shot record).
set -uo pipefail
export PYTHONDONTWRITEBYTECODE=1
X=/n/data1/hms/neurobio/wilson/dcv_ssl/cross_dataset_eval
KD=/n/data3_vast/hms/neurobio/htem2/users/kd193/banc_dcv
PY=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/venv/bin/python
CK=$KD/train/checkpoints/bancsyn
FAFB_PROD=$CK/unet_20261019_0801_v2_fafbsoma_fafbsyn8nm_4depth_z3_crop320loss256_scratch_dicefix_lr0.001_cosine/best_model.pt
BANC_PROD=$CK/unet_20261019_0908_v2_banc_bancsyn8nmraw_4depth_z3_crop320loss256_scratch_dicefix_lr0.001_cosine/best_model.pt
FAFB_F0=$CK/unet_20261021_0324_v2_fafbsoma_fafbsyn8nm_4depth_z3_crop320loss256_scratch_dicefix_lr0.001_cosine_cvf0/best_model.pt
BANC_F0=$CK/unet_20261028_0706_v2_banc_bancsyn8nmraw_4depth_z3_crop320loss256_scratch_dicefix_lr0.001_cosine_banccvf0/best_model.pt
mkdir -p $X/results $X/lists
for DS in fafb banc; do
  cat $KD/train/dataset/cv/${DS}_f{0,1,2,3,4}_test.lst | sed '/^\s*$/d' > $X/lists/${DS}_union_test.lst
  echo "$DS union: $(wc -l < $X/lists/${DS}_union_test.lst) lines, $(sort -u $X/lists/${DS}_union_test.lst | wc -l) unique"
done
nvidia-smi --query-gpu=name,memory.total --format=csv
ev () {  # tag checkpoint lst
  echo "=== $1  $(date)"
  $PY $X/scripts/run_kmd_eval.py $KD/eval/scripts/evaluate_model.py --checkpoint "$2" --lst "$3" --tag "$1" --out-dir $X/results \
    --mode tiled --margin 64 --inner 1024 --quantize-uint8 \
    --postproc pipeline --gt-instances pipeline \
    --instance-xy-stride 1 --inst-overlap 0.25 --min-inst-voxels 0 \
    --min-pred-diameter-px 6.25 --score-margin 64 \
    --thresholds 0.3 0.5 0.7 0.8 0.9 > $X/logs/$1.log 2>&1
  rc=$?; echo "  $1 rc=$rc"; return $rc
}
# Harness checks: must reproduce KMD's cv_fafb/fafbcvf0 and cv_banc/banccvf0 exactly.
ev check_fafbcvf0 $FAFB_F0 $KD/train/dataset/cv/fafb_f0_test.lst || { tail -40 $X/logs/check_fafbcvf0.log; exit 1; }
ev check_banccvf0 $BANC_F0 $KD/train/dataset/cv/banc_f0_test.lst
# Transfer: each production model on all 46 of the other dataset's painted soma cutouts.
ev fafbmodel_on_banc $FAFB_PROD $X/lists/banc_union_test.lst
ev bancmodel_on_fafb $BANC_PROD $X/lists/fafb_union_test.lst
ls -la $X/results
