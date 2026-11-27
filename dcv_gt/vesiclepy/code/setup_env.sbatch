#!/bin/bash
#SBATCH -J vpy_env
#SBATCH -p short
#SBATCH -A wilson
#SBATCH -t 0:45:00
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -o /n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp/logs/%x_%j.log
#
# Build the VesiclePy environment for ROADMAP §766 (VesiclePy vs our DCV detector).
#
# A NEW venv on top of the dcvssl conda python (torch 2.3.1+cu121, numpy 2.4), with
# --system-site-packages so torch/numpy/scipy/skimage come from dcvssl unchanged. dcvssl
# itself is never modified: everything installed here lands in the venv.
#
# PyTorch Connectomics is the LEGACY yacs/Trainer code (commit 8f242a5a, 2025-06-16): VesiclePy
# (d5d65fa, 2025-07-31) calls connectomics.engine.Trainer and connectomics.utils.process, which
# the current PyTC master (a rewrite) no longer has. It is a git worktree at src/pytc_legacy.
#
#   sbatch o2/vesiclepy/setup_env.sbatch      (from the copy under vesiclepy_cmp/scripts)
set -euo pipefail

CMP=/n/data1/hms/neurobio/wilson/dcv_ssl/vesiclepy_cmp
BASE_PY=/home/ab714/.conda/envs/dcvssl/bin/python
VENV=$CMP/venv

# pip caches go to data1, not $HOME (home quota)
export PIP_CACHE_DIR=$CMP/pip_cache
export TMPDIR=$CMP/tmp
mkdir -p "$PIP_CACHE_DIR" "$TMPDIR"

if [ ! -x "$VENV/bin/python" ]; then
  "$BASE_PY" -m venv --system-site-packages "$VENV"
fi
PY=$VENV/bin/python

# Pin what dcvssl already provides, so pip cannot swap torch or numpy underneath it.
CONSTRAINTS=$CMP/constraints.txt
"$PY" - > "$CONSTRAINTS" <<'EOF'
import importlib.metadata as md
for name in ["torch", "numpy", "scipy", "scikit-image", "opencv-python-headless", "pandas", "matplotlib"]:
    print(f"{name}=={md.version(name)}")
EOF
echo "constraints:"; cat "$CONSTRAINTS"

"$PY" -m pip install --upgrade pip
# torchvision matching torch 2.3.1+cu121 (PyTC legacy imports torchvision); --no-deps keeps torch.
"$PY" -m pip install --no-deps torchvision==0.18.1+cu121 --index-url https://download.pytorch.org/whl/cu121
# PyTC legacy runtime deps (setup.py install_requires minus jupyter) and em_util's.
"$PY" -m pip install -c "$CONSTRAINTS" yacs gputil h5py tensorboard einops \
    connected-components-3d networkx edt
# monai 1.4 declares numpy<2 but dcvssl has numpy 2.4; PyTC legacy imports monai only for its
# transformer models (unetr/swinunetr), not VesiclePy's unet_3d. Installed WITHOUT deps so it
# cannot pull numpy 1.x into the venv; the import check below confirms it still loads.
echo "WARNING: monai installed with --no-deps over numpy $("$PY" -c 'import numpy; print(numpy.__version__)') (monai 1.4 declares numpy<2)" >&2
"$PY" -m pip install --no-deps "monai==1.4.0"
# The two repos, editable, without letting them re-resolve dependencies.
"$PY" -m pip install --no-deps --no-build-isolation -e "$CMP/src/pytc_legacy"
"$PY" -m pip install --no-deps --no-build-isolation -e "$CMP/src/em_util"

echo "=== import check (CPU)"
"$PY" - <<'EOF'
import torch, numpy, monai, connectomics, em_util, cc3d, h5py, yacs
from connectomics.utils.process import bcd_watershed
from connectomics.engine import Trainer
print("torch", torch.__version__, "numpy", numpy.__version__, "monai", monai.__version__)
print("connectomics from", connectomics.__file__)
EOF
"$PY" -m pip freeze > "$CMP/venv_freeze.txt"
echo "ENV OK"
