"""Run KMD's eval/scripts/evaluate_model.py UNCHANGED, in a venv that lacks packages its imports name
but the scorer never calls (train/models.py imports torchio etc.; inference/pipeline/utils.py imports
caveclient, trimesh, meshparty, cloudvolume, tensorstore ...).
For each such name, ONLY if the real import fails, a stub module is registered whose attributes raise
when used. Every stub is printed. Before running, the deployed pipeline post-processing is loaded the
same way evaluate_model.py loads it, and we stop if that fails (evaluate_model.py would otherwise fall
back silently inside a try/except).
Usage: python run_kmd_eval.py /path/to/evaluate_model.py <its arguments>"""
import importlib, importlib.util, os, runpy, sys, traceback, types

import torch  # the real one, first: a failed probe below must never leave torch half-imported
print("torch", torch.__version__, "cuda", torch.cuda.is_available(), flush=True)

OPTIONAL = ["torchio", "tifffile", "cv2", "sklearn", "sklearn.model_selection",
            "torchvision", "torch.utils.tensorboard", "caveclient", "trimesh", "meshparty", "meshparty.trimesh_io",
            "cloudvolume", "tensorstore", "h5py", "joblib", "networkx", "matplotlib", "matplotlib.pyplot",
            "pandas"]


class _Missing:
    def __init__(self, name): self._n = name
    def __call__(self, *a, **k): raise RuntimeError(f"stubbed module used: {self._n}")
    def __getattr__(self, a): return _Missing(f"{self._n}.{a}")


def _stub(name):
    m = types.ModuleType(name); m.__path__ = []
    m.__getattr__ = lambda a, _n=name: _Missing(f"{_n}.{a}")
    sys.modules[name] = m
    if "." in name:
        parent, child = name.rsplit(".", 1)
        if parent in sys.modules: setattr(sys.modules[parent], child, m)


stubbed = []
for name in OPTIONAL:
    try:
        importlib.import_module(name)
    except Exception as e:
        print(f"--- probe {name} failed:", flush=True); traceback.print_exc()
        for k in [k for k in sys.modules if k == name or k.startswith(name + ".")]:
            del sys.modules[k]  # drop a partial import before stubbing
        _stub(name); stubbed.append(f"{name} ({type(e).__name__})")
print("WARNING: stubbed (absent, unused by the scorer):", stubbed if stubbed else "none", flush=True)

script = os.path.abspath(sys.argv[1])
pipe = os.path.join(os.path.dirname(script), "..", "..", "inference", "pipeline", "utils.py")
spec = importlib.util.spec_from_file_location("dcv_pipeline_utils_check", pipe)
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
assert callable(mod._process_single_slice) and callable(mod.stitch_2d_labels_to_3d)
print("pipeline post-processing loads:", pipe, flush=True)

sys.argv = [script] + sys.argv[2:]
g = runpy.run_path(script, run_name="__main__")
