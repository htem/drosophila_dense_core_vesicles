"""Per-tensor sha256 of a checkpoint's weights (the 'model' entry if present), so two files can be
compared without moving them. Usage: python tensor_hashes.py OUT.json CKPT [CKPT ...]"""
import hashlib, json, sys
import torch
out = {}
for p in sys.argv[2:]:
    ck = torch.load(p, map_location="cpu", weights_only=False)
    sd = ck.get("model", ck.get("model_state_dict", ck)) if isinstance(ck, dict) else ck
    out[p] = {"top_keys": sorted(ck.keys()) if isinstance(ck, dict) else None,
              "tensors": {k: [str(v.dtype), list(v.shape),
                              hashlib.sha256(v.detach().cpu().contiguous().numpy().tobytes()).hexdigest()]
                          for k, v in sd.items() if hasattr(v, "shape")}}
    print(p, len(out[p]["tensors"]), "tensors")
json.dump(out, open(sys.argv[1], "w"), indent=0)
