"""vpy_classify.py -- VesiclePy's released clear / dense-core classifier, applied to its own instances (ROADMAP §766).

VesiclePy's ves_seg segments ALL vesicles, clear and dense-core; our GT and detector are
DCV-only. VesiclePy's own answer is ves_cls/: a 3-class 3D CNN (StandardNet; classes CV =
clear vesicle, DV = dense-core vesicle, DVH = dense-core vesicle with halo) on a
5 x 31 x 31 (z, y, x) image patch centred on each instance. We reproduce its predict path:

  patch  : data/vesicle_mask.py:vesicle_instance_crop_chunk -- centre = (bbox min + bbox
           max) // 2 per axis, crop 5 x 31 x 31 from the CLAHE image, 'edge'-pad where the
           crop leaves the volume (with that function's own pad_left = (size - crop) // 2,
           reproduced as written).
  input  : ves_cls/scripts/data_loader.py:CustomDataset -- image.transpose(2, 0, 1), then
           (image - mean) / std of the patch. The instance mask is NOT a network input.
  model  : ves_cls/scripts/vesicle_net.py:StandardNet(1, 3), checkpoint
           model_checkpoint_balanced_multi.pth (the one its README's predict mode uses);
           argmax of the logits, 0 CV / 1 DV / 2 DVH.
Dense-core = DV or DVH.

Differences from VesiclePy's own use, stated in every record: our sections are 40 / 45 nm
(theirs 30 nm), so 5 sections span 200 / 225 nm rather than 150 nm; the image is CLAHE of
the 8-section em_zctx stack (6 GT sections plus one real section each side).
"""
import os
import sys
import warnings

import numpy as np
import torch
from scipy import ndimage as ndi

PATCH_SIZE = np.array([5, 31, 31])
CLASS_NAMES = ("CV", "DV", "DVH")
DENSE_CORE_CLASSES = (1, 2)
CHECKPOINT_NAME = "model_checkpoint_balanced_multi.pth"


class VesicleClassifier:
    def __init__(self, vesiclepy_dir, n_threads=4):
        sys.path.insert(0, os.path.join(vesiclepy_dir, "ves_cls"))
        from scripts.vesicle_net import StandardNet  # VesiclePy's own class
        torch.set_num_threads(n_threads)
        self.model = StandardNet(in_channels=1, num_classes=3)
        checkpoint = torch.load(os.path.join(vesiclepy_dir, "ves_cls", CHECKPOINT_NAME),
                                map_location="cpu")
        self.model.load_state_dict(checkpoint["model_state_dict"], strict=True)
        self.model.eval()
        self.cache = {}   # patch centre (z, y, x) -> class; the patch depends only on its centre

    def patch(self, image, centre):
        """vesicle_instance_crop_chunk's crop + edge pad, for one centre."""
        half = PATCH_SIZE // 2
        cz, cy, cx = centre
        crop = image[max(0, cz - half[0]):cz + half[0] + 1,
                     max(0, cy - half[1]):cy + half[1] + 1,
                     max(0, cx - half[2]):cx + half[2] + 1]
        pad_left = (PATCH_SIZE - crop.shape) // 2
        pad_right = PATCH_SIZE - crop.shape - pad_left
        return np.pad(crop, list(zip(pad_left, pad_right)), mode="edge")

    def classify(self, image, labels, batch_size=512):
        """image, labels: (Z, Y, X) on the same grid. Returns {label_id: class 0/1/2}."""
        boxes = ndi.find_objects(labels)
        ids, centres = [], []
        for index, box in enumerate(boxes):
            if box is None:
                continue
            # bbox max is inclusive in VesiclePy's compute_bbox_all; slice.stop is exclusive
            centres.append(tuple((s.start + (s.stop - 1)) // 2 for s in box))
            ids.append(index + 1)
        todo = sorted({c for c in centres if c not in self.cache})
        for start in range(0, len(todo), batch_size):
            chunk = todo[start:start + batch_size]
            labels_out = self.predict_patches(np.stack([self.patch(image, c) for c in chunk]))
            for centre, label in zip(chunk, labels_out):
                self.cache[centre] = int(label)
        return {i: self.cache[c] for i, c in zip(ids, centres)}

    def predict_patches(self, patches):
        """(N, 5, 31, 31) z-y-x image patches -> class 0/1/2 per patch, as CustomDataset feeds them."""
        batch = patches.astype(np.float32).transpose(0, 3, 1, 2)   # per-patch transpose(2, 0, 1)
        mean = batch.mean(axis=(1, 2, 3), keepdims=True)
        std = batch.std(axis=(1, 2, 3), keepdims=True, ddof=1)      # torch .std() is unbiased
        if np.any(std == 0):
            warnings.warn(f"{int(np.sum(std == 0))} flat patches (std 0); their class is "
                          "undefined -- they are called CV (not dense-core)")
            std[std == 0] = np.inf
        batch = (batch - mean) / std
        with torch.no_grad():
            logits = self.model(torch.from_numpy(batch)[:, None])
        return logits.argmax(dim=1).numpy()


if __name__ == "__main__":
    # Wiring check on VesiclePy's own labelled cell (ves_cls/data/SHL55: im.h5 patches +
    # 1-based label.h5): our transpose / normalisation / checkpoint must classify it as well as
    # VesiclePy's eval mode would. A low accuracy here means our harness is wrong, not the model.
    import h5py
    vesiclepy_dir = sys.argv[1]
    cell_dir = os.path.join(vesiclepy_dir, "ves_cls", "data", "SHL55")
    with h5py.File(os.path.join(cell_dir, "im.h5"), "r") as handle:
        patches = handle["main"][:]
    with h5py.File(os.path.join(cell_dir, "label.h5"), "r") as handle:
        truth = handle["main"][:].astype(int) - 1
    if len(truth) != len(patches):
        # SHL55 ships 2853 labels for 2768 patches; VesiclePy's eval mode (CustomDataset,
        # labels[idx]) pairs them by position, so the first len(patches) labels are used. We
        # do the same, and say so: a misalignment would show as accuracy near the class base rate.
        warnings.warn(f"SHL55: {len(truth)} labels for {len(patches)} patches -- pairing by "
                      "position as VesiclePy's eval does (first labels only)")
        truth = truth[:len(patches)]
    classifier = VesicleClassifier(vesiclepy_dir)
    predicted = np.concatenate([classifier.predict_patches(patches[i:i + 512])
                                for i in range(0, len(patches), 512)])
    unlabelled = truth < 0     # label 0 in the 1-based file = not labelled; CustomDataset maps it to -1
    print(f"SHL55 patches {patches.shape} {patches.dtype}; {int(unlabelled.sum())} unlabelled (left out); "
          f"labels {np.bincount(truth[~unlabelled], minlength=3)}")
    predicted, truth = predicted[~unlabelled], truth[~unlabelled]
    base_rate = np.bincount(truth, minlength=3).max() / len(truth)
    print(f"accuracy {np.mean(predicted == truth):.3f} (n = {len(truth)}; majority-class base rate {base_rate:.3f})")
    for k, name in enumerate(CLASS_NAMES):
        sel = truth == k
        print(f"  {name}: recall {np.mean(predicted[sel] == k):.3f} (n {int(sel.sum())}), "
              f"predicted {int(np.sum(predicted == k))}")
