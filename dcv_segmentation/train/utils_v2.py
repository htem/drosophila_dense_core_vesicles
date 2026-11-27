"""
utils_v2.py

Dataset and loss for train_v2.py. Shares the architecture and the GT-instancing
helpers with models.py; what differs is listed here, with the measurement that
motivated each change.

1. POSITIVE CROPPING IS ACTUALLY APPLIED, AND IS PER-DOMAIN.
   In models.py the call to _random_crop_with_foreground is commented out, so
   `positive_crop=True` silently did nothing and every crop was a plain
   A.RandomCrop. Measured on the BANC mix (300 crops each):

       banc_syn  off -> 12% of crops contain no annotated DCV
       banc_syn  on  ->  0%                      (mean positive px +6%)
       banc      off -> 64% of crops contain no annotated DCV

   The soma domain is the one that suffers most: a 256 crop out of a soma
   cutout frequently lands outside cell_seg entirely, and there the loss is
   masked to zero, so the batch teaches nothing. Which domains get the
   foreground-biased crop is therefore a parameter, not a constant.

2. DICE IS MASKED AFTER THE SIGMOID.
   models.py computes dice_loss_per_batch(logits * cell_mask, masks * cell_mask).
   Multiplying the LOGITS by zero outside the ROI gives logit 0 -> sigmoid 0.5,
   i.e. half a positive prediction on every pixel outside the cell, which lands
   in the Dice denominator. Measured on a real batch at epoch 80:

       banc soma   dice_loss as-coded 0.9923   masked after sigmoid 0.8016
       banc_syn    dice_loss as-coded 0.9932   masked after sigmoid 0.9932

   banc_syn has no cell_seg (mask is all ones) so it is unaffected; the bug is
   asymmetric across domains, which is exactly what you do not want in a mixed
   run. Set mask_dice_after_sigmoid=False to reproduce the old behaviour.

3. pos_weight IS ACTUALLY PASSED TO THE BCE.
   train.py defines POS_WEIGHT = 2.0 and never uses it: the call is
   binary_cross_entropy_with_logits(logits, masks, reduction='none') with no
   pos_weight argument. Here it is a real parameter; pass 1.0 for the old
   behaviour.

4. WHOLE VOLUMES ARE CACHED PER WORKER.
   models.py calls zarr.open(p) inside __getitem__, so every sample re-opens the
   store. On NFS that put all 12 workers in uninterruptible sleep, and with
   z_context=3 each sample reads 3 slices instead of 1 (measured: 93 s/epoch
   against ~15 s for plain 2D). The arrays are small -- a BANC soma cutout is
   6 x 1500 x 1500 uint8 = 13.5 MB, the whole training set ~0.5 GB per worker --
   so each worker decodes a volume once on first touch and keeps it.

5. 2.5D INPUT (z_context).
   The network sees k adjacent sections as CHANNELS and predicts the centre one.
   Measured on BANC GT: 65% of soma DCVs and 90% of syn DCVs occupy a SINGLE
   section, so z carries almost no shape information -- but it does carry
   context, which is what separates a real vesicle from a one-section cross
   section of a tubule or a mitochondrial edge. z is collapsed in conv1, so the
   output stays 2D and the deployed per-slice watershed + 3D IoU stitch is
   unchanged. Cost measured at +288 parameters and 1.01x forward time.
   Edges prefer REAL context: if the zarr carries `volumes/em_zctx` (written by
   groundtruth/add_z_context.py) the window is taken from it, offset by the
   root attribute `gt_z_offset`, so the first and last annotated sections see
   genuine neighbouring tissue. Without it the window is replicate-padded,
   which affected 33% of soma training slices at k=3 and 67% at k=5.

6. CENTRE-CROP LOSS (centre_crop).
   Measured effective receptive field of the trained model on real EM: 95% of
   the gradient mass within +-48 px, 99% within +-64 px (full RF 188 px). A
   256 crop reflect-pads its own borders, so 61% of its pixels are partly
   conditioned on fabricated context, while at inference --margin 64 gives every
   pixel real context. Feeding a 320 crop and supervising the centre 256 removes
   that mismatch at 1.56x compute, and keeps the supervised pixel count (masking
   the loss inside a 256 crop would cost 61% of the supervised pixels for the
   same compute).

The focal normalisation (dividing by masked_bce.sum() rather than by a pixel
count) is kept as-is so v2 runs stay comparable to the v1 runs; it is exposed as
focal_weight if you want to rebalance the two terms.
"""

import numpy as np
import torch
import torch.nn.functional as F
from torch.utils.data import Dataset
import zarr

from models import UNet, pipeline_instance_labels, create_boundary_weight_map  # noqa: F401


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def normalised_distance_map(gt3d):
    """Per-object, per-slice normalised EDT in [0, 1], as uint8 0-255.

    Why per-OBJECT normalisation: VesiclePy seeds its watershed from a "high
    distance" threshold, which only works at a fixed threshold if every object
    peaks at the same value regardless of size. Dividing each connected
    component by its own maximum guarantees a 1.0 voxel in every vesicle,
    whether it is 60 nm or 150 nm across.

    Why per-SLICE (2D) rather than 3D: 65% of BANC soma DCVs and 90% of syn
    DCVs occupy a single section, so a 3D EDT would be degenerate in z. The
    in-plane distance is the informative one at 8 x 8 x 45 nm.
    """
    from scipy import ndimage as ndi
    out = np.zeros(gt3d.shape, dtype=np.uint8)
    for z in range(gt3d.shape[0]):
        m = gt3d[z]
        if not m.any():
            continue
        d = ndi.distance_transform_edt(m)
        lab, n = ndi.label(m)
        if not n:
            continue
        peak = ndi.maximum(d, lab, index=np.arange(1, n + 1))
        peak = np.concatenate([[1.0], np.maximum(peak, 1e-6)])
        out[z] = np.clip(d / peak[lab] * 255.0, 0, 255).astype(np.uint8)
    return out


def centre_crop(t, size):
    """Centre (size x size) of a (..., H, W) tensor. No-op when already size."""
    h, w = t.shape[-2:]
    if h == size and w == size:
        return t
    top, left = (h - size) // 2, (w - size) // 2
    return t[..., top:top + size, left:left + size]


N_BINS = 1000


def ap_from_histograms(pos_hist, neg_hist):
    """Voxel-level average precision from probability histograms.

    Mirrors eval/evaluate_model.py:sweep_from_histograms so the number selected
    on during training is the same quantity reported afterwards. Threshold-free,
    which matters: Dice at a fixed 0.5 picked the wrong epoch in three of three
    runs (syn-only scored the BEST Dice, 0.634, and the WORST AP, 0.659).
    """
    pos_hist = np.asarray(pos_hist, dtype=np.float64)
    neg_hist = np.asarray(neg_hist, dtype=np.float64)
    tp = np.cumsum(pos_hist[::-1])[::-1]
    fp = np.cumsum(neg_hist[::-1])[::-1]
    fn = pos_hist.sum() - tp
    prec = np.divide(tp, tp + fp, out=np.zeros_like(tp), where=(tp + fp) > 0)
    rec = np.divide(tp, tp + fn, out=np.zeros_like(tp), where=(tp + fn) > 0)
    f1 = np.divide(2 * prec * rec, prec + rec,
                   out=np.zeros_like(tp), where=(prec + rec) > 0)
    order = np.argsort(rec)
    r, p = rec[order], prec[order]
    ap = float(np.sum(np.diff(np.concatenate([[0.0], r])) * p))
    b = int(np.argmax(f1))
    edges = np.linspace(0.0, 1.0, N_BINS + 1)
    centres = 0.5 * (edges[:-1] + edges[1:])
    return ap, float(f1[b]), float(centres[b])


# --------------------------------------------------------------------------- #
# Loss
# --------------------------------------------------------------------------- #
def masked_focal_dice_loss(logits, masks, cell_masks,
                           focal_alpha=1.0, focal_gamma=2.0, focal_weight=1.0,
                           dice_weight=1.0, pos_weight=1.0,
                           mask_dice_after_sigmoid=True, smooth=1e-7):
    """Focal + Dice, both restricted to cell_masks.

    cell_masks is 1 inside the supervised region and 0 outside. For the soma
    domains that is the segmented cell; for the whole-cell/neuropil domains it
    is the entire field of view.

    Returns (total, focal_loss, dice_loss). Both components are LOSSES, so
    LOWER IS BETTER; dice_loss = 1 - dice_coefficient. They are returned
    separately because the Dice term saturates near 1.0 on this task (i.e. a
    dice coefficient near 0), so it carries most of the loss MAGNITUDE while
    contributing very little of the loss VARIATION.
    """
    pw = None
    if pos_weight is not None and pos_weight != 1.0:
        pw = torch.as_tensor(pos_weight, device=logits.device, dtype=logits.dtype)

    bce_map = F.binary_cross_entropy_with_logits(
        logits, masks, reduction="none", pos_weight=pw)
    masked_bce = bce_map * cell_masks
    pt = torch.exp(-masked_bce)
    # NORMALISE BY THE SUPERVISED PIXEL COUNT, NOT BY THE BCE SUM.
    #
    # Dividing by masked_bce.sum() turned this into a RATIO -- the share of total BCE
    # contributed by hard examples -- instead of a magnitude. Under that form a confident
    # background is PENALISED: the denominator collapses faster than the numerator, so
    # with foreground held at p=0.47 and 0.3% positives, the loss reads 0.0272 at a
    # background of 0.154, bottoms out at 0.0143 around 0.05, and climbs to 0.1950 at
    # 0.001 -- 13x worse for being confidently right. The trained model duly sat at a
    # near-constant background of 0.154 (median 0.1542, p90 0.1573 on bancdcvsoma031),
    # which is simply the optimum of the objective as it was written.
    #
    # It also compressed the whole output into [0.15, 0.90]: the GT median probability
    # was 0.474, so half of every annotated vesicle fell below a 0.5 threshold, which
    # cost recall at every operating point.
    #
    # Dividing by the number of supervised pixels is the standard formulation and is
    # monotone in the thing we want: the same sweep gives 0.00459 -> 0.00064 as the
    # background falls, so there is a real gradient pushing it to zero.
    focal = ((focal_alpha * (1 - pt) ** focal_gamma * masked_bce).sum()
             / (cell_masks.sum() + 1e-8))

    if mask_dice_after_sigmoid:
        # Correct: zero out PROBABILITIES outside the ROI.
        pred = torch.sigmoid(logits) * cell_masks
    else:
        # Original behaviour: zeroing logits makes outside-ROI pixels predict 0.5.
        pred = torch.sigmoid(logits * cell_masks)
    tgt = masks * cell_masks

    pred = pred.reshape(pred.size(0), -1)
    tgt = tgt.reshape(tgt.size(0), -1)
    inter = (pred * tgt).sum(dim=1)
    union = pred.sum(dim=1) + tgt.sum(dim=1)
    dice_loss = 1 - ((2.0 * inter + smooth) / (union + smooth)).mean()

    return (focal_weight * focal + dice_weight * dice_loss), focal, dice_loss


# --------------------------------------------------------------------------- #
# Dataset
# --------------------------------------------------------------------------- #
class Zarr2DDatasetV2(Dataset):
    """One item per z slice of each zarr.

    positive_crop_tags : iterable of domain tags whose training crops are
                         rejection-sampled until the crop holds >=1 annotated
                         voxel. None => every domain. Empty => none.
                         Ignored when positive_crop is False (i.e. validation).
    """

    def __init__(self, zarr_paths, transforms=None, img_size=256,
                 positive_crop=False, positive_crop_tags=None, max_tries=30,
                 min_gt_voxels=0, min_gt_diameter_px=0, verbose=True,
                 cell_aware_crop=True, val_bbox_margin=0,
                 z_context=1, boundary_weight=False, pre_crop=False,
                 train_mode=False, dist_target=False, z_ranges=None):
        self.items = []
        self.transforms = transforms
        self.img_size = img_size
        self.positive_crop = positive_crop
        self.train_mode = bool(train_mode)
        self.dist_target = bool(dist_target)
        self.positive_crop_tags = (None if positive_crop_tags is None
                                   else set(positive_crop_tags))
        self.max_tries = max_tries
        if z_context < 1 or z_context % 2 == 0:
            raise ValueError("z_context must be odd and >= 1")
        self.z_context = z_context          # 1 = plain 2D, 3 = 2.5D, ...
        # create_boundary_weight_map is a distance transform over the FULL
        # slice (1500x1500 for a soma cutout) and the v2 loss never uses it:
        # computing it per sample cost ~80 s of every 97 s epoch. Off by default.
        self.boundary_weight = boundary_weight
        # A soma slice is 1500x1500; materialising it as float32 (x k channels)
        # for every sample, only for A.RandomCrop to keep 320, dominated the
        # epoch time. Take a rotation-safe window (ceil(img_size*sqrt2)) out of
        # the uint8 array first -- ~10x less data through the augmentations.
        # ONLY for training. It takes a RANDOM window, so leaving it on for a
        # validation set scores a different crop every epoch -- which silently
        # corrupted checkpoint selection on the first 2.5D run.
        self.pre_crop = bool(pre_crop) and bool(train_mode)
        self.pre_size = int(np.ceil(img_size * np.sqrt(2))) if pre_crop else None
        # CELL-AWARE CROPPING. The pre-crop window used to be drawn uniformly over the
        # whole field of view, which ignores where the target cell actually is. The loss
        # is masked by cell_seg, so a window that misses the soma produces exactly zero
        # gradient. Measured on banctrain_v2: 24.1% of 320px crops contained NO cell
        # voxels at all, and mean cell coverage inside a crop was only 37%. (FAFB is
        # unaffected -- its cutouts are cropped per soma, 0.0% empty.) Anchoring the
        # window on a random ON-CELL voxel removes the dead draws.
        #
        # Deliberately NOT forcing full coverage: crops straddling the soma boundary
        # teach the membrane, which is where a chunk of the false positives live. The
        # anchor is a random cell voxel, so partial-coverage windows still occur
        # naturally at the right rate -- we only drop the ones that see nothing.
        self.cell_aware_crop = bool(cell_aware_crop) and self.pre_crop
        self._cell_anchor_cache = {}
        # VALIDATION BBOX CROP. Every val metric is accumulated only where cell_seg > 0
        # (see validate(): tp/fp/fn are multiplied by c_, and the AP histograms use
        # valid = c_ > 0), so voxels outside the soma cost compute and change nothing.
        # A BANC soma cutout is 1500x1500 with the cell filling 5-70% of it, which made
        # one validation pass ~32 s against FAFB's 1-4 s -- about half of BANC's wall
        # clock at VAL_EVERY_STEPS=400.
        #
        # Cropping to the cell bbox grown by `val_bbox_margin` and CLIPPED to the frame
        # leaves the reported numbers unchanged, provided the margin is at least
        # VAL_MARGIN: a cell voxel that sat >= VAL_MARGIN from the original frame edge
        # still sits >= VAL_MARGIN from the cropped edge, and one that sat closer was
        # clipped at the same real boundary, so the border exclusion makes the identical
        # decision either way. The margin also has to cover the receptive field -- 99% of
        # the trained model's gradient mass is within +-64 px -- so 192 is comfortable.
        self.val_bbox_margin = int(val_bbox_margin) if not train_mode else 0
        self._bbox_cache = {}
        self.has_cell_seg = {}
        self._handles = {}          # per-worker cache, populated lazily
        self._vol_cache = {}        # per-worker decoded volumes

        # Optional per-zarr section range, {path: (z0, z1)}. Restricts which sections
        # become items; the z-context window in __getitem__ still indexes the full EM
        # array, so a section at z1-1 reads real neighbouring EM from z1.
        self.z_ranges = dict(z_ranges or {})

        self.z_src = {}          # path -> ("em"|"em_zctx", gt_z_offset)
        for p, tag in zarr_paths:
            root = zarr.open(p, mode="r")
            vols = root["volumes"]
            self.has_cell_seg[p] = "cell_seg" in vols
            if "em_zctx" in vols:
                self.z_src[p] = ("em_zctx", int(root.attrs.get("gt_z_offset", 0)))
            else:
                self.z_src[p] = ("em", 0)
            n_z = int(vols["em"].shape[0])
            z0, z1 = self.z_ranges.get(p, (0, n_z))
            z0, z1 = max(0, int(z0)), min(n_z, int(z1))
            for z in range(z0, z1):
                self.items.append((p, tag, z))

        n_ctx = sum(1 for v in self.z_src.values() if v[0] == "em_zctx")
        if n_ctx and verbose:
            print(f"Zarr2DDatasetV2: {n_ctx}/{len(self.z_src)} zarrs have em_zctx; "
                  f"z-context read from real neighbouring sections for those.")

        n_ranged = sum(1 for p in self.z_src if p in self.z_ranges)
        if n_ranged and verbose:
            print(f"Zarr2DDatasetV2: {n_ranged}/{len(self.z_src)} zarrs restricted to a "
                  f"section range; only those sections are used as items.")

        n_no_cell = sum(1 for v in self.has_cell_seg.values() if not v)
        if n_no_cell and verbose:
            print(f"Zarr2DDatasetV2: {n_no_cell}/{len(self.has_cell_seg)} zarrs have no "
                  f"cell_seg; supervising the full field of view for those.")

        self.gt_keep = self._build_gt_filter(zarr_paths, min_gt_voxels,
                                             min_gt_diameter_px, verbose)

    # ---------------- GT size filter (unchanged logic from models.py) --------
    def _build_gt_filter(self, zarr_paths, min_gt_voxels, min_gt_diameter_px, verbose):
        gt_keep = {}
        if not (min_gt_voxels or min_gt_diameter_px):
            return gt_keep
        from scipy import ndimage as _ndi

        def _thr(spec, tag):
            return float(spec.get(tag, 0)) if isinstance(spec, dict) else float(spec or 0)

        dropped = kept = 0
        for p, tag in dict((p, t) for p, t in zarr_paths).items():
            v_thr, d_thr = _thr(min_gt_voxels, tag), _thr(min_gt_diameter_px, tag)
            if v_thr <= 0 and d_thr <= 0:
                continue
            annot = np.asarray(zarr.open(p, mode="r")["volumes"]["dcv_annot"][:])
            gt = annot > (127 if annot.max() > 1 else 0)
            lab = pipeline_instance_labels(gt)       # deployed watershed, not plain CC
            n = int(lab.max())
            if not n:
                continue
            drop = np.zeros(n + 1, dtype=bool)
            if v_thr > 0:
                drop |= np.bincount(lab.ravel(), minlength=n + 1) < v_thr
            if d_thr > 0:
                area = np.zeros(n + 1)
                for z in range(lab.shape[0]):
                    s = lab[z][lab[z] > 0]
                    if s.size:
                        area = np.maximum(area, np.bincount(s, minlength=n + 1))
                drop |= (2 * np.sqrt(area / np.pi)) < d_thr
            drop[0] = False
            small = np.flatnonzero(drop)

            # Hand object rims (opened away by the watershed) to their nearest
            # instance, so dropping an object takes its rim with it.
            orphan = gt & (lab == 0)
            for z in np.flatnonzero(orphan.any(axis=(1, 2))):
                if not (lab[z] > 0).any():
                    continue
                idx = _ndi.distance_transform_edt(lab[z] == 0, return_distances=False,
                                                  return_indices=True)
                m = orphan[z]
                lab[z][m] = lab[z][tuple(idx)][m]

            keep = ~np.isin(lab, small) if small.size else np.ones(lab.shape, dtype=bool)
            keep &= ~(gt & (lab == 0))
            gt_keep[p] = keep
            dropped += int(small.size)
            kept += int(n - small.size)
        if verbose:
            print(f"Zarr2DDatasetV2: GT filter (min_voxels={min_gt_voxels}, "
                  f"min_diameter_px={min_gt_diameter_px}) -> kept {kept} objects, "
                  f"dropped {dropped} across {len(gt_keep)} zarrs")
        return gt_keep

    # ---------------- plumbing ----------------------------------------------
    def __len__(self):
        return len(self.items)

    def _vols(self, p):
        """Cached per worker process; zarr handles do not survive forking."""
        v = self._handles.get(p)
        if v is None:
            v = zarr.open(p, mode="r")["volumes"]
            self._handles[p] = v
        return v

    def _arr(self, p, name):
        """Whole decoded array, cached per worker. See note 4 in the header."""
        key = (p, name)
        a = self._vol_cache.get(key)
        if a is None:
            if name == "_dist_target":
                g = self._arr(p, "dcv_annot")
                g = g > (127 if g.max() > 1 else 0)
                keep = self.gt_keep.get(p)
                if keep is not None:
                    g = g & keep
                a = normalised_distance_map(g)
            else:
                a = np.asarray(self._vols(p)[name][:])
            self._vol_cache[key] = a
        return a

    def _cell_bbox(self, p, z):
        """(y0, y1, x0, x1) of cell_seg on slice z, grown by val_bbox_margin and clipped."""
        key = (p, z)
        if key in self._bbox_cache:
            return self._bbox_cache[key]
        out = None
        if self.has_cell_seg.get(p, False):
            c = self._arr(p, "cell_seg")[z] > 0
            ys, xs = np.nonzero(c)
            if ys.size:
                e = self.val_bbox_margin
                H, W = c.shape
                out = (max(int(ys.min()) - e, 0), min(int(ys.max()) + 1 + e, H),
                       max(int(xs.min()) - e, 0), min(int(xs.max()) + 1 + e, W))
        self._bbox_cache[key] = out
        return out

    def _cell_anchors(self, p, z, step=8):
        """Coordinates of on-cell voxels for slice z, subsampled on a `step` grid.

        Cached per (path, z) and per worker. Subsampling keeps the cache small
        (a 1500x1500 soma at step 8 is at most ~35k points) while still covering
        the mask densely enough that the chosen anchor is effectively uniform
        over it. Returns None when the slice has no cell_seg or is empty, in
        which case the caller falls back to a uniform draw.
        """
        key = (p, z)
        if key in self._cell_anchor_cache:
            return self._cell_anchor_cache[key]
        out = None
        if self.has_cell_seg.get(p, False):
            c = self._arr(p, "cell_seg")[z][::step, ::step] > 0
            ys, xs = np.nonzero(c)
            if ys.size:
                out = (ys * step, xs * step)
        if len(self._cell_anchor_cache) > 512:      # bound the per-worker cache
            self._cell_anchor_cache.clear()
        self._cell_anchor_cache[key] = out
        return out

    def _crop_with_foreground(self, img, mask, cell, dist):
        """Rejection-sample a crop containing >=1 annotated voxel."""
        H, W = mask.shape
        s = self.img_size
        if H <= s or W <= s:
            return img, mask, cell, dist
        for _ in range(self.max_tries):
            y = np.random.randint(0, H - s)
            x = np.random.randint(0, W - s)
            if mask[y:y + s, x:x + s].sum() > 0:
                break
        else:
            y = np.random.randint(0, H - s)
            x = np.random.randint(0, W - s)
        sl = (slice(y, y + s), slice(x, x + s))
        return img[sl], mask[sl], cell[sl], dist[sl]      # img may be (H,W,C)

    def _wants_positive_crop(self, tag):
        return (self.positive_crop
                and (self.positive_crop_tags is None or tag in self.positive_crop_tags))

    def __getitem__(self, idx):
        p, tag, z = self.items[idx]
        vols = self._vols(p)

        src, zoff = self.z_src.get(p, ("em", 0))
        EM = self._arr(p, src)
        nz = EM.shape[0]
        zc = z + zoff                      # centre of the window inside EM
        ys = xs = slice(None)
        if self.val_bbox_margin:
            bb = self._cell_bbox(p, z)
            if bb is not None:
                ys, xs = slice(bb[0], bb[1]), slice(bb[2], bb[3])
        if self.pre_crop and not self._wants_positive_crop(tag):
            H, W = EM.shape[1], EM.shape[2]
            ps = self.pre_size
            if H > ps and W > ps:
                y0 = x0 = None
                if self.cell_aware_crop:
                    anc = self._cell_anchors(p, z)
                    if anc is not None:
                        i = np.random.randint(anc[0].size)
                        # centre the window on the anchor, then clip into bounds;
                        # clipping is what still allows partial-coverage windows
                        # near the edge of the field of view.
                        y0 = int(np.clip(anc[0][i] - ps // 2, 0, H - ps))
                        x0 = int(np.clip(anc[1][i] - ps // 2, 0, W - ps))
                if y0 is None:                       # no cell_seg -> uniform, as before
                    y0 = np.random.randint(0, H - ps)
                    x0 = np.random.randint(0, W - ps)
                ys, xs = slice(y0, y0 + ps), slice(x0, x0 + ps)
        if self.z_context == 1:
            em = EM[zc][ys, xs].astype(np.float32)[..., None]
        else:
            # replicate-pad at the cutout edges: a 6-slice soma cutout must
            # still yield 6 training samples, not 4.
            r = self.z_context // 2
            idx = [min(max(zc + d, 0), nz - 1) for d in range(-r, r + 1)]
            em = np.stack([EM[i][ys, xs] for i in idx], axis=-1).astype(np.float32)
        dcv = self._arr(p, "dcv_annot")[z][ys, xs].astype(np.float32)

        keep = self.gt_keep.get(p)
        if keep is not None:
            dcv = dcv * keep[z]

        if self.has_cell_seg.get(p, True):
            cell = self._arr(p, "cell_seg")[z][ys, xs].astype(np.float32) * 255.0
        else:
            # em is (H, W, k) under z_context > 1 -- the mask must stay 2D
            cell = np.full(em.shape[:2], 255.0, dtype=np.float32)
        dist = (self._arr(p, "_dist_target")[z][ys, xs].astype(np.float32)
                if self.dist_target else cell)

        if not np.isfinite(em).all() or not np.isfinite(dcv).all():
            print(f"CRITICAL: NaNs found in source Zarr: {p}, slice {z}")
            em = np.nan_to_num(em)
            dcv = np.nan_to_num(dcv)

        cell = np.clip(cell / 255.0, 0.0, 1.0)
        if dcv.max() > 1.0:                 # soma GT is {0,1}, syn GT is {0,255}
            dcv = dcv / 255.0
        dcv = np.clip(dcv, 0.0, 1.0)
        em = em / 255.0                    # (H, W, k)
        dist = dist / 255.0 if self.dist_target else dist / 20.0

        if self._wants_positive_crop(tag):
            em, dcv, cell, dist = self._crop_with_foreground(em, dcv, cell, dist)

        image = em                         # already (H, W, k)
        boundary_weight = (create_boundary_weight_map(dcv, w0=5.0)
                           if self.boundary_weight
                           else np.zeros(dcv.shape, dtype=np.float32))

        if self.transforms:
            aug = self.transforms(image=image, mask=dcv, cell=cell, dist=dist,
                                  boundary_weight=boundary_weight)
            image, dcv = aug["image"], aug["mask"]
            cell, dist = aug["cell"], aug["dist"]
            boundary_weight = aug["boundary_weight"]

        return image, dcv, cell, dist, boundary_weight, tag


def collate_fn(batch):
    images = torch.stack([b[0] for b in batch])
    masks = torch.stack([torch.from_numpy(np.array(b[1], dtype=np.float32))
                         for b in batch]).unsqueeze(1)
    cells = torch.stack([torch.from_numpy(np.array(b[2], dtype=np.float32))
                         for b in batch]).unsqueeze(1)
    dists = torch.stack([torch.from_numpy(np.array(b[3], dtype=np.float32)) for b in batch])
    bws = torch.stack([torch.from_numpy(np.array(b[4], dtype=np.float32)) for b in batch])
    tags = [b[5] for b in batch]
    return images, masks, cells, dists, bws, tags
