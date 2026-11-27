import os
import sys

import numpy as np
import torch
import torch.nn as nn
from torchvision import transforms
from torch.utils.data import Dataset, DataLoader
import torch.nn.functional as F
import torchio as tio
from torch.utils.tensorboard import SummaryWriter
from sklearn.model_selection import train_test_split
import tifffile
import gc

class DCVDataset(Dataset):
    def __init__(self, ids, transform=None, data={}, annotations={}, dist_transform_data={}):
        self.samples = ids
        self.transform = transform
        self.data = data
        self.annotations = annotations
        self.dist_transform_data = dist_transform_data

    def get_sample_id(self, idx):
        return self.samples[idx]

    def __len__(self):
        return len(self.samples)
    
    def __getitem__(self, idx):
        image = self.data[self.samples[idx]]
        mask = self.annotations[self.samples[idx]]
        dist_t = self.dist_transform_data[self.samples[idx]]
        
        mask = mask.astype(np.float32)
        dist_t = dist_t.astype(np.float32)

        if self.transform is not None:
            for _ in range(100):
                augmented = self.transform(image=image, mask=mask, dist_t=dist_t)
                image_aug = augmented['image']
                mask_aug = augmented['mask']
                dist_aug = augmented['dist_t']

                if torch.sum(mask_aug) > 200:
                    image = image_aug
                    mask = mask_aug
                    dist_t = dist_aug
                    break
            else:
                image = image_aug
                mask = mask_aug
                dist_t = dist_aug

            mask = mask.unsqueeze(0)
            dist_t = dist_t.unsqueeze(0)
        else:
            image = torch.from_numpy(image).unsqueeze(0)
            mask = torch.from_numpy(mask).unsqueeze(0)
            dist_t = torch.from_numpy(dist_t).unsqueeze(0)

        return image, mask, dist_t


class DCVDataset3D(Dataset):
    def __init__(self, ids, transform=None, data={}, annotations={}, dist_transform_data={}, crop_size=(6,256,256)):
        self.samples = ids
        self.transform = transform
        self.data = data
        self.annotations = annotations
        self.dist_transform_data = dist_transform_data
        self.crop_size=crop_size

    def get_sample_id(self, idx):
        return self.samples[idx]

    def __len__(self):
        return len(self.samples)
    
    def __getitem__(self, idx):

        if idx == 10:
            gc.collect()

        vol = self.data[self.samples[idx]]
        mask = self.annotations[self.samples[idx]].astype(np.float32)
        dist_t = self.dist_transform_data[self.samples[idx]].astype(np.float32)

        # Get the full volume dimensions
        vol_D, vol_H, vol_W = vol.shape
        # Get the desired crop dimensions
        crop_D, crop_H, crop_W = self.crop_size

        # Calculate the maximum possible starting indices for a valid crop.
        max_start_D = vol_D - crop_D
        max_start_H = vol_H - crop_H
        max_start_W = vol_W - crop_W

        if self.transform:
            # Retry
            for _ in range(100):
                # Generate random starting indices for the crop along each dimension
                start_D = np.random.randint(0, max_start_D + 1)
                start_H = np.random.randint(0, max_start_H + 1)
                start_W = np.random.randint(0, max_start_W + 1)

                # Define slices to extract the crop
                slice_D = slice(start_D, start_D + crop_D)
                slice_H = slice(start_H, start_H + crop_H)
                slice_W = slice(start_W, start_W + crop_W)

                mask_temp = mask[slice_D, slice_H, slice_W].copy()

                if np.sum(mask_temp) > 600: # try to find a mask with at least 100 true pixels
                    break

            # Extract the crop from the zarr_vol (D, H, W)
            vol = vol[slice_D, slice_H, slice_W]
            mask = mask[slice_D, slice_H, slice_W]
            dist_t = dist_t[slice_D, slice_H, slice_W] 

        vol = torch.from_numpy(vol / 255.0).float()
        mask = torch.from_numpy(mask).float()
        dist_t = torch.from_numpy(dist_t).float()

        vol = vol.unsqueeze(0)
        mask = mask.unsqueeze(0)
        dist_t = dist_t.unsqueeze(0)


        if self.transform:
            subject = tio.Subject( # Create a Torchio Subject
                x=tio.Image(tensor=vol, type=tio.INTENSITY),
                y=tio.Image(tensor=mask, type=tio.LABEL), 
                dt=tio.Image(tensor=dist_t, type=tio.LABEL),
            )
            # Extract transformed tensors # Squeeze x back to (D, H, W) as it was single-channel
            vol = subject['x'].tensor
            mask = subject['y'].tensor
            dist_t = subject['dt'].tensor


        # tifffile.imwrite('test.tiff', vol[0].numpy())
        # tifffile.imwrite('test_mask.tiff', mask[0].numpy())
        # assert False


        return vol, mask, dist_t


class DiceCoefficientBatch(nn.Module):
    def __init__(self, eps=1e-6):
        super().__init__()
        self.eps = eps

    def forward(self, prediction, target):
        intersection = (prediction * target).sum(dim=(2, 3))  # Sum over spatial dimensions
        union = prediction.sum(dim=(2, 3)) + target.sum(dim=(2, 3))  # Sum of masks
        dice = (2. * intersection + self.eps) / (union + self.eps)  # Compute Dice score per image
        return dice.mean()  # Average over batch


class DiceCoefficientBatch3D(nn.Module):
    def __init__(self, eps=1e-6):
        super().__init__()
        self.eps = eps
    def forward(self, prediction, target):
        # prediction/target: (B,C,Z,Y,X)
        intersection = (prediction * target).sum(dim=(2,3,4))
        union = prediction.sum(dim=(2,3,4)) + target.sum(dim=(2,3,4))
        dice = (2. * intersection + self.eps) / (union + self.eps)
        return dice.mean()


def dice_loss(pred, target, smooth=1.0):
    pred = torch.sigmoid(pred)  # Ensure predictions are between 0 and 1
    intersection = (pred * target).sum()
    union = pred.sum() + target.sum()
    dice = (2. * intersection + smooth) / (union + smooth)
    return 1 - dice

def dice_loss_per_batch(preds, target, smooth=1.0, eps=1e-7):
    pred = torch.sigmoid(preds)
    # flatten each sample separately
    pred = pred.reshape(pred.size(0), -1)
    target = target.reshape(target.size(0), -1)

    intersection = (pred * target).sum(dim=1)
    union = pred.sum(dim=1) + target.sum(dim=1)
    dice = (2. * intersection + eps) / (union + eps)
    return 1 - dice.mean()



class CombinedLoss(torch.nn.Module):
    def __init__(self, alpha=1.0, gamma=2.0, dice_weight=1.0, focal_weight=1.0):
        super(CombinedLoss, self).__init__()
        self.alpha = alpha
        self.gamma = gamma
        self.dice_weight = dice_weight
        self.focal_weight = focal_weight

    def focal_loss(self, preds, targets):
        """ Focal Loss to focus more on hard-to-classify pixels """
        bce_loss = F.binary_cross_entropy_with_logits(preds, targets, reduction='none')
        pt = torch.exp(-bce_loss)  # Probability of the true class
        focal_loss = (self.alpha * (1 - pt) ** self.gamma * bce_loss).mean()
        return focal_loss

    def forward(self, preds, targets):
        dice = dice_loss_per_batch(preds, targets)
        focal = self.focal_loss(preds, targets)
        return self.dice_weight * dice + self.focal_weight * focal



class MultiTaskLoss3D(torch.nn.Module):
    def __init__(self, seg_loss_fn, dist_loss_fn, seg_weight=1.0, dist_weight=1.0):
        super().__init__()
        self.seg_loss = seg_loss_fn
        self.dist_loss = dist_loss_fn
        self.seg_weight = seg_weight
        self.dist_weight = dist_weight

    def forward(self, preds, seg_target, dist_target):
        # preds: (B, 2, H, W)
        seg_pred = preds[:, 0:1, :, :, :]
        seg_loss = self.seg_loss(seg_pred, seg_target)

        if self.dist_weight > 0:
            dist_pred = preds[:, 1:2, :, :, :]
            dist_loss = self.dist_loss(dist_pred, dist_target.float())  # ensure float
            return self.seg_weight * seg_loss + self.dist_weight * dist_loss
        else:
            return  self.seg_weight * seg_loss
        
        
        
class MultiTaskLoss(torch.nn.Module):
    def __init__(self, seg_loss_fn, dist_loss_fn, seg_weight=1.0, dist_weight=1.0):
        super().__init__()
        self.seg_loss = seg_loss_fn
        self.dist_loss = dist_loss_fn
        self.seg_weight = seg_weight
        self.dist_weight = dist_weight

    def forward(self, preds, seg_target, dist_target):
        # preds: (B, C, H, W)
        seg_pred = preds[:, 0:1, :, :]
        seg_loss = self.seg_loss(seg_pred, seg_target)

        if self.dist_weight > 0:
            dist_pred = preds[:, 1:2, :, :]
            dist_loss = self.dist_loss(dist_pred, dist_target.float())  # ensure float
            return self.seg_weight * seg_loss + self.dist_weight * dist_loss
        else:
            return  self.seg_weight * seg_loss
        

class DiceCoefficient(nn.Module):
    def __init__(self, eps=1e-6):
        super().__init__()
        self.eps = eps

    # the dice coefficient of two sets represented as vectors a, b ca be
    # computed as (2 *|a b| / (a^2 + b^2))
    def forward(self, prediction, target):
        intersection = (prediction * target).sum()
        denominator = (prediction * prediction).sum() + (target * target).sum()
        return 2 * intersection / denominator.clamp(min=self.eps)


class UNet(nn.Module):
    def __init__(self, in_channels=1, out_channels=1, depth=4, initial_features=16, final_activation=None):
        super().__init__()

        assert depth < 10, "Max supported depth is 9" # Good safety check
        if final_activation is not None:
            assert isinstance(final_activation, nn.Module), "Activation must be torch module"

        self.depth = depth
        self.initial_features = initial_features # Starting number of features

        # Modules for encoder, base, decoder, pooling, upsampling
        self.encoder = nn.ModuleList()
        self.poolers = nn.ModuleList([nn.MaxPool2d(2) for _ in range(depth)])
        self.upsamplers = nn.ModuleList()
        self.decoder = nn.ModuleList()

        # Build Encoder
        current_in_channels = in_channels
        encoder_features_list = [] # To store feature counts for skip connections

        for i in range(depth):
            out_features = initial_features * (2 ** i)
            self.encoder.append(self._conv_block(current_in_channels, out_features))
            encoder_features_list.append(out_features)
            current_in_channels = out_features
        
        # Base (Bottleneck)
        base_in_features = current_in_channels
        base_out_features = current_in_channels * 2 # Double features at the bottleneck
        self.base = self._conv_block(base_in_features, base_out_features)

        # Build Decoder
        current_in_channels = base_out_features # Input to first upsampler/decoder comes from base

        for i in range(depth - 1, -1, -1): # Iterate backwards for decoder
            skip_features = encoder_features_list[i]
            
            # Up-sampling layer: reduces channels by half for subsequent concatenation
            upsampler_out_features = current_in_channels // 2
            self.upsamplers.append(self._upsampler(current_in_channels, upsampler_out_features))

            # Decoder conv block: input is upsampled features + skip features
            decoder_conv_in_features = upsampler_out_features + skip_features
            decoder_conv_out_features = skip_features # Output features match the skip connection's features
            self.decoder.append(self._conv_block(decoder_conv_in_features, decoder_conv_out_features))
            
            current_in_channels = decoder_conv_out_features # For the next level's input

        # Output convolution and activation
        self.out_conv = nn.Conv2d(initial_features, out_channels, kernel_size=1) # Last decoder output is initial_features
        self.activation = final_activation

    # Convolutional block: Conv -> BN -> ReLU -> Conv -> BN -> ReLU (or LeakyReLU)
    def _conv_block(self, in_channels, out_channels):
        return nn.Sequential(
            nn.Conv2d(in_channels, out_channels, kernel_size=3, padding=1, bias=False), # No bias with BN
            nn.BatchNorm2d(out_channels),
            nn.LeakyReLU(inplace=True), # or nn.LeakyReLU(inplace=True)
            nn.Conv2d(out_channels, out_channels, kernel_size=3, padding=1, bias=False), # No bias with BN
            nn.BatchNorm2d(out_channels),
            nn.LeakyReLU(inplace=True), # or nn.LeakyReLU(inplace=True)
            nn.Dropout2d(p=0.1) # Optional: add dropout here or after pooling
        )

    # Upsampling via transposed 2d convolutions
    def _upsampler(self, in_channels, out_channels):
        return nn.ConvTranspose2d(in_channels, out_channels, kernel_size=2, stride=2)

    def forward(self, input):
        x = input
        
        # Apply encoder path
        encoder_out = []
        for level in range(self.depth):
            x = self.encoder[level](x)
            encoder_out.append(x)
            x = self.poolers[level](x)

        # Apply base
        x = self.base(x)

        # Apply decoder path
        # Iterate decoder and upsamplers in reverse order
        for level in range(self.depth):
            # Upsample
            x = self.upsamplers[level](x)
            
            # Get corresponding skip connection from encoder_out (reversed)
            skip_connection = encoder_out[self.depth - 1 - level] 
            
            # If the sizes don't perfectly match due to padding/striding, you might need to crop:
            # x = F.interpolate(x, size=skip_connection.shape[2:], mode='bilinear', align_corners=False)
            # Or ensure your input dimensions are suitable for the U-Net downsampling/upsampling factors.

            # Concatenate with skip connection
            x = torch.cat((x, skip_connection), dim=1)
            
            # Apply decoder conv block
            x = self.decoder[level](x)

        # Apply output conv and activation (if given)
        x = self.out_conv(x)
        if self.activation is not None:
            x = self.activation(x)
        return x


# import torch.nn.functional as F
# import torch
# import torch.nn as nn

# # Helper function for a single convolutional block
# def conv_block_3d(in_channels, out_channels):
#     return nn.Sequential(
#         nn.Conv3d(in_channels, out_channels, kernel_size=3, padding=1),
#         nn.ReLU(inplace=True),
#         nn.Conv3d(out_channels, out_channels, kernel_size=3, padding=1),
#         nn.ReLU(inplace=True)
#     )

# class UNet3D(nn.Module):
#     def __init__(self, in_channels, out_channels):
#         super(UNet3D, self).__init__()
        
#         # Contracting Path - Downsample only Y and X
#         self.conv_down1 = conv_block_3d(in_channels, 64)
#         self.pool1 = nn.MaxPool3d(kernel_size=(1, 2, 2), stride=(1, 2, 2))
        
#         self.conv_down2 = conv_block_3d(64, 128)
#         self.pool2 = nn.MaxPool3d(kernel_size=(1, 2, 2), stride=(1, 2, 2))
        
#         self.conv_down3 = conv_block_3d(128, 256)
#         self.pool3 = nn.MaxPool3d(kernel_size=(1, 2, 2), stride=(1, 2, 2))
        
#         # Bottleneck
#         self.bottleneck = conv_block_3d(256, 512)
        
#         # Expanding Path - Upsample only Y and X
#         self.upconv3 = nn.ConvTranspose3d(512, 256, kernel_size=(1, 2, 2), stride=(1, 2, 2))
#         self.conv_up3 = conv_block_3d(512, 256)
        
#         self.upconv2 = nn.ConvTranspose3d(256, 128, kernel_size=(1, 2, 2), stride=(1, 2, 2))
#         self.conv_up2 = conv_block_3d(256, 128)
        
#         self.upconv1 = nn.ConvTranspose3d(128, 64, kernel_size=(1, 2, 2), stride=(1, 2, 2))
#         self.conv_up1 = conv_block_3d(128, 64)
        
#         # Final output layer
#         self.conv_final = nn.Conv3d(64, out_channels, kernel_size=1)

#     def forward(self, x):
#         # Contracting Path
#         conv1 = self.conv_down1(x)
#         x = self.pool1(conv1)
        
#         conv2 = self.conv_down2(x)
#         x = self.pool2(conv2)
        
#         conv3 = self.conv_down3(x)
#         x = self.pool3(conv3)
        
#         # Bottleneck
#         x = self.bottleneck(x)
        
#         # Expanding Path with skip connections
#         x = self.upconv3(x)
#         x = torch.cat([x, conv3], dim=1)
#         x = self.conv_up3(x)
        
#         x = self.upconv2(x)
#         x = torch.cat([x, conv2], dim=1)
#         x = self.conv_up2(x)
        
#         x = self.upconv1(x)
#         x = torch.cat([x, conv1], dim=1)
#         x = self.conv_up1(x)
        
#         # Final layer
#         x = self.conv_final(x)
        
#         return x

import zarr
import cv2


# Deployed instance segmentation, imported (not reimplemented) from the pipeline so the GT
# size filter separates touching vesicles exactly the way the object metrics do. Plain
# connected components fuses them, and a clump of sub-DCV vesicles then measures as one large
# object and survives the size floor (41 such clumps in stack 004 alone).
_PIPELINE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "..", "inference", "pipeline")
try:
    # Load by explicit path: `utils` is ambiguous (train/utils.py is also on sys.path)
    import importlib.util as _ilu
    _spec = _ilu.spec_from_file_location("dcv_pipeline_utils",
                                         os.path.join(_PIPELINE, "utils.py"))
    _pu = _ilu.module_from_spec(_spec)
    sys.modules["dcv_pipeline_utils"] = _pu
    _spec.loader.exec_module(_pu)
    from skimage.morphology import disk as _disk
    HAVE_PIPELINE_POSTPROC = True
except Exception as _e:  # pragma: no cover
    HAVE_PIPELINE_POSTPROC = False
    _PIPELINE_IMPORT_ERROR = _e

PIPELINE_IOU_THRESH = 0.15      # stitch_2d_labels_to_3d defaults used by the pipeline
PIPELINE_MIN_OVERLAP_PX = 3


def pipeline_instance_labels(mask):
    """Deployed 2D watershed + 3D IoU stitch. mask: bool (Z, Y, X) -> int32 instance labels."""
    if not HAVE_PIPELINE_POSTPROC:
        raise RuntimeError(f"could not import pipeline postprocessing: "
                           f"{_PIPELINE_IMPORT_ERROR}")
    prob = mask.astype(np.float32)
    selem = _disk(1)
    labels = np.zeros(prob.shape, dtype=np.uint32)
    counter = 0
    for z in range(prob.shape[0]):
        zi, roi, n = _pu._process_single_slice(z, prob[z], 0.5, selem)
        if roi is None:
            continue
        y0, y1, x0, x1, lab = roi
        lab = lab.copy()
        lab[lab > 0] += counter
        labels[zi, y0:y1, x0:x1] = lab
        counter += n
    if counter == 0:
        return np.zeros(prob.shape, dtype=np.int32)
    group_of_label, _ = _pu.stitch_2d_labels_to_3d(
        np.ascontiguousarray(labels.transpose(1, 2, 0)),
        iou_thresh=PIPELINE_IOU_THRESH, min_overlap_px=PIPELINE_MIN_OVERLAP_PX)
    return group_of_label[labels].astype(np.int32)


def create_boundary_weight_map(mask, sigma=2, w0=10):
    """
    mask: binary numpy array (0 or 1)
    w0: weight multiplier for the boundary
    """
    # 1. Find the boundary by subtracting eroded mask from dilated mask
    kernel = np.ones((3,3), np.uint8)
    dilated = cv2.dilate(mask, kernel, iterations=1)
    eroded = cv2.erode(mask, kernel, iterations=1)
    boundary = dilated - eroded
    
    # 2. Gaussian blur the boundary to create a smooth weight gradient
    # This helps the network learn the "gap" before it actually touches
    weight_map = cv2.GaussianBlur(boundary.astype(np.float32), (5, 5), sigma)
    
    # Scale and add base weight
    weight_map = 1.0 + (weight_map * w0)
    return weight_map

# Dataset with DCV-positive random cropping
class Zarr2DDataset(Dataset):
    """
    - supports positive-only random cropping around DCVs.
    """
    def __init__(self, zarr_paths, transforms=None,
                 img_size=256, positive_crop=False, max_tries=30,
                 min_gt_voxels=0, min_gt_diameter_px=0,
                 positive_crop_tags=None):
        """Optional GT size filters, applied to 3D connected components once per zarr.

        min_gt_voxels      : drop objects below this total volume in voxels.
        min_gt_diameter_px : drop objects whose largest single-section apparent diameter
                             (2*sqrt(area/pi)) is below this, in pixels. This matches how
                             annotators state an inclusion rule, and unlike a volume
                             threshold it does not conflate diameter with z-span.

        Each is an int applied to every zarr, or a dict {tag: int} for per-dataset values.
        0 disables. If both are set an object must pass both.
        """
        self.items = []
        self.transforms = transforms
        self.img_size = img_size
        self.positive_crop = positive_crop
        # Which domains get foreground-biased crops. None => all of them. The whole-cell
        # /neuropil sets need it (positives are ~0.3% of the volume, so a plain 256 crop
        # from a 600 slice often lands on no DCV at all); the soma sets do not, since
        # cell_seg already concentrates the crop on labelled tissue.
        self.positive_crop_tags = (set(positive_crop_tags)
                                   if positive_crop_tags is not None else None)
        self.max_tries = max_tries

        # Zarrs without a cell_seg array (e.g. the whole-cell/neuropil GT, which is
        # annotated exhaustively over the full FOV) supervise every pixel instead.
        self.has_cell_seg = {}

        for p, tag in zarr_paths:
            root = zarr.open(p, mode='r')
            vols = root["volumes"]
            em = vols["em"]
            self.has_cell_seg[p] = "cell_seg" in vols
            for z in range(em.shape[0]):
                self.items.append((p, tag, z))

        n_no_cell = sum(1 for v in self.has_cell_seg.values() if not v)
        if n_no_cell:
            print(f"Zarr2DDataset: {n_no_cell}/{len(self.has_cell_seg)} zarrs have no "
                  f"cell_seg; supervising the full field of view for those.")

        # Optional GT size filter. The whole-cell GT contains many objects far smaller than
        # a DCV (~46 nm at 8 nm vs ~85-109 nm for objects confirmed by an independent
        # annotator), so this drops them from the training target.
        self.gt_keep = {}
        if min_gt_voxels or min_gt_diameter_px:
            from scipy import ndimage as _ndi

            def _thr(spec, tag):
                if isinstance(spec, dict):
                    return float(spec.get(tag, 0))
                return float(spec or 0)

            dropped = kept = 0
            for p, tag in dict((p, t) for p, t in zarr_paths).items():
                v_thr = _thr(min_gt_voxels, tag)
                d_thr = _thr(min_gt_diameter_px, tag)
                if v_thr <= 0 and d_thr <= 0:
                    continue
                annot = np.asarray(zarr.open(p, mode='r')["volumes"]["dcv_annot"][:])
                gt = annot > (127 if annot.max() > 1 else 0)
                # Separate touching vesicles the way the object metrics do; plain connected
                # components would measure a fused clump as one large object.
                lab = pipeline_instance_labels(gt)
                n = int(lab.max())
                if not n:
                    continue
                drop = np.zeros(n + 1, dtype=bool)
                if v_thr > 0:
                    drop |= np.bincount(lab.ravel(), minlength=n + 1) < v_thr
                if d_thr > 0:
                    # largest per-section area -> apparent diameter
                    area = np.zeros(n + 1)
                    for z in range(lab.shape[0]):
                        s = lab[z][lab[z] > 0]
                        if s.size:
                            area = np.maximum(area, np.bincount(s, minlength=n + 1))
                    drop |= (2 * np.sqrt(area / np.pi)) < d_thr
                drop[0] = False
                small = np.flatnonzero(drop)

                # The watershed opens the mask before labelling, so ~1.5% of annotated voxels
                # (object rims) carry no instance id. Sizes above are measured on the raw
                # labels, matching the evaluation; only now are the rims handed to their
                # nearest instance in-plane, so dropping an object takes its rim with it
                # instead of leaving a positive ring behind.
                orphan = gt & (lab == 0)
                for z in np.flatnonzero(orphan.any(axis=(1, 2))):
                    if not (lab[z] > 0).any():
                        continue           # nothing survived opening here; dropped below
                    idx = _ndi.distance_transform_edt(lab[z] == 0, return_distances=False,
                                                      return_indices=True)
                    m = orphan[z]
                    lab[z][m] = lab[z][tuple(idx)][m]

                keep = ~np.isin(lab, small) if small.size else np.ones(lab.shape, dtype=bool)
                keep &= ~(gt & (lab == 0))   # annotated voxels no instance ever claimed
                self.gt_keep[p] = keep
                dropped += int(small.size)
                kept += int(n - small.size)
            print(f"Zarr2DDataset: GT filter (min_voxels={min_gt_voxels}, "
                  f"min_diameter_px={min_gt_diameter_px}) -> kept {kept} objects, "
                  f"dropped {dropped} across {len(self.gt_keep)} zarrs")

    def __len__(self):
        return len(self.items)

    def _random_crop_with_foreground(self, img, mask, cell, dist):
        """
        Rejection sampling: crop until mask contains DCVs.
        """
        H, W = mask.shape
        s = self.img_size

        for _ in range(self.max_tries):
            y = np.random.randint(0, H - s)
            x = np.random.randint(0, W - s)
            m_crop = mask[y:y+s, x:x+s]
            if m_crop.sum() > 0:
                return (
                    img[y:y+s, x:x+s],
                    m_crop,
                    cell[y:y+s, x:x+s],
                    dist[y:y+s, x:x+s]
                )

        # fallback: random crop even if no DCVs
        y = np.random.randint(0, H - s)
        x = np.random.randint(0, W - s)
        return (
            img[y:y+s, x:x+s],
            mask[y:y+s, x:x+s],
            cell[y:y+s, x:x+s],
            dist[y:y+s, x:x+s]
        )

    def __getitem__(self, idx):
        p, tag, z = self.items[idx]
        vols = zarr.open(p, mode='r')["volumes"]

        em  = np.asarray(vols["em"][z], dtype=np.float32)
        dcv = np.asarray(vols["dcv_annot"][z], dtype=np.float32)  # always float32
        keep = self.gt_keep.get(p)
        if keep is not None:
            dcv = dcv * keep[z]                      # zero out sub-DCV-sized objects
        if self.has_cell_seg.get(p, True):
            cell = np.asarray(vols["cell_seg"][z], dtype=np.float32) * 255 # since it starts as bools
        else:
            cell = np.full_like(em, 255.0, dtype=np.float32) # no ROI: whole FOV is labeled
        dist = cell #np.array([0.0]) #np.asarray(vols["dist_transform"][z], dtype=np.float32)

        # CHECK FOR NANs IN SOURCE DATA
        if not np.isfinite(em).all() or not np.isfinite(dcv).all():
            # If FAFB has NaNs in the Zarr, this is your culprit
            print(f"CRITICAL: NaNs found in source Zarr: {p}, slice {z}")
            em = np.nan_to_num(em)

        # Normalize cell mask to 0-1
        cell = cell / 255.0
        cell = np.clip(cell, 0.0, 1.0)

        # Normalize dcv mask if needed. Soma GT stores {0,1}, syn GT stores {0,255}.
        if np.max(dcv) > 1.0:
            dcv = dcv / 255.0
        dcv = np.clip(dcv, 0.0, 1.0) 

        # EM NORMALIZATION CHECK
        em = em / 255.0

        # Normalize distance transform (important for MSE stability)
        MAX_DT_VALUE = 20.0 
        dist = dist / MAX_DT_VALUE

        # APPLY POSITIVE CROP BEFORE ALBUMENTATIONS. Only for the domains named in
        # positive_crop_tags; everything else falls through to A.RandomCrop. The crop is
        # already img_size, so the RandomCrop downstream is a no-op on these.
        if (self.positive_crop
                and (self.positive_crop_tags is None or tag in self.positive_crop_tags)
                and em.shape[0] > self.img_size and em.shape[1] > self.img_size):
            em, dcv, cell, dist = self._random_crop_with_foreground(em, dcv, cell, dist)

        # Albumentations expects HWC
        image = em[..., None]
        mask = dcv
        cell_mask = cell
        dist_mask = dist
        boundary_weight = create_boundary_weight_map(mask, w0=5.0)

        if self.transforms:
            augmented = self.transforms(image=image, mask=mask, cell=cell_mask, dist=dist_mask, boundary_weight=boundary_weight)
            image = augmented["image"]
            mask = augmented["mask"]
            cell_mask = augmented["cell"]
            dist_mask = augmented["dist"]
            boundary_weight = augmented["boundary_weight"]

        return image, mask, cell_mask, dist_mask, boundary_weight, tag, p

