# Per-section metrics of the sub-pixel export

Every row is **one 2D section of one DCV** (`group_id`, `z`). A DCV spanning three sections gets
three rows; 93% of DCVs span one. `build_subpixel_export.py` picks a representative section per
DCV (`is_rep_subpixel`) on the sub-pixel area.

Four groups, three sources. The instance mask never *measures* anything below — it only selects
which object a measurement belongs to.

| group | measured on | grid | BANC | FAFB |
|---|---|---|---|---|
| detection confidence | probability | 8 nm | yes | yes |
| sub-pixel shape | probability | 8 nm | yes | yes |
| EM shape (`em_*`) | raw EM | 4 nm | yes | no (no 4 nm EM on this filesystem) |
| appearance | raw EM | 4 / 8 nm | yes | yes |
| enclosure vote | flat segmentation | 16 nm | yes | yes |

Lengths are in **8 nm px**, areas in **8 nm px²**, for both the probability and the EM
measurements — the EM's 4 nm results are divided by `px_scale` so the existing filters
(area 12–400, eccentricity < 0.82) keep their meaning. Columns with an explicit `_nm` suffix are
nanometres.

---

## 1. Detection confidence — 2 columns

`confidence()`, over the object's own instance mask, excluding every other instance.

| column | how |
|---|---|
| `prob_max` | max of the 8 nm probability over the mask, rescaled to 0–1 |
| `prob_mean` | mean of the same |

Not a shape at all; it is how sure the network was.

---

## 2. Sub-pixel shape — 11 columns + `subpixel_ok`

`measure()`. **The outline is the iso-line of the probability at the detection threshold (0.8),
traced with marching squares** (`skimage.measure.find_contours`), which interpolates linearly
between pixel centres. Area, perimeter, centroid and second moments are then exact functions of
that polygon, so they move continuously as the vesicle shifts against the grid.

Selection: probability is kept inside the own mask dilated by `SELECT_MARGIN = 2` px and zeroed
outside it and over every other instance, so a watershed neighbour cannot leak into the outline.
The array is zero-padded by 1 so every contour closes.

| column | how |
|---|---|
| `area` | shoelace area of the polygon |
| `perimeter` | summed segment lengths of the polygon |
| `equivalent_diameter_area` | `sqrt(4·area/π)` — the diameter of a disc of equal area |
| `major_axis_length` | `4·sqrt(λ₁)` of the polygon's second moments (regionprops convention) |
| `minor_axis_length` | `4·sqrt(λ₂)` |
| `eccentricity` | `sqrt(1 − λ₂/λ₁)` |
| `solidity` | area / convex-hull area |
| `convexity` | convex-hull perimeter / perimeter — 1 if convex, lower when lumpy or notched |
| `core_area` | area of the outline inset by `ero_px = 2` px, by polygon offset (exact; a supersampled raster at 1 nm if shapely is missing) |
| `shape_residual` | RMS radial distance of the outline from the ellipse with the same second moments, over the equivalent radius. 0 for an exact ellipse; merged, dented or squashed objects score higher |
| `diam_sensitivity` | re-trace at 0.875× and 1.125× the level; `(d_loose − d_strict)/d`. How far the size moves when the threshold moves — a soft edge gives an uncertain size |
| `subpixel_ok` | False, all shape NaN, when no closed outline encloses the object |

**Why not the binary mask.** `regionprops` on the 16 nm instance mask moves in 16 nm steps, and a
DCV is only 5–8 such pixels across, so which step it lands on depends on where its centre falls on
the grid. Measured on 400k detections per dataset (2026-11-11), that crop phase explains **up to
16%** of the variance of diameter, solidity and axis ratio; classes fitted on those features come
out almost pure in phase (one BANC class 100% one phase, 88–100% of a class at a single diameter).
The binary versions are kept beside these as `crop_<name>`.

---

## 3. EM shape — the same 11 columns as `em_*` + `em_subpixel_ok` (BANC only)

`measure_em()`. Same polygon maths; **the outline is set by the image, not the model.**

1. `ref` = median EM of an annulus 8–24 nm outside the mask (the local cytoplasm); `dark` = 5th
   percentile just inside. **If `ref > dark` fails — no contrast — returns NaN.** It does not guess.
2. `sig = ref − em` (darkness, after a 1 px Gaussian); the edge is at `lvl = (ref − dark)/2`,
   i.e. **half the vesicle's own contrast against its own surroundings** — so staining and section
   brightness cancel per vesicle.
3. Threshold at `lvl`, label connected components, keep only those overlapping the mask.
4. **Close the membrane, fill the lumen.** A light-cored vesicle's membrane is a dark *ring*, often
   with a faint gap. A naive trace returns a C-shaped polygon — out around the outside, back in
   through the gap, around the inside — whose area is the *membrane's*, not the vesicle's. So gaps
   are closed by `GAP_CLOSE = 8 nm`, the eroded mask is unioned in, holes are filled, and the signal
   inside the filled blob is raised above every level the tracer uses, so the contour cannot dive
   into the lumen.
5. Marching squares at `lvl` on the 4 nm grid.

Sub-pixel everywhere **except across a closed gap**, where the outline is a short synthetic bridge.

The mask is still used four ways — to place the cytoplasm annulus, to bound the search region, to
pick which dark component is this vesicle, and to seed the lumen fill. **The model says where and
which object; the EM says where the edge is.** This is a control on threshold drift, not a
model-independent measurement.

---

## 4. Appearance — 29 columns + `appearance_outline`

`appearance()`, measured on the raw EM **against the outline from §3 (or §2 projected onto the EM
grid when the EM trace failed)** and normalised to the local cytoplasm. `appearance_outline`
records which: 1 = EM's own, 2 = probability outline.

Regions are defined by **signed distance to the outline** (inside negative), with other instances
excluded everywhere:

```
core   <= -16 nm      shell  -16 .. 0      ring  0 .. +16
halo    +8 .. +24     cytoplasm reference  +16 .. +48
```

### Brightness, normalised
| column | how |
|---|---|
| `cyto_ref`, `cyto_ref_sd` | median of the cytoplasm reference, and 1.4826·MAD. The denominator for everything below |
| `cal_mean`, `cal_core`, `cal_shell`, `cal_ring`, `cal_halo` | region mean / `cyto_ref` |
| `cal_p10`, `cal_p90` | 10th / 90th percentile inside, / `cyto_ref` |
| `dense_ratio` | core mean / ring mean — **< 1 means a dense core** |
| `dark_frac` | share of inside px darker than halfway from `cyto_ref` to the inside's 5th percentile |

### Membrane, from the radial profile
Profile in 2 nm bins from −24 to +24 nm of signed distance.

| column | how |
|---|---|
| `edge_depth` | 1 − (profile minimum within −12..+8 nm) / `cyto_ref` — how dark the edge gets |
| `membrane_thickness_nm` | width of the dark band around that minimum at half its depth, linearly interpolated. **NaN when the minimum is not a band with lighter values both sides** — true for most dense-cored vesicles, whose darkest point is the core |
| `edge_sharpness` | steepest slope within ±12 nm, over the depth, per nm |
| `halo_extent_nm` | first distance outside the minimum where the profile returns within 10% of depth of `cyto_ref` |
| `membrane_frac` | the band −8..+4 nm is split into angular sectors (16 at 4 nm, 8 at 8 nm); the share whose mean is darker than `cyto_ref` by both half `edge_depth` **and** one `cyto_ref_sd`. **How continuous the dark edge is around the vesicle** — the main "is this a real vesicle" signal |

### The dense core as an object
The core is the largest connected set of inside px ≥ 8 nm in from the outline (clear of the
membrane) darker than halfway from `cyto_ref` to the inside's 5th percentile, holes filled.

| column | how |
|---|---|
| `core_fill` | core area / inside area; **0 when there is no core** |
| `core_gap_nm` | equivalent radius of the inside minus that of the core — mean width of the pale gap plus membrane. NaN with no core |
| `core_offset` | distance from the darkness-weighted centre to the outline's centroid, over the equivalent radius — is the core centred or slumped to one side |

### Texture, inside the core
Filters run on a copy of the EM with every px outside the region set to the region's mean, so the
membrane and the outline's edge cannot enter.

| column | how |
|---|---|
| `core_cv` | sd / mean inside the core |
| `spot_density` | dark local minima of a band-pass (Gaussian 4 nm − 8 nm) deeper than half the band-passed sd, per 1,000 nm² |
| `hf_fraction` | variance of (EM − its 4 nm Gaussian) over the EM's variance |
| `grain_nm` | grain size: `2√2·σ` at the scale-normalised Laplacian-of-Gaussian scale with the most energy, refined by a parabola in log σ. Searched range 11–32 nm at 4 nm, 23–64 nm at 8 nm; **a value at either end means the grain is at or beyond it**, and grains near the core's own size are underestimated |
| `grain_strength` | that energy over the same scale's energy in the cytoplasm, so section noise and contrast cancel. **1 = no more texture than cytoplasm** |
| `core_coherence` | `(λ₁−λ₂)/(λ₁+λ₂)` of the structure tensor over the core. 0 isotropic, 1 parallel stripes |
| `core_coherence_rel` | that minus the same over as many cytoplasm px, since a small region is never exactly 0 |
| `cal_skew` | skewness of the lumen's px. **Negative = a dark minority**, e.g. a compact dense core in a pale lumen |
| `bimodality` | Otsu between-class share of the lumen's variance. 1 = two clean levels; **0.64 (2/π) = a single Gaussian level**, so values near 0.64 mean one level plus noise |
| `lacunarity` | gliding-box lacunarity of darkness (`cyto_ref − EM`, floored at 0) in 12 nm boxes lying wholly in the lumen: `E[M²]/E[M]²`. 1 = evenly spread, higher = clumped and gappy |

`cal_skew`, `bimodality` and `lacunarity` are unchanged by brightness and contrast, so need no
cytoplasm normalisation.

---

## 5. Enclosure vote — 4 columns

`add_subpixel_geometry.py:one_group`, on the **flat segmentation at the label grid (16 nm)** — the
same window as the labels, no resampling. Not a shape metric: this is attribution.

The shell is the object's own label dilated by `--ring-nm` (64 nm = 4 px), minus itself, minus
every other instance. Majority vote of the segment ids in that shell, zeros dropped.

| column | how |
|---|---|
| `encl_root_id` | the winning segment id in the shell |
| `encl_purity` | its share of the shell's non-zero voxels |
| `encl_votes` | how many shell voxels were read |
| `encl_clipped` | the own mask touches the crop border, so the mask — and its shell — may be truncated |

**Shell, not interior.** The interior vote reads the lumen, which the flat segmentation often
carves out as its own fragment; it then returns that fragment id at purity ≈ 1.0, so `purity` is
blind to the failure and `build_cell_dcv_master.py` drops the object. The shell reads the tissue
that *contains* the vesicle instead.

`build_subpixel_export.py` rolls the per-section votes up per DCV (argmax of `purity × votes`
summed over the DCV's sections) and, with `--neuron-table`, decides:

```
root_id_final = interior vote, if it names a known neuron
              | encl_root_id,  if it names a known neuron and encl_purity >= --min-encl-purity (0.6)
              | 0
attribution   = "interior" | "enclosure" | "none"
```

Measured on BANC row groups 190 and 380 (1.83M vesicles): recovers 3.9–4.5% of all vesicles, i.e.
12–15% of the objects the interior vote loses. On the 1.26M where both votes name a known neuron —
so the interior vote is an answer key — the shell agrees 99.8%; the 0.6 floor halves the remaining
disagreement at a cost of 1% of recoveries. Recovered vesicles are larger (92–96 nm vs 72 nm),
which is the mechanism: big vesicles are the ones the segmentation carves out.
