# BANC soma plane cut-outs for human DCV review (ROADMAP §506)

Generated 2026-09-04 13:19 EDT by `o2/scripts/banc_soma_plane_cutouts.py`
(github.com/htem/dcv) from Kevin Dolan's dcv-segmentation per-soma outputs on HMS O2.

**Sample:** `manual_review/1000_sample_meta_banc.csv` -- **914 somata, not 1,000**
(see `1000_sample_meta_banc_shortfall.csv` for the 43 cell-type x side cells that could not be
matched). Somata with at least one plane written: **914**; planes written:
**5484**; entries in `issues_log.csv`: **0**. A soma absent from `planes/`
is in the issues log -- there are no silent gaps.

**Plane rule (six planes, evenly spread).** For each soma the non-empty sections of its 64 nm
cytoplasm mask are listed in z; the 6 planes are the ones at the 1/12, 3/12, 5/12, 7/12,
9/12 and 11/12 quantiles of that list, so they span the cell body from near its top to near its
bottom rather than sitting in the middle (the FAFB review kept the middle 10 sections). Somata
with fewer than 5 non-empty sections are skipped and logged, as in FAFB.

**Files.** `planes/<nucleus_id>/<nucleus_id>_z<zzzzz>_raw.jpg` is the 8 nm greyscale EM of
that plane as a JPEG (quality 92; the source EM volume is itself stored as JPEG q75, so nothing the detector saw is lost, and the shard count is a third of PNG's), cropped to the cytoplasm mask's bounding box plus a 24 px margin; `..._seg.png` is
a transparent RGBA overlay of the same field with the detector's DCV mask in RED (alpha 0.45) and
the outline of the scored cytoplasm region in CYAN (alpha 0.6). Overlay the two (any image viewer
with layers, or a browser) to judge the detections; view the raw alone to judge the tissue.
`<zzzzz>` is the absolute z section index of the BANC 4/8 nm volume, and `index.csv` gives each
plane's 8 nm-pixel origin (`x0_8nm`, `y0_8nm`), so a plane can be found again in Neuroglancer.

**Frame.** Kevin's per-soma bbox (`bbox_v1.json`, BANC nm), padded 1000 nm; DCV mask
`instance_seg_v1_16nm` (16 nm) and cytoplasm mask `soma_mask_64nm` (64 nm) upsampled to the 8 nm
EM grid by pixel repetition, so mask edges are blocky at 2 and 8 px respectively -- that is the
resolution the detector was scored at, not a rendering error. The cytoplasm mask is
nucleus-punched: the nucleus lies outside the cyan outline by construction.

**Detector.** The masks are the production BANC soma-DCV instance segmentation
(`masks_v1.zarr`, dcv-segmentation, 2026-08), i.e. exactly what the paper's `banc_soma_dcv_density`
is computed from -- not a re-run.

**Review key.** `nucleus_id` (the folder name) is the key the BANC soma-DCV scores are held on;
`banc_root_id`, `matched_type` and `side` are carried in `index.csv` from the sample table.
