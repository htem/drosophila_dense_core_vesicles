# dcv-gt — image ground truth for the DCV detection project

Human annotations for dense core vesicle (DCV) detection in the FAFB and BANC *Drosophila* EM
volumes, supporting the DCV manuscript (analysis code in `dcv_analysis/` of this repository).

DCVs were painted by hand in WebKnossos on serial sections from neurons spanning a broad range
of cell types, identified by electron density, vesicular morphology and appearance across
adjacent sections. Every annotation was peer reviewed by a second annotator.

## Conventions

- **Root ids are 18-digit integers — always read them as character/string**, never numeric.
  Numeric parsing silently loses precision and every downstream join then misses.
- FAFB coordinates are FlyWire (FAFB14.1) space. Where a column stores voxel coordinates the
  voxel size is stated per table below.
- **Every table carries its dataset in the filename** — `_fafb`, `_banc`, or `_combined`.

---

## `fafb/fafb_soma_dcv_ground_truth_reannotated.csv` — the FAFB somatic ground truth, **current**

**46 rows, 13 columns.** The current FAFB somatic cohort.

| column | meaning |
|---|---|
| `wk_id` | WebKnossos task id; the join key to every other table here. |
| `round` | `1` (37), `2` (6), and two targeted additions: `ol` (1, an optic-lobe Mi4) and `vp` (2, the s-LNv_b pair). The non-numeric rounds are additions to the cohort, not re-ratings. |
| `annotator` | Who reannotated. **7 rows are blank** — all six of round 2, plus `ol`. |
| `rating` | Ordinal somatic DCV load, 1–5. 1→14, 2→9, 3→1, 4→8, 5→14. |
| `root_783` | FlyWire v783 root id (string). `nucleus_id`, `center` as elsewhere. |
| `super_class`, `cell_class`, `cell_type`, `region`, `side` | Neuron annotation. |
| `segment #` | Free-text note from the sheet. |

## `fafb/fafb_whole_cell_dcv_ground_truth.csv` — the FAFB whole-cell cutouts

**8 rows.** One per whole-cell subvolume. Sections per cutout: 100, except `006` and `007`, whose 12 revised sections are the ground truth.

| column | meaning |
|---|---|
| `WK_name` | `fafbdcvsyn001` … `008`; the Zarr name. |
| `status` | `original pass` · `revised` · `revised, sections 0-11 only` · `expert reference` (`008`, the standard the others are revised against). |
| `zarr_shape_zyx` | Shape of `dcv_annot`. `006` and `007` are truncated to their revised sections. |

## `banc/banc_soma_dcv_ground_truth.csv` — the BANC somatic ground truth

One row per annotated BANC cell body: **50 rows** (16 in the ventral nerve cord).

| column | meaning |
|---|---|
| `root_id` | BANC root id (string). |
| `supervoxel_id` | A supervoxel inside the soma (string), proofreading-stable. |
| `neuron` | The annotation id, `bancdcvsoma000` … `bancdcvsoma049`. |
| `first_pass` | Who annotated the soma first (name). |
| `qualitative_dcv_density` | The first-pass qualitative call, **free text** as typed: `A Lot`, `Decent`/`decent`, `Little`/`little`, `Little to None`, `very little`, `large, clear`, and `optic lobe, negative example` for the four optic-lobe negatives (`046`–`049`). 2 rows are blank. The harmonised 1–5 version is in `labels/gt_soma_labels_combined.csv`, which does not yet map the two newest strings. |
| `second_pass` | Initials of the second-pass reviewers. **46 of the 50** have one. `bancdcvsoma039` and `bancdcvsoma043` have neither a second pass nor a density call; `044` and `045` are annotations in progress. |
| `notes` | Free-text remarks. |

## `banc/banc_whole_cell_dcv_ground_truth.csv` — the BANC whole-cell cutouts

**4 rows.** `WK_name` (the Zarr name) and `zarr_shape_zyx` (shape of `dcv_annot`). Sections per cutout: 30 for `bancdcvsyn000` and `001`, 10 for `002` and `003`.

## `labels/gt_soma_labels_combined.csv` — the harmonised per-soma labels, both datasets

**92 rows = 46 FAFB + 46 BANC.** The single table downstream evaluation joins against: it
reconciles FAFB's numeric ratings and BANC's free-text calls onto one scale, built from
`fafb_soma_dcv_ground_truth_reannotated.csv` and the second-passed BANC rows.

| column | meaning |
|---|---|
| `dataset` | `fafb` or `banc`. |
| `id` | The neuron id (string); see `id_kind`. |
| `id_kind` | `root_783` (FAFB) or `root_id` (BANC). |
| `supervoxel_id` | Proofreading-stable supervoxel (string). |
| `neuron` | The annotation id (`dcvsomaN` / `bancdcvsomaNNN`). |
| `gt_raw` | The original human call verbatim: `1`–`5` for FAFB, free text for BANC. |
| `gt_level` | The harmonised ordinal level, **1–5**. |
| `gt_class` | `poor` (1), `mid` (2–3), `rich` (4–5). |

**BANC free text → level**, matched after stripping and lower-casing:

| 5 | 4 | 3 | 2 | 1 |
|---|---|---|---|---|
| `a lot`, `lots` | `decent` | `moderate to little` | `little` | `little to none`, `very little`, `optic lobe, negative example` |

**Four BANC rows are excluded**: `bancdcvsoma039` and `043` have no density call and no second
pass; `044` and `045` are annotations in progress.

## `manual_review/` — the independent 1,000-neuron detection review

A stratified 1,000-neuron FAFB sample whose detector output was reviewed by eye.

### `manual_review/1000_sample_meta_fafb.csv` — the sample (1,000 rows, 22 columns)

| column | meaning |
|---|---|
| `root_783`, `old_id`, `new_id` | FlyWire root ids (string): the v783 id, the id at sampling, and the refreshed id. |
| `block` | Sampling stratum. |
| `known_np`, `known_np_source`, `known_np_evidence`, `known_np_confidence`, `known_np_evidence_type` | Literature neuropeptide annotation for the neuron where one exists (peptide, citation, evidence category, 0–5 confidence). |
| `dcv_voxels`, `vesicle_count`, `soma_voxels` | Detector output at sampling time: DCV-positive voxels, detected vesicles, soma size in voxels. |
| `old_soma_density` | The density value used at sampling. |
| `sx_nm`, `sy_nm`, `sz_nm` | Voxel size of the detection volume: **8 × 8 × 40 nm**. |
| `voxel_um3_16` | Volume of one voxel in µm³. |
| `cutoff` | Detector probability cutoff in force at sampling. |
| `dcv_volume_um3`, `soma_volume_um3` | The voxel counts converted to µm³. |
| `dcv_score`, `dcv_score_percentile_100` | The soma DCV score and its population percentile **at sampling time**. ⚠ The DCV data has since been re-scored: these values no longer equal the live scores (the analysis repo measured ratios 0.02–3.2×), so any score-based cut must be re-derived against live data. The reviewer's calls below remain valid. |

### `manual_review/DCV_assessment_SC_fafb.csv` — the reviewer's calls (1,000 rows)

One row per sampled neuron: `root_783` (string) plus `Yes` / `No` (1 or 0) — whether the
reviewer confirmed the detections on inspecting the neuron. 195 rows are Yes, 804 No, and one row has neither. Reviewer initials SC.

### `manual_review/DCV_manual_assessment.R`

The script that drew the sample and collated the assessment.

### `manual_review/1000_sample_meta_banc.csv` — the BANC counterpart sample (914 rows, 17 columns)

The BANC neurons reviewed the same way, **matched to the FAFB sample above on cell type and
side** so the two reviews are comparable.

**Matched on identity, not on DCV score** — matching on percentile would match the samples on the
very quantity the review judges. Keys in order: `fafb_cell_type` (889 rows), then
`fafb_alignment_cell_type` from the BANC SeaTable (25). BANC's own `cell_type` is never used.
Among BANC copies of a (cell type, side) the pick is a seeded random draw (seed 42).

| column | meaning |
|---|---|
| `banc_root_id` | BANC v888 root id (string). |
| `nucleus_id` | BANC nucleus id of the soma (string); the key the soma DCV scores are held on. |
| `matched_type` | The **FAFB** cell-type name this neuron was matched on — the same string as the FAFB sample's `cell_type`. |
| `side` | `left` / `right`, matched to the FAFB neuron's side. |
| `banc_cell_type` | BANC's own `cell_type` for the neuron, carried for reference only. It is NOT the join key and may disagree with `matched_type`. |
| `super_class`, `banc_region` | BANC annotation. |
| `nucleus_x_nm`, `nucleus_y_nm`, `nucleus_z_nm` | Soma (nucleus) centre in **BANC-space nanometres** — the frame `bancr::banc.surf` uses. |
| `banc_soma_dcv_density`, `banc_soma_dcv_count` | Live soma DCV score and vesicle count. |
| `soma_voxels`, `dcv_voxels` | The underlying voxel counts. |
| `match_key` | `fafb_cell_type` or `fafb_alignment_cell_type` — which key found this neuron. |
| `dcv_score_percentile_100` | The neuron's soma DCV percentile **within the whole scored BANC population**, not within this sample. |
| `fafb_n` | How many neurons of this (cell type, side) the FAFB sample contained, i.e. how many were requested. |

### `manual_review/1000_sample_meta_banc_shortfall.csv` — what could not be matched (43 rows)

**914 of the 989 matchable FAFB neurons found a BANC counterpart (92.4%).** The sample is
deliberately **not backfilled** from other cell types: padding it would destroy the matching that is
its entire purpose. This table says what is missing and why, per (cell type, side).

| column | meaning |
|---|---|
| `cell_type`, `side` | The FAFB cell shortfall applies to. |
| `need`, `got` | Neurons requested, and found. |
| `banc_named` | How many neurons BANC NAMES with that type, by either key, ignoring side and score. |
| `banc_scored` | How many of those carry a soma DCV score (a nucleus in the DCV table). |
| `banc_scored_this_side` | The same, restricted to the requested side. |

### `manual_review/DCV_assessment_SC_banc.csv` — the BANC reviewer's calls (914 rows)

`nucleus_id` plus one-hot `Yes` / `No`, same question as FAFB. **262 Yes, 652 No**, against
FAFB's 195 Yes and 804 No (one FAFB row has neither).

### `manual_review/build_banc_review_sample.R`

The script that built the BANC list and the shortfall table from the FAFB sample.

### `manual_review/fetch_banc_assessment.R`

Pulls the reviewer's answers into `DCV_assessment_SC_banc.csv`, which is therefore a dated
snapshot; re-run it to take a new one.

### `manual_review/fafb_five_matched_to_banc.csv` — five extra FAFB cutouts (5 rows)

FAFB neurons matched to BANC counterparts. Reports: `FAFB_5_soma_cutouts_extra/fafb_soma_reports_five.zip`.

---

## `vesiclepy/` — VesiclePy compared with our DCV detector on this ground truth

VesiclePy (Adhinarta et al., *PLoS Comput Biol*, doi:10.1371/journal.pcbi.1013499) scored against
our v2 soma models on the 46 FAFB and 46 BANC painted cutouts. No detector transfers to a new
preparation without training on it: zero-shot, VesiclePy misses most fly DCVs; fine-tuned on our
cutouts it matches us in FAFB (per-vesicle recall 0.78 vs 0.79) and trails in BANC (0.60 vs 0.68).
Full write-up: [`vesiclepy/README.md`](vesiclepy/README.md).

## External resources (the image-level data)

### Somatic DCV image ground truth

One Zarr per annotated cell body, holding the EM, the DCV annotation and the soma mask.
Deposited in [doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) under
`dcv_data/ground_truth/`:

| set | volumes | file |
|---|---|---|
| BANC soma | 46 | [`dcv_ground_truth_banc_soma.zip`](https://dataverse.harvard.edu/file.xhtml?fileId=14482829) |
| FAFB soma, reannotated | 46 | [`dcv_ground_truth_fafb_soma_relabeled.zip`](https://dataverse.harvard.edu/file.xhtml?fileId=14482832) |

```bash
curl -L "https://dataverse.harvard.edu/api/access/datafile/14482829" \
  -o dcv_ground_truth_banc_soma.zip
```

The Zarr name is the join key: BANC `bancdcvsomaNNN` → `neuron`, FAFB `dcvsomaN` → `wk_id`;
both match `neuron` in `labels/gt_soma_labels_combined.csv`.

|  | BANC | FAFB reannotated |
|---|---|---|
| volumes deposited | **46** | **46** |
| rows in the table here | 50 — `039` and `043` have no volume, `044` and `045` are not yet annotated | 46 — one volume each |
| sections per volume | 6 (`em_zctx`: 8) | 6 (`em_zctx`: 8) |
| in-plane size | 1500 × 1500 px | variable, 456–1254 px (median 828) |
| voxel size | 8 × 8 × 45 nm | 8 × 8 × 40 nm |

Each volume holds, all in **(z, y, x)** order:

| array | BANC | FAFB | meaning |
|---|---|---|---|
| `volumes/em` | uint8 | uint8 | grayscale EM, the 6 annotated sections |
| `volumes/em_zctx` | uint8 | uint8 | the same block with **one section of z-context either side** (8 sections) |
| `volumes/dcv_annot` | uint8, `{0, 255}` | uint8, `{0, 1}` | the DCV annotation |
| `volumes/cell_seg` | bool | uint8, `{0, 255}` | the soma mask — **the only region where labels are valid** |

Notes:

- **`dcv_annot` and `cell_seg` are encoded differently in the two datasets.** Threshold with
  `> 0` rather than `== 1` or `== 255`.
- **Only voxels inside `cell_seg` are annotated.** Vesicles in neighbouring cells are real but
  unlabelled, so scoring outside the mask manufactures false positives.
- **Annotations are binary masks with no per-vesicle ids.** Vesicle counts therefore depend on
  how touching annotations are separated; we use a watershed split at 16 nm.
- Two local-only arrays are **not** deposited: `dcv_annot_original` (the pre-edit
  annotation) and `dist_transform` (deprecated, from an earlier training experiment).

Reading one, after unzipping the deposited archive:

```python
import zarr, numpy as np
vols = zarr.open("dcv_ground_truth_fafb_soma_relabeled/dcvsoma115.zarr",
                 mode="r")["volumes"]
em    = np.asarray(vols["em"][:])                  # (6, y, x) uint8
annot = np.asarray(vols["dcv_annot"][:]) > 0       # works for both encodings
soma  = np.asarray(vols["cell_seg"][:]).astype(bool)
```

### Cell DCV image ground truth

Subvolumes annotated throughout the field of view rather than inside a soma mask.
Per-volume detail is in `fafb/fafb_whole_cell_dcv_ground_truth.csv` and
`banc/banc_whole_cell_dcv_ground_truth.csv`.

| set | volumes | file |
|---|---|---|
| FAFB cell | 8 | [`dcv_ground_truth_fafb_cell.zip`](https://dataverse.harvard.edu/file.xhtml?fileId=14482830) |
| BANC cell | 4 | [`dcv_ground_truth_banc_cell.zip`](https://dataverse.harvard.edu/file.xhtml?fileId=14482831) |

| | FAFB | BANC |
|---|---|---|
| volumes | **8** (`001`–`008`) | **4** (`000`–`003`) |
| shape | 100 × 325² (`001`–`005`), 100 × 500² (`008`), 12 × 500² (`006`, `007`) | 30 × 600² (`000`, `001`), 10 × 600² (`002`, `003`) |
| voxel size | 8 × 8 × 40 nm | 8 × 8 × 45 nm |

| array | dtype | meaning |
|---|---|---|
| `volumes/em` | uint8 | grayscale EM |
| `volumes/em_zctx` | uint8 | the same block ±1 section of z-context. **BANC only** — the FAFB whole-cell volumes have `em` and no `em_zctx`. |
| `volumes/dcv_annot` | uint8, `{0, 255}` | the DCV annotation, size-filtered at ≥ 6.25 px (50 nm) |

There is **no `cell_seg`**: the entire field of view is annotated, so every voxel is scored.
Per-volume provenance is in each Zarr's attributes. Local-only arrays, not uploaded:
`dcv_annot_original` (pre-size-filter), and `dcv_pred` / `dcv_pred_seed` (model output).
