# Dense-core vesicle detection & quantification

**Dense-core vesicles (DCVs)** in connectomic EM: 2.5D U-Net probability, watershed
instances, per-vesicle metrics over whole cells. Applied to **BANC** (`banc_888`, brain +
nerve cord) and **FAFB** (`fafb_783`, FlyWire v14.1). Runs on Slurm (HMS O2).
Builds on [htem/vesicleseg](https://github.com/htem/vesicleseg).

<table align="center"><tr valign="middle">
<td align="center"><img src="docs/dcv_map_banc_cns.png" height="360" alt="BANC whole CNS"></td>
<td align="center">
<img src="docs/dcv_map_fafb_soma.png" height="165" alt="FAFB soma"><br>
<img src="docs/dcv_map_fafb_cell.png" height="165" alt="FAFB whole-cell">
</td>
</tr></table>

Every detection, binned and coloured by percentile among occupied bins. Left, BANC whole CNS (brain
above nerve cord); right, FAFB somatic above FAFB whole-cell. Panels c-e of the paper's figure 1.

**[DATA_REPORT.md](DATA_REPORT.md) reports the data location** — every volume, export,
checkpoint and ground-truth set this pipeline produced, with its path and file id in the
Harvard Dataverse deposit.

## Pipeline

One detection pass over the whole cell. The per-soma tables are a derived view: DCVs are placed
in somata by testing position against the soma's own mask, not by root id.

Scripts are in `inference/pipeline/`; `inference/configs/*_cell_*_v6.yaml` holds paths,
resolutions, checkpoints and id columns, and selects the dataset.

**Paths.** Cluster paths are written as placeholders. The job files and the evaluation scripts read
environment variables; the configs and the dataset lists (`inference/configs/*.yaml`,
`train/dataset/**/*.lst`) and the result tables under `eval/results/` hold the default text, so
replace it in the configs and lists before a run (for example
`sed -i "s#/path/to/banc_dcv#$DCV_DETECTOR_ROOT#g" train/dataset/*.lst train/dataset/cv/*.lst`).

| Variable | Meaning | Default text |
|---|---|---|
| `DCV_DETECTOR_ROOT` | this tree as run, with `groundtruth/`, `train/checkpoints/`, `outputs/` and `meshes/` | `/path/to/banc_dcv` |
| `DCV_BANC_VOLUMES` | folder of the BANC EM and segmentation volumes | `/path/to/banc_volumes` |
| `DCV_FAFB_VOLUMES` | folder of the FAFB EM and FlyWire segmentation volumes | `/path/to/fafb_volumes` |

`paths.base_user_dir` in the configs is the parent folder of `DCV_DETECTOR_ROOT`. Submit jobs with
`sbatch --export=ALL` so that the variables reach the job.

```text
download_meshes_from_seg.py          neuron + nucleus meshes
generate_per_soma_instance_seg_v2.py soma masks + bboxes
inference.py                         2.5D U-Net -> DCV probability
generate_instance_seg_cell_level.py  watershed + metrics + 3D stitch
build_cell_dcv_master.py             shards -> *_cell_dcv_*.parquet
assign_dcvs_to_somata.py             DCV -> soma -> *_soma_dcv_density_scores_*.parquet
apply_boundary_merge_to_somata.py    correct DCVs split across shard boundaries
build_fafb_soma_dcv_coordinates.py   -> *_soma_dcv_coordinates_*.parquet
```

**1. Meshes and soma masks.** `download_meshes_from_seg.py --config <cfg> [--download_nucleus]`,
then `sbatch generate_instance_seg_v2.job` for each soma's bbox and solidified cytoplasm mask,
then `build_soma_bbox_cache.py`.

**2. Inference** — `sbatch inference_v6.job`. Writes a uint8 probability volume (0–255) at 8 nm
XY to `global_dcvs.path`.

**3. Instance segmentation + metrics** — watershed, every per-slice metric (shape,
ring/core/shell intensity, contrast) and the 3D IoU stitch that assigns `group_id`, in one pass.
Writes per-slab parquet shards; a slab whose shard exists is skipped, so resubmitting mops up
timeouts. `DS` picks the dataset:

```bash
sbatch --export=ALL,DS=fafb generate_instance_seg_cell_level.job
sbatch --export=ALL,DS=banc -J banc_cell_instance_seg --array=0-350%150 \
       generate_instance_seg_cell_level.job
```

Runs at 16 nm (`--pred-stride 2`) and threshold 0.8.

**4. Aggregation.** `sbatch build_cell_dcv_master.job` concatenates the shards into the cell
table and writes the boundary-merge links. `assign_dcvs_to_somata.py` then places DCVs in
somata against each soma's mask and writes the density scores, and
`apply_boundary_merge_to_somata.py` corrects both for DCVs duplicated across shard boundaries.
`sbatch build_soma_dcv_coordinates.job` joins the assignments to the shards' metrics for the
soma per-vesicle table.

## Releasing a model to dcvdetect

[htem/dcvdetect](https://github.com/htem/dcvdetect) is the pip / uv installable package that lets
other people run these detectors on their own EM. It does not import this repo: it ships verbatim
copies of the functions that define the detector, each recorded by sha256.

`release/export_to_dcvdetect.py` is the one way a model gets there — it refuses to proceed unless
dcvdetect's vendored copies still match this repo, then builds the release and opens the pull
request. `--dry-run` stops before anything leaves the machine. The v2 models in dcvdetect 0.1.0
were released with it.

## Layout

| | |
|---|---|
| `inference/` | the pipeline above and its configs |
| `train/` | model training, CV folds, checkpoints |
| `eval/` | evaluation against held-out ground truth, including the VesiclePy comparison |
| `release/` | exporting a checkpoint to dcvdetect |
