# Data Report — what this repo contributes to the Dataverse deposit

The files below are the output of this repository's pipeline — the detector, its volumes, its
exports and its ground truth — deposited as part of
[*Dense core vesicles map neuropeptide signaling across the fly brain-and-cord*](https://doi.org/10.7910/DVN/AJTJKJ),
doi:10.7910/DVN/AJTJKJ on Harvard Dataverse. The deposit also holds files produced elsewhere,
which this page does not cover.

Each file's id links to its landing page; the same id fetches the bytes:

```bash
curl -L "https://dataverse.harvard.edu/api/access/datafile/<FILEID>" -o <name>
```

`md5` is the first 8 hex digits of the deposited checksum.

---

## 1. Volumes

Zarr trees, packaged as `.zip` and split into numbered parts.

| name | deposit path | parts | size | file ids | produced by |
|---|---|---|---|---|---|
| BANC DCV probability, v6 | `dcv_detections/banc/volumes/banc_888_dcv_probability_v6.zarr.partNN.zip` | 8 | 326.4 GB | [01](https://dataverse.harvard.edu/file.xhtml?fileId=14484321) [02](https://dataverse.harvard.edu/file.xhtml?fileId=14484324) [03](https://dataverse.harvard.edu/file.xhtml?fileId=14484334) [04](https://dataverse.harvard.edu/file.xhtml?fileId=14484341) [05](https://dataverse.harvard.edu/file.xhtml?fileId=14484349) [06](https://dataverse.harvard.edu/file.xhtml?fileId=14484361) [07](https://dataverse.harvard.edu/file.xhtml?fileId=14484365) [08](https://dataverse.harvard.edu/file.xhtml?fileId=14484366) | `inference/pipeline/inference.py` |
| FAFB DCV probability, v6 | `dcv_detections/fafb/volumes/fafb_783_dcv_probability_v6.zarr.partNN.zip` | 13 | 562.0 GB | [01](https://dataverse.harvard.edu/file.xhtml?fileId=14486288) [02](https://dataverse.harvard.edu/file.xhtml?fileId=14486289) [03](https://dataverse.harvard.edu/file.xhtml?fileId=14486294) [04](https://dataverse.harvard.edu/file.xhtml?fileId=14486679) [05](https://dataverse.harvard.edu/file.xhtml?fileId=14486686) [06](https://dataverse.harvard.edu/file.xhtml?fileId=14486718) [07](https://dataverse.harvard.edu/file.xhtml?fileId=14486924) [08](https://dataverse.harvard.edu/file.xhtml?fileId=14486925) [09](https://dataverse.harvard.edu/file.xhtml?fileId=14486928) [10](https://dataverse.harvard.edu/file.xhtml?fileId=14486931) [11](https://dataverse.harvard.edu/file.xhtml?fileId=14486932) [12](https://dataverse.harvard.edu/file.xhtml?fileId=14486933) [13](https://dataverse.harvard.edu/file.xhtml?fileId=14486934) | `inference/pipeline/inference.py` |
| BANC DCV instances, 16 nm, thr 0.8 | `dcv_detections/banc/volumes/banc_cell_dcv_instance_16nm_v6_thr0.8.zarr.partNN.zip` | 5 | 185.6 GB | [01](https://dataverse.harvard.edu/file.xhtml?fileId=14483925) [02](https://dataverse.harvard.edu/file.xhtml?fileId=14483948) [03](https://dataverse.harvard.edu/file.xhtml?fileId=14483952) [04](https://dataverse.harvard.edu/file.xhtml?fileId=14483958) [05](https://dataverse.harvard.edu/file.xhtml?fileId=14483959) | `generate_instance_seg_cell_level.py` |
| FAFB DCV instances, 16 nm, thr 0.8 | `dcv_detections/fafb/volumes/fafb_cell_dcv_instance_16nm_v6_thr0.8.zarr.partNN.zip` | 5 | 185.7 GB | [01](https://dataverse.harvard.edu/file.xhtml?fileId=14484287) [02](https://dataverse.harvard.edu/file.xhtml?fileId=14484291) [03](https://dataverse.harvard.edu/file.xhtml?fileId=14484302) [04](https://dataverse.harvard.edu/file.xhtml?fileId=14484306) [05](https://dataverse.harvard.edu/file.xhtml?fileId=14484309) | `generate_instance_seg_cell_level.py` |

## 2. Models, exports and ground truth

| name | deposit path | size | file id | md5 |
|---|---|---|---|---|
| U-Net checkpoints, both datasets | `dcv_detections/models/dcv_unet_checkpoints.zip` | 0.043 GB | [14483270](https://dataverse.harvard.edu/file.xhtml?fileId=14483270) | `f9d8af74` |
| BANC soma density scores | `dcv_detections/banc/banc_888_soma_dcv_density_scores_v2.parquet` | 0.014 GB | [14482993](https://dataverse.harvard.edu/file.xhtml?fileId=14482993) | `0b12485f` |
| FAFB soma density scores | `dcv_detections/fafb/fafb_783_soma_dcv_density_scores_reannot_v2.parquet` | 0.011 GB | [14482992](https://dataverse.harvard.edu/file.xhtml?fileId=14482992) | `a53a4fb1` |
| BANC per-soma DCV metrics | `dcv_detections/banc/banc_888_soma_dcv_coordinates_enriched_metrics_v2.parquet` | 9.384 GB | [14482999](https://dataverse.harvard.edu/file.xhtml?fileId=14482999) | `0b19d037` |
| FAFB per-soma DCV metrics | `dcv_detections/fafb/fafb_783_soma_dcv_coordinates_enriched_metrics_reannot_v2.parquet` | 6.441 GB | [14482994](https://dataverse.harvard.edu/file.xhtml?fileId=14482994) | `db624339` |
| BANC (DCV, soma) assignments | `dcv_detections/banc/banc_888_soma_dcv_assignments_v2_merged.parquet` | 1.356 GB | [14483266](https://dataverse.harvard.edu/file.xhtml?fileId=14483266) | `e5bb8f7b` |
| FAFB (DCV, soma) assignments | `dcv_detections/fafb/fafb_783_soma_dcv_assignments_v6_merged.parquet` | 0.875 GB | [14483267](https://dataverse.harvard.edu/file.xhtml?fileId=14483267) | `f33c1990` |
| BANC cell DCVs, sub-pixel | `dcv_detections/banc/banc_888_cell_dcv_v2_subpixel_partNN.parquet` (3) | 111.5 GB | [01](https://dataverse.harvard.edu/file.xhtml?fileId=14483254) [02](https://dataverse.harvard.edu/file.xhtml?fileId=14483263) [03](https://dataverse.harvard.edu/file.xhtml?fileId=14483264) | [sidecar](https://dataverse.harvard.edu/file.xhtml?fileId=14483265) |
| FAFB cell DCVs, sub-pixel | `dcv_detections/fafb/fafb_783_cell_dcv_reannot_v2_subpixel_partNN.parquet` (3) | 87.7 GB | [01](https://dataverse.harvard.edu/file.xhtml?fileId=14482995) [02](https://dataverse.harvard.edu/file.xhtml?fileId=14482996) [03](https://dataverse.harvard.edu/file.xhtml?fileId=14482997) | [sidecar](https://dataverse.harvard.edu/file.xhtml?fileId=14482998) |
| BANC boundary-merge links | `dcv_detections/banc/banc_888_cell_dcv_boundary_merge.parquet` | 0.007 GB | [14483268](https://dataverse.harvard.edu/file.xhtml?fileId=14483268) | `863c8fe1` |
| FAFB boundary-merge links | `dcv_detections/fafb/fafb_783_cell_dcv_boundary_merge.parquet` | 0.008 GB | [14483269](https://dataverse.harvard.edu/file.xhtml?fileId=14483269) | `00ad5872` |
| BANC soma ground truth | `dcv_data/ground_truth/dcv_ground_truth_banc_soma.zip` | 1.358 GB | [14482829](https://dataverse.harvard.edu/file.xhtml?fileId=14482829) | `1e535011` |
| FAFB soma ground truth (relabelled) | `dcv_data/ground_truth/dcv_ground_truth_fafb_soma_relabeled.zip` | 0.383 GB | [14482832](https://dataverse.harvard.edu/file.xhtml?fileId=14482832) | `cf870660` |
| BANC cell ground truth | `dcv_data/ground_truth/dcv_ground_truth_banc_cell.zip` | 0.058 GB | [14482831](https://dataverse.harvard.edu/file.xhtml?fileId=14482831) | `113d8840` |
| FAFB cell ground truth | `dcv_data/ground_truth/dcv_ground_truth_fafb_cell.zip` | 0.076 GB | [14482830](https://dataverse.harvard.edu/file.xhtml?fileId=14482830) | `d42b9d25` |
