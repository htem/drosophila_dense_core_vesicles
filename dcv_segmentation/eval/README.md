# DCV model evaluation

How the deployed detectors score, and the commands that produce those numbers.

```
eval/
  scripts/   evaluation and plotting code; run FROM eval/, not from scripts/
  results/   per run: *_summary.json, *_metrics.csv, *_per_zarr.csv
  logs/      run logs
```

`results/` holds every run:

| | |
|---|---|
| `*FINAL_*` | the six held-out runs, **including the soma validation split** |
| `cv_fafb/`, `cv_banc/` | five folds each, plus `pooled_instance.csv` |
| `instancing_grid_check/` | 8 nm scoring vs the 16 nm deployment grid (own README) |
| `vesiclepy/` | the external VesiclePy benchmark |

## Models

| | FAFB | BANC |
|---|---|---|
| checkpoint | `unet_20261019_0801_v2_fafbsoma_fafbsyn8nm_…_cosine` | `unet_20261019_0908_v2_banc_bancsyn8nmraw_…_cosine` |
| threshold | 0.8 | 0.8 |
| trained on | 34 soma + 5 whole-cell cutouts | 34 soma + 3 whole-cell cutouts |
| selected at | 15,444 steps | 7,236 steps |

One model per dataset, trained from scratch on both domains together.

## Held out

Whole-cell has no test split, so those rows are its validation cutouts.

| dataset | set | cutouts | GT objects | voxel P | voxel R | inst. P | inst. R |
|---|---|---|---|---|---|---|---|
| FAFB | soma, test | 6 | 1,208 | 90.5% | 87.7% | 88.8% | 93.4% |
| FAFB | whole-cell, val | 3 | 1,166 | 76.4% | 67.9% | 83.7% | 74.9% |
| BANC | soma, test | 6 | 3,116 | 66.3% | 75.5% | 68.2% | 91.0% |
| BANC | whole-cell, val | 1 | 232 | 70.1% | 75.2% | 73.7% | 81.0% |

## Cross-validation

Five folds stratified on object count, each scored by a model trained **and selected**
without it.

| dataset | cutouts | GT objects | pooled P | pooled R | per-fold F1 | per-fold P | per-fold R |
|---|---|---|---|---|---|---|---|
| FAFB | 46 | 10,105 | 83.4% | 87.6% | 0.865 ± 0.076 | 86.4 ± 6.3 | 86.8 ± 9.2 |
| BANC | 46 | 13,302 | 72.2% | 83.6% | 0.777 ± 0.104 | 73.9 ± 14.6 | 83.0 ± 5.8 |

## Reproduce

Needs the checkpoints
([14483270](https://dataverse.harvard.edu/file.xhtml?fileId=14483270)) and the ground truth
([BANC soma](https://dataverse.harvard.edu/file.xhtml?fileId=14482829),
[FAFB soma](https://dataverse.harvard.edu/file.xhtml?fileId=14482832),
[BANC cell](https://dataverse.harvard.edu/file.xhtml?fileId=14482831),
[FAFB cell](https://dataverse.harvard.edu/file.xhtml?fileId=14482830)) from
[doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ). Splits are
`train/dataset/*.lst`; their paths are absolute, so rewrite the prefix.

From `eval/`:

```bash
./scripts/run_final_eval.sh              # held out, both datasets

python3 ../train/make_cv_folds.py --k 5 --prefix banc
../train/run_cv.sh banc                  # train the five folds
./scripts/run_cv_eval.sh banc            # score each on its own held-out cutouts
python3 scripts/pool_cv_results.py --dir results/cv_banc
```

Both drivers share one settings block. **Change one, change the other**, or the two tables
stop being comparable.
