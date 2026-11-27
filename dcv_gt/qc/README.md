# `qc/` — what the DCV ground truth contains

Measured from the annotation masks only, per cutout. No model, no threshold, no detection
output.

SOMA sets are `dcv_annot` inside `cell_seg` — only voxels in the soma mask are annotated, so
it is both the denominator and the region the numbers are valid in. CELL sets have no
`cell_seg`: the whole field of view is annotated, so the denominator is the full cutout.

## Statistics

| | FAFB SOMA GT | BANC SOMA GT | FAFB CELL GT | BANC CELL GT |
|---|---|---|---|---|
| cutouts | 46 | 46 | 8 | 4 |
| annotated voxels | 4,315,782 | 3,622,467 | 840,169 | 129,978 |
| DCV objects | 12,909 | 13,664 | 10,278 | 1,420 |

Objects use the deployed watershed at 16 nm, seeded at 32 nm (md 2 px).

## Files

| file | what |
|---|---|
| `gt_measurements.csv` | one row per cutout, all four sets |
| `measure_gt.py` | writes it, from the local Zarrs |

## Regenerating

Needs the four ground-truth archives from
[doi:10.7910/DVN/AJTJKJ](https://doi.org/10.7910/DVN/AJTJKJ) unpacked locally
([BANC soma](https://dataverse.harvard.edu/file.xhtml?fileId=14482829),
[FAFB soma](https://dataverse.harvard.edu/file.xhtml?fileId=14482832),
[BANC cell](https://dataverse.harvard.edu/file.xhtml?fileId=14482831),
[FAFB cell](https://dataverse.harvard.edu/file.xhtml?fileId=14482830)), plus the
`banc_dcv` pipeline for the watershed. Paths at the top of the script are absolute.

```bash
python measure_gt.py
```
