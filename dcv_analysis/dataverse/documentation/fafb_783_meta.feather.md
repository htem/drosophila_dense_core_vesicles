---
filename: fafb_783_meta.feather
size_bytes: 13539866
size_human: 13.5 MB
md5: 8ec1ea8ccf68c58abf85d3ca0d7f37ec
nrows: null
ncols: null
content_type: application/vnd.apache.arrow.file
id_columns: fafb_783_id
description: 'FAFB v783 neuron metadata as this paper read it: identity, annotation and volume. Source
  of neuron identity for FAFB figures. Producer: fafbpipeline, flywire/flywire-sjcabs.R.'
categories:
- Data
directoryLabel: dcv_data/connectome_snapshots/fafb
restrict: false
tabIngest: false
---

# fafb_783_meta.feather

## Purpose

This table gives identity and annotation for each FAFB neuron. It is the join table for every FAFB result here. Terms are defined in the glossary in `README.md`.

## Provenance

Producer `fafbpipeline`, `flywire/flywire-sjcabs.R`, with `extend_fafb_meta()` adding `nucleus_id`, `pd_width` and `volume_nm3`.

## Schema

| column | type | meaning | units |
|---|---|---|---|
| `fafb_783_id` | string | FAFB v783 neuron id. The key. | id |
| `region` | string | CNS region. |  |
| `side` | string | Side. |  |
| `hemilineage` | string | Hemilineage. |  |
| `nerve` | string | Entry or exit nerve. |  |
| `flow` | string | `intrinsic`, `afferent` or `efferent`. |  |
| `super_class` | string | Super class. |  |
| `cell_class` | string | Cell class. |  |
| `cell_sub_class` | string | Cell subclass. |  |
| `cell_type` | string | Cell type. |  |
| `neurotransmitter_predicted` | string | Predicted transmitter. |  |
| `neurotransmitter_score` | string | Its confidence, as text. | 0-1 |
| `cell_function` | string | Functional label. |  |
| `cell_function_detailed` | string | Finer functional label. |  |
| `body_part_sensory` | string | Body part innervated, for afferents. |  |
| `body_part_effector` | string | Body part targeted, for efferents. |  |
| `status` | string | Curation flags. |  |
| `sexually_dimorphic` | string | Dimorphism call. |  |
| `soma_dcv_density` | double | A soma DCV column of the upstream table. Do not use: read `supplemental_data_file_2.csv`. |  |
| `cell_dcv_density_um` | double | A whole-cell DCV column of the upstream table. Do not use. |  |
| `cell_dcv_density_um3` | double | A whole-cell DCV column of the upstream table. Do not use. |  |
| `nucleus_id` | string | Nucleus id of the soma. | id |
| `pd_width` | double | Primary-dendrite width. |  |
| `volume_nm3` | double | Neuron volume. Source of `cell_volume` in Supplemental Data 2. | nm3 |

## Usage

```r
x <- arrow::read_feather("fafb_783_meta.feather")   # id columns are strings
```

```python
import pyarrow.feather as feather
x = feather.read_feather("fafb_783_meta.feather")   # id columns are strings
```

## Related files

- FlyWire Codex: codex.flywire.ai.
- `supplemental_data_file_2.csv`: FAFB neurons with DCV values.
- `fafb_783_meta_np.csv`: further per-neuron measures.

## Notes

- 144,837 rows. The paper's neuron table has 137,992.
- `soma_dcv_density` is -1 where unmeasured. Do not use the DCV columns here.
- Ids are strings.
- `fafb_783_id` is in FlyWire v783. Coordinates elsewhere for FAFB are FlyWire (FAFB14.1).
