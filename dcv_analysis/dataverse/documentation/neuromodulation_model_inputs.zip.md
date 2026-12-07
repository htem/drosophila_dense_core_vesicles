---
filename: neuromodulation_model_inputs.zip
size_bytes: 2741952398
size_human: 2.7 GB
md5: null
nrows: null
ncols: null
content_type: application/zip
id_columns: null
description: 'Inputs and outputs of Figure 7''s model of neuromodulation, 26 files, about 0.55 GB. Serves
  Figure 7 and Figure S20, and Methods on the neuromodulation experiments. Producers: python/influence/al_neuromod_sweeps_sil.py,
  python/neuromod_screen_*.py, python/neuromod_cluster_*.py.'
categories:
- Data
directoryLabel: dcv_data/derived/neuromodulation
restrict: false
tabIngest: false
---

# neuromodulation_model_inputs.zip

## Purpose

These arrays and tables let a reader redraw Figure 6 and Figure S19 without rerunning the solves. The model asks how modulating the partners of DCV-rich neurons changes the sensory drive that reaches downstream neurons. Terms are defined in the glossary in `README.md`.

## Provenance

Written by the `python/influence/al_neuromod_*.py` and `python/influence/neuromod_*.py` scripts of the code repository, which read the files under these names (the `f6_` and `fig6_` prefixes are file names, not figure numbers). Screens and the antennal-lobe sweeps use FAFB v783 connectivity; the cluster flow fields use BANC v888. When a channel is seeded, every sensory neuron outside it is removed for that solve (files named `_sil`).

## Schema

A zip of 26 files.

| files | contents | read by |
|---|---|---|
| `f6_setup.npz, f6_setup22_sil.npz` | Antennal-lobe subnetwork: nodes, cell classes and types, signs, readout neurons and modulator sets (8 and 22 modulators). | `R/figures/panels_al_neuromodulation.R`, `python/influence/influence_common.py`, `python/influence/al_neuromod_*.py` |
| `f6_channels62.npz` | The 62 sensory channels of that subnetwork. | `python/influence/al_neuromod_*.py`, `python/influence/neuromod_offpath.py` |
| `f6_W22_signed.npz` | Signed weight matrix of the subnetwork, as sparse parts (`indices`, `indptr`, `data`, `shape`, `format`). | `python/influence/neuromod_offpath.py` |
| `f6_sweeps22_sil.npz, f6_sweeps22_unsigned_sil.npz, f6_sweeps22_signed_gain134_sil.npz` | Solved responses, readout neuron (6,394) by channel (62): `XB` baseline response, `LB` baseline latency, `amp_<modulator>_<gain>` modulated response. Signed and unsigned operators. | `python/influence/al_neuromod_tables_sil.py`, `python/influence/al_neuromod_within_neuron_sil.py`, `python/influence/al_neuromod_rerank_unsigned_sil.py` |
| `fig6_arm_channel_shifts.npz` | Baseline and modulated influence for named manipulations, per sensory channel (132). | `python/influence/neuromod_arms.py` |
| `neuromod_cluster_flow_fields.npz, neuromod_cluster_flow_fields_unsigned_sil.npz, neuromod_cluster_flow_unsigned_sil_run.json` | BANC: sensory body part by effector or readout flow under each connectivity cluster's manipulation (`F_baseline`, `F_<cluster>`), and the settings of the run. | `python/influence/neuromod_cluster_sensory_effector_flow.py`, `python/influence/neuromod_cluster_flow_unsigned_sil.py` |
| `neuromod_offpath_screen_paths.csv` | Shortest sensory-to-readout paths per channel. | `python/influence/neuromod_offpath.py` |
| `fig6_sens_screen_pin*.csv, fig6_sens_screen_rho.csv` | Screen of DCV-rich types repeated at other operator scales (`pin`) and gains: `sum_abs_pp`, `rel_change`, `rho_max`, `status`. | `python/influence/neuromod_sensitivity_screen.py` |
| `screen_baseline_signed_sil.npy, screen_baseline_unsigned_sil.npy, screen_unsigned_baseline.npy` | Baseline response, readout neuron (32,369) by channel (13). | `python/influence/neuromod_screen_sil.py`, `python/influence/neuromod_screen_unsigned.py` |
| `screen_final_unsigned_sil_baseline_full.npy` | Baseline response on all nodes (137,026) by channel (13). | `python/influence/neuromod_screen_final_sil.py`, `python/influence/neuromod_sensitivity_screen.py` |
| `screen_final_unsigned_sil_rho.csv, screen_rho_signed_sil.csv, screen_rho_unsigned_sil.csv, screen_unsigned_rho.csv` | Stability of each manipulated type: spectral radius per setting, and `status`. | `python/influence/neuromod_screen_final_sil.py`, `R/figures/panels_neuromod_screen_distribution.R` |
| `screen_unsigned_structure.json` | Strongly connected structure of the unsigned operator. | `python/influence/neuromod_screen_unsigned.py` |

List an NPZ file's keys with `numpy.load(path).files`.

## Usage

```r
# NPZ and NPY are Python formats
np <- reticulate::import("numpy")
z <- np$load("f6_sweeps22_sil.npz", allow_pickle = TRUE)
```

```python
import numpy as np
z = np.load("f6_sweeps22_sil.npz", allow_pickle=True)
print(z.files); baseline = z["XB"]   # readout x channel
```

## Related files

- `python/influence/` in the code repository: readers and producers.
- `figures.zip`: the panels.

## Notes

- Some arrays hold strings as objects. Load with `allow_pickle=True`, and only from a source you trust.
- Ids in `nodes` can be text. Do not cast them to double.
