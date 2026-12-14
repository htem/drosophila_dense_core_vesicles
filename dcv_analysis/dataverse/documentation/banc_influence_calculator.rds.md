---
filename: banc_influence_calculator.rds
size_bytes: 16389388
size_human: 16.4 MB
md5: 5b2d7b73ea72ffc1f79f61c0ade656a4
nrows: null
ncols: null
content_type: application/octet-stream
id_columns: null
description: influencer::influence_calculator_r object for BANC with its operator, built on edges of at
  least 5 synapses. Every BANC influence table reads it. Serves Methods, "Influence".
categories:
- Data
directoryLabel: dcv_data/derived/influence
restrict: false
tabIngest: false
---

# banc_influence_calculator.rds

## Purpose

This object lets a reader run new BANC influence queries without rebuilding the operator. We compute influence as in the BANC connectome paper: the steady state of a linear model on the synaptic graph, with connections of at least 5 synapses weighted by their share of the target's input (Methods, "Influence"). Terms are defined in the glossary in `README.md`.

## Provenance

An `influencer::influence_calculator_r` object on `banc_888_edgelist_simple_v3_dcv_paper.feather` at 5 or more synapses (1,919,871 connections), with `banc_888_annotations_cache.feather` as metadata.

## Schema

An R6 object of class `InfluenceCalculatorR`. Main fields: `W` (sparse weight matrix, W[post, pre], rows sum to 1), `n_neurons` (151,949), `index_to_id` and `id_to_index`, `meta`, `const` (24). Main method: `calculate_influence(seed_ids, silenced_neurons, const)`.

## Usage

```r
library(influencer)
calc <- readRDS("banc_influence_calculator.rds")
calc$n_neurons
```

This is an R object. Read it from R. In Python, the `rdata` or `pyreadr` packages can read plain lists and tables, but not R6 objects or sparse matrices.

## Related files

- `sensory_modality_region_influence_all_targets_silenced.parquet`, `efferent_subclass_backward_influence_silenced.parquet`: tables made with it.
- `banc_888_edgelist_simple_v3_dcv_paper.feather`: the edgelist it was built on. The file named `banc_888_edgelist_simple_v3.feather` in the BANC deposit (doi:10.7910/DVN/7WTH1N) is a different file.

## Notes

- Needs the `influencer` package to use its methods.
- The neuron count is the edgelist's node count at 5 or more synapses, not every BANC neuron.
