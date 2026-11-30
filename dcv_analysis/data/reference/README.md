# `data/reference/`

Curated inputs: tables written or chosen by hand from the literature and from annotation, which the analyses
read but no script in this repository produces. Each has a row in `data/PROVENANCE.tsv`.

| file | contents | source |
|---|---|---|
| `np_gene_panel.csv` | neuropeptide genes and their alternate spellings | curated from FlyBase and the neuropeptide literature |
| `peptide_gene_panels.csv` | genes of the DCV machinery by tier and step (the single definition of each gene panel) | curated |
| `peptide_receptor_pairs.csv` | peptide to receptor pairs, with confidence, evidence and citation | curated from the literature (one citation per pair) |
| `control_gene_sets.csv` | non-peptide control genes in families | curated |
| `allen_nsc_markers.csv` | marker genes used to name neurosecretory cell clusters in the Allen et al. (2026) atlas | curated from the literature |
| `ito_lee_hemilineage_choices.csv` | Ito/Lee to Hartenstein hemilineage name choices | hand matching of the two nomenclatures |
| `sensory_body_region.csv` | body region for each sensory neuron body part | hand annotation |
| `al_modulator_classes.csv` | antennal-lobe modulator cell types and their classes | hand curation (the `source` column says how each was chosen) |
| `np_negative_types.csv` | cell types shown not to express neuropeptides | literature (sources column) |
| `sifar_known_types.csv` | central-brain cell types with measured SIFamide-receptor expression | hand curation from split-GAL4 and single-cell studies |
| `literature/marin2026_table1_serial_homology.csv` | Table 1 of Marin et al. (2026), transcribed by hand | the paper |
| `go/README` | how to fetch the Gene Ontology files the GO rank test reads | geneontology.org |

## Third-party files that are fetched, not shipped

These are read by the code but are other people's data, so they are gitignored. `data/sources/data_sources.csv` has a
row for each.

- `data/external/Neuropeptide_meta.xlsx`: the FlyBase neuropeptide table (Symbol, Name, CG id, receptors,
  family), read by `R/startup/np_symbols.R`. Export it from FlyBase (gene group "Neuropeptides").
- `data/reference/go/fb.gaf.gz`, `data/reference/go/go-basic.obo`: Gene Ontology files; see `go/README`.
- `data/fafb/column_assignment.csv.gz`: the FlyWire Codex visual-column assignment (Matsliah et al.), read by
  `R/figures/panels_ol_column_dcv.R` and `R/text/numbers.R`. Download it from codex.flywire.ai (FAFB v783 downloads).
- `data/DCV_descript.xlsx` and `data/external/meet_galleries/*.pdf`: collaborators' hand annotations and
  light-microscopy galleries, to be deposited with the data (see `data/sources/data_sources.csv`).
