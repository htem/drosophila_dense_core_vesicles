# DNp32 dense core vesicle video (BANC)

Code and inputs to rebuild the 2-minute video of DNp32 (BANC root `720575941472733451`) used for the tweetorial:
reconstruction from the soma outward with its predicted dense core vesicles (DCVs), EM close-ups of DCVs and of a
synapse onto its top downstream partner DNge075, DNp32's connectivity cluster (C19) and the other 34 clusters, then
whole-CNS DCV maps for BANC and FAFB. Output: 3840×2160 and 1920×1080, 30 fps, 122 s, no audio.
The narration script is `render/narration.md`.

## Pipeline

Run from this folder. Steps 1–4 only need to be done once; each script skips work that is already done.

| Step | Command | Time | Writes |
|---|---|---|---|
| 1 | `python3 fetch_banc.py` | 30–90 min | `fetch/`: BANC 888 metadata, DNp32 synapses, partners, meshes (DNp32, partners, 2,779 cluster neurons), EM stacks (soma, DCV sites, synapse sites, one wide section) |
| 2 | `python3 fetch_seg_banc.py` | 10–30 min | `fetch/<stack>/lab_<z>.png`: segmentation masks (DNp32 = 1, DNge075 = 2) |
| 3 | `python3 prep3d.py` | a few min | `work/`: simplified DNp32 mesh, path distance from the soma, DCV point sets |
| 4 | `python3 prep_scene_assets.py` | ~10 min | `work/`: BANC brain-and-cord surface, merged cluster meshes |
| 5 | `cd render && python3 render.py` | hours | `DNp32_DCV_4K.mp4`, `DNp32_DCV_1080p.mp4` |

```
pip3 install -r requirements.txt
```

Steps 1–2 need a BANC CAVE token in `~/.cloudvolume/secrets/` (`cave-secret.json` or `cave.fanc-fly.com-cave-secret.json`).
The fetched and derived files (~3 GB) are not in the repository; see `.gitignore`.

### Render options

```
cd render
python3 render.py --preview          # 1080p at 3 fps, to check content (~10 min)
python3 render.py                    # full render, 4K and 1080p
python3 render.py --still 62 113     # 4K stills at chosen times (s)
python3 render.py --workers 4        # parallel workers (default: half the cores)
```

Rendering is split into 2-second segments kept in `~/dnp32_banc_render_tmp/`, so an interrupted render resumes where it
stopped. Delete that folder after changing `scenes.py`.

## Files

- `fetch_banc.py`, `fetch_seg_banc.py` – downloads (BANC public data, CAVE meshes and segmentation, BANC EM).
- `prep3d.py`, `prep_scene_assets.py` – derived meshes and point sets.
- `render/scenes.py` – the timeline (`T = dict(...)`), captions, camera and every scene (`frame(t, W, H)`);
  `render/render.py` – parallel segment rendering and ffmpeg encoding; `render/common.py` – data access.
- `render/fonts/` – DejaVu Sans (licence included).
- `fetch/sites_video.json` – the soma centre and partner used by the video. The EM close-ups are fixed in `scenes.py`:
  `SITE_A = ('dcv_3', 2210)` (DCV close-up) and `SITE_D = ('syn_DNge075_3', 2000)` (synapse).
- `fetch/sites.json`, `partners.json`, `em_source.json`, `cluster_gallery_neurons.csv` – what step 1 picked
  (kept for reference; step 1 rewrites them identically from the same inputs).

### Data (`data/`)

| File | Contents |
|---|---|
| `dnp32_banc_dcv_slim.parquet` | DNp32's rows of the BANC 888 DCV table (`banc_888_cell_dcv_v2.parquet`). 27 MB, so not in git: step 1 downloads it from the paper's Harvard Dataverse deposit (doi:10.7910/DVN/AJTJKJ, `preprint_announcement_video/`) and checks its md5 |
| `dnp32_banc_nuclei.csv` | DNp32 nucleus position (soma) |
| `banc_neuron_clusters.csv`, `cluster_names.csv` | Figure 6d connectivity clusters of DCV-rich cell types and their names |
| `cell_dcv_map_bins.csv`, `cell_dcv_map_totals.csv` | Figure 1 whole-CNS DCV map bins (BANC and FAFB) |

## Data sources

- BANC (brain and nerve cord) connectome, materialization 888: EM `precomputed://gs://seunglab_lee_fly_cns_001_alignment/aligned/v0`
  (8 × 8 × 45 nm), segmentation `graphene://https://cave.fanc-fly.com/segmentation/table/wclee_fly_cns_001`, synapses and
  metadata from the public BANC 888 release.
- BANC brain-and-cord surface: `flybrains.BANC` (the `flybrains` package).
- FAFB map bins as in Figure 1.
