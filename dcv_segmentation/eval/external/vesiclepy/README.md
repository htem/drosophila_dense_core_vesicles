# External evaluation: VesiclePy's labelled Hydra EM

Scores any DCV checkpoint on the labelled data that VesiclePy ships, using this repo's own
evaluation code (`eval/scripts/evaluate_model.py`). It is the reverse of running VesiclePy on
our fly ground truth: fly-trained models applied to another lab's EM, organism and labels.

```
cd eval
python external/vesiclepy/fetch_vesiclepy.py --out external/vesiclepy/data      # once, ~90 MB
bash   external/vesiclepy/run_vesiclepy_eval.sh <checkpoint.pt> <tag> [cpu|cuda]
```

Outputs go to `results/vesiclepy/`: `<tag>_vesiclepy_7-13_large_*` (evaluate_model's usual
files) and `<tag>_vesiclepy_shl55_rates.csv`. CPU is enough (about 8 min per checkpoint on 8 cores).
`data/` is not tracked; the fetch script rebuilds it.

## The data

[VesiclePy](https://github.com/PytorchConnectomics/VesiclePy) at commit `d5d65fa` (MIT; the
notice is in `LICENSE-VesiclePy.txt`). Adhinarta et al., *VesiclePy*, PLoS Comput Biol,
doi:10.1371/journal.pcbi.1013499. High-pressure-frozen *Hydra vulgaris*, serial-section SEM;
the files are tagged 30-8-8, i.e. 30 nm sections and 8 nm pixels. Files are md5-checked.

What is labelled, checked 2026-11-19:

| set | what ships | labels | used here |
|---|---|---|---|
| 7-13 | one volume, 80 x 1000 x 1000 voxels (2.4 x 8 x 8 um), EM + neuron mask | large-vesicle **segmentation** (`vesicle_big`) | binary ground truth, all large vesicles |
| SHL55 | 2,768 per-vesicle patches, 5 x 31 x 31 voxels (248 nm square), with the vesicle's mask | **human class labels** (`label.h5`): CV 629, DV 2,094, DVH 34, 11 unlabelled | per-class call rates |
| 11-5 | 240 patches | none | not used |

Label classes (the paper's names in brackets): **CV** clear vesicle; **DV** dense-core vesicle
(DCV); **DVH** dense-core vesicle with a halo (DCVH). So DV + DVH are the dense-core classes and
the fair target for a DCV detector; CV is the class it should leave alone. Only **large**
vesicles are labelled: the paper calls vesicles under 80 nm small (SCV, SDV) and they are not
in these labels. Labelled large vesicles in 7-13 have a median largest-section diameter of
about 220 nm (10th-90th percentile 165-300 nm), larger than most fly DCVs.

**Two defects in 7-13, so it has no class labels.**
1. `vesicle_big` is uint8 and its ids have wrapped: 211 of its 254 ids are 2-20 separate
   objects (507 26-connected objects in all). As a binary mask it is fine.
2. `7-13_lv_label.txt` (CV 169, DV 43, DVH 42) is not human labelling: its id sets equal
   `ves_cls/results/7-13/{CV,DV,DVH}`, the classifier's predict output, made on patches centred
   on the merged ids' bounding boxes.

## Settings and adaptations

7-13 uses `run_final_eval.sh`'s settings unchanged: tiled, margin 64, inner 1024, uint8
quantisation, pipeline postprocessing and pipeline GT instancing at 8 nm, inst-overlap 0.25,
min-pred-diameter 6.25 px (50 nm), score-margin 64. ROI = VesiclePy's neuron mask. Primary
threshold 0.8; 0.3-0.95 also reported. Adaptations:
- GT instances are re-derived from the binary mask by the pipeline watershed (614 objects),
  as for our painted GT, not read from VesiclePy's (wrapped) ids.
- The EM is fed as shipped: 30 nm sections (our models were trained on 40 or 45 nm; the
  3-section z context therefore spans 90 nm, not 120-135 nm) and **already CLAHE-enhanced**
  (VesiclePy does not ship raw EM).
- SHL55 has only patches: there is no room for a score margin or for instance segmentation, so
  `score_shl55_patches.py` predicts each patch alone with evaluate_model's own `load_model` and
  `predict_slice` (same settings) and calls a vesicle a DCV when >= 25% of its mask voxels
  (the inst-overlap rule) are >= threshold.

## Results, 2026-11-19 (v2 soma models, threshold 0.8)

Positive control first: the same two checkpoint files and this code reproduce the held-out
soma-test rows of `eval/README.md` exactly (FAFB voxel P/R 90.5% / 87.7%, instance 88.8% /
93.4%; BANC 66.3% / 75.5%, 68.2% / 91.0%).

7-13 volume, all labelled large vesicles (614 instances):

| model | voxel P | voxel R | instance P | instance R | predicted objects |
|---|---|---|---|---|---|
| FAFB v2 | 9.5% | 0.007% | 0% | 0% (0 / 614) | 11 |
| BANC v2 | 50% | 0.25% | 18% | 0.98% (6 / 614) | 50 |

Lowering the threshold to 0.3 does not help (FAFB 0 / 614; BANC 10 / 614). The voxel average
precision (FAFB 0.081, BANC 0.096) is close to the fraction of ROI voxels that are labelled
(0.081), the value a model with no information would get.

SHL55 patches, fraction of each human class called a DCV:

| model | CV (n = 629) | DV (n = 2,094) | DVH (n = 34) |
|---|---|---|---|
| FAFB v2 | 6.7% | 8.7% | 2.9% |
| BANC v2 | 25% | 1.4% | 21% |
| VesiclePy's own classifier (reference) | 32% | 92% | 59% |

The reference row is VesiclePy's `ves_cls` checkpoint (`model_checkpoint_balanced_multi.pth`)
calling DV or DVH on the same patches; its exact-class accuracy is 83.6% (n = 2,757), its
paper's figure. That checkpoint was trained on "all labelled cells", which probably include
SHL55, so it is not a held-out number.

Is a lone 248 nm patch a fair test? On our own held-out fly cutouts, where the models work,
each painted DCV predicted as a 5 x 31 x 31 patch is called as often as in the full cutout
(FAFB 96.4% vs 96.6%, n = 442, same call for 99.3%; BANC 94.2% vs 94.6%, n = 1,287, 98.1%).

**Neither fly model transfers to this data.** FAFB barely fires; BANC fires more on clear
vesicles than on dense-core ones. A CLAHE control on our own held-out cutouts (same model, raw
vs CLAHE-enhanced input) costs at most 6 points of instance recall (FAFB 93.0% -> 92.5%,
BANC 91.1% -> 85.5%), so the contrast enhancement does not explain it; section thickness,
organism, preparation (high-pressure freezing in Hydra; chemical fixation in FAFB and BANC) and
vesicle size (about 220 nm here) remain confounded and cannot be separated with this data.

## Cross-check with dcvdetect

dcvdetect 0.1.0 (`dcvdetect.evaluate`, `DCVModel.predict`, the same two weight files) run on
the same 7-13 volume and SHL55 patches gives identical counts at every threshold 0.3-0.95:
voxel TP / FP / FN, GT and predicted instance counts and detected instances on 7-13 (16 rows),
and called vesicles per class on SHL55 (48 rows). No differences.
