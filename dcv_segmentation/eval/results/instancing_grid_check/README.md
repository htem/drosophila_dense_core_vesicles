# 8 nm vs 16 nm instancing — does the evaluation grid match deployment?

Deployment instances at 16 nm (`process_res_xy: 16`); every evaluation here runs at 8 nm
(`--instance-xy-stride 1`). These two runs ask whether that matters, on the soma test sets,
with everything else held at the canonical settings.

**Both sides matched physically.** Seeding converts per grid automatically (32 nm -> 4 px at
8 nm, 2 px at 16 nm). `--min-pred-diameter-px` does NOT: it applies in whatever grid you are
on, so these runs pass `3.125` at stride 2 to mean the same 50 nm floor as `6.25` at stride 1.
Comparing strides without that correction doubles the size cut-off and makes the 16 nm
pipeline look far worse than it is.

Produced 2026-10-29, `--thresholds 0.8`, `--score-margin 0` (both sides, so the comparison is
internally consistent; it is not comparable to the main tables, which use 64).
