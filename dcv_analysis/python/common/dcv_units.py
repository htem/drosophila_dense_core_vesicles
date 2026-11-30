#!/usr/bin/env python3
"""The one place the DCV size unit is written down. Import it; never re-derive it.

DCV size columns (`equiv_diam`, `diameter`) are in INSTANCE-SEGMENTATION pixels, not the pixels
of the EM volume a figure is drawn on. Multiplying by the EM resolution gives a circle of
plausible but wrong size, so always convert here, keyed on the dataset (and ideally the column).

Pixel sizes (settled 2026-10-16 on O2, data/derived/O4_pixel_size.md, from the producer configs and
coordinate slopes): both per-vesicle feature parquets (`equiv_diam`) are 16 nm px; FAFB's soma
feather `diameter` (skimage feret_diameter_max) is 8 nm px.

    from common.dcv_units import radius_nm
    rad_um = radius_nm(r.equiv_diam, "banc") / 1000
"""

from __future__ import annotations

#: Instance-segmentation pixel size per dataset: the unit of `equiv_diam`. BANC matches
#: `inference/configs/banc_888.yaml: process_res_xy: 16` and `O2 file extract_crops.SEG_RES_NM`;
#: if one changes, both must.
SEG_RES_NM = {"banc": 16.0, "fafb": 16.0}

#: Pixel size per (dataset, column), for when the size column is not the dataset's
#: `equiv_diam` (e.g. FAFB soma `diameter`). Add a row only with a measurement that justifies it.
TABLE_RES_NM = {
    ("fafb", "diameter"): 8.0,      # data/fafb/fafb_783_soma_dcv_detection.feather (feret_diameter_max, 8 nm px; O4)
    ("fafb", "equiv_diam"): 16.0,   # data/derived/dcv_appearance/fafb_dcv_vesicle_features.parquet (16 nm px; O4)
    ("banc", "equiv_diam"): 16.0,   # data/derived/dcv_appearance/banc_dcv_vesicle_features.parquet
}


def _res(dataset):
    """Segmentation pixel size for a dataset; raises on an unknown one."""
    try:
        return SEG_RES_NM[dataset]
    except KeyError:
        raise KeyError(
            f"dcv_units: no segmentation resolution recorded for dataset {dataset!r}. "
            f"Known: {sorted(SEG_RES_NM)}. Add it here with the measurement that justifies "
            f"it rather than guessing at the call site -- guessing at the call site is the "
            f"bug this module exists to prevent."
        ) from None


def diam_nm(equiv_diam, dataset):
    """Vesicle diameter in nm from `equiv_diam` in that dataset's segmentation pixels.

    Only correct for the dataset's `equiv_diam` coordinate table. If you are holding some
    OTHER size column -- FAFB's soma-detection `diameter`, say -- use `diam_nm_col`, which
    keys on the column as well and will not silently apply the wrong basis.
    """
    return equiv_diam * _res(dataset)


def diam_nm_col(value, dataset, column):
    """Vesicle diameter in nm, resolved from (dataset, column) via `TABLE_RES_NM`.

    Prefer this: two tables of one dataset can use different pixel sizes (FAFB does). Unknown
    pairs raise rather than fall back to the dataset default.
    """
    try:
        return value * TABLE_RES_NM[(dataset, column)]
    except KeyError:
        raise KeyError(
            f"dcv_units: no pixel size recorded for column {column!r} of dataset {dataset!r}. "
            f"Known: {sorted(TABLE_RES_NM)}. Establish it by an independent measurement of the "
            f"table's pixel size (that is how ('fafb','diameter') was fixed at 8 nm: the "
            f"coordinate slope of the feather itself, 8.000 nm/px, O2 O4 2026-10-15), then add it "
            f"here -- do NOT fall back to the dataset default."
        ) from None


def radius_nm(equiv_diam, dataset):
    """Vesicle radius in nm, for a figure circle. Takes the DATASET, never the EM resolution."""
    return diam_nm(equiv_diam, dataset) / 2.0
