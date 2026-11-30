"""The house matplotlib style, loaded from python/matplotlibrc.

matplotlib reads a `matplotlibrc` from the working directory, so while the file sat at the repo
root every script run from the root picked it up without asking. It now lives in python/, which
matplotlib does not search. Entry points that draw call `use_house_style()` once after importing
matplotlib; build_paper.sh and O2 script o2_env.sh also export MATPLOTLIBRC for scripts that do not.
"""
from __future__ import annotations

import os
import sys

RC_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "matplotlibrc")


def use_house_style() -> None:
    """Apply python/matplotlibrc to the current matplotlib session (warns if it is missing)."""
    import matplotlib
    if not os.path.isfile(RC_FILE):
        print(f"WARNING use_house_style: {RC_FILE} is missing; falling back to matplotlib's defaults, "
              "so fonts and sizes will not match the R panels.", file=sys.stderr, flush=True)
        return
    matplotlib.rc_file(RC_FILE)
