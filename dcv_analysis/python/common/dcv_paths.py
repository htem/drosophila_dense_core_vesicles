"""Per-machine paths for the python side, mirroring dcv_path() in R/startup.

    from common.dcv_paths import REPO, dcv_path
    allen = dcv_path("allen_root")          # $DCV_ALLEN_ROOT, else data/private/paths.csv, else error

Resolution order for a key: environment variable DCV_<KEY>, then data/private/paths.csv
(gitignored; settings/paths.example.csv lists every key), then `default` if given. A missing key
with no default is an error naming all three places, never a silent guess.
"""
import csv
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_CFG = os.path.join(REPO, "data", "private", "paths.csv")


def dcv_path(key: str, default: str | None = None) -> str:
    env = os.environ.get("DCV_" + key.upper(), "")
    if env:
        return env
    if os.path.exists(_CFG):
        with open(_CFG, newline="") as fh:
            for row in csv.DictReader(fh):
                if (row.get("key") or "").strip() == key:
                    return (row.get("path") or "").strip()   # paths.csv may carry CRLF
    if default is not None:
        return default
    sys.exit(f"dcv_path: no path for {key!r}. Set $DCV_{key.upper()} or add a row to {_CFG} "
             f"(see settings/paths.example.csv).")


def repo_file(*parts: str) -> str:
    """A path inside this repository, independent of the working directory."""
    return os.path.join(REPO, *parts)
