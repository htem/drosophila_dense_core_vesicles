"""A fork worker pool that refuses to start where it would deadlock.

On macOS numpy/scipy link Apple Accelerate, which is not fork-safe: once the parent has run a
multithreaded BLAS/LAPACK call (an eigensolve, an LU), forked workers block forever at 0% CPU and
the pool never returns (measured 2026-10-24: the FAFB figure-6 chain sat 52 min at 0% CPU; a
20-line reproducer hangs by default and runs with VECLIB_MAXIMUM_THREADS=1). Single-threaded
BLAS in the parent removes the hazard. The variables must be set BEFORE numpy is imported, so
this cannot fix it from inside the script; it stops with the command instead of hanging.

    from common.fork_safe import fork_pool
    with fork_pool(8) as pool: ...
"""
import multiprocessing as mp
import os
import sys

BLAS_VARS = ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")


def fork_pool(n):
    """mp.get_context("fork").Pool(n), after checking the BLAS thread settings on macOS."""
    if sys.platform == "darwin":
        bad = [v for v in BLAS_VARS if os.environ.get(v) != "1"]
        if bad:
            sys.exit("fork_pool: on macOS forked workers deadlock after a multithreaded BLAS call "
                     f"in the parent (Accelerate is not fork-safe). Unset or not 1: {', '.join(bad)}. "
                     "Re-run as:\n  " + " ".join(f"{v}=1" for v in BLAS_VARS) + " python3 "
                     + " ".join(sys.argv))
    return mp.get_context("fork").Pool(n)
