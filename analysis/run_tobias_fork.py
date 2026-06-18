#!/usr/bin/env python
"""Run TOBIAS with fork multiprocessing on macOS.

The conda TOBIAS environment uses Python 3.12, where macOS defaults to the
spawn multiprocessing method. TOBIAS 0.17.3 can fail there because its logger is
not pickleable. Setting fork before TOBIAS imports keeps the normal CLI behavior
while avoiding that pickling path.
"""

from __future__ import annotations

import multiprocessing as mp
import os


def patch_logomaker_counts_conversion() -> None:
    """Make logomaker compatible with newer pandas dtype assignment rules."""
    try:
        import numpy as np
        import logomaker.src.matrix as matrix
    except Exception:
        return

    def counts_to_probability(counts_df, pseudocount=1.0):
        counts_df = matrix.validate_matrix(counts_df).astype(float)
        matrix.check(pseudocount >= 0, "pseudocount must be >= 0.")
        vals = counts_df.values + pseudocount
        prob_df = counts_df.copy()
        prob_df.iloc[:, :] = vals / vals.sum(axis=1)[:, np.newaxis]
        prob_df = matrix._normalize_matrix(prob_df)
        return matrix.validate_matrix(prob_df, matrix_type="probability")

    matrix._counts_mat_to_probability_mat = counts_to_probability


def patch_pandas_legacy_series_getitem() -> None:
    """Restore legacy integer positional fallback expected by TOBIAS 0.17.3."""
    try:
        import pandas as pd
    except Exception:
        return

    original_getitem = pd.Series.__getitem__

    def legacy_getitem(self, key):
        try:
            return original_getitem(self, key)
        except KeyError:
            if isinstance(key, int) and key not in self.index:
                return self.iloc[key]
            raise

    pd.Series.__getitem__ = legacy_getitem


def main() -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
    os.environ.setdefault("XDG_CACHE_HOME", "/tmp")

    try:
        mp.set_start_method("fork")
    except RuntimeError:
        pass

    patch_logomaker_counts_conversion()
    patch_pandas_legacy_series_getitem()

    from tobias.TOBIAS import main as tobias_main

    tobias_main()


if __name__ == "__main__":
    main()
