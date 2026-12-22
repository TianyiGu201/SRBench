"""Compare HVG and non-HVG prediction and structural metrics."""
from __future__ import annotations
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu


def compare_groups(df, metric):
    """Compare HVG and non-HVG scores with a two-sided Mann-Whitney U test.

    Drop missing scores separately in each group and reject infinities.
    Return both groups, U and the unadjusted p-value. If either group is
    empty, keep the group counts available and return NaN for both statistics.
    """
    def values(label):
        series = pd.to_numeric(df.loc[df.hvg_status == label, metric], errors='raise').dropna()
        if not np.isfinite(series).all():
            raise ValueError(f'Non-finite {metric} values')
        return series

    a, b = values('HVG'), values('non-HVG')
    if a.empty or b.empty:
        return a, b, np.nan, np.nan
    u, p = mannwhitneyu(a, b, alternative='two-sided')
    return a, b, u, p
