"""Compare HVG and non-HVG prediction and structural metrics."""
from __future__ import annotations
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu


def compare_groups(df, metric):
    """Compare finite HVG and non-HVG scores for a metric."""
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
