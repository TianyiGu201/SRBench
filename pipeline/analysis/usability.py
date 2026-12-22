"""Normalize usability observations."""
from __future__ import annotations
import numpy as np
import pandas as pd


BIN_METRICS = {'Installation', 'Input', 'Purpose/Usage', 'Output', 'Peer review', 'Scale'}
TRI_METRICS = {'Analysis', 'Reliability', 'Parameters'}
CONT_METRICS = {'Activity', 'Response', 'PArobustness', 'SArobustness'}

def _read_usability_table(path: str) -> pd.DataFrame:
    """
    Robust reader for:
      - comma/tab separated CSV
      - whitespace-separated table (ragged)
    Assumes first column is method/algorithm name.
    Keeps missing as NaN.
    """
    try:
        df = pd.read_csv(path, index_col=0)
        if df.shape[1] >= 3:
            return df
    except Exception:
        pass
    df = pd.read_csv(path, sep=None, engine='python', index_col=0)
    return df

def _score_response_closeness(x: pd.Series, target: float=30.0) -> pd.Series:
    """
    Response: closer to 30 is better -> score in [0,1].
    score = 1 - |x-target| / max(|x-target|)
    If all finite values equal to target -> score=1 for finite.
    """
    x = pd.to_numeric(x, errors='coerce')
    dev = (x - target).abs()
    if not np.isfinite(dev.values).any():
        return pd.Series(np.nan, index=x.index)
    max_dev = np.nanmax(dev.values)
    if np.isclose(max_dev, 0):
        return pd.Series(np.where(np.isfinite(x.values), 1.0, np.nan), index=x.index)
    s = 1.0 - dev / max_dev
    return s.clip(0, 1)

def _minmax01(x: pd.Series) -> pd.Series:
    """Scale a continuous metric relative to the methods in this table.

    A constant column has no range to normalize and yields missing scores.
    Adding methods can change both endpoints and the scores of other methods.
    """
    x = pd.to_numeric(x, errors='coerce')
    if not np.isfinite(x.values).any():
        return pd.Series(np.nan, index=x.index)
    vmin, vmax = (np.nanmin(x.values), np.nanmax(x.values))
    if np.isclose(vmin, vmax):
        return pd.Series(np.nan, index=x.index)
    return (x - vmin) / (vmax - vmin)

def compute_normalized_scores(df: pd.DataFrame) -> pd.DataFrame:
    """
    Returns a 0..1 normalized score table (same shape), with rules:
      - Binary metrics: 0->0, 1->1 (NaN preserved)
      - Ternary metrics: 0->0, 0.5->0.5, 1->1 (NaN preserved)
      - Continuous:
          * Activity, PArobustness, SArobustness: min-max across methods
          * Response: closeness-to-30 score in [0,1] (no min-max after)
    """
    out = pd.DataFrame(index=df.index)
    for col in df.columns:
        if col in BIN_METRICS:
            x = pd.to_numeric(df[col], errors='coerce')
            out[col] = x.where(x.isna(), x.clip(0, 1))
        elif col in TRI_METRICS:
            x = pd.to_numeric(df[col], errors='coerce')
            out[col] = x.where(x.isna(), x.clip(0, 1))
        elif col == 'Response':
            out[col] = _score_response_closeness(df[col], target=30.0)
        elif col in {'Activity', 'PArobustness', 'SArobustness'}:
            out[col] = _minmax01(df[col])
        else:
            out[col] = _minmax01(df[col])
    return out
