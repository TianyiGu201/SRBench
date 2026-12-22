"""Rank FOV predictions."""
from __future__ import annotations
import os
import re
import numpy as np
import pandas as pd
from .fov_status import mask_non_evaluable_fovs
from sklearn.preprocessing import MinMaxScaler

HIGHER_IS_BETTER = {'PCC', 'SCC', 'SSIM', 'PSNR'}
_RANGE_RE = re.compile('minx(?P<minx>-?\\d+(?:\\.\\d+)?)_maxx(?P<maxx>-?\\d+(?:\\.\\d+)?)_miny(?P<miny>-?\\d+(?:\\.\\d+)?)_maxy(?P<maxy>-?\\d+(?:\\.\\d+)?)')

def parse_range_from_name(path_or_name: str):
    """Extract minx/maxx/miny/maxy bounds from a filename or full path."""
    base = os.path.splitext(os.path.basename(path_or_name))[0]
    m = _RANGE_RE.search(base)
    if m is None:
        return None
    d = {k: float(v) for k, v in m.groupdict().items()}
    return (d['minx'], d['maxx'], d['miny'], d['maxy'])

def read_table_auto(path):
    return pd.read_csv(path, sep='\t' if path.endswith('.tsv') else ',')

def _rank_worst_invalid(series, ascending: bool):
    """Rank numeric values, assigning NaN and infinite values the worst ranks."""
    s = pd.to_numeric(series, errors='coerce').replace([np.inf, -np.inf], np.nan)
    r = s.rank(ascending=ascending, method='average', na_option='bottom')
    if r.notna().any():
        worst = float(r.max())
        r = r.fillna(worst)
    else:
        r = pd.Series(np.ones(len(s), dtype=float), index=s.index)
    return r

def _minmax_0_1(arr: np.ndarray):
    """Scale finite values to [0, 1]; map equal finite values to 0 and invalid values to 1."""
    x = np.asarray(arr, dtype=float)
    finite = np.isfinite(x)
    out = np.empty_like(x, dtype=float)
    out[:] = 1.0
    if not finite.any():
        return out
    xmin = x[finite].min()
    xmax = x[finite].max()
    if xmax == xmin:
        out[finite] = 0.0
        return out
    out[finite] = (x[finite] - xmin) / (xmax - xmin)
    return out

def prepare_rank_par_norm_fovsize_level(fov_dirs: dict, out_csv_path: str, metrics=('SCC', 'PCC', 'KLD', 'JSD'), out_metric_name='PARnorm'):
    """Calculate gene-level PAR and PARnorm within each FOV size.

    Pool gene rows over regions, rank each metric, average metric ranks to PAR,
    then min-max normalize PAR. Retain region coordinates in the combined CSV.
    Whole-FOV failures are masked after ranking.
    """
    higher_better_for_rank = {'SCC', 'PCC'}
    all_sizes_rows = []
    for fov_size, in_dir in fov_dirs.items():
        rows_size = []
        for fn in os.listdir(in_dir):
            if not fn.endswith(('.csv', '.tsv')):
                continue
            in_path = os.path.join(in_dir, fn)
            r = parse_range_from_name(in_path)
            if r is None:
                continue
            minx, maxx, miny, maxy = r
            df = read_table_auto(in_path).copy()
            base = os.path.splitext(os.path.basename(fn))[0]
            df['FOV_size'] = fov_size
            df['FOV_region'] = base
            df['minx'], df['maxx'], df['miny'], df['maxy'] = (minx, maxx, miny, maxy)
            for m in metrics:
                if m not in df.columns:
                    df[m] = np.nan
            rows_size.append(df)
        if not rows_size:
            continue
        df_size = pd.concat(rows_size, ignore_index=True)
        rank_cols = []
        for m in metrics:
            asc = m not in higher_better_for_rank
            col_rank = f'{m}_rank'
            df_size[col_rank] = _rank_worst_invalid(df_size[m], ascending=asc)
            rank_cols.append(col_rank)
        df_size['PAR'] = df_size[rank_cols].mean(axis=1)
        df_size[out_metric_name] = _minmax_0_1(df_size['PAR'].to_numpy())
        all_sizes_rows.append(df_size)
    if not all_sizes_rows:
        raise ValueError('No valid FOV data found. Check fov_dirs paths and filename range pattern.')
    df_all = mask_non_evaluable_fovs(pd.concat(all_sizes_rows, ignore_index=True))
    os.makedirs(os.path.dirname(out_csv_path) or '.', exist_ok=True)
    df_all.to_csv(out_csv_path, index=False)
    return df_all


def preprocess_PARnorm(csv_path, write_back=False):
    """Rank gene-region observations across all FOV sizes in one table.

    PARnorm compares observations within each size. PARnorm_all_fov pools
    sizes before ranking, so each observed row contributes to the ranking.
    Lower composite ranks indicate better performance. A region with no
    finite accuracy measurement for any gene receives a blank score.
    """
    df = pd.read_csv(csv_path)
    if 'PARnorm_all_fov' in df.columns:
        return (mask_non_evaluable_fovs(df), 'PARnorm_all_fov')
    rep = df.shape[0]
    df['SCC_rank'] = df['SCC'].rank(ascending=False)
    df['PCC_rank'] = df['PCC'].rank(ascending=False)
    df['KLD_rank'] = df['KLD'].rank()
    df['JSD_rank'] = df['JSD'].rank()
    ranks_df = df[['SCC_rank', 'PCC_rank', 'KLD_rank', 'JSD_rank']].fillna(rep)
    df['PAR_all_fov'] = np.average(ranks_df.values, axis=1)
    scaler = MinMaxScaler()
    df['PARnorm_all_fov'] = scaler.fit_transform(df[['PAR_all_fov']])
    df = mask_non_evaluable_fovs(df)
    if write_back:
        df.to_csv(csv_path, index=False)
    return (df, 'PARnorm_all_fov')
