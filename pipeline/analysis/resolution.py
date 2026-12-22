"""Aggregate gene metrics by sampling scheme and parameter value.

The proportional, dense and fixed_spotDistance schemes use spotSize files.
The fixed_spotSize scheme uses spotDistance files. The TESLA analysis expects
only fixed_spotSize. These labels come from the input paths, so verify the
actual sampling geometry separately before interpreting a trend.
"""
from __future__ import annotations
from pathlib import Path
import re
import numpy as np
import pandas as pd

def process_data(fs, output_dir, method, dataset):
    dfs = []
    for myfile in fs:
        p = Path(myfile)
        repeat, simulation = p.parent.parent.name, p.parent.name
        parameter = 'spotDistance' if simulation == 'fixed_spotSize' else 'spotSize'
        match = re.fullmatch(parameter + r'_(\d+)\.csv', p.name)
        if not match:
            raise ValueError(f'Expected {parameter}_<value>.csv in {p.parent}, got {p.name}')
        df = pd.read_csv(p, dtype={'gene': str})
        if df.empty:
            raise ValueError(f'No gene measurements in {p}')
        dfs.append(df.assign(method=method, dataset=dataset, repeat=repeat,
                              simulation=simulation, resolution=int(match[1])))
    res = pd.concat(dfs, ignore_index=True)
    res_mean, res_rank = aggregate_resolution(res)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / 'res_all.csv', index=False)
    res_mean.to_csv(out / 'res_mean.csv', index=False)
    res_rank.to_csv(out / 'res_rank.csv', index=False)
    return res_rank


def aggregate_resolution(res):
    """Calculate per-gene means and within-scheme ranks for one method and dataset."""
    keys = ['method', 'dataset', 'gene', 'simulation', 'resolution']
    if res.empty or len(res[['method', 'dataset']].drop_duplicates()) != 1:
        raise ValueError('Expected measurements for a single method and dataset')
    method = res['method'].iloc[0]
    if res[keys + ['repeat']].isna().any().any():
        raise ValueError('Incomplete resolution measurement keys')
    genes = res['gene'].astype(str)
    if genes.str.strip().eq('').any() or genes.str.startswith(("b'", 'b"')).any():
        raise ValueError('Expected plain-text gene identifiers')
    if res.duplicated(keys + ['repeat']).any():
        raise ValueError('Expected one measurement per gene, configuration and run')
    metric_cols = ['PCC', 'SCC', 'JSD', 'KLD', 'SSIM', 'PSNR']
    groups = res.groupby(keys, sort=True, observed=True)
    res_mean = groups[metric_cols].mean()
    res_mean['repeat'] = groups['repeat'].agg(lambda x: ','.join(sorted(map(str, x))))
    res_mean['gt_counts'] = groups['gt_counts'].first()
    # Missing scores can differ by metric. Each _n column records the
    # non-missing run count for that metric, gene and sampling condition.
    res_mean = res_mean.join(groups[metric_cols].count().add_suffix('_n')).reset_index()
    if method == 'TESLA':
        simulations = ['fixed_spotSize']
    else:
        simulations = ['proportional', 'dense', 'fixed_spotSize', 'fixed_spotDistance']
    if set(res_mean['simulation']) != set(simulations):
        raise ValueError(f'Expected these simulation schemes for {method}: {simulations}')
    res_rank_list = []
    for sim in simulations:
        df = res_mean[res_mean['simulation'] == sim].copy()
        df['SCC_rank'] = df['SCC'].rank(ascending=False, method='average', na_option='bottom')
        df['PCC_rank'] = df['PCC'].rank(ascending=False, method='average', na_option='bottom')
        df['KLD_rank'] = df['KLD'].rank(method='average', na_option='bottom')
        df['JSD_rank'] = df['JSD'].rank(method='average', na_option='bottom')
        df['SSIM_rank'] = df['SSIM'].rank(ascending=False, method='average', na_option='bottom')
        df['PSNR_rank'] = df['PSNR'].rank(ascending=False, method='average', na_option='bottom')
        rank_cols_acc = ['SCC_rank', 'PCC_rank', 'KLD_rank', 'JSD_rank']
        rank_cols_img = ['SSIM_rank', 'PSNR_rank']
        for suffix, cols in [('', rank_cols_acc), ('_img', rank_cols_img)]:
            par = df[cols].mean(axis=1)
            span = par.max() - par.min()
            df['PAR' + suffix] = par
            df['PARnorm' + suffix] = (par - par.min()) / span if span else 0.0
        res_rank_list.append(df)
    res_rank = pd.concat(res_rank_list, ignore_index=True)
    return res_mean, res_rank
