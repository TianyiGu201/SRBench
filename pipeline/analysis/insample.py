"""Aggregate repeated in-sample metrics, calculate robustness and rank methods."""
from __future__ import annotations
import os
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from glob import glob

DEFAULT_METHODS = ['XFuse', 'TESLA', 'iSTAR', 'scstGCN', 'SuperST_t', 'SuperST_t_g']
METRICS = ['PCC', 'SCC', 'KLD', 'JSD', 'SSIM', 'PSNR']
LOWER_BETTER = {'JSD', 'KLD'}
HIGHER_BETTER = set(METRICS) - LOWER_BETTER
ASCENDING = {'PCC': False, 'SCC': False, 'KLD': True, 'JSD': True, 'SSIM': False, 'PSNR': False}

def minmax_norm_series(x: pd.Series) -> pd.Series:
    x = x.astype(float)
    mn, mx = (x.min(), x.max())
    if pd.isna(mn) or pd.isna(mx) or mx == mn:
        return x.where(x.isna(), 0.0)
    return (x - mn) / (mx - mn)

def get_rep_file_path(base_dir: Path, method: str, dataset: str, rep: str) -> Path:
    base_dir = Path(base_dir)
    if dataset.startswith('Xe'):
        return base_dir / method / dataset / 'raw_resolution' / rep / 'fixed_spotSize' / 'spotDistance_100.csv'
    elif dataset.startswith('ViHD'):
        return base_dir / method / dataset / 'raw_resolution' / rep / 'fixed_spotSize' / 'spotDistance_96.csv'
    elif dataset.lower().startswith('cos'):
        return base_dir / method / dataset / f'{rep}.csv'
    else:
        raise ValueError(f"Unknown dataset prefix for dataset='{dataset}'. Expected it to start with Xe / ViHD / Cos.")

def compute_rep_robustness_overall_sd(long_df: pd.DataFrame, metrics, pa_metrics=('PCC', 'SCC', 'KLD', 'JSD'), sa_metrics=('SSIM', 'PSNR')):
    """Calculate robustness from normalized gene-by-run metrics.

    For each metric, min-max normalize across all gene/run observations, average
    over genes within each run, then calculate the population SD of the run means.
    PArobustness and SArobustness are one minus the mean SD for their metric sets.
    """
    df = long_df.copy()
    metric_sd_over_reps = {}
    for m in metrics:
        norm_col = f'{m}__norm'
        df[norm_col] = minmax_norm_series(df[m])
        rep_means = df.groupby('rep')[norm_col].mean()
        sd_over_reps = float(rep_means.std(ddof=0)) if rep_means.count() >= 2 else np.nan
        metric_sd_over_reps[m] = sd_over_reps

    def safe_mean(metric_list):
        vals = [metric_sd_over_reps[m] for m in metric_list if m in metric_sd_over_reps]
        if len(vals) == 0:
            return np.nan
        return float(np.mean(vals))
    pa_sd_mean = safe_mean(pa_metrics)
    sa_sd_mean = safe_mean(sa_metrics)
    PArobustness = 1 - pa_sd_mean if not np.isnan(pa_sd_mean) else np.nan
    SArobustness = 1 - sa_sd_mean if not np.isnan(sa_sd_mean) else np.nan
    return (PArobustness, SArobustness, metric_sd_over_reps)

def merge_by_method_datasets_and_compute_robustness(base_dir, out_dir, method_datasets: dict, reps=('rep1', 'rep2', 'rep3'), metrics=('PCC', 'SCC', 'KLD', 'JSD', 'SSIM', 'PSNR'), pa_metrics=('PCC', 'SCC', 'KLD', 'JSD'), sa_metrics=('SSIM', 'PSNR'), save_metric_sd_over_reps=True):
    """Write one gene-level summary table per dataset and method output.

    Each requested run must have a file. Each gene can occur at most once
    per run. Metric means use available values for that gene. Robustness is
    calculated across runs before aggregation and repeated on every gene row.
    """
    base_dir = Path(base_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    required_cols = ['gene'] + list(metrics)
    all_saved = []
    for method, datasets in method_datasets.items():
        for dataset in datasets:
            rep_dfs = []
            for rep in reps:
                fpath = get_rep_file_path(base_dir, method, dataset, rep)
                if not fpath.exists():
                    raise FileNotFoundError(f'Missing file for method={method}, dataset={dataset}, rep={rep}\nExpected: {fpath}')
                df = pd.read_csv(fpath, dtype={'gene': str}, keep_default_na=False, na_values=[''])
                missing = [c for c in required_cols if c not in df.columns]
                if missing:
                    raise ValueError(f'File {fpath} missing columns: {missing}\nColumns found: {list(df.columns)}')
                use_cols = ['gene']
                if 'gt_counts' in df.columns:
                    use_cols.append('gt_counts')
                use_cols += list(metrics)
                df_use = df[use_cols].copy()
                df_use['rep'] = rep
                rep_dfs.append(df_use)
            long_df = pd.concat(rep_dfs, ignore_index=True)
            if long_df['gene'].isna().any() or long_df.duplicated(['gene', 'rep']).any():
                raise ValueError(f'Expected one row per gene and run for {method} on {dataset}')
            PArobustness, SArobustness, metric_sd_over_reps = compute_rep_robustness_overall_sd(long_df=long_df, metrics=metrics, pa_metrics=pa_metrics, sa_metrics=sa_metrics)
            agg_dict = {m: 'mean' for m in metrics}
            if 'gt_counts' in long_df.columns:
                agg_dict['gt_counts'] = 'mean'
            gene_mean = long_df.groupby('gene', as_index=False).agg(agg_dict)
            gene_mean['dataset'] = dataset
            gene_mean['method'] = method
            gene_mean['PArobustness'] = PArobustness
            gene_mean['SArobustness'] = SArobustness
            if save_metric_sd_over_reps:
                for m, sd_val in metric_sd_over_reps.items():
                    gene_mean[f'{m}_repSD'] = sd_val
            out_path = out_dir / f'{dataset}_{method}.csv'
            gene_mean.to_csv(out_path, index=False)
            all_saved.append(out_path)
            print(f'[Saved] {out_path}')
    return all_saved

def find_csvs_for_dataset(input_dir: str, dataset_name: str, methods=None):
    """Find files named <dataset>_<method>.csv in the input directory."""
    if methods is None:
        methods = DEFAULT_METHODS
    found = {}
    for m in methods:
        pattern = os.path.join(input_dir, f'{dataset_name}_{m}.csv')
        hits = glob(pattern)
        if hits:
            found[m] = sorted(hits)[0]
    missing = [m for m in methods if m not in found]
    return (found, missing)

def load_and_merge_dataset(input_dir: str, dataset_name: str, methods=None, gene_col='gene'):
    """Merge method tables and infer dataset/method identifiers from filenames."""
    if methods is None:
        methods = DEFAULT_METHODS
    found, missing = find_csvs_for_dataset(input_dir, dataset_name, methods=methods)
    if missing:
        raise FileNotFoundError(f'[{dataset_name}] Missing method files: {missing}\nExpected filename format: {dataset_name}_<method>.csv\nCheck directory: {input_dir}')
    dfs = []
    for m in methods:
        f = found[m]
        df = pd.read_csv(f, dtype={gene_col: str}, keep_default_na=False, na_values=[''])
        if gene_col not in df or df.empty or df[gene_col].isna().any() or df[gene_col].duplicated().any():
            raise ValueError(f'Expected one row per gene in {f}')
        df['dataset'] = dataset_name
        df['method'] = m
        for c in METRICS + ['PArobustness', 'SArobustness']:
            if c in df.columns:
                df[c] = pd.to_numeric(df[c], errors='coerce')
        dfs.append(df)
    out = pd.concat(dfs, ignore_index=True)
    return out

# This order reproduces the archived in-sample ranking table. Display order is independent.
REFERENCE_TIE_ORDER = ('iSTAR', 'scstGCN', 'TESLA', 'XFuse', 'SuperST_t', 'SuperST_t_g')
RANK_COLUMNS = ['PArank', 'SArank', 'PA_rank_mean', 'SA_rank_mean', 'PA_tied', 'SA_tied',
                'tie_policy', 'n_genes'] + [f'rank_{m}' for m in METRICS] + [f'n_{m}' for m in METRICS]


def _method_ranks(values, methods, order):
    """Rank defined scores only. An absent order keeps ties at their average rank."""
    if order is None:
        return values.rank(method='average')
    priority = methods.map({name: i for i, name in enumerate(order)})
    if priority.isna().any() or len(set(order)) != len(order):
        raise ValueError('Tie order must list each method once. Use average ties for other methods.')
    return values.loc[priority.sort_values().index].rank(method='first').reindex(values.index)


def merge_and_rank_strict(df: pd.DataFrame, gene_col='gene', method_order=None, require_n_methods=6,
                          *, ties='reference'):
    """Rank pooled gene scores within datasets, then combine method ranks.

    method_order is an explicit tie order for callers of the original Python API.
    Passing ties='average' retains tied methods at the same rank.
    """
    if ties not in ('reference', 'average') or (ties == 'average' and method_order is not None):
        raise ValueError('Choose reference ties, average ties or one explicit method order')
    order = None if ties == 'average' else (REFERENCE_TIE_ORDER if method_order is None else tuple(method_order))
    keys = ['dataset', 'method', gene_col]
    missing = set(keys + METRICS) - set(df.columns)
    if missing:
        raise ValueError(f'Missing columns: {sorted(missing)}')
    if df.empty or df[keys].isna().any().any():
        raise ValueError('Expected nonempty data with dataset, method and gene identifiers')
    work = df[keys + METRICS].copy()
    # Infinite PSNR denotes a perfect match. Keep it in the ordering.
    if np.isinf(work[[m for m in METRICS if m != 'PSNR']].to_numpy(dtype=float)).any() or (work.PSNR == -np.inf).any():
        raise ValueError('Only positive infinite PSNR is supported')
    gene_level = work.groupby(keys, as_index=False, observed=True)[METRICS].mean()
    method_rows = []
    for ds, sub in gene_level.groupby('dataset', sort=False, observed=True):
        n = sub.method.nunique()
        if require_n_methods is not None and n != require_n_methods:
            raise ValueError(f'[{ds}] observed {n} methods, expected {require_n_methods}')
        groups = sub.groupby('method', observed=True)
        if sub[gene_col].nunique() != groups.size().min():
            warnings.warn(f'[{ds}] Gene sets differ across methods. Review identifiers and coverage before comparing ranks.', stacklevel=2)
        scores = groups.size().rename('n_genes').reset_index()
        scores['dataset'] = ds
        scores['tie_policy'] = ties if method_order is None else 'explicit'
        for metric in METRICS:
            # Tied gene-level observations always share an average rank.
            # The chosen tie policy acts on method ranks and composite ranks.
            pooled = sub[metric].rank(ascending=ASCENDING[metric], method='average')
            by_method = pooled.groupby(sub.method, observed=True)
            scores[f'n_{metric}'] = scores.method.map(by_method.count())
            means = scores.method.map(by_method.mean()).astype(float)
            scores[f'rank_{metric}'] = _method_ranks(means, scores.method, order)
        for task, metrics in [('PA', ('PCC', 'SCC', 'JSD', 'KLD')), ('SA', ('SSIM', 'PSNR'))]:
            mean = scores[[f'rank_{m}' for m in metrics]].mean(axis=1, skipna=False)
            scores[f'{task}_rank_mean'] = mean
            scores[f'{task}_tied'] = mean.notna() & mean.duplicated(keep=False)
            scores[f'{task}rank'] = _method_ranks(mean, scores.method, order)
        method_rows.append(scores)
    ranks = pd.concat(method_rows, ignore_index=True)
    return df.drop(columns=RANK_COLUMNS, errors='ignore').merge(
        ranks, on=['dataset', 'method'], how='left', validate='many_to_one')

def build_rank_table(input_dir: str, dataset_names, methods=None, gene_col='gene', require_n_methods=6, *, ties='reference'):
    if methods is None:
        methods = DEFAULT_METHODS
    if isinstance(dataset_names, str):
        dataset_names = [dataset_names]
    dfs = []
    for ds in dataset_names:
        d = load_and_merge_dataset(input_dir, ds, methods=methods, gene_col=gene_col)
        dfs.append(d)
    df_all = pd.concat(dfs, ignore_index=True)
    df_all = merge_and_rank_strict(df_all, gene_col=gene_col, ties=ties, require_n_methods=require_n_methods)
    return df_all
