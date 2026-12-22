"""Summarize stratified gene-property effects across datasets."""
from __future__ import annotations
import os
import glob
import numpy as np
import pandas as pd


METHOD_ORDER = ['XFuse', 'TESLA', 'iSTAR', 'scstGCN', 'SuperST_t', 'SuperST_t_g']
LEVEL_ORDER = ['Low', 'Medium', 'High']

def load_all_csvs(input_dir: str) -> pd.DataFrame:
    paths = sorted(glob.glob(os.path.join(input_dir, '*.csv')))
    if not paths:
        raise ValueError(f'No CSV files found in {input_dir}')
    dfs = [pd.read_csv(p) for p in paths]
    return pd.concat(dfs, ignore_index=True)

def zscore(x: pd.Series) -> np.ndarray:
    x = x.astype(float)
    # A constant metric contributes zero to the standardized score for
    # measured genes. Missing observations stay missing.
    std = x.std(ddof=0)
    if std == 0 or np.isnan(std):
        return np.where(x.isna(), np.nan, 0.0)
    return ((x - x.mean()) / std).to_numpy(dtype=float)

def build_task_scores(df: pd.DataFrame) -> pd.DataFrame:
    """
    Prediction_Score = mean(z(PCC), z(SCC), z(-KLD), z(-JSD))
    Structure_Score  = mean(z(SSIM), z(PSNR))
    Z-scoring is within each dataset–method.
    """
    required_cols = {'dataset', 'method', 'Gene_Expression_Level', 'Spatial_Variability_Level'}
    missing = required_cols - set(df.columns)
    if missing:
        raise ValueError(f'Missing required columns: {missing}')
    out = df.copy()
    out['Gene_expression_level'] = pd.Categorical(out['Gene_Expression_Level'], categories=LEVEL_ORDER, ordered=True)
    out['Spatial_variability_level'] = pd.Categorical(out['Spatial_Variability_Level'], categories=LEVEL_ORDER, ordered=True)

    def per_group(g: pd.DataFrame) -> pd.DataFrame:
        g = g.copy()
        pred_parts = []
        for c in ['PCC', 'SCC']:
            if c in g.columns:
                pred_parts.append(zscore(g[c]))
        for c in ['KLD', 'JSD']:
            if c in g.columns:
                pred_parts.append(zscore(-g[c]))
        g['Prediction_Score'] = np.mean(np.vstack(pred_parts), axis=0) if pred_parts else np.nan
        struct_parts = []
        for c in ['SSIM', 'PSNR']:
            if c in g.columns:
                struct_parts.append(zscore(g[c]))
        g['Structure_Score'] = np.mean(np.vstack(struct_parts), axis=0) if struct_parts else np.nan
        return g
    return pd.concat([per_group(g) for _, g in out.groupby(['dataset', 'method'], sort=False)], ignore_index=True)

def compute_group_means(df_scores: pd.DataFrame, score_col: str) -> pd.DataFrame:
    g = df_scores.dropna(subset=[score_col]).groupby(['dataset', 'method', 'Gene_expression_level', 'Spatial_variability_level'], observed=True).agg(mean_score=(score_col, 'mean'), n_genes=(score_col, 'size')).reset_index()
    return g

def marginal_contrasts(group_means: pd.DataFrame) -> pd.DataFrame:
    """
    ΔExpression abundance = mean(score | High) - mean(score | Low), averaged across spatial variability levels
    ΔSpatial variability  = mean(score | High) - mean(score | Low), averaged across expression levels
    Each observed stratum mean has equal weight, regardless of its gene count.
    High and low margins each omit their own missing strata. A contrast stays
    undefined if either margin has no observations. n_cells_available counts
    occupied strata in the 3 by 3 table.
    """
    rows = []
    for (dataset, method), g in group_means.groupby(['dataset', 'method'], observed=True):
        pivot = g.pivot(index='Spatial_variability_level', columns='Gene_expression_level', values='mean_score')
        pivot = pivot.reindex(index=LEVEL_ORDER, columns=LEVEL_ORDER)
        gel_marg = pivot.mean(axis=0, skipna=True)
        svl_marg = pivot.mean(axis=1, skipna=True)
        d_gel = np.nan
        d_svl = np.nan
        if pd.notna(gel_marg.get('High')) and pd.notna(gel_marg.get('Low')):
            d_gel = float(gel_marg['High'] - gel_marg['Low'])
        if pd.notna(svl_marg.get('High')) and pd.notna(svl_marg.get('Low')):
            d_svl = float(svl_marg['High'] - svl_marg['Low'])
        rows.append({'dataset': dataset, 'method': method, 'Delta_gene_expression_level': d_gel, 'Delta_spatial_variability': d_svl, 'n_cells_available': int(pivot.notna().sum().sum())})
    return pd.DataFrame(rows)

def run_overall_summary(input_dir: str, out_summary_csv: str):
    df = load_all_csvs(input_dir)
    df = build_task_scores(df)
    gm_pred = compute_group_means(df, 'Prediction_Score')
    contr_pred = marginal_contrasts(gm_pred)
    contr_pred['task'] = 'Prediction'
    gm_struct = compute_group_means(df, 'Structure_Score')
    contr_struct = marginal_contrasts(gm_struct)
    contr_struct['task'] = 'Structure'
    summary = pd.concat([contr_pred, contr_struct], ignore_index=True)
    summary['method'] = pd.Categorical(summary['method'], categories=METHOD_ORDER, ordered=True)
    summary = summary.sort_values(['task', 'method', 'dataset']).reset_index(drop=True)
    os.makedirs(os.path.dirname(os.path.abspath(out_summary_csv)), exist_ok=True)
    summary.to_csv(out_summary_csv, index=False)
