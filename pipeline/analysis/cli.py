"""Command-line entry points for SRBench analyses.

Run `python -m pipeline.analysis.cli TASK --help` from the repository root.

Use insample to merge per-run tables or export-source to extract existing
workbook means. Both routes provide gene-level tables for rank-insample.
The hvg, strata and gene-effects tasks use annotated tables. The fov,
adjacent and resolution tasks expect separate region, section or sampling
condition inputs. See README.md for the layouts and output filenames.
"""
from __future__ import annotations
import argparse
import importlib
import json
import re
from pathlib import Path

METRICS = ['PCC', 'SCC', 'JSD', 'KLD', 'SSIM', 'PSNR']
METHODS = ['XFuse', 'TESLA', 'iSTAR', 'scstGCN', 'SuperST_t', 'SuperST_t_g']


def load(name):
    return importlib.import_module('pipeline.analysis.' + name)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='task', required=True)
    q = sub.add_parser('export-source', help='Export existing replicate-averaged workbook rows to analysis CSVs')
    q.add_argument('--workbook', type=Path, required=True)
    q.add_argument('--output-dir', type=Path, required=True)
    q.add_argument('--pipeline-gene-ids', action='store_true', help='Apply the documented CosMx slash-to-underscore filename mapping and record it')
    q = sub.add_parser('insample', help='Aggregate three runs and compute registered robustness')
    q.add_argument('--metric-root', type=Path, required=True)
    q.add_argument('--config', type=Path, required=True, help='JSON: method_datasets mapping')
    q.add_argument('--output-dir', type=Path, required=True)
    q = sub.add_parser('rank-insample', help='Rank methods within each dataset')
    q.add_argument('--input-dir', type=Path, required=True)
    q.add_argument('--datasets', nargs='+', required=True)
    q.add_argument('--output-dir', type=Path, required=True)
    q.add_argument('--ties', choices=['reference', 'average'], default='reference',
                   help='Resolve equal scores by the reference table order or give them average ranks')
    q = sub.add_parser('hvg', help='HVG/non-HVG counts and two-sided Mann–Whitney U-test results')
    q.add_argument('--input-dir', type=Path, required=True)
    q.add_argument('--dataset', required=True)
    q.add_argument('--methods', nargs='+', default=METHODS)
    q.add_argument('--output-dir', type=Path, required=True)
    q = sub.add_parser('strata', help='Expression-by-Moran-I means and gene counts')
    q.add_argument('--input-dir', type=Path, required=True)
    q.add_argument('--dataset', required=True)
    q.add_argument('--methods', nargs='+', default=METHODS)
    q.add_argument('--output-dir', type=Path, required=True)
    q = sub.add_parser('gene-effects', help='Standardized high-minus-low contrasts')
    q.add_argument('--input-dir', type=Path, required=True)
    q.add_argument('--output-dir', type=Path, required=True)
    q = sub.add_parser('top-genes', help='In-sample top-gene selection without requiring resolution inputs')
    q.add_argument('--input-dir', type=Path, required=True)
    q.add_argument('--output-dir', type=Path, required=True)
    q = sub.add_parser('fov', help='Rank fields of view within and across sizes')
    q.add_argument('--config', type=Path, required=True, help='JSON with fov_dirs by size')
    q.add_argument('--output-dir', type=Path, required=True)
    q = sub.add_parser('adjacent', help='Gene-paired within-slide/cross-slide Wilcoxon tests')
    q.add_argument('--input-dir', type=Path, required=True)
    q.add_argument('--methods', nargs='+', required=True)
    q.add_argument('--output-dir', type=Path, required=True)
    q = sub.add_parser('resolution', help='Replicate means and resolution ranks')
    q.add_argument('--input-dir', type=Path, required=True, help='rep*/scheme/parameter_value.csv')
    q.add_argument('--method', required=True, choices=METHODS)
    q.add_argument('--dataset', required=True)
    q.add_argument('--output-dir', type=Path, required=True)
    q = sub.add_parser('usability', help='Normalize usability observations')
    q.add_argument('--input', type=Path, required=True)
    q.add_argument('--output-dir', type=Path, required=True)
    args = p.parse_args(argv)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    if args.task == 'export-source':
        load('source_tables').export_workbook(args.workbook, out, pipeline_gene_ids=args.pipeline_gene_ids)
        return
    import numpy as np
    import pandas as pd
    if args.task == 'insample':
        config = json.loads(args.config.read_text(encoding='utf-8'))
        load('insample').merge_by_method_datasets_and_compute_robustness(
            str(args.metric_root), str(out), config['method_datasets'])
    elif args.task == 'rank-insample':
        module = load('insample')
        df = module.build_rank_table(str(args.input_dir), args.datasets, methods=METHODS, ties=args.ties)
        df.to_csv(out / 'insample_gene_metrics_and_ranks.csv', index=False, float_format='%.17g')
        df[['dataset', 'method'] + module.RANK_COLUMNS].drop_duplicates().to_csv(out / 'method_ranks.csv', index=False)
    elif args.task in {'hvg', 'strata'}:
        rows = []
        levels = ['Low', 'Medium', 'High']
        for method in args.methods:
            path = args.input_dir / f'{args.dataset}_{method}_classified.csv'
            df = pd.read_csv(path)
            if df['gene'].duplicated().any():
                raise ValueError(f'Duplicate gene identifiers: {path}')
            if args.task == 'hvg':
                for metric in METRICS:
                    a, b, statistic, pv = load('hvg').compare_groups(df, metric)
                    rows.append(dict(dataset=args.dataset, method=method, metric=metric,
                                     n_HVG=len(a), n_non_HVG=len(b), U=statistic, P_value=pv,
                                     test='two-sided Mann-Whitney U', adjustment='none'))
            else:
                for metric in METRICS:
                    for spatial in levels:
                        for expression in levels:
                            values = pd.to_numeric(df.loc[
                                (df.Spatial_Variability_Level == spatial) &
                                (df.Gene_Expression_Level == expression), metric], errors='coerce')
                            values = values[np.isfinite(values)]
                            rows.append(dict(dataset=args.dataset, method=method, metric=metric,
                                             Spatial_Variability_Level=spatial,
                                             Gene_Expression_Level=expression,
                                             n_genes=len(values), mean_value=values.mean()))
        pd.DataFrame(rows).to_csv(out / f'{args.task}_statistics.csv', index=False, float_format='%.17g')
    elif args.task == 'gene-effects':
        load('gene_effects').run_overall_summary(str(args.input_dir),
            str(out / 'gene_property_effects.csv'))
    elif args.task == 'top-genes':
        module = load('gene_selection')
        frame = module.load_f2_data(str(args.input_dir))
        if set(frame.dataset_id) != set(module.DATASET_NAME_TO_ID.values()):
            raise ValueError('The study top-gene analysis requires all 13 datasets')
        if frame.duplicated(['dataset_id', 'method', 'gene']).any():
            raise ValueError('Duplicate dataset-method-gene rows')
        for dataset, group in frame.groupby('dataset_id'):
            if set(group.method) != set(METHODS):
                raise ValueError(f'Missing method outputs for {dataset}')
        top3 = module.identify_top3_methods(frame)
        statistics, selected = module.identify_top_performing_genes(frame, top3)
        statistics.to_csv(out / 'top_gene_statistics.csv', index=False, float_format='%.17g')
        (out / 'selected_top_genes.json').write_text(json.dumps(selected, indent=2) + '\n')
        (out / 'top3_method_outputs.json').write_text(json.dumps(top3, indent=2) + '\n')
    elif args.task == 'fov':
        config = json.loads(args.config.read_text(encoding='utf-8'))
        base = args.config.resolve().parent
        resolve = lambda x: str((base / x).resolve()) if not Path(x).is_absolute() else x
        dirs = {str(k): resolve(v) for k, v in config['fov_dirs'].items()}
        big_csv = out / 'fov_gene_metrics.csv'
        load('fov').prepare_rank_par_norm_fovsize_level(dirs, str(big_csv))
        frame, _ = load('fov').preprocess_PARnorm(str(big_csv))
        frame.to_csv(big_csv, index=False, float_format='%.17g')
    elif args.task == 'adjacent':
        from scipy.stats import wilcoxon
        rows = []
        for method in args.methods:
            a = pd.read_csv(args.input_dir / method / 'within_slice.csv')
            b = pd.read_csv(args.input_dir / method / 'cross_slice.csv')
            if a.gene.isna().any() or b.gene.isna().any():
                raise ValueError(f"Missing gene identifier for {method}")
            # A gene must occur once on each side to form a pair. Each metric
            # can have a different sample size after dropping missing values.
            paired = a.merge(b, on='gene', suffixes=('_within', '_cross'), validate='one_to_one')
            for metric in METRICS:
                pair = paired[[metric + '_within', metric + '_cross']].replace([np.inf, -np.inf], np.nan).dropna()
                statistic, pv = wilcoxon(pair.iloc[:, 0], pair.iloc[:, 1], alternative='two-sided') if len(pair) else (np.nan, np.nan)
                rows.append(dict(method=method, metric=metric, n_pairs=len(pair), W=statistic,
                                 P_value=pv, test='two-sided Wilcoxon signed-rank', adjustment='none'))
        pd.DataFrame(rows).to_csv(out / 'adjacent_statistics.csv', index=False, float_format='%.17g')
    elif args.task == 'resolution':
        files = sorted(path for path in args.input_dir.glob('*/*/*.csv')
                       if re.fullmatch(r'(?:rep|extra)[0-9]+', path.parent.parent.name))
        if not files:
            raise FileNotFoundError(f'No rep*/scheme/*.csv files in {args.input_dir}')
        module = load('resolution')
        module.process_data(files, str(out), args.method, args.dataset)
    elif args.task == 'usability':
        module = load('usability')
        raw = module._read_usability_table(str(args.input))
        module.compute_normalized_scores(raw).to_csv(out / 'normalized_usability.csv', float_format='%.17g')



if __name__ == '__main__':
    main()
