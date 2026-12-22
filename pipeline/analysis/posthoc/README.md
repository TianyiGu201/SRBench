# Post hoc analyses

These scripts use the study's dataset names, method outputs and workbook
layouts. Run them from the repository root.

| Script | Inputs | Results |
| --- | --- | --- |
| [build_insample_absolute_summaries.py](build_insample_absolute_summaries.py) | Figure 2 and Supplementary Figure 5 source workbooks | Absolute in-sample metric summaries |
| [build_dropout_replicate_means.py](build_dropout_replicate_means.py) | Per-gene metric tables for each dropout ratio and repeat | One table of replicate means |
| [build_dropout_paired_statistics.py](build_dropout_paired_statistics.py) | The replicate means from the preceding step | Paired changes, endpoint comparisons and a summary workbook |

## Run the dropout analyses

For each method and dataset, place the metric files under
`DATA/metric_csv/<method>/<dataset>/drop_out/drop_out_<ratio>/rep<N>.csv`.
Use ratios from 0.1 to 0.5 in steps of 0.1. The scripts pair observations by
seed, so check that `rep1`, `rep2` and `rep3` correspond to seeds 123, 124 and
125 at every ratio.

The replicate builder expects the six Xenium datasets. It skips scstGCN
on `Xe_hsa_skin_h` because all 15 study runs were non-evaluable. For the
remaining combinations, each repeat must supply at least one finite value
for each of PCC, SCC, JSD and KLD.

```bash
python -m pipeline.analysis.posthoc.build_dropout_replicate_means \
  --input-root DATA/metric_csv --output RESULTS/dropout/dropout_replicate_means_all_Xenium.csv
python -m pipeline.analysis.posthoc.build_dropout_paired_statistics \
  --input RESULTS/dropout/dropout_replicate_means_all_Xenium.csv --output-dir RESULTS/dropout
```

Review the available repeats before interpreting the 10% versus 50% comparison.
The [analysis guide](../README.md) describes the statistical tests, adjustment
for multiple comparisons and the separate in-sample workbook workflow.
