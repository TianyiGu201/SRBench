# SRBench

**SRBench is an actively maintained framework for benchmarking spatial transcriptomics super-resolution methods.** We update the framework as we test new method configurations, input formats and evaluation settings.

SRBench currently supports **XFuse, TESLA, iSTAR, scstGCN and SuperST**. You can run one method or compare several methods on the same tissue region and gene set. Each method runs in its own environment.

> **Last update to configuration and input tests — December 20, 2026**
>
> We tested different ways to configure existing methods and prepare their inputs. For XFuse, we varied the image conversion scale and gene map output scale while keeping their product fixed. For iSTAR, we compared different target resolutions. We also checked how gene identifiers, spot barcodes and image coordinates are passed to each method.

## Choose a starting point

| If you have | Start here |
| --- | --- |
| Raw Xenium, Visium HD or CosMx data | [Register images and prepare inputs](docs/PREPROCESSING.md) |
| Aligned counts, spot coordinates and an H&E image | [Package inputs](#package-inputs) |
| Method-specific inputs | [Run a method](docs/METHODS.md) or [configure a batch](#run-a-batch) |
| Predictions and a matched high-resolution reference | [Calculate metrics](#calculate-metrics) |
| Gene-level metric tables | [Summarize and rank methods](pipeline/analysis/README.md) |

See the [environment guide](docs/ENVIRONMENTS.md) and [data requirements](docs/DATA_REQUIREMENTS.md) before you start. Supply the upstream methods, model weights and datasets separately. Run the examples from the repository root after replacing the example paths and physical dimensions.

## Package inputs

Use a spot-by-gene count matrix and a location table with matching, unique spot barcodes. Keep barcodes as text. In the location table, `x` is the image column and `y` is the row. Specify pixel size in micrometres per pixel and spot diameter in micrometres.

```bash
python -m pip install -r requirements-preprocessing.txt
python -m pipeline.preprocessing.prepare_inputs \
  --counts DATA/cnts.tsv --locations DATA/locs-raw.tsv \
  --image DATA/he-raw.tiff --output-dir DATA/prepared \
  --pixel-size 1.7 --spot-diameter 55 \
  --dataset Xe_hsa_breast_c --gene-list DATA/gene-names.txt
```

The packager exports matrix files and a Visium-style H5 with a position table. XFuse requires a separate H5 conversion. SuperST requires image-size preparation. See the [method guide](docs/METHODS.md) for each input layout and the [required adaptations](methods/patches/README.md).

## Compare configurations

- **XFuse** — Regenerate `data.h5` for each image conversion scale. Set the gene map output scale in the [TOML template](methods/xfuse_config.example.toml). To compare runs at the same nominal resolution, keep the product of the two scales fixed and check the actual output dimensions after rounding.
- **iSTAR** — Set `ISTAR_PIXEL_SIZE` to the target image pixel size in micrometres (default `0.5`). Use a fresh input directory per setting and check the resulting prediction grid before scoring.
- **TESLA** — Supply standard Visium coordinates. The launcher maps the image row to `pixel_x` and the column to `pixel_y` because TESLA reads `img[x, y]`. The [earlier launcher](https://github.com/TianyiGu201/SRBench/blob/033a8df24ebcc6a8ea404a7abe11432a03434e05/methods/TESLA_run.py#L112-L113) reversed these axes. Check the revision used for existing predictions and rerun affected inputs before comparing scores.
- **scstGCN** — Record the UNI checkpoint and use the same gene panel and image registration across runs.
- **SuperST** — Evaluate `SuperST_t` and `SuperST_t_g` separately on the same region.

## Run a batch

Edit the example configuration to set method installations, environments, input paths and output directories. Use separate directories for each dataset, setting and repeat.

```bash
cp configs/method_runs.example.json configs/my_runs.json
# Edit configs/my_runs.json before continuing.
python run_methods.py --config configs/my_runs.json --dry-run
python run_methods.py --config configs/my_runs.json --check
python run_methods.py --config configs/my_runs.json
```

The runner records commands, elapsed times and exit codes. Use `--methods iSTAR TESLA` to select jobs. Run preprocessing and scoring separately.

## Calculate metrics

```bash
python -m pip install -r requirements-metrics.txt
python pipeline/metrics/Xenium_eval.py --help
python pipeline/metrics/VisiumHD_eval.py --help
```

Use the Xenium evaluator for registered transcript coordinates, including prepared CosMx inputs. Visium HD requires a reference H5, a position table and verified evaluation ranges. Compare the same genes and physical region across methods. Record any exclusions.

## Analyze results

```bash
python -m pip install -r requirements-analysis.txt
python -m pipeline.analysis.cli --help
```

The [analysis guide](pipeline/analysis/README.md) describes CSV inputs and outputs, replicate summaries, tie handling and statistical comparisons. For separate exploratory analyses, see the [dataset similarity](tools/dataset_similarity/README.md) and [histology similarity](tools/fov_similarity/README.md) tools.

## Versioning and citation

SRBench was developed for [Systematic Evaluation of Super-Resolution Methods in Spatial Transcriptomics](https://doi.org/10.1038/s41592-026-03396-0). The framework continues to evolve. Record the SRBench commit, upstream versions, input transformations and evaluation settings with each run.

The [December 20 snapshot](https://github.com/TianyiGu201/SRBench/tree/69dbdc49fc27937d8269b3a2bd90093a09c216ce) retains the study-specific plotting scripts. Consult the paper’s data and code availability statements for the study materials. Results from newer configurations may differ from published values.

## Checks and feedback

With the analysis, preprocessing and metric dependencies installed, run the offline tests and verify the file manifest.

```bash
python -m unittest discover -s tests -v
sha256sum -c MANIFEST.sha256
```

We welcome [issues](https://github.com/TianyiGu201/SRBench/issues) about new datasets, configurations and reproducibility. Include the commit, method version and a minimal example you can share. You can also contact tygu25@m.fudan.edu.cn.

Original SRBench contributions use the [MIT license](LICENSE). See [third-party notices](THIRD_PARTY_NOTICES.md) for upstream licenses and attribution.
