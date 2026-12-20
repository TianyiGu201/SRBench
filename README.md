# SRBench

SRBench provides a standard workflow for running and comparing spatial transcriptomics super-resolution methods. We developed it for *Systematic Evaluation of Super-Resolution Methods in Spatial Transcriptomics* to study how tissue characteristics, sampling design and computational settings influence reconstructed gene expression patterns.

The framework supports **XFuse, TESLA, iSTAR, scstGCN and SuperST**. It uses the original implementations with method-specific adaptations for input preparation, boundary handling and prediction export. With prepared data, you can run a single method or configure a sequence of jobs across datasets and settings. Each method runs in its own environment. The batch runner records commands, logs and elapsed times.

You can also adapt parts of the workflow to compare predictions in unmeasured regions or adjacent sections, or to explore the effects of spot geometry and transcript detection rates.

**Questions and feedback**

We welcome suggestions from users and method developers, particularly about parameter settings and applications to new datasets. Please open a GitHub issue or contact tygu25@m.fudan.edu.cn. For help with a run, include the SRBench revision, method version, platform, settings and a small example if you can share one.

## Practical guidance from the study and additional experiments

We also tested settings beyond those reported in the paper using the same in-sample evaluation framework. Use these observations as a starting point for your own comparisons. They depend on the tissue, reference measurements and computational resources available.

### XFuse

We tested several combinations of the image conversion scale and the gene map output scale. We kept their product fixed to maintain the same nominal target resolution. Resource use varied substantially across combinations, and higher computational cost did not consistently yield better accuracy. We chose a balance between accuracy and cost for the benchmark. For a new dataset, compare runtime and peak memory across scale pairs that fit your budget.

### TESLA

In our additional in-sample comparisons, TESLA scored higher and moved up in the prediction accuracy rankings on several datasets compared with the published benchmark. Its results were consistent across repeated runs with fixed inputs in our tests. TESLA’s imputation step does not require a GPU, making it a practical option when GPU access is limited.

### iSTAR

iSTAR performed particularly well on prediction accuracy. In our additional tests, modest changes in target resolution had little effect on its performance over the range we examined.

### scstGCN

Structural accuracy was a strength of scstGCN in our in-sample comparisons. Consider it when the spatial arrangement of expression patterns is important to your application.

### SuperST

SuperST performance varied with parameter settings in our tests. Compare both outputs, `SuperST_t` and `SuperST_t_g`, at the intended resolution on a representative region before processing an entire section.

### Comparing predictions

If you already have spatial transcriptomics data, trying several methods on a representative region can help prioritize follow-up experiments. Where matched reference measurements are available, evaluate the same genes over the same tissue area. Agreement across predictions alone cannot establish their accuracy.

### Interpretation of results

Performance estimates may vary with data preprocessing and evaluation settings. In our in-sample comparisons, differences in input preprocessing and alignment affected some performance estimates and method rankings. These comparisons continued to support the respective strengths of iSTAR in prediction accuracy and scstGCN in structural accuracy.

## What is included?

| Component | Purpose | Inputs and outputs | Instructions |
| --- | --- | --- | --- |
| `pipeline/preprocessing/` | Image registration and low-resolution (LR) input generation for Xenium, Visium HD and CosMx. Available simulations vary by platform | Platform data and registration settings → counts, coordinates, images and method input files | [Preprocessing](docs/PREPROCESSING.md) |
| `methods/` | Five method launchers, method adaptations and prediction export | Prepared inputs, upstream installations and model settings → gene-expression maps | [Method commands](docs/METHODS.md) |
| `run_methods.py` | Sequential execution of configured method jobs | JSON command list → predictions, per-step logs and a run summary | Batch usage below |
| `pipeline/metrics/` | PCC, SCC, KLD, JSD, SSIM and PSNR calculation | Prediction maps and matched high-resolution (HR) references → per-gene metric CSVs | Metric usage below |
| `pipeline/analysis/` | Replicate summaries, rankings, robustness, gene-level effects, FOVs, adjacent sections, resolution, usability, gene selection and supplied post hoc tables | Gene-level metric tables → summary CSVs, figures and workbooks | [Analysis guide](pipeline/analysis/README.md) |
| `tools/dataset_similarity/` | Dataset characterization and comparison with reference datasets | Spatial transcriptomics data or feature tables → dataset features and ranked references | [Dataset tool](tools/dataset_similarity/README.md) |
| `tools/fov_similarity/` | UNI image-feature extraction and comparison with reference training fields of view (FOVs) | H&E images, UNI weights and reference features → ranked regions, features and previews | [FOV tool](tools/fov_similarity/README.md) |

The code package includes example configurations and documentation. Supply your data, upstream method installations, model weights and reference feature collections separately. Data access follows the paper’s Data Availability statement. See [input requirements](docs/DATA_REQUIREMENTS.md) for the resources needed by each workflow.

## Where should I start?

| What you already have | Starting point |
| --- | --- |
| Raw platform data and histology | Register the data and generate LR inputs using platform preprocessing |
| Aligned counts, coordinates and an H&E image | Package method inputs with `prepare_inputs` |
| Prepared method inputs | Install the upstream method and study modifications, then use its launcher |
| Predicted expression maps and matched HR data | Calculate metrics, then run the relevant analysis |
| A new dataset or tissue image to compare with reference data | Use a standalone similarity tool |

The model workflow is **prepare inputs → run methods → calculate metrics → analyze results**. These are separate steps. The batch runner handles method execution. Run registration, simulation and downstream analyses separately.

## Installation and paths

Run examples from the extracted package root unless a command changes directory. `DATA/` denotes user-supplied data and `RESULTS/` denotes generated outputs. Replace placeholder paths and dataset-specific settings with actual values. Shell examples use Linux/Bash. Activate environments using the appropriate command on other systems.

The numerical analysis environment targets **Python 3.12**.

```bash
python -m venv .venv-analysis
source .venv-analysis/bin/activate
python -m pip install -r requirements-analysis.txt
python -m pipeline.analysis.cli --help
```

| Task | Environment/dependencies |
| --- | --- |
| Numerical analyses and figures | `requirements-analysis.txt`. Reference versions are in `requirements-analysis-tested.txt` |
| Python preprocessing | `requirements-preprocessing.txt` |
| Notebook execution | `requirements-notebooks.txt` and platform-specific dependencies |
| Prediction metrics | `requirements-metrics.txt`, including Scanpy/PyArrow for Visium HD |
| Prediction methods | Each original method's own environment and GPU dependencies |
| Standalone tools | Each tool's `requirements.txt`, with R/HEARTSVG or UNI weights where required |

The analysis environment does not install all five models. iSTAR and XFuse launchers require Bash. Visium HD SVG selection uses R/IRkernel and HEARTSVG. CosMx registration uses an interactive napari environment. See [environment notes](docs/ENVIRONMENTS.md) for installation boundaries and the dependency requirements.

## Prepare method inputs

The platform notebooks/scripts in `pipeline/preprocessing/` align histology and expression coordinates and generate simulated inputs. Configure paths, physical pixel sizes, selected genes and tissue/FOV bounds before execution. Visually check the registration before training.

Use the following command to package aligned simulated counts.

```bash
python -m pip install -r requirements-preprocessing.txt
python -m pipeline.preprocessing.prepare_inputs \
  --counts DATA/cnts.tsv \
  --locations DATA/locs-raw.tsv \
  --image DATA/he-raw.tiff \
  --output-dir DATA/prepared \
  --pixel-size 1.7 --spot-diameter 55 \
  --dataset Xe_hsa_breast_c \
  --gene-list DATA/gene-names.txt
```

- `cnts.tsv` contains a **spot-by-gene** matrix with a header and spot identifiers in column 1.
- `locs-raw.tsv` contains the same spot identifiers and `x`, `y` image-pixel coordinates.
- `gene-names.txt` lists the intended genes, one per line.
- Set `--pixel-size` in micrometres per image pixel and `--spot-diameter` to the simulated spot diameter or square side length in micrometres. The values above illustrate one configuration and must match the actual data.

The packager matches spots by barcode, matches feature metadata by gene name and exports matrix-format files, histology, `filtered_feature_bc_matrix.h5`, position tables and a `spatial/` directory. Register the image and simulate counts before packaging. Keep barcodes as text, use unique gene identifiers and check that spot centers lie inside the image. TESLA requires unique names after conversion to uppercase. Use an empty output directory and separate inputs for each method, condition and repeat. XFuse needs its own H5 conversion. SuperST also has an image-size preparation step. See the preprocessing guide for platform-specific steps.

## Run one method

Install the chosen upstream method in its own environment. Before running iSTAR or scstGCN, or converting XFuse inputs, install the corresponding adaptations.

```bash
python methods/install_patches.py --method iSTAR --method-dir /path/to/istar --apply
python methods/install_patches.py --method scstGCN --method-dir /path/to/scstGCN --apply
python methods/install_patches.py --method XFuse --method-dir /path/to/xfuse --apply
```

Run only the installation command for the method you need. Original files are backed up as `*.srbench-original`. Use `--verify` to check installation. See the [study modification guide](methods/patches/README.md).

For iSTAR, activate its environment and run the launcher from the upstream checkout.

```bash
cd /path/to/istar
bash /path/to/SRBench/methods/iSTAR_run.sh /path/to/DATA/iSTAR/rep1
```

The launcher runs image preparation, feature extraction and prediction. It keeps the supplied gene list and writes gene maps under the input's `cnts-super/`.

| Method | Launcher | Outputs/settings |
| --- | --- | --- |
| XFuse | `methods/XFuse_run.sh`, then `methods/xfuse_export.py` | XFuse analysis output, then mean expression maps. Configure the TOML for your data |
| TESLA | `methods/TESLA_run.py` | `tesla_enhanced/`. Supply the actual patch size |
| iSTAR | `methods/iSTAR_run.sh` | `cnts-super/` after 400 epochs |
| scstGCN | `methods/scstGCN_run.py` | `cnts-super/` after 500 epochs. Set `UNI_CHECKPOINT` or `--uni-checkpoint` |
| SuperST | `methods/SuperST_run.py` | `SuperST_enhanced_t/` and `SuperST_enhanced_t_g/`. Supply the actual target size |

The method guide provides example commands, required files and working directories for all five methods. Preserve the actual gene lists, conversion scales, model settings and evaluation domains when reproducing results.

### Choosing XFuse scales

Set the image conversion scale when preparing `data.h5` and the output scale under `[analyses.analysis-gene_maps.options]` in the [XFuse configuration](methods/xfuse_config.example.toml). Keep the product of these two factors constant across runs. Regenerate `data.h5` whenever the conversion scale changes.

If matched reference measurements are available, compare prediction accuracy over the same tissue area and genes. Check the output grid and crop boundaries before comparing maps. Rounding can change the final image dimensions.

## Run several methods

Return to the package root and copy the example configuration. Edit the paths and settings before running the jobs.

```bash
cp configs/method_runs.example.json configs/my_runs.json
# Edit project_root, installations, environment names, inputs and outputs.
python run_methods.py --config configs/my_runs.json --dry-run
python run_methods.py --config configs/my_runs.json --check
python run_methods.py --config configs/my_runs.json
```

`--dry-run` prints commands without executing models or requiring example data paths to exist. `--check` checks working directories, declared inputs and output destinations. It does not load models or verify GPU compatibility. With neither flag, jobs run sequentially. Each command selects its own environment. The supplied configuration uses `conda run`.

A job represents a method/dataset/condition/repeat. Use unique IDs and separate run directories. XFuse uses two steps, prediction and export. Replace example TESLA patch sizes and SuperST target sizes with the intended values.

```bash
python run_methods.py --config configs/my_runs.json --methods iSTAR TESLA
python run_methods.py --config configs/my_runs.json --keep-going
```

`--methods` selects configured methods. A failure stops that job's remaining steps. `--keep-going` permits subsequent independent jobs. Existing declared outputs are protected. The configured `log_dir` (`RUN_LOGS/` by default) contains per-step logs and `summary.json` with commands, exit codes, elapsed times and errors.

In the JSON, `project_root` is relative to the configuration file. Relative `cwd`, `inputs`, `outputs` and `log_dir` resolve against that project root. Command arguments use `{root}` for the project root and `{package}` for the code package. Analysis configurations may use different path conventions. Consult their guides.

## Calculate prediction metrics

Run the platform evaluation scripts directly from the package root.

```bash
python -m pip install -r requirements-metrics.txt
python pipeline/metrics/Xenium_eval.py --help
python pipeline/metrics/VisiumHD_eval.py --help
```

This example evaluates iSTAR predictions against registered transcript coordinates.

```bash
python pipeline/metrics/Xenium_eval.py \
  --he-path DATA/he-raw.tiff \
  --transcript-use-path DATA/transcripts_use.tsv \
  --algorithm iSTAR \
  --prediction-path DATA/iSTAR/rep1 \
  --output-path RESULTS/metrics/Xenium/iSTAR
```

Coordinates must lie inside the registered image. For a cropped image, select the matching reference region and transform its coordinates to the crop origin.

This route also handles prepared CosMx transcript-coordinate data. Set the gene and coordinate column arguments if their order differs from `feature_name, x, y`. The image and transcript coordinates must describe the same registered region. For dropout evaluation, use the full high-resolution reference.

Visium HD uses the 8 µm reference H5, a Parquet file of positions and a finalized range JSON file.

```bash
python pipeline/metrics/VisiumHD_eval.py evaluate \
  --algorithm iSTAR \
  --prediction-path DATA/iSTAR/rep1 \
  --gt-data DATA/filtered_feature_bc_matrix.h5 \
  --tissue-positions DATA/tissue_positions.parquet \
  --range-info DATA/finalized_ranges.json \
  --output-path RESULTS/metrics/VisiumHD/iSTAR
```

`detect-range` generates candidate ranges. Inspect the alignment before using them. The XFuse range tool supports the explicit study transform/cropping step. Review [evaluation inputs](docs/DATA_REQUIREMENTS.md) before evaluating cropped predictions or reusing ground-truth caches.

Use a separate output directory per method, dataset and condition. Both evaluators stop if a result CSV already exists. Pass `--force` only when you intend to recompute and replace that file.

Use the metric-to-analysis file layout in [the analysis guide](pipeline/analysis/README.md#metric-file-layout) before running `insample`.

Outputs are per-gene CSVs with `PCC`, `SCC`, `KLD`, `JSD`, `SSIM`, `PSNR` and `gt_counts`. Keep separate per-run files to analyze computational variability.

## Analyze prediction metrics

```bash
python -m pipeline.analysis.cli --help
```

For raw metric CSVs, use `insample` to summarize three computational runs, then `rank-insample`. The latter reports component ranks, valid gene counts and ties. Its default tie order matches the reference ranking table. Use `--ties average` to give tied methods the same rank. Review gene coverage before comparing outputs.

For gene-level tables with highly variable gene (HVG) annotations, use `hvg` to compare HVGs with other genes.

```bash
python -m pipeline.analysis.cli hvg \
  --input-dir DATA/classified \
  --dataset Xe_hsa_breast_c --methods iSTAR scstGCN \
  --output-dir RESULTS/hvg
```

The analysis guide supplies commands, input layouts, dataset/method identifiers and output definitions. Full-study table builders require the stated dataset and method collections. Individual analysis tasks can use the relevant subsets where supported.

## Use the two standalone tools

Install the chosen tool's dependencies in its own environment. Supply reference data separately. Neither tool requires running all prediction methods first.

### Dataset similarity

Extract characteristics with `compute_dataset_metrics.py`, then compare query and reference feature tables.

```bash
python tools/dataset_similarity/find_similar_dataset.py \
  --query-csv DATA/query_features.csv \
  --candidate-csv DATA/reference_features.csv \
  --topk 3 --output-csv RESULTS/similar_datasets.csv
```

### Histological FOV similarity

Build reference features with `extract_top3_uni_features.py` or extract a region with `extract_single_region_feature.py`, then search a query image.

```bash
python tools/fov_similarity/search_similar_regions.py \
  --npy_path DATA/reference_features.npy \
  --he_image_path DATA/query_he.tiff \
  --ckpt_path CHECKPOINTS/UNI/pytorch_model.bin \
  --fov_width 1500 --fov_height 1500 \
  --output_dir RESULTS/similar_regions
```

Window dimensions above are examples in pixels. Query and reference features require compatible physical scales and the same checkpoint/preprocessing. Image-feature similarity does not establish prediction accuracy on a new tissue.

## Local checks

With the metric dependencies installed, run the offline tests from the package root.

```bash
python -m unittest discover -s tests -v
```

These small fixtures exercise input handling, coordinate bounds, metric files, ranking and plots. They do not require model training or study data.

## Integrity and licensing

Reproducing a result requires its actual data, registrations, selected genes, method settings and evaluation domains. The batch runner does not infer these. Clinical data and third-party models retain their respective access conditions.

To check the extracted files on Linux, run the following command.

```bash
sha256sum -c MANIFEST.sha256
```

Original SRBench contributions use the [MIT license](LICENSE). Adapted iSTAR/scstGCN files retain GPL-3.0. XFuse files retain upstream MIT notices. See [third-party notices](THIRD_PARTY_NOTICES.md). Cite the manuscript, archived software DOI and original methods as applicable.
