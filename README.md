# SRBench

### An actively maintained benchmarking framework for spatial transcriptomics super-resolution

> [!IMPORTANT]
> **SRBench is a continuously evolving benchmarking framework.**
>
> We regularly expand method coverage, evaluate alternative parameter configurations and data preparation strategies, and explore additional benchmarking scenarios. Our findings and practical recommendations are updated as new experimental results become available.

SRBench provides a standardized and extensible workflow for evaluating spatial transcriptomics super-resolution methods across diverse datasets, tissue types and experimental conditions.

The framework currently includes **XFuse, TESLA, iSTAR, scstGCN and SuperST**, with ongoing efforts to incorporate emerging methods, alternative implementations and additional evaluation scenarios.

## Latest updates

> [!NOTE]
> **Last update to configuration and input experiments: December 20, 2026**
>
> Recent experiments focused on evaluating how method-specific configurations and data input strategies influence prediction accuracy, structural accuracy and computational efficiency.

- **XFuse** — Evaluated different combinations of image conversion scales and gene map output scales.
- **TESLA** — Evaluated image alignment and data input strategies.
- **iSTAR** — Evaluated different target resolutions and their effects on prediction performance.
- **scstGCN** — Examined prediction performance and structural preservation across tissue types.
- **SuperST** — Compared alternative parameter configurations and prediction outputs.

## Current findings and practical recommendations

The following observations summarize our benchmarking experience and additional experiments. These recommendations will be updated as further experimental results become available.

### XFuse

XFuse demonstrated competitive prediction accuracy across multiple datasets. Different scale combinations can substantially affect computational cost, while higher computational expenditure does not consistently yield better prediction accuracy. We recommend balancing prediction performance and computational efficiency when selecting scale combinations.

### TESLA

In our additional in-sample evaluations, TESLA achieved higher prediction accuracy in several scenarios than observed in the original benchmark. It also demonstrated consistent performance across repeated runs with fixed inputs. Considering its stability, relatively low computational requirements and GPU-independent imputation procedure, TESLA remains a promising complementary option for spatial transcriptomics super-resolution.

### iSTAR

iSTAR consistently demonstrated strong prediction accuracy across the evaluated datasets and remains our primary recommendation when prediction accuracy is the main consideration. Moderate changes in target resolution had relatively limited effects on prediction accuracy within the tested range.

### scstGCN

scstGCN demonstrated particularly strong structural accuracy across the evaluated datasets. It remains a preferred option for applications in which preserving spatial expression patterns is a primary objective.

### SuperST

SuperST exhibited dataset-dependent performance and sensitivity to parameter configurations. We recommend evaluating both prediction outputs on representative tissue regions before selecting a configuration for large-scale analysis.

### General recommendations

Method performance may vary with tissue characteristics, spatial resolution, data preprocessing and computational settings. We recommend evaluating multiple methods on representative tissue regions whenever suitable reference measurements are available.

## Getting started

SRBench provides four main components for benchmarking spatial transcriptomics super-resolution methods.

| Component | Description | Documentation |
| --- | --- | --- |
| Data preprocessing | Prepare aligned images, expression matrices and spatial coordinates | [Preprocessing guide](docs/PREPROCESSING.md) |
| Method execution | Run individual methods or configure batch experiments | [Method guide](docs/METHODS.md) |
| Performance evaluation | Calculate prediction metrics against matched reference measurements | [Data requirements](docs/DATA_REQUIREMENTS.md) |
| Benchmark analysis | Summarize performance, compare methods and conduct statistical analyses | [Analysis guide](pipeline/analysis/README.md) |

### Installation

Clone the repository and install the dependencies required for the intended workflow.

```bash
git clone https://github.com/TianyiGu201/SRBench.git
cd SRBench

pip install -r requirements-analysis.txt
```

Each super-resolution method requires its own upstream installation and computational environment. See the [environment guide](docs/ENVIRONMENTS.md) for details.

### Prepare inputs

For aligned expression matrices, spatial coordinates and histological images, use the input preparation module.

```bash
python -m pipeline.preprocessing.prepare_inputs --help
```

Platform-specific preprocessing workflows are available in [`pipeline/preprocessing/`](pipeline/preprocessing/).

### Run benchmark experiments

Individual method launchers are available in [`methods/`](methods/). For batch execution, customize the example configuration according to your datasets, environments and experimental settings.

```bash
cp configs/method_runs.example.json configs/my_runs.json

# Edit the configuration before execution
python run_methods.py --config configs/my_runs.json --dry-run
python run_methods.py --config configs/my_runs.json
```

The batch runner records execution commands, logs and elapsed times.

### Evaluate predictions

Platform-specific evaluation scripts are available in [`pipeline/metrics/`](pipeline/metrics/).

```bash
pip install -r requirements-metrics.txt

python pipeline/metrics/Xenium_eval.py --help
python pipeline/metrics/VisiumHD_eval.py --help
```

For downstream performance comparisons and statistical analyses, use the analysis module.

```bash
python -m pipeline.analysis.cli --help
```

### Additional tools

SRBench also provides two standalone tools for exploring dataset and tissue similarity.

- [Dataset similarity analysis](tools/dataset_similarity/README.md)
- [Histological region similarity analysis](tools/fov_similarity/README.md)

## Reproducibility and versioning

SRBench was developed for [Systematic evaluation of super-resolution methods in spatial transcriptomics](https://doi.org/10.1038/s41592-026-03396-0).

As the framework continues to evolve, benchmarking results may vary across software versions, method implementations, data preparation strategies and experimental configurations. Users are encouraged to record the repository revision, method versions and experimental settings associated with each analysis.

## Contributions and feedback

We welcome contributions from method developers and users, particularly regarding new methods, alternative parameter settings, additional datasets and improvements to evaluation protocols.

Please open a [GitHub issue](https://github.com/TianyiGu201/SRBench/issues) or contact tygu25@m.fudan.edu.cn.

## License

Original SRBench contributions are distributed under the [MIT License](LICENSE). Third-party implementations and adaptations retain their respective licenses. See [Third-party notices](THIRD_PARTY_NOTICES.md) for details.
