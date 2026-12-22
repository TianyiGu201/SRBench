# SRBench

### An actively maintained benchmarking framework for spatial transcriptomics super-resolution

> [!IMPORTANT]
> **SRBench is a continuously evolving benchmarking framework.**
>
> We regularly expand method coverage, evaluate alternative parameter configurations and data preparation strategies, and explore additional benchmarking scenarios. Our findings and practical recommendations are continuously updated as new experimental results become available.

SRBench provides a standardized and extensible workflow for evaluating spatial transcriptomics super-resolution methods across diverse datasets, tissue types and experimental conditions.

The framework currently includes **XFuse, TESLA, iSTAR, scstGCN and SuperST**. We are continuously expanding the framework to accommodate emerging methods, alternative implementations and additional evaluation scenarios.

With prepared data, users can run individual methods or configure a sequence of benchmarking jobs across datasets and experimental settings. Each method runs in its own environment. The batch runner records commands, execution logs and elapsed times.

## Latest updates

> [!NOTE]
> **Last update to configuration and input experiments: December 20, 2026**
>
> Recent experiments focused on evaluating how method-specific configurations and data input strategies influence prediction accuracy, structural accuracy and computational efficiency.

- **XFuse** — Evaluated different combinations of image conversion scales and gene map output scales while maintaining equivalent nominal target resolutions.
- **TESLA** — Examined spatial coordinate conventions, image alignment, data input strategies and prediction consistency.
- **iSTAR** — Evaluated different target resolutions and their effects on prediction accuracy and computational requirements.
- **scstGCN** — Examined prediction performance and structural preservation across different tissue types.
- **SuperST** — Compared alternative parameter configurations and the two prediction outputs, `SuperST_t` and `SuperST_t_g`.

## Current findings and practical recommendations

The following observations summarize our benchmarking experience and additional experiments. These recommendations are subject to ongoing evaluation and will be updated as further experimental results become available.

### XFuse

XFuse demonstrated competitive prediction accuracy across multiple datasets. Different combinations of image conversion and gene map output scales can substantially affect computational cost, even when the nominal target resolution remains unchanged. Higher computational expenditure does not consistently translate into improved prediction accuracy.

We recommend exploring several scale combinations to achieve an appropriate balance between prediction quality, runtime and memory consumption.

### TESLA

TESLA demonstrated competitive prediction accuracy across multiple datasets in our additional in-sample evaluations. Its relatively consistent performance across repeated runs with fixed inputs and GPU-independent imputation procedure make it an attractive option for applications with limited computational resources.

We recommend carefully checking spatial coordinate conventions, image registration and the correspondence between expression measurements and spatial locations when preparing new datasets.

### iSTAR

iSTAR consistently demonstrated strong prediction accuracy across the evaluated datasets and remains our primary recommendation when prediction accuracy is the main consideration.

Additional experiments indicated that moderate changes in target resolution had relatively limited effects on prediction accuracy within the tested range. Users may therefore consider selecting an appropriate target resolution based on the biological question and available computational resources.

### scstGCN

scstGCN demonstrated particularly strong structural accuracy across the evaluated datasets. It remains a preferred option for applications in which preserving spatial expression patterns and tissue-associated structures is a primary objective.

### SuperST

SuperST exhibited dataset-dependent performance and sensitivity to parameter configurations. The relative performance of `SuperST_t` and `SuperST_t_g` varied across evaluation settings.

We recommend evaluating both outputs at the intended target resolution on representative tissue regions before selecting a configuration for large-scale analysis.

### General recommendations

Method performance can depend on tissue characteristics, spatial resolution, gene expression properties, preprocessing procedures and computational settings.

We recommend evaluating multiple methods on representative tissue regions whenever suitable reference measurements are available. Comparisons should use consistent gene sets, spatial domains and evaluation criteria.

As SRBench continues to evolve, benchmarking results may vary across framework versions, method implementations and experimental configurations. Users are encouraged to record the repository revision, method versions, input preparation procedures and parameter settings to facilitate reproducibility.

## Contributions and feedback

We welcome contributions from method developers and users, particularly in the following areas:

- Integration of emerging spatial transcriptomics super-resolution methods
- Evaluation of alternative parameter configurations and data input strategies
- Benchmarking on additional datasets, tissue types and experimental platforms
- Development of complementary evaluation metrics and benchmarking scenarios
- Improvements to computational efficiency, usability and reproducibility

Please open a [GitHub issue](https://github.com/TianyiGu201/SRBench/issues).

For questions about a specific run, please include the SRBench revision, method version, experimental platform, parameter settings and a minimal reproducible example whenever possible.
