# Configure a run

Copy the example you need into this directory and edit the copy. Keep the
files valid JSON. Put notes about your experiment in a separate text file.

| Example | What to set |
| --- | --- |
| [method_runs.example.json](method_runs.example.json) | Set `project_root`, working directories, environments, input files and output paths for each job. Give each job a unique ID. |
| [fov.example.json](fov.example.json) | Map each field-of-view size to the directory of per-region metric tables for one method and dataset. Relative paths start at the JSON file's directory. |
| [insample.example.json](insample.example.json) | List the datasets available for each method output. The two SuperST outputs have separate entries. |
| [xenium_paths.example.json](xenium_paths.example.json) | Set the input and result directories for the [Xenium notebook workflow](../docs/PREPROCESSING.md). |

## Check a batch before running it

Run these commands from the repository root. Edit the copy after the first step.

```bash
cp configs/method_runs.example.json configs/my_runs.json
python run_methods.py --config configs/my_runs.json --dry-run
python run_methods.py --config configs/my_runs.json --check
```

The batch runner resolves `project_root` relative to the configuration file.
In a command, `{root}` expands to that project directory and `{package}` to the
directory containing `run_methods.py`. The dry run displays the planned jobs.
Use `--check` after preparing the data to verify working directories and paths.

For iSTAR, set `env.ISTAR_PIXEL_SIZE` to a positive target image pixel size in
micrometres, such as `"0.5"`. Keep the original image calibration in
`pixel-size-raw.txt`. Use a separate working directory for each setting so
that rescaled images, coordinates and predictions stay together.

See the [method guide](../docs/METHODS.md) for launch instructions and the
[analysis guide](../pipeline/analysis/README.md) for metric table layouts.
