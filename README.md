# Human Settlement Quality Analysis

This repository contains R source code for analyzing the spatial and temporal dynamics and driving factors of the human settlement quality index (HSQ) using county-level data. The workflow combines three complementary analytical components:

1. Boosted Regression Trees (BRT) for nonlinear driver assessment, prediction, variable importance, partial dependence, grouped validation, cluster Bootstrap uncertainty, and residual spatial autocorrelation diagnostics.
2. Optimal-parameter Geographical Detector (OPGD) analysis for factor, interaction, and ecological detection after automatic discretization.
3. Spatial Markov Chain (SMC) analysis for state transitions conditioned on the spatial-lag environment.

The repository contains analysis code and minimal schema examples.

## Repository structure

```text
Human-Settlement-Quality-Analysis/
|-- R/
|   |-- install_dependencies.R
|   |-- brt_analysis.R
|   |-- brt_bootstrap.R
|   |-- opgd_analysis.R
|   `-- spatial_markov_chain.R
|-- data/
|   |-- brt_2010_2020_example.csv
|   |-- brt_2010_2022_example.csv
|   |-- county_boundaries_example.geojson
|   |-- opgd_2010_2022_example.csv
|   |-- opgd_2010_example.csv
|   |-- opgd_2015_example.csv
|   |-- opgd_2020_example.csv
|   |-- opgd_2022_example.csv
|   `-- spatial_markov_hsq_example.csv
|-- results/
|-- .gitignore
`-- README.md
```

All file and directory names are in English. Every analysis script resolves the repository root from its own location and uses relative default paths. Optional environment variables can be used to select complete input datasets without editing the source code.

## Example data

The files in `data/` are demonstration samples provided only to show the expected file structure and column names; they are not intended for model execution.

## Software requirements

The code was tested with R 4.6.1 on Windows. Base R is sufficient to run the dependency installer.

From the repository root, install all missing dependencies with:

```bash
Rscript R/install_dependencies.R
```

The installer uses the CRAN cloud mirror by default, skips packages that are already installed, installs the required dependency chain, verifies that every required package can be loaded, and prints the installed versions. To use another CRAN mirror, set the `CRAN_REPO` environment variable before running it.

PowerShell example:

```powershell
$env:CRAN_REPO = "https://cloud.r-project.org"
Rscript R/install_dependencies.R
```

The required packages are:

```r
c("gbm", "ggplot2", "writexl", "sf", "spdep", "dplyr", "tidyr", "GD")
```

The installer does not modify the analysis scripts or data. Internet access is required only when one or more packages are missing. On Linux or macOS, spatial packages may require operating-system geospatial libraries. Refer to the official installation instructions for `sf` if compilation fails.

## Input data schemas

### BRT panel data

Files: `brt_2010_2020_example.csv` and `brt_2010_2022_example.csv`.

The BRT workflow expects a long county-year table with one row per county and year:

| Column | Description | Expected type |
|---|---|---|
| `year` | Observation year | Integer |
| `county` | Stable county identifier matching the boundary file | Character |
| `HSQ` | Human settlement quality index; response variable | Numeric |
| `NDVI` | Normalized Difference Vegetation Index | Numeric |
| `PM2.5` | Fine particulate matter indicator | Numeric |
| `Waste` | Waste-treatment or environmental-service indicator | Numeric |
| `Inco` | Income indicator | Numeric |
| `Agri` | Agricultural production indicator | Numeric |
| `Reta` | Retail or consumption indicator | Numeric |
| `Teach` | Education-resource indicator | Numeric |
| `Medi` | Medical-resource indicator | Numeric |
| `Tran` | Transportation indicator | Numeric |

The full dataset must not contain missing values or duplicate `county`-`year` pairs. At least ten counties are required for grouped validation. For the analysis design, the three-period dataset contains 2010, 2015, and 2020, while the four-period dataset additionally contains 2022.

### County boundary data

File: `county_boundaries_example.geojson`.

The boundary layer must contain one valid polygon or multipolygon per county and a character field named `county`. County identifiers must exactly match the normalized `county` values in the BRT and SMC tables. A complete analysis requires all study counties and a valid Queen-contiguity network without isolated features.

GeoJSON is used because it stores geometry, attributes, and coordinate reference information in one English-named file. A Shapefile or GeoPackage can also be supplied through an environment variable if it contains the same `county` field.

### OPGD data

Files: `opgd_2010_example.csv`, `opgd_2015_example.csv`, `opgd_2020_example.csv`, and `opgd_2022_example.csv`.

The OPGD script uses the following variables:

| Column | Description | Expected type |
|---|---|---|
| `HSQ` | Response variable | Numeric |
| `Reta` | Retail or consumption factor | Numeric |
| `Tran` | Transportation factor | Numeric |
| `PM2.5` | Fine particulate matter factor | Numeric |

The script tests equal-interval, natural-break, and quantile discretization with three to five intervals. The full input must contain enough observations and variation for all candidate discretizations. `opgd_2010_2022_example.csv` is an additional combined-period schema example; the default OPGD formula uses the year-specific English variable names shown above.

### Spatial Markov Chain data

File: `spatial_markov_hsq_example.csv`.

The SMC workflow expects a wide table:

| Column | Description | Expected type |
|---|---|---|
| `county` | County identifier matching the boundary file | Character |
| `HSQ_2010` | HSQ in 2010 | Numeric |
| `HSQ_2015` | HSQ in 2015 | Numeric |
| `HSQ_2020` | HSQ in 2020 | Numeric |
| `HSQ_2022` | HSQ in 2022 | Numeric |

The code pools all four years to calculate one fixed set of quintile thresholds. The 2010-2015 and 2015-2020 transitions form the main equal-duration analysis. The 2020-2022 transition is evaluated separately as a sensitivity analysis.

## Running the analyses

Run commands from the repository root. For a new R environment, install the dependencies first:

```bash
Rscript R/install_dependencies.R
```

### 1. BRT main analysis

The default path points to the one-row example and therefore stops after schema checks that require a complete panel. To run a complete dataset without changing the source code, set relative environment variables first.

PowerShell:

```powershell
$env:BRT_INPUT_FILE = "data/full_brt_2010_2022.csv"
$env:BRT_SHAPE_FILE = "data/full_county_boundaries.geojson"
$env:BRT_OUTPUT_DIR = "results/brt_2010_2022"
Rscript R/brt_analysis.R
```

Bash:

```bash
BRT_INPUT_FILE=data/full_brt_2010_2022.csv \
BRT_SHAPE_FILE=data/full_county_boundaries.geojson \
BRT_OUTPUT_DIR=results/brt_2010_2022 \
Rscript R/brt_analysis.R
```

The BRT workflow retains the Gaussian model and nine explanatory variables. Counties, rather than individual county-year rows, are assigned to the 70/30 training/test split. Hyperparameters are selected by grouped cross-validation over:

- learning rate: 0.005, 0.01, and 0.05;
- tree complexity: 3 and 5;
- bag fraction: 0.50 and 0.75.

The selected model is evaluated with a single consistent definition of R-squared (`1 - SSE/SST`), RMSE, and MAE. Residual Moran's I is calculated independently for each available target year using Queen contiguity and row-standardized weights.

### 2. BRT county-cluster Bootstrap

Run the main BRT analysis first so that `BRT_model_bundle.rds` exists in the selected output directory. Then run:

PowerShell:

```powershell
$env:BRT_OUTPUT_DIR = "results/brt_2010_2022"
$env:BRT_SKIP_MAIN = "true"
$env:BRT_BOOTSTRAP_N = "300"
$env:BRT_BOOTSTRAP_PDP_POINTS = "50"
Rscript R/brt_bootstrap.R
```

Bash:

```bash
BRT_OUTPUT_DIR=results/brt_2010_2022 \
BRT_SKIP_MAIN=true \
BRT_BOOTSTRAP_N=300 \
BRT_BOOTSTRAP_PDP_POINTS=50 \
Rscript R/brt_bootstrap.R
```

Each Bootstrap iteration resamples counties with replacement and retains all years for a sampled county. The same final BRT hyperparameters are used for variable importance, partial dependence, and out-of-bag performance. Variable-importance intervals are reported as 95% Bootstrap confidence intervals and are not interpreted as conventional hypothesis-test significance.

### 3. OPGD analysis

PowerShell:

```powershell
$env:OPGD_INPUT_FILE = "data/full_opgd_2022.csv"
$env:OPGD_OUTPUT_DIR = "results/opgd_2022"
Rscript R/opgd_analysis.R
```

Bash:

```bash
OPGD_INPUT_FILE=data/full_opgd_2022.csv \
OPGD_OUTPUT_DIR=results/opgd_2022 \
Rscript R/opgd_analysis.R
```

Repeat the command with the corresponding complete input for each study year. The script writes a text summary, a serialized model object, and factor, interaction, and ecological detector figures.

### 4. Spatial Markov Chain analysis

PowerShell:

```powershell
$env:SMC_INPUT_FILE = "data/full_spatial_markov_hsq.csv"
$env:SMC_SHAPE_FILE = "data/full_county_boundaries.geojson"
$env:SMC_OUTPUT_DIR = "results/spatial_markov"
Rscript R/spatial_markov_chain.R
```

Bash:

```bash
SMC_INPUT_FILE=data/full_spatial_markov_hsq.csv \
SMC_SHAPE_FILE=data/full_county_boundaries.geojson \
SMC_OUTPUT_DIR=results/spatial_markov \
Rscript R/spatial_markov_chain.R
```

The SMC workflow builds Queen neighbors, applies row-standardized spatial weights, assigns fixed five-level states, estimates ordinary and spatial transition matrices, performs permutation testing, and produces separate main-versus-sensitivity summaries.

## Main outputs

### BRT

The BRT result directory contains:

- `01_core_results`: tuning, final parameters, training/test metrics, grouped 10-fold CV, residual Moran's I, importance, and partial-dependence tables;
- `02_diagnostics`: validated inputs, county assignments, fold assignments, predictions, residuals, and matching diagnostics;
- `03_reproducibility`: model bundle, analysis settings, automatic validation, and R session information;
- `04_figures`: held-out prediction, global importance, partial dependence, and Bootstrap uncertainty figures.

### OPGD

The OPGD result directory contains the printed detector results, the fitted model object, and detector plots.

### Spatial Markov Chain

The SMC result directory contains:

- ordinary and spatial transition counts and probabilities;
- formatted spatial transition tables;
- fixed pooled quintile thresholds;
- spatial-effect permutation tests;
- state distributions by year;
- main-versus-sensitivity comparisons;
- heatmaps, validation reports, settings, and session information.

## Reproducibility settings

The scripts use fixed random seeds for the BRT split, grouped cross-validation, Bootstrap analysis, and SMC permutation tests. Exact numerical results can still vary across R or package versions. Preserve `R_sessionInfo.txt` files produced by completed analyses when archiving final results.

The repository does not include generated analysis results, cached models, R history files, backup directories, logs, or complete datasets.

## Troubleshooting

- `Too few counties for grouped validation`: replace the one-row BRT example with the complete panel dataset.
- `BRT county names do not match the boundary county field`: make the `county` identifiers identical in the panel and boundary files.
- `At least one county has no Queen neighbour`: check geometry validity, coordinate reference information, and disconnected polygon groups.
- `Five stable classes cannot be formed`: the full SMC data must contain sufficient variation to produce four distinct pooled quintile thresholds.
- OPGD discretization errors: confirm that the full year-specific dataset has enough observations and non-constant values.
- Missing package errors: install the packages listed in the Software requirements section and restart R.

## Usage notes

When adapting the workflow, record the repository version, R version, package versions, input schema, and parameter settings used for the analysis.
