# Invariant feature extraction via the OTBP — code repository

Code that reproduces the paper's Table 1 and the numerical figures
(population experiment, real-data illustration, and synthetic
finite-sample experiments). Two languages: R for everything computed
directly from covariance matrices or real data, MATLAB for the
finite-sample synthetic experiments with covariance shifts parametrized
by `alpha`/`beta`.

## What each table/figure in the paper corresponds to

| in the paper | pipeline | script | output |
|---|---|---|---|
| Short note (Overleaf: `Note version/note_main.tex`), Figure `fig:lambda`, Experiment 1 | R | `R/figure_lambda_note.R` | `output/tables/fig_lambda_note.csv`, pasted verbatim into the .tex as `\pgfplotstableread{...}\figlambdadata` |
| Short note, Experiment 2 (42% / 31% / 27%) | R | `R/population_experiment.R` | same run as Table 1 |
| Table 1 | R | `R/population_experiment.R` | `results/population_experiment.RData` |
| Figure 1 (scatterplot, best MSE) | R | `R/population_experiment.R` | `figures/scatter_barycentric_vs_anchor.pdf` |
| Figure 2 (Frobenius distance boxplot) | R | `R/population_experiment.R` | `figures/boxplot_frobenius_by_method.pdf` |
| Figure 4 (conditional correlation curves) | MATLAB | not yet in this repo | see `matlab/figure_4_conditional_correlation/README.md` |
| Figures 5-8 ($\alpha$/$\beta$ grid) | MATLAB | `matlab/figures_5_to_8/` | see `matlab/README.md` |
| Table `tab:pm25.pooled` (pooled, 4 rows) | R | `R/pm25/04_table_pooled.R` | `output/tables/table_pooled.csv` |
| Table `tab:pm25` (disaggregated, 12 rows) | R | `R/pm25/05_table_disaggregated.R` | `output/tables/table_disaggregated.csv` |
| Figure `fig:pm25` (bar chart) | R | `R/pm25/07_make_figures.R` | `output/figures/final_bar_pm25.pdf` |
| Figure `fig:heatmap` (4x4) | R | `R/pm25/07_make_figures.R` | `output/figures/final_heatmap_season.pdf` |
| Figure `fig:heatmap.month` (12x12) | R | `R/pm25/07_make_figures.R` | `output/figures/final_heatmap_month.pdf` |

`R/experiment_A_finite_sample.R` is a supplementary finite-sample check
(not tied to a specific published figure): for many random covariance
shifts, it records the smallest $\lambda$ giving a non-negligible test-MSE
improvement over OLS, alongside the Frobenius distance of the shift.

## The method, in one line

Both the population experiment and the PM2.5 illustration use the same
closed-form barycentric extractor: the leading eigenvector(s) of
$H=(1-\lambda)CC^\top-\lambda DD^\top$, with $C=\mathrm{Cov}(X,Y)$ and
$D=\mathrm{Cov}(X,T(S,Y))$, $T(S,Y)$ the linear (Gaussian) barycenter of
$S$ given $Y$. No numerical optimization (`optim`) is used anywhere for
this extractor or for Anchor Regression -- both are solved by direct
linear algebra (`eigen()` and linear systems respectively). See
`R/functions_core.R` for the population-experiment version and
`R/pm25/02_methods.R` for the PM2.5 version (they implement the same
formula; the PM2.5 version works with raw data instead of a population
covariance matrix).

## Structure

```
.
├── README.md
├── run_all.R                          runs every R pipeline end to end
├── data/
│   └── pm25.csv                       Beijing PM2.5 data (Liang et al. 2015)
├── R/
│   ├── install_packages.R             installs ggplot2, dplyr
│   ├── functions_core.R               closed-form barycentric extractor + Anchor regression
│   ├── population_experiment.R        Table 1, Figures 1-2
│   ├── figure_lambda_note.R           short note, Figure fig:lambda
│   ├── experiment_A_finite_sample.R   supplementary finite-sample check
│   └── pm25/
│       ├── 01_load_data.R
│       ├── 02_methods.R
│       ├── 03_ridge_check.R
│       ├── 04_table_pooled.R
│       ├── 05_table_disaggregated.R
│       ├── 06_month_analysis.R
│       └── 07_make_figures.R
├── figures/                           population-experiment figures land here
├── results/                           population_experiment.RData
├── output/
│   ├── tables/                        PM2.5 CSVs
│   └── figures/                       PM2.5 PDFs
└── matlab/
    ├── figure_4_conditional_correlation/   placeholder, code not yet added
    ├── figures_5_to_8/                     scripts + PDFs for the alpha/beta grid
    └── other_versions/                     variants not used in the final paper
```

## How to run

Requires R (>=4.0) with `ggplot2` and `dplyr`:

```bash
Rscript R/install_packages.R
```

From the repository root:

```bash
Rscript run_all.R
```

This runs the population experiment, prints a note about Experiment A
(skipped by default -- see below), and runs the full PM2.5 pipeline.
Total time: roughly 4-5 minutes.

`R/experiment_A_finite_sample.R` is not run by `run_all.R`: at its full
setting (`n_rep = 5000`) it takes on the order of 15-30 minutes. To run
it, either source it directly (`source("R/experiment_A_finite_sample.R")`
from the repository root) or lower `n_rep` at the top of the file for a
quicker check.

The MATLAB pipelines (`matlab/figures_5_to_8/`, and Figure 4 once its
code is added) are run separately, from MATLAB; see `matlab/README.md`.

## Data

Beijing PM2.5, hourly measurements 2010-2014, originally compiled by
Liang et al. (2015), *Proceedings of the Royal Society A*, available from
the UCI Machine Learning Repository. `data/pm25.csv` is that same dataset.
