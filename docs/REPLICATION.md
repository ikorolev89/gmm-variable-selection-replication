# Replication guide

[Overview and commands](../README.md) · [Rendered results](results.pdf) · [Checks for the text](claims.md) · [Grid comparisons](grid.md)

## Map from the paper to the files

Paths in the last column are relative to `output/full/`. Archived versions of the seven numerical summaries used for verification are in [reference/](../reference/).

| Location | Calculation | Output |
|---|---|---|
| Sections 2 and 3, Appendix A | [Designs, estimators, and tuning](../R/estimators.R), [simulation loop](../R/simulate.R), and [C++ solvers](../src/) | `core_d*_n*.rds`, `summary/diagnostics.csv` |
| Tables 1 and 2 | [Selection frequencies, full-vector RMSE, and rankings](../R/summarize.R) | `summary/rankings.csv`, `tables/signal1.tex`, `tables/signal2.tex` |
| Table A.1 | Descriptive method definitions in the [report template](../scripts/results.tex) | Page 3 of `results.pdf` |
| Table B.1 | Two tuning criteria on the same three-point elastic net grid | `summary/rankings.csv`, `tables/signal_criteria.tex` |
| Table B.2 and Appendix B.2 | [Six grids and endpoint comparisons](../R/grid.R), [grid solver](../src/grid.cpp) | `summary/grid/{summary,paired,grid_endpoints}.csv`, `tables/elastic_grids.tex`, `grid.md` |
| Appendices C.1 and C.2 | Paired draws, clipping checks, and the three components of MSE | `summary/rankings.csv`, `claims.md` |
| Table C.1 | Direct comparison of the two lowest feasible RMSEs in each setting | `summary/paired.csv`, `tables/signal_pairs.tex` |
| Figure D.1 and Appendix D | [First-stage overlap and paired intervals](../scripts/figure.py) | `summary/overlap.csv`, `summary/overlap_pairs.csv`, `figure_D1.csv`, `tables/overlap.tex` |
| Numerical comparisons throughout the paper and appendix | [Recalculate comparisons from unrounded estimates](../scripts/claims.py) | `claims.md` |

## Draws and pairing

Each of the four design and sample-size pairs has a separate R random-number stream. The worker count determines how many streams run at once. It leaves the draw order within each stream unchanged.

| Sample size | Design 1 | Design 2 |
|---|---|---|
| 100 | Mersenne Twister, seed 20261029 | Mersenne Twister, seed 20261030 |
| 1,000 | L'Ecuyer-CMRG, seed 20261220, first stream | L'Ecuyer-CMRG, seed 20261220, second stream |

R uses `Inversion` for normal draws and `Rejection` for sampling. The two coefficient vectors at the original signal strength are (0.8, 0, 0.7, 0, 0.9) and (2, 0, 1, 0, 0.5). Each draw is shared across methods and across signal multipliers 1/4, 1/2, 1, and 2. Thus 40,000 underlying draws yield 10,000 observations of each estimator's loss in each of 16 settings.

The centered two-step weight uses unrestricted 2SLS residuals and is common to the 32 candidate models. For Appendix D, the code changes the first-stage loadings of the two irrelevant regressors at sample size 100 and multiplier 1. The overlap values are 0, 0.5, 0.8, and 0.95. Zero reuses the baseline. Appendix B.2 regenerates the same samples and checks the three-point grid against the baseline fits before reporting the larger grids.

## Reading the estimates

In the baseline files, `T` denotes the paper's sample size *n* and `multiplier` denotes *c*. The grid files use `n` and `c` directly. Each method has a separate row.

| Code | Estimator |
|---|---|
| `oracle` | GMM on regressors 1, 3, and 5 |
| `full` | Unrestricted GMM |
| `aic`, `bic` | GMM on the model chosen by AIC or BIC |
| `lasso`, `post` | Normalized Lasso and its GMM refit |
| `pen_bridge`, `bridge` | Bridge GMM and its GMM refit |
| `elastic`, `post_elastic` | Adaptive elastic net and its GMM refit using the Caner, Han, and Lee criterion |
| `cz_elastic`, `cz_post_elastic` | Adaptive elastic net and its GMM refit using the Caner and Zhang criterion |

The nine feasible estimators in the main tables receive ranks based on unrounded RMSE. The oracle and the two estimators added for Table B.1 have no rank. In `grid/summary.csv`, the `bic_` prefix denotes the Caner, Han, and Lee tuning criterion for elastic net. The exhaustive BIC selector appears under `method=bic` in `rankings.csv`.

- **Selection.** In `rankings.csv`, `correct` counts exact recoveries. The variables `exact`, `omission`, `extra`, `empty`, and `full` are proportions. An omission means at least one relevant regressor was excluded. An extra means at least one irrelevant regressor was included. Both can occur on one draw. In the grid files, columns ending in `_pct` are percentages and `grid_endpoints.csv` reports `correct` as a proportion.
- **Loss.** Each final coefficient is bounded at ±10 after selection and any refit. The variables `mse_omitted`, `mse_retained`, and `mse_irrelevant` correspond to O, H, and F in Appendix C.2. They sum to squared RMSE. The column `capped_draws` counts draws affected by the bound.
- **Paired comparisons.** Divide the RMSE of `method` by that of `reference` to obtain `ratio`. The reported percentage gap equals 100 × (ratio − 1). The columns `low` and `high` give the paired 95% Monte Carlo interval on the ratio scale. The code uses the log-ratio delta method in Appendix C.3. An interval is left missing when the paired losses give no measurable variation.
- **Grids.** The three penalties move together on `tied3`, `tied8`, and `tied13`. They vary independently on `free3`, `free8`, and `free13`, producing 27, 512, and 2,197 combinations. The endpoint analysis measures changes relative to the 512-combination grid.
- **Draw-level files.** Each `core_d*_n*.rds` contains raw estimates, diagnostic arrays, RNG states, versions, and input checksums. The dimensions of `est` are draw, coefficient, estimator, and setting. For example, in R, `readRDS("output/full/core_d1_n100.rds")$est[, , "bridge", "c100"]` gives the 10,000 refitted bridge vectors in Design 1 at the original signal strength.

## Verification and computing environment

The full workflow generates fresh estimates in an empty directory. [Verification](../scripts/verify.py) compares them by key with the archived summaries from the manuscript analysis. Counts and ranks must agree exactly. The tolerance for rates is 10⁻¹². Other floating-point comparisons allow absolute differences up to 10⁻¹⁰ or relative differences up to 10⁻⁸. Independently, the regenerated numerical table and figure inputs must match the [manuscript inputs](../expected/) at printed precision. The quick workflow starts from the archived summaries and applies the display and text checks.

The reference run used macOS on Apple silicon, Python 3.15.2, R 4.6.1 with the default R BLAS, Rcpp 1.1.2, and lars 1.3. The C++ code compiles through `Rcpp::sourceCpp` with C++14 support. Use the command-line developer tools on macOS, the R development tools on Linux, or the Rtools release for your version of R on Windows. The installer uses available packages and fetches missing ones from CRAN. It does not pin package versions.

The optional report was built with TeX Live 2026 and PGFPlots compatibility level 1.18. Its [template](../scripts/results.tex) lists the LaTeX packages. PDF metadata can vary across builds.

On the reference machine, a complete four-worker run including the PDF took about 30 seconds and wrote 114 MB. Allow space for temporary compilation files and any previous runs. The default is two workers. Use `--workers 1` to run serially. Windows uses a single worker. Other platforms have not been tested.

The driver records commands and elapsed times in `run.json` and full console output in `run.log`. A failed run stays under `output/` with its temporary name, so the last successful output remains available. If a verification check fails, inspect the first differing row or display and the logged R, package, and BLAS versions.
