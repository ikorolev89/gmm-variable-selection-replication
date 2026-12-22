# Replication guide

[Overview and commands](../README.md) · [Rendered results](results.pdf) · [Checks for the text](claims.md) · [Grid comparisons](grid.md)

## Map from the paper to the files

The [report](results.pdf) follows the table and figure numbering in the paper and online appendix. Paths in the last column are relative to `output/full/`. The [numerical checks](claims.md) follow the results by section. The [grid comparisons](grid.md) cover the additional calculations in Appendix B.2.

| Location | Calculation | Output |
|---|---|---|
| Sections 2 and 3, Appendix A | [Designs, estimators, and tuning](../R/estimators.R), [simulation loop](../R/simulate.R), and [C++ solvers](../src/) | `core_d*_n*.rds`, `summary/diagnostics.csv` |
| Tables 1 and 2, Sections 4.1 and 4.2 | [Selection frequencies, full-vector RMSE, and rankings](../R/summarize.R) | `summary/rankings.csv`, `tables/signal1.tex`, `tables/signal2.tex` |
| Table A.1 | Descriptive method definitions in the [report template](../scripts/results.tex) | Page 3 of `results.pdf` |
| Introduction, Table B.1, and Appendix B.1 | Two tuning criteria on the same three-point elastic net grid | `summary/rankings.csv`, `tables/signal_criteria.tex` |
| Section 4.1, Table B.2, and Appendix B.2 | [Six grids and endpoint comparisons](../R/grid.R), [grid solver](../src/grid.cpp) | `summary/grid/{summary,paired,grid_endpoints}.csv`, `tables/elastic_grids.tex`, `grid.md` |
| Section 4.3 and Appendices C.1 and C.2 | Paired draws, clipping checks, and the three components of MSE | `summary/rankings.csv`, `claims.md` |
| Section 4, Table C.1, and Appendix C.3 | Direct comparison of the two lowest feasible RMSEs in each setting | `summary/paired.csv`, `tables/signal_pairs.tex` |
| Section 4.3, Figure D.1, and Appendix D | [First-stage overlap and paired intervals](../scripts/figure.py), omission costs, and estimation error on selected regressors | `summary/overlap.csv`, `summary/overlap_pairs.csv`, `figure_D1.csv`, `tables/overlap.tex` |
| Numerical comparisons throughout the paper and appendix | [Recalculate comparisons from unrounded estimates](../scripts/claims.py) | `claims.md` |

## Map from the files to the paper

Each file in [reference/](../reference/) has a counterpart under `output/full/summary/`. Together they contain 3,140 rows. The baseline and overlap files retain both directions of every pairwise comparison, so readers can check the reported pairs and compare other methods on the same draws.

| Archived file | Rows | How to find the reported results |
|---|---:|---|
| [rankings.csv](../reference/rankings.csv) | 192 | Filter by `design`, `T`, and `multiplier` for a setting in Tables 1 and 2. The ten main rows include the oracle. The two additional `cz_` rows supply the original criterion in Table B.1. Compare each penalized fit with its refit for Section 4.3. |
| [paired.csv](../reference/paired.csv) | 2,112 | For Table C.1 use the estimator ranked second as `method` and first as `reference` in each setting. For the intervals in Appendix B.1 use `cz_post_elastic` relative to `full` at `T=100` and `multiplier=0.5`. |
| [grid/summary.csv](../reference/grid/summary.csv) | 12 | Table B.2 reports selection rates and refitted RMSE for six grids per design at *n* = 100 and *c* = 1. Compare `tied3` and `free13` for the ranking change in Section 4.1. |
| [grid/paired.csv](../reference/grid/paired.csv) | 12 | The rows compare `modified_refit` with `aic` for the gaps and intervals in Table B.2. |
| [grid/grid_endpoints.csv](../reference/grid/grid_endpoints.csv) | 12 | The final paragraph of Appendix B.2 compares the 512 and 2,197 combinations. The other rows isolate changes to the lower and upper bounds. The `new` and `saved` columns count omissions introduced and avoided. |
| [overlap.csv](../reference/overlap.csv) | 80 | Each design has ten estimates at each of four values of `eta`. For the final paragraph of Appendix D, compare `post_elastic` and `bridge` at `eta=0.95` using the omission and inclusion rates and the three MSE components. |
| [overlap_pairs.csv](../reference/overlap_pairs.csv) | 720 | Figure D.1 uses `aic`, `bic`, `post`, `bridge`, and `post_elastic` relative to `full`. Section 4.3 and Appendix D compare `post_elastic` directly with `bridge`. |

The full run also writes `summary/diagnostics.csv` for Appendix C.1. It records maximum solver residuals, iteration counts, and discrepancies between the last Lasso knot and unrestricted GMM. The Lasso optimality check covers every knot on every draw. The [table code](../scripts/tables.py) and [grid code](../scripts/grids.py) convert unrounded summaries into the displayed entries.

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
- **Loss.** Each final coefficient is bounded at ±10 after selection and any refit. In both `rankings.csv` and `overlap.csv`, the variables `mse_omitted`, `mse_retained`, and `mse_irrelevant` correspond to O, H, and F in Appendix C.2. They sum to squared RMSE. In `rankings.csv`, the column `capped_draws` counts draws affected by the bound.
- **Paired comparisons.** Divide the RMSE of `method` by that of `reference` to obtain `ratio`. The reported percentage gap equals 100 × (ratio − 1). The columns `low` and `high` give the paired 95% Monte Carlo interval on the ratio scale. The code uses the log-ratio delta method in Appendix C.3. An interval is left missing when the paired losses give no measurable variation.
- **Grids.** The three penalties move together on `tied3`, `tied8`, and `tied13`. They vary independently on `free3`, `free8`, and `free13`, producing 27, 512, and 2,197 combinations. The endpoint analysis measures changes relative to the 512-combination grid.
- **Draw-level files.** Each `core_d*_n*.rds` contains raw estimates, diagnostic arrays, RNG states, versions, and input checksums. The dimensions of `est` are draw, coefficient, estimator, and setting. For example, in R, `readRDS("output/full/core_d1_n100.rds")$est[, , "bridge", "c100"]` gives the 10,000 refitted bridge vectors in Design 1 at the original signal strength.

## Verification and computing environment

The full workflow generates fresh estimates in an empty directory. [Verification](../scripts/verify.py) compares them by key with the archived summaries from the manuscript analysis. Counts and ranks must agree exactly. The tolerance for rates is 10⁻¹². Other floating-point comparisons allow absolute differences up to 10⁻¹⁰ or relative differences up to 10⁻⁸. Independently, the regenerated numerical table and figure inputs must match the [manuscript inputs](../expected/) at printed precision. The quick workflow starts from the archived summaries and applies the display and text checks.

The reference run used macOS on Apple silicon, Python 3.15.2, R 4.6.1 with the default R BLAS, Rcpp 1.1.2, and lars 1.3. The C++ code compiles through `Rcpp::sourceCpp` with C++14 support. Use the command-line developer tools on macOS, the R development tools on Linux, or the Rtools release for your version of R on Windows. The installer uses available packages and fetches missing ones from CRAN. It does not pin package versions.

The optional report was built with TeX Live 2026 and PGFPlots compatibility level 1.18. Its [template](../scripts/results.tex) lists the LaTeX packages. PDF metadata can vary across builds.

On the reference machine, a complete four-worker run including the PDF took about 40 seconds and wrote 114 MB. Allow space for temporary compilation files and any previous runs. The default is two workers. Use `--workers 1` to run serially. Windows uses a single worker. Other platforms have not been tested.

The driver records commands and elapsed times in `run.json` and full console output in `run.log`. A failed run stays under `output/` with its temporary name, so the last successful output remains available. If a verification check fails, inspect the first differing row or display and the logged R, package, and BLAS versions.
