# Variable Selection and Estimation Error in GMM

**Ivan Korolev** · Replication package for the paper and online appendix

[Tables and figure (PDF)](docs/results.pdf) · [Numerical checks](docs/claims.md) · [Tuning grids](docs/grid.md) · [Map from paper to files](docs/REPLICATION.md#map-from-the-paper-to-the-files)

The simulations compare five methods for selecting regressors in a linear instrumental variables model. They measure both the probability of selecting the true model and estimation error across all five coefficients. The code generates all observations from the seeds in Appendix C.1. No external data are needed.

## Reproduce the results

Run these commands from the directory containing `replicate.py`. The full replication uses Python 3.10 or later (standard library only), R, and a C++ compiler configured for R. The installer checks for **Rcpp** and **lars** and installs any missing packages from CRAN in `.r-library/`.

```sh
Rscript --vanilla R/install.R
python3 replicate.py full --workers 4
```

This runs 10,000 paired draws per design and sample size, evaluates the four signal strengths, repeats the tuning-grid and first-stage overlap experiments, and verifies the results. The [replication guide](docs/REPLICATION.md) maps each table and figure to the code and output. To typeset the six-page report, add `--pdf` to the second command. This requires a LaTeX installation with `latexmk`, pdfLaTeX, and PGFPlots.

### Faster checks

| Command | What it does |
|---|---|
| `python3 replicate.py quick` | Rebuilds the numerical tables, figure data, and comparisons in the text from the archived summaries. Only Python is required. |
| `python3 replicate.py quick --pdf` | Also creates `output/quick/results.pdf`. |
| `python3 replicate.py pilot` | Compiles the estimators and runs 25 draws per design and sample size to test the simulation workflow. The pilot skips comparisons with the paper. |

## Read the output

A successful full run writes to `output/full/`. Start with `claims.md` for the comparisons in the text, `grid.md` for the elastic net experiment, and `summary/rankings.csv` for unrounded estimates. The `tables/` directory contains the numerical LaTeX inputs. The PDF is optional.

The full run verifies 3,140 summary rows and performs 83 numerical checks for the text. It reproduces the five numerical tables and all 40 ratios and paired intervals in Figure D.1. The report also includes the descriptive Table A.1. A failed check stops the run and keeps the diagnostics. Earlier successful runs are preserved under `output/previous-*/`.

The [file guide](docs/REPLICATION.md#map-from-the-files-to-the-paper) identifies the results used in the paper and online appendix and explains the additional pairwise comparisons and diagnostics.
