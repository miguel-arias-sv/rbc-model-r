# A real business cycle model, solved by hand in R

[![Checks](https://github.com/miguel-arias-sv/rbc-model-r/actions/workflows/checks.yml/badge.svg)](https://github.com/miguel-arias-sv/rbc-model-r/actions/workflows/checks.yml)
[![Website](https://img.shields.io/badge/read-the%20website-1f5f99)](https://miguel-arias-sv.github.io/rbc-model-r/)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/miguel-arias-sv/rbc-model-r/blob/main/notebook/rbc_model.ipynb)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

An exercise from my graduate coursework in Economics. The textbook real business cycle (RBC) model, log-linearized
by hand and solved with the **method of undetermined coefficients**, in **base R with no packages**: impulse
responses to a technology shock, second moments, and what they say about the business cycle. A second, independent
method (Blanchard and Kahn, 1980) gives the same solution to 15 digits, and a companion page maps every step to the
usual MATLAB/Dynare workflow.

**You choose how far to go.** Reading the results needs nothing. Running the code online needs only a Google account,
and on your computer only R. Dynare is an optional extra, and every option below says what it needs.

## Start here

| I want to | Go to | What it needs |
| --- | --- | --- |
| **Read the results** | [The website](https://miguel-arias-sv.github.io/rbc-model-r/): derivations, figures, tables, with the code under each result | Nothing |
| **Run it online** | The **Open In Colab** button above, then *Runtime > Run all* | A Google account; nothing is installed |
| **Run it on my computer** | Open `rbc-model-r.Rproj` in RStudio and `source("R/rbc.R")` | R 4.0 or newer |
| **See how it compares with Dynare** | [R vs MATLAB/Dynare](https://miguel-arias-sv.github.io/rbc-model-r/r-vs-dynare.html) and the two `.mod` files in [`dynare/`](dynare) | MATLAB or the free GNU Octave, plus Dynare |
| **Check that it is right** | `Rscript tests/run_checks.R` (also runs on every push) | R |

## Folders

| Folder | What it holds |
| --- | --- |
| [`R/`](R/rbc.R) | All the code, in one file: calibration, steady state, two solvers, impulse responses, moments, figure |
| [`tests/`](tests/run_checks.R) | 25 automated checks |
| [`notebook/`](notebook/rbc_model.ipynb) | The same code as an R notebook for Google Colab (built from `R/rbc.R` by `tools/build_notebook.R`) |
| [`dynare/`](dynare) | The model as Dynare files, log-linear and nonlinear, and a script that exports Dynare's results for comparison |
| [`docs/`](docs) | The rendered website, published with GitHub Pages |
| `index.qmd`, `r-vs-dynare.qmd`, `run-it-yourself.qmd` | The website's source (Quarto) |
| [`tools/`](tools) | The notebook builder |

## From the model to the code

| Step | Where it is explained | Code |
| --- | --- | --- |
| Model and log-linearization | [Website, sections 1-2](https://miguel-arias-sv.github.io/rbc-model-r/#the-model) | equations in `rbc_solve()` |
| Calibration and steady state | [Section 3](https://miguel-arias-sv.github.io/rbc-model-r/#calibration-and-steady-state) | `rbc_params()`, `rbc_steady_state()` |
| Undetermined coefficients (one quadratic, two linear equations) | [Section 4](https://miguel-arias-sv.github.io/rbc-model-r/#solving-the-model-by-undetermined-coefficients) | `rbc_solve()` |
| Blanchard-Kahn eigenvalue method (independent check) | [R vs MATLAB/Dynare](https://miguel-arias-sv.github.io/rbc-model-r/r-vs-dynare.html) | `rbc_solve_bk()` |
| Impulse responses | [Section 5](https://miguel-arias-sv.github.io/rbc-model-r/#impulse-responses) | `rbc_irf()`, `plot_irf()` |
| Unconditional and HP-filtered moments | [Section 6](https://miguel-arias-sv.github.io/rbc-model-r/#second-moments) | `rbc_moments()`, `rbc_hp_moments()` |

## What the checks cover

`tests/run_checks.R` confirms that the steady state solves the nonlinear model; that the decision rules satisfy every
log-linear equation; that undetermined coefficients and Blanchard-Kahn agree for both calibrations and on 200 random
parameter draws; that a case with a known closed-form solution ($\sigma=1$, $\varphi=0$, $\delta=1$) comes out
exactly; that the results match an independent Python solver (QZ, Klein 2000) to 4 decimals; and that moments and
impulse responses are internally consistent.

**Limits, plainly.** The R code reproduces Dynare's first-order solution of this model, not Dynare's other features
(higher-order approximations, estimation). The two `.mod` files have not yet been run in Dynare: once they are,
the comparison page fills in a coefficient-by-coefficient table by itself.

## Rebuild

- Website: `quarto render` from this folder (Quarto ships with RStudio; the website also uses `knitr` and `rmarkdown`).
- Notebook, after changing `R/rbc.R`: `Rscript tools/build_notebook.R` (uses `jsonlite`).

## Author and licence

Miguel Arias Rodas ([ORCID 0000-0001-5346-0770](https://orcid.org/0000-0001-5346-0770)). Code under the
[MIT licence](LICENSE); text and figures under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
To cite, see [`CITATION.cff`](CITATION.cff).

The model follows the standard RBC literature: Kydland and Prescott (1982), Hansen (1985), and King, Plosser and
Rebelo (1988). Full references are on the website.
