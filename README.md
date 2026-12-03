# A real business cycle model, solved by hand in R

[![Checks](https://github.com/miguel-arias-sv/rbc-model-r/actions/workflows/checks.yml/badge.svg)](https://github.com/miguel-arias-sv/rbc-model-r/actions/workflows/checks.yml)
[![Website](https://img.shields.io/badge/read-the%20website-1f5f99)](https://miguel-arias-sv.github.io/rbc-model-r/)
[![Open In Colab: R](https://img.shields.io/badge/Colab-R%20notebook-F9AB00?logo=googlecolab)](https://colab.research.google.com/github/miguel-arias-sv/rbc-model-r/blob/main/notebook/rbc_model.ipynb)
[![Open In Colab: Python](https://img.shields.io/badge/Colab-Python%20notebook-F9AB00?logo=googlecolab)](https://colab.research.google.com/github/miguel-arias-sv/rbc-model-r/blob/main/notebook/rbc_libraries_python.ipynb)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

An exercise from my graduate coursework in Economics. The textbook real business cycle (RBC) model, log-linearized
by hand and solved with the **method of undetermined coefficients**, in **base R with no packages**: impulse
responses to a technology shock, second moments, and what they say about the business cycle. A second, independent
method (Blanchard and Kahn, 1980) gives the same solution to 15 digits, and a companion page maps every step to the
usual MATLAB/Dynare workflow.

Two more ways in: an **[Explore with sliders](https://miguel-arias-sv.github.io/rbc-model-r/explore.html)** page that solves the model live in the browser as you
move each parameter ($\sigma, \alpha, \beta, \delta, \varphi, \rho, \sigma_\varepsilon^2$), and a
**[Libraries in R and Python](https://miguel-arias-sv.github.io/rbc-model-r/libraries.html)** page that solves the same model, from its nonlinear equations, with
the R package `dsge` and the Python package `linearsolve`, with a dictionary from each symbol to its name in every tool.
Both libraries give the hand solution to 9 decimal places.

**You choose how far to go.** Reading the results needs nothing. Running the code online needs only a Google account,
and on your computer only R. Dynare is an optional extra, and every option below says what it needs.

## Start here

| I want to | Go to | What it needs |
| --- | --- | --- |
| **Read the results** | [The website](https://miguel-arias-sv.github.io/rbc-model-r/): derivations, figures, tables, with the code under each result | Nothing |
| **Move the parameters and see what changes** | [Explore with sliders](https://miguel-arias-sv.github.io/rbc-model-r/explore.html) | Nothing (it runs in the browser) |
| **Run it online** | The **Colab: R notebook** button above, then *Runtime > Run all* | A Google account; nothing is installed |
| **Run it online in Python, with a library** | The **Colab: Python notebook** button above: by hand and with `linearsolve`, plus sliders | A Google account |
| **Solve it with a library** | [Libraries in R and Python](https://miguel-arias-sv.github.io/rbc-model-r/libraries.html) and the scripts in [`libraries/`](libraries) | R and `dsge`, or Python and `linearsolve` |
| **Run it on my computer** | Open `rbc-model-r.Rproj` in RStudio and `source("R/rbc.R")` | R 4.0 or newer |
| **See how it compares with Dynare** | [R vs MATLAB/Dynare](https://miguel-arias-sv.github.io/rbc-model-r/r-vs-dynare.html) and the two `.mod` files in [`dynare/`](dynare) | MATLAB or the free GNU Octave, plus Dynare |
| **Check that it is right** | `Rscript tests/run_checks.R` (also runs on every push) | R |

## Folders

| Folder | What it holds |
| --- | --- |
| [`R/`](R/rbc.R) | All the code, in one file: calibration, steady state, two solvers, impulse responses, moments, figure |
| [`tests/`](tests/run_checks.R) | 27 automated checks |
| [`notebook/`](notebook) | Two notebooks for Google Colab: [`rbc_model.ipynb`](notebook/rbc_model.ipynb) (R, the code in `R/rbc.R`) and [`rbc_libraries_python.ipynb`](notebook/rbc_libraries_python.ipynb) (Python: by hand and with `linearsolve`) |
| [`libraries/`](libraries) | The model solved with two published libraries: [`dsge_rbc.R`](libraries/dsge_rbc.R) (R) and [`linearsolve_rbc.py`](libraries/linearsolve_rbc.py) (Python); their results are saved in `libraries/output/` |
| [`dynare/`](dynare) | The model as Dynare files, log-linear and nonlinear, and a script that exports Dynare's results for comparison |
| [`docs/`](docs) | The rendered website, published with GitHub Pages |
| `index.qmd`, `explore.qmd`, `libraries.qmd`, `r-vs-dynare.qmd`, `run-it-yourself.qmd` | The website's source (Quarto); the slider page is Observable JavaScript |
| [`tools/`](tools) | The two notebook builders |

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
exactly; that the results match an independent Python solver (QZ, Klein 2000) to 4 decimals; that they match the
`dsge` and `linearsolve` packages, which start from the nonlinear model, to 8 decimals (from their saved results, so
the checks still need only base R); and that moments and impulse responses are internally consistent.

**Limits, plainly.** The base-R code reproduces Dynare's first-order solution of this model, not Dynare's other
features (higher-order approximations, estimation); the R package `dsge` covers many of those (see the libraries
page). The two `.mod` files have not yet been run in Dynare: once they are, the comparison page fills in a
coefficient-by-coefficient table by itself.

## Rebuild

- Website: `quarto render` from this folder (Quarto ships with RStudio; the website also uses `knitr` and `rmarkdown`).
- R notebook, after changing `R/rbc.R`: `Rscript tools/build_notebook.R` (uses `jsonlite`).
- Python notebook: `python tools/build_python_notebook.py`, then
  `jupyter nbconvert --to notebook --execute --inplace notebook/rbc_libraries_python.ipynb` (uses `nbformat`,
  `linearsolve`, `ipywidgets`).
- Library results: `Rscript libraries/dsge_rbc.R` and `python libraries/linearsolve_rbc.py`.

## Author and licence

Miguel Arias Rodas ([ORCID 0000-0001-5346-0770](https://orcid.org/0000-0001-5346-0770)). Code under the
[MIT licence](LICENSE); text and figures under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
To cite, see [`CITATION.cff`](CITATION.cff).

The model follows the standard RBC literature: Kydland and Prescott (1982), Hansen (1985), and King, Plosser and
Rebelo (1988). Full references are on the website.
