# build_notebook.R
# Builds notebook/rbc_model.ipynb, an R notebook that runs in Google Colab with nothing to install.
# The notebook embeds R/rbc.R, so it works on its own; rebuild it whenever R/rbc.R changes:
#   Rscript tools/build_notebook.R
# Needs the jsonlite package (only to write the file; the notebook itself uses base R).

repo <- "https://github.com/miguel-arias-sv/rbc-model-r"
site <- "https://miguel-arias-sv.github.io/rbc-model-r/"

lines_of <- function(text) {
  x <- unlist(strsplit(text, "\n", fixed = TRUE))
  if (length(x) > 1) x[-length(x)] <- paste0(x[-length(x)], "\n")
  x
}
md   <- function(text) list(cell_type = "markdown", metadata = setNames(list(), character()), source = lines_of(text))
code <- function(text) list(cell_type = "code", execution_count = NULL, metadata = setNames(list(), character()),
                            outputs = list(), source = lines_of(text))

rbc_source <- paste(readLines(file.path("R", "rbc.R")), collapse = "\n")

cells <- list(
  md(paste0(
"# A real business cycle model, solved by hand in R\n",
"\n",
"**Miguel Arias Rodas**. An exercise from my graduate coursework in Economics.\n",
"\n",
"This notebook solves a log-linear real business cycle (RBC) model with the **method of undetermined coefficients**, ",
"in base R with no packages. The full explanation, with every equation derived step by step, is on the website: ",
"[", site, "](", site, ").\n",
"\n",
"**To run it:** *Runtime > Run all*. Nothing is installed. Then change the parameters in the last section and run ",
"again.")),
  md(paste0(
"## 1. The functions\n",
"\n",
"All the code is in this one cell (the same file as `R/rbc.R` in the [repository](", repo, ")). It defines:\n",
"`rbc_params()` (calibration), `rbc_steady_state()`, `rbc_solve()` (undetermined coefficients), ",
"`rbc_solve_bk()` (Blanchard-Kahn, a check), `rbc_irf()`, `rbc_moments()`, `rbc_hp_moments()` and `plot_irf()`.")),
  code(rbc_source),
  code("options(repr.plot.width = 12, repr.plot.height = 7)   # figure size in the notebook"),
  md(paste0(
"## 2. Calibration and steady state\n",
"\n",
"Quarterly model. Calibration A: $\\sigma = 2$, $\\alpha = 0.36$, $\\beta = 0.99$, $\\delta = 0.028$, $\\varphi = 2$, ",
"$\\rho = 0.9$, $\\sigma_\\varepsilon^2 = 0.075$. Calibration B: $\\varphi = 5$, $\\sigma_\\varepsilon^2 = 0.0129$.")),
  code(paste0(
"p  <- rbc_params(\"A\")\n",
"ss <- rbc_steady_state(p)\n",
"round(unlist(ss[c(\"KN\", \"YK\", \"CY\", \"IY\", \"psi\")]), 4)")),
  md(paste0(
"## 3. Solve by undetermined coefficients\n",
"\n",
"Guess $k_t = P_{kk}k_{t-1} + P_{ka}a_t$ and $c_t = P_{ck}k_{t-1} + P_{ca}a_t$, substitute into the model and match ",
"coefficients. The $k_{t-1}$ terms give a quadratic with two roots; only one keeps capital from exploding.")),
  code(paste0(
"sol <- rbc_solve(p)\n",
"sol$roots          # the two roots of the quadratic: keep the stable one\n",
"round(sol$H, 4)    # decision rules: each variable as a function of (k_{t-1}, a_t)")),
  md("A second, independent method (Blanchard and Kahn, 1980) must give the same numbers:"),
  code("max(abs(sol$H - rbc_solve_bk(p)$H))"),
  md("## 4. Impulse responses to a one-time 1% technology shock"),
  code(paste0(
"irf <- rbc_irf(sol, shock = 0.01, horizon = 40)\n",
"plot_irf(irf)\n",
"round(head(irf), 3)")),
  md(paste0(
"## 5. Second moments\n",
"\n",
"Unconditional (exact, unfiltered) and HP-filtered (simulated, $\\lambda = 1600$). Standard deviations scale with ",
"$\\sigma_\\varepsilon$; ratios and correlations do not.")),
  code(paste0(
"m <- rbc_moments(sol); m[, -1] <- round(m[, -1], 3); m\n",
"h <- rbc_hp_moments(sol, n_rep = 100); h[, -1] <- round(h[, -1], 3); h")),
  md(paste0(
"## 6. Your turn\n",
"\n",
"Change any parameter by name and run the cell. For example, more elastic labour supply ($\\varphi$ = 0.5) ",
"against the baseline:")),
  code(paste0(
"sol2 <- rbc_solve(rbc_params(\"A\", varphi = 0.5))\n",
"plot_irf(irf, rbc_irf(sol2, shock = 0.01), labels = c(\"varphi = 2\", \"varphi = 0.5\"))\n",
"round(sol2$H, 4)"))
)

nb <- list(
  cells = cells,
  metadata = list(
    kernelspec = list(name = "ir", display_name = "R", language = "R"),
    language_info = list(name = "R"),
    colab = list(provenance = list())
  ),
  nbformat = 4L,
  nbformat_minor = 4L
)

dir.create("notebook", showWarnings = FALSE)
jsonlite::write_json(nb, file.path("notebook", "rbc_model.ipynb"), auto_unbox = TRUE, pretty = TRUE, null = "null")
cat("Wrote notebook/rbc_model.ipynb with", length(cells), "cells\n")
