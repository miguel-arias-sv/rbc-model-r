# run_checks.R
# Automated checks for R/rbc.R. Run from the repository folder:
#   Rscript tests/run_checks.R
# Exits with status 1 if any check fails. Base R only.

source(file.path("R", "rbc.R"))

n_fail <- 0
check <- function(label, ok, detail = "") {
  cat(sprintf("[%s] %s %s\n", if (isTRUE(ok)) "pass" else "FAIL", label, detail))
  if (!isTRUE(ok)) n_fail <<- n_fail + 1
}
tol <- 1e-10

# 1. The steady state solves the nonlinear model ------------------------------------------------
for (cal in c("A", "B")) {
  p <- rbc_params(cal)
  L <- rbc_steady_state(p)$levels
  with(as.list(c(p[c("sigma", "alpha", "beta", "delta", "varphi")], L)), {
    check(sprintf("steady state %s: production", cal), abs(Y - K^alpha * N^(1 - alpha)) < tol)
    check(sprintf("steady state %s: labour market", cal),
          abs((1 - alpha) * K^alpha * N^(-alpha) - C^sigma * N^varphi) < tol)
    check(sprintf("steady state %s: Euler equation", cal),
          abs(alpha * K^(alpha - 1) * N^(1 - alpha) + 1 - delta - 1 / beta) < tol)
    check(sprintf("steady state %s: resource constraint", cal), abs(Y - C - delta * K) < tol)
  })
}

# 2. The decision rules satisfy every log-linear equation ---------------------------------------
residuals_at <- function(sol, state) {
  p <- sol$p; ss <- sol$ss; H <- sol$H; F <- sol$F
  x  <- drop(H %*% state)                       # k, c, n, y, i today
  nx <- drop(H %*% (F %*% state))               # expected values next period (E_t eps_{t+1} = 0)
  k_lag <- state[1]; a <- state[2]; a_next <- p$rho * a
  with(p, c(
    resource   = ss$YC * x["y"] + (1 - delta) * ss$KC * k_lag - ss$KC * x["k"] - x["c"],
    euler      = sigma * (x["c"] - nx["c"]) +
                 ss$psi * (a_next - (1 - alpha) * x["k"] + (1 - alpha) * nx["n"]),
    labour     = a + alpha * (k_lag - x["n"]) - sigma * x["c"] - varphi * x["n"],
    production = x["y"] - a - alpha * k_lag - (1 - alpha) * x["n"],
    investment = delta * x["i"] - x["k"] + (1 - delta) * k_lag))
}
set.seed(2026)
for (cal in c("A", "B")) for (ef in c(TRUE, FALSE)) {
  sol <- rbc_solve(rbc_params(cal, euler_factor = ef))
  worst <- max(sapply(1:20, function(j) max(abs(residuals_at(sol, rnorm(2))))))
  check(sprintf("log-linear equations hold, calibration %s, euler_factor = %s", cal, ef), worst < 1e-12,
        sprintf("(max residual %.1e)", worst))
}

# 3. Two independent methods give the same solution -------------------------------------------
for (cal in c("A", "B")) for (ef in c(TRUE, FALSE)) {
  d <- max(abs(rbc_solve(rbc_params(cal, euler_factor = ef))$H -
               rbc_solve_bk(rbc_params(cal, euler_factor = ef))$H))
  check(sprintf("undetermined coefficients = Blanchard-Kahn, calibration %s, euler_factor = %s", cal, ef),
        d < 1e-10, sprintf("(max difference %.1e)", d))
}
set.seed(8020)
worst <- 0
for (j in 1:200) {
  p <- rbc_params("A", sigma = runif(1, 0.5, 5), alpha = runif(1, 0.2, 0.5), beta = runif(1, 0.95, 0.995),
                  delta = runif(1, 0.01, 0.1), varphi = runif(1, 0.1, 8), rho = runif(1, 0, 0.99))
  worst <- max(worst, max(abs(rbc_solve(p)$H - rbc_solve_bk(p)$H)))
}
check("undetermined coefficients = Blanchard-Kahn, 200 random parameter draws", worst < 1e-8,
      sprintf("(max difference %.1e)", worst))

# 4. A case with a known exact solution -----------------------------------------------------------
# Log utility (sigma = 1), labour disutility linear in N (varphi = 0, as in Hansen 1985) and full
# depreciation (delta = 1): consumption and capital are fixed shares of output and hours are constant,
# so k_t = alpha k_{t-1} + a_t, c_t = alpha k_{t-1} + a_t, n_t = 0.
H <- rbc_solve(rbc_params("A", sigma = 1, varphi = 0, delta = 1))$H
expected <- rbind(k = c(0.36, 1), c = c(0.36, 1), n = c(0, 0), y = c(0.36, 1), i = c(0.36, 1))
check("exact solution with sigma = 1, varphi = 0, delta = 1", max(abs(H - expected)) < 1e-10)

# 5. Same numbers as an independent Python solver (QZ / Klein 2000), saved earlier -------------
ref <- list(A = c(P_kk = 0.9657, P_ka = 0.1026, P_ck = 0.4046, P_ca = 0.2360),
            B = c(P_kk = 0.9703, P_ka = 0.0940, P_ck = 0.4306, P_ca = 0.2369))
for (cal in names(ref)) {
  H <- rbc_solve(rbc_params(cal))$H
  got <- c(P_kk = H["k", 1], P_ka = H["k", 2], P_ck = H["c", 1], P_ca = H["c", 2])
  check(sprintf("matches the Python QZ solver, calibration %s (4 decimals)", cal),
        max(abs(got - ref[[cal]])) < 6e-5)
}

# 5b. Same decision rules as two published libraries, which start from the NONLINEAR model -----------
# libraries/dsge_rbc.R (R package dsge) and libraries/linearsolve_rbc.py (Python package linearsolve)
# save their results as CSV files; this check needs neither package, only the saved files.
H_A <- rbc_solve(rbc_params("A"))$H
for (lib in c("dsge", "linearsolve")) {
  f <- file.path("libraries", "output", paste0(lib, "_coefficients.csv"))
  if (!file.exists(f)) { cat(sprintf("[skip] %s results not found (%s)\n", lib, f)); next }
  L <- read.csv(f, row.names = 1)
  check(sprintf("matches the %s package, calibration A (8 decimals)", lib),
        max(abs(as.matrix(L[rownames(H_A), colnames(H_A)]) - H_A)) < 1e-8)
}

# 6. Moments and impulse responses -----------------------------------------------------------------
sol <- rbc_solve(rbc_params("A"))
m <- rbc_moments(sol)
# Lyapunov solution against a long truncated sum: Var(state) = sum_j F^j Q F'^j
Q <- matrix(c(0, 0, 0, sol$p$var_eps), 2); S <- matrix(0, 2, 2); Fj <- diag(2)
for (j in 0:5000) { S <- S + Fj %*% Q %*% t(Fj); Fj <- Fj %*% sol$F }
sd_sum <- 100 * sqrt(diag(sol$H %*% S %*% t(sol$H)))
check("unconditional std. devs: Lyapunov = truncated sum", max(abs(sd_sum - m$sd_pct)) < 1e-6)
check("correlation of y with itself is 1", abs(m$corr_y[m$variable == "y"] - 1) < 1e-12)
irf <- rbc_irf(sol, shock = 0.01, horizon = 40)
check("technology IRF is 100 * 0.01 * rho^t", max(abs(irf$a - 0.9^(0:39))) < 1e-12)
check("impact responses equal the a-column of the decision rules",
      max(abs(unlist(irf[1, c("k", "c", "n", "y", "i")]) - sol$H[, "a"])) < 1e-12)
irf_sd <- rbc_irf(sol, shock = "sd")
check("one-std-dev IRF = sqrt(var_eps)/0.01 times the 1% IRF",
      max(abs(irf_sd$y - irf$y * sqrt(sol$p$var_eps) / 0.01)) < 1e-10)

cat(sprintf("\n%d check(s) failed.\n", n_fail))
if (n_fail > 0) quit(status = 1)
