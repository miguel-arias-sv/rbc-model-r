# rbc.R
# A log-linear Real Business Cycle (RBC) model, solved in base R (no packages).
#
#   rbc_params()        parameter values (two calibrations, A and B) and switches
#   rbc_steady_state()  steady-state ratios and levels
#   rbc_solve()         method of undetermined coefficients (by hand: one quadratic, two linear equations)
#   rbc_solve_bk()      Blanchard-Kahn (1980) eigenvalue method, an independent check
#   rbc_irf()           impulse responses to a one-time technology shock
#   rbc_moments()       unconditional (population) second moments, unfiltered
#   rbc_hp_moments()    HP-filtered moments from simulated samples
#   plot_irf()          the five-panel impulse-response figure (base graphics)
#
# Notation: lowercase x_t = log(X_t / X*) is the percent deviation of X_t from its steady state X*.
# Timing: capital chosen in t is k_t; production in t uses k_{t-1} (the same convention as Dynare).

# ---------------------------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------------------------

#' Parameter values.
#' calibration "A": sigma = 2, alpha = 0.36, beta = 0.99, delta = 0.028, varphi = 2, rho = 0.9, var_eps = 0.075
#' calibration "B": the same, except varphi = 5 and var_eps = 0.0129
#' euler_factor: TRUE keeps psi = 1 - beta(1 - delta) in the log-linear Euler equation (exact first-order
#'   approximation); FALSE sets psi = 1 (a common shortcut, kept only to show what it changes).
#' Any parameter can be overridden by name, e.g. rbc_params("A", varphi = 1).
rbc_params <- function(calibration = c("A", "B"), euler_factor = TRUE, ...) {
  calibration <- match.arg(calibration)
  p <- list(sigma = 2, alpha = 0.36, beta = 0.99, delta = 0.028, varphi = 2, rho = 0.9, var_eps = 0.075)
  if (calibration == "B") {
    p$varphi <- 5
    p$var_eps <- 0.0129
  }
  extra <- list(...)
  unknown <- setdiff(names(extra), names(p))
  if (length(unknown)) stop("Unknown parameter(s): ", paste(unknown, collapse = ", "))
  p[names(extra)] <- extra
  p$euler_factor <- euler_factor
  p$calibration <- calibration
  p
}

# ---------------------------------------------------------------------------------------------
# Steady state
# ---------------------------------------------------------------------------------------------

#' Steady state (A* = 1). Ratios come from the Euler equation and the resource constraint;
#' the level of N* comes from the labour-market condition.
rbc_steady_state <- function(p) {
  with(p, {
    KN <- (alpha / (1 / beta - (1 - delta)))^(1 / (1 - alpha))      # K*/N*
    YK <- KN^(alpha - 1)                                            # Y*/K*
    CK <- YK - delta                                                # C*/K*
    N  <- ((1 - alpha) * KN^alpha / (CK * KN)^sigma)^(1 / (sigma + varphi))
    K  <- KN * N
    psi <- if (isTRUE(euler_factor)) 1 - beta * (1 - delta) else 1
    list(KN = KN, YK = YK, CK = CK,
         YC = YK / CK, KC = 1 / CK, CY = CK / YK, IY = delta / YK,
         psi = psi,
         levels = c(Y = YK * K, C = CK * K, K = K, N = N, I = delta * K))
  })
}

# Coefficients shared by both solvers.
# Labour market:  a_t + alpha k_{t-1} - alpha n_t = sigma c_t + varphi n_t
#   => n_t = (a_t + alpha k_{t-1} - sigma c_t) / (alpha + varphi)
# Production:     y_t = a_t + alpha k_{t-1} + (1 - alpha) n_t = dk k_{t-1} + da a_t + dc c_t
.rbc_blocks <- function(p, ss) {
  with(p, {
    g  <- alpha + varphi
    list(g  = g,
         dk = alpha + (1 - alpha) * alpha / g,
         da = 1 + (1 - alpha) / g,
         dc = -(1 - alpha) * sigma / g)
  })
}

# Rows of the five variables (k, c, n, y, i) as functions of the state (k_{t-1}, a_t).
.rbc_rows <- function(p, b, P_kk, P_ka, P_ck, P_ca) {
  h_k <- c(P_kk, P_ka)
  h_c <- c(P_ck, P_ca)
  h_n <- (c(p$alpha, 1) - p$sigma * h_c) / b$g
  h_y <- c(p$alpha, 1) + (1 - p$alpha) * h_n
  h_i <- (h_k - (1 - p$delta) * c(1, 0)) / p$delta     # from K_t = I_t + (1 - delta) K_{t-1}, I* = delta K*
  H <- rbind(k = h_k, c = h_c, n = h_n, y = h_y, i = h_i)
  colnames(H) <- c("k_lag", "a")
  H
}

# ---------------------------------------------------------------------------------------------
# Solver 1: method of undetermined coefficients
# ---------------------------------------------------------------------------------------------

#' Guess c_t = P_ck k_{t-1} + P_ca a_t and k_t = P_kk k_{t-1} + P_ka a_t, substitute into the
#' resource constraint (R) and the Euler equation (E), and match coefficients.
#'   k_{t-1} terms: P_kk = a0 + a1 P_ck (from R), then a quadratic in P_ck (from E): keep the stable root.
#'   a_t terms:     two linear equations in (P_ca, P_ka).
#' Returns the decision rules H (rows k, c, n, y, i; columns k_lag, a), the state transition F, and details.
rbc_solve <- function(p) {
  ss <- rbc_steady_state(p)
  b  <- .rbc_blocks(p, ss)
  with(c(p, ss, b), {
    # (R) k_{t-1} terms: KC P_kk = YC (dk + dc P_ck) + (1 - delta) KC - P_ck
    a0 <- (YC * dk + (1 - delta) * KC) / KC
    a1 <- (YC * dc - 1) / KC
    # (E) k_{t-1} terms: sigma P_ck - s P_ck P_kk - m P_kk = 0
    s  <- sigma * (1 + psi * (1 - alpha) / g)
    m  <- psi * (1 - alpha) * varphi / g
    A2 <- -s * a1
    A1 <- sigma - s * a0 - m * a1
    A0 <- -m * a0
    roots <- polyroot(c(A0, A1, A2))                 # polyroot takes increasing powers
    if (any(abs(Im(roots)) > 1e-10)) stop("Complex roots: no real solution for these parameters.")
    roots <- Re(roots)
    P_kk_roots <- a0 + a1 * roots
    stable <- abs(P_kk_roots) < 1
    if (sum(stable) != 1) stop("Need exactly one stable root (Blanchard-Kahn); found ", sum(stable), ".")
    P_ck <- roots[stable]
    P_kk <- P_kk_roots[stable]

    # a_t terms of (R) and (E): two linear equations in (P_ca, P_ka)
    M <- rbind(c(YC * dc - 1, -KC),
               c(sigma * (1 - rho) - psi * (1 - alpha) * sigma * rho / g,
                 -sigma * P_ck - psi * (1 - alpha) + psi * (1 - alpha) * (alpha - sigma * P_ck) / g))
    rhs <- c(-YC * da, -psi * rho * (1 + (1 - alpha) / g))
    sol <- solve(M, rhs)
    P_ca <- sol[1]
    P_ka <- sol[2]

    H <- .rbc_rows(p, b, P_kk, P_ka, P_ck, P_ca)
    F <- rbind(c(P_kk, P_ka), c(0, rho))
    dimnames(F) <- list(c("k", "a_next"), c("k_lag", "a"))
    list(H = H, F = F, p = p, ss = ss, method = "undetermined coefficients",
         quadratic = c(A2 = A2, A1 = A1, A0 = A0),
         roots = data.frame(P_ck = roots, P_kk = P_kk_roots, stable = stable))
  })
}

# ---------------------------------------------------------------------------------------------
# Solver 2: Blanchard-Kahn (1980), an independent check
# ---------------------------------------------------------------------------------------------

#' Stack x_t = (k_{t-1}, a_t, c_t): two predetermined variables and one jump variable.
#' The model gives E_t x_{t+1} = A x_t. Blanchard-Kahn: A must have exactly one eigenvalue outside
#' the unit circle (one jump variable). The jump variable is pinned down by setting the unstable
#' combination w'x_t to zero, where w' is the matching row of the inverse eigenvector matrix.
rbc_solve_bk <- function(p) {
  ss <- rbc_steady_state(p)
  b  <- .rbc_blocks(p, ss)
  with(c(p, ss, b), {
    # (R): k_t as a function of x_t
    r_k <- c(YC * dk + (1 - delta) * KC, YC * da, YC * dc - 1) / KC
    # technology: E_t a_{t+1} = rho a_t
    r_a <- c(0, rho, 0)
    # (E) with E_t n_{t+1} = (E_t a_{t+1} + alpha k_t - sigma E_t c_{t+1}) / g, solved for E_t c_{t+1}
    s   <- sigma * (1 + psi * (1 - alpha) / g)
    r_c <- (sigma * c(0, 0, 1) + psi * da * r_a + psi * (1 - alpha) * (alpha / g - 1) * r_k) / s
    A <- rbind(r_k, r_a, r_c)
    e <- eigen(A)
    unstable <- Mod(e$values) > 1
    if (sum(unstable) != 1) stop("Blanchard-Kahn condition fails: ", sum(unstable), " unstable eigenvalues.")
    W <- solve(e$vectors)
    w <- W[unstable, ]
    P_ck <- Re(-w[1] / w[3])
    P_ca <- Re(-w[2] / w[3])
    P_kk <- r_k[1] + r_k[3] * P_ck
    P_ka <- r_k[2] + r_k[3] * P_ca
    H <- .rbc_rows(p, b, P_kk, P_ka, P_ck, P_ca)
    F <- rbind(c(P_kk, P_ka), c(0, rho))
    dimnames(F) <- list(c("k", "a_next"), c("k_lag", "a"))
    list(H = H, F = F, p = p, ss = ss, method = "Blanchard-Kahn", A = A, eigenvalues = e$values)
  })
}

# ---------------------------------------------------------------------------------------------
# Impulse responses and moments
# ---------------------------------------------------------------------------------------------

#' Impulse responses to a one-time shock eps_0 = shock (then eps_t = 0), in percent.
#' shock = "sd" uses one standard deviation, sqrt(var_eps), as Dynare does by default.
rbc_irf <- function(sol, shock = 0.01, horizon = 40) {
  if (identical(shock, "sd")) shock <- sqrt(sol$p$var_eps)
  state <- c(0, shock)
  out <- matrix(NA_real_, horizon, 6, dimnames = list(NULL, c(rownames(sol$H), "a")))
  for (t in seq_len(horizon)) {
    out[t, ] <- c(sol$H %*% state, state[2])
    state <- sol$F %*% state
  }
  data.frame(quarter = 0:(horizon - 1), 100 * out)
}

#' Unconditional moments of the log deviations (no filter).
#' Var(state) solves Sigma = F Sigma F' + Q; then Var(x) = h Sigma h', Cov(x_t, x_{t-1}) = h F Sigma h'.
rbc_moments <- function(sol, var_eps = sol$p$var_eps) {
  F <- sol$F
  H <- sol$H
  Q <- matrix(c(0, 0, 0, var_eps), 2)
  Sigma <- matrix(solve(diag(4) - kronecker(F, F), as.vector(Q)), 2)
  V0 <- H %*% Sigma %*% t(H)
  V1 <- H %*% F %*% Sigma %*% t(H)
  sdv <- sqrt(diag(V0))
  data.frame(variable = rownames(H),
             sd_pct = 100 * sdv,
             rel_to_y = sdv / sdv["y"],
             autocorr1 = diag(V1) / diag(V0),
             corr_y = V0[, "y"] / (sdv * sdv["y"]),
             row.names = NULL)
}

#' Hodrick-Prescott cycle operator: cycle = (I - (I + lambda D'D)^{-1}) x.
hp_cycle_matrix <- function(n, lambda = 1600) {
  D <- diff(diag(n), differences = 2)
  diag(n) - solve(diag(n) + lambda * crossprod(D))
}

#' Simulate the model and return the five variables (log deviations) for n_obs quarters.
rbc_simulate <- function(sol, n_obs = 200, burn = 200, var_eps = sol$p$var_eps) {
  state <- c(0, 0)
  X <- matrix(NA_real_, n_obs, nrow(sol$H), dimnames = list(NULL, rownames(sol$H)))
  eps <- rnorm(n_obs + burn, 0, sqrt(var_eps))
  for (t in seq_len(n_obs + burn)) {
    state <- sol$F %*% state + c(0, eps[t])
    if (t > burn) X[t - burn, ] <- sol$H %*% state
  }
  X
}

#' HP-filtered moments: mean over n_rep simulated samples of n_obs quarters (lambda = 1600).
rbc_hp_moments <- function(sol, n_obs = 200, n_rep = 200, burn = 200, lambda = 1600, seed = 1,
                           var_eps = sol$p$var_eps) {
  set.seed(seed)
  C <- hp_cycle_matrix(n_obs, lambda)
  k <- nrow(sol$H)
  stats <- array(NA_real_, c(n_rep, 3, k))
  for (r in seq_len(n_rep)) {
    cyc <- C %*% rbc_simulate(sol, n_obs, burn, var_eps)
    stats[r, 1, ] <- apply(cyc, 2, sd)
    stats[r, 2, ] <- sapply(seq_len(k), function(j) cor(cyc[-1, j], cyc[-n_obs, j]))
    stats[r, 3, ] <- sapply(seq_len(k), function(j) cor(cyc[, j], cyc[, "y"]))
  }
  m <- apply(stats, c(2, 3), mean)
  data.frame(variable = rownames(sol$H),
             sd_pct = 100 * m[1, ],
             rel_to_y = m[1, ] / m[1, which(rownames(sol$H) == "y")],
             autocorr1 = m[2, ],
             corr_y = m[3, ],
             row.names = NULL)
}

# ---------------------------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------------------------

#' Five panels (k, c, n, y, i) plus the technology path. Pass a second IRF in `compare` to overlay it.
plot_irf <- function(irf, compare = NULL, labels = c("baseline", "comparison"),
                     ylab = "% deviation from steady state") {
  titles <- c(k = "Capital k", c = "Consumption c", n = "Labour n", y = "Output y",
              i = "Investment i", a = "Technology a (the shock)")
  op <- par(mfrow = c(2, 3), mar = c(4.2, 4.4, 2.6, 1), cex.main = 1.3, cex.lab = 1.1, cex.axis = 1.05)
  on.exit(par(op))
  for (v in names(titles)) {
    rng <- range(c(irf[[v]], if (!is.null(compare)) compare[[v]], 0))
    plot(irf$quarter, irf[[v]], type = "l", lwd = 2, col = "#1f5f99", ylim = rng,
         main = titles[v], xlab = "quarters after the shock", ylab = ylab)
    if (!is.null(compare)) lines(compare$quarter, compare[[v]], lwd = 2, lty = 2, col = "#c0504d")
    abline(h = 0, col = "grey60")
    if (v == "a" && !is.null(compare))
      legend("topright", legend = labels, lwd = 2, lty = c(1, 2), col = c("#1f5f99", "#c0504d"),
             bty = "n", cex = 0.85)
  }
  invisible(NULL)
}
