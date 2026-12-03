# dsge_rbc.R
# The RBC model solved with the R package dsge (CRAN). You write the six equations in their original, nonlinear
# form; dsge finds the steady state, linearizes and solves (Klein's QZ method), like Dynare does.
#
#   install.packages("dsge")        # once
#   Rscript libraries/dsge_rbc.R    # from the repository folder
#
# Symbols -> names: sigma = sigma, alpha = alpha, beta = beta, delta = delta, varphi = varphi, rho = rho.
# Timing: in dsge, K is the capital the firm uses this period (K_{t-1} in our notation) and K(+1) is the
# capital chosen this period (our K_t). A is log technology (a_t), so exp(A) is the level A_t.

library(dsge)

# Calibration A (for calibration B: varphi = 5 and a shock variance of 0.0129)
sigma <- 2; alpha <- 0.36; beta <- 0.99; delta <- 0.028; varphi <- 2; rho <- 0.9

# A starting guess for the steady state (dsge refines it numerically)
KN <- (alpha / (1 / beta - (1 - delta)))^(1 / (1 - alpha))
CN <- KN^alpha - delta * KN
N  <- ((1 - alpha) * KN^alpha / CN^sigma)^(1 / (sigma + varphi))
guess <- c(C = CN * N, N = N, Y = KN^alpha * N, I = delta * KN * N, K = KN * N, A = 0)

rbc <- dsgenl_model(
  "C^(-sigma) = beta * C(+1)^(-sigma) * (alpha * exp(A(+1)) * K(+1)^(alpha - 1) * N(+1)^(1 - alpha) + 1 - delta)",  # (2) Euler
  "C^sigma * N^varphi = (1 - alpha) * exp(A) * K^alpha * N^(-alpha)",                                               # (1) labour
  "Y = exp(A) * K^alpha * N^(1 - alpha)",                                                                          # (4) production
  "I = Y - C",                                                                                                     # (3) goods market
  "K(+1) = I + (1 - delta) * K",                                                                                   # (6) capital
  "A(+1) = rho * A",                                                                                               # (5) technology
  observed = "Y", unobserved = c("C", "N", "I"),
  endo_state = "K", exo_state = "A",
  fixed = list(sigma = sigma, alpha = alpha, beta = beta, delta = delta, varphi = varphi, rho = rho),
  ss_guess = guess
)
sol <- solve_dsge(rbc, shock_sd = c(A = 0.01))

# dsge works in LEVELS: G gives dX_t for a change in each state, H moves the states (A, K) forward.
# A 1% change in K is dK = K*/100, and dA is already in logs, so the log-deviation coefficients
# (elasticities) are   P_xk = G[x, "K"] * K* / X*   and   P_xa = G[x, "A"] / X*.
ss <- sol$steady_state
G  <- sol$G
H  <- sol$H
to_logs <- function(dX_dK, dX_dA, X) c(k_lag = dX_dK * ss[["K"]] / X, a = dX_dA / X)
P <- rbind(
  k = to_logs(H["K", "K"], H["K", "A"], ss[["K"]]),   # capital chosen today: the state transition
  c = to_logs(G["C", "K"], G["C", "A"], ss[["C"]]),
  n = to_logs(G["N", "K"], G["N", "A"], ss[["N"]]),
  y = to_logs(G["Y", "K"], G["Y", "A"], ss[["Y"]]),
  i = to_logs(G["I", "K"], G["I", "A"], ss[["I"]])
)
print(round(P, 4))

# Save for the website and the checks
out <- file.path("libraries", "output")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.csv(data.frame(variable = rownames(P), P, row.names = NULL), file.path(out, "dsge_coefficients.csv"),
          row.names = FALSE)
cat("Saved", file.path(out, "dsge_coefficients.csv"), "\n")
