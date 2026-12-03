"""linearsolve_rbc.py

The RBC model solved with the Python package linearsolve (PyPI). You write the six equations in their original,
nonlinear form; linearsolve finds the steady state, log-linearizes and solves (Klein's QZ method), like Dynare does.

    pip install linearsolve                  # once
    python libraries/linearsolve_rbc.py      # from the repository folder

Symbols -> names: sigma = sigma, alpha = alpha, beta = beta, delta = delta, varphi = varphi, rho = rho.
Timing: cur.k is the capital the firm uses this period (K_{t-1} in our notation) and fwd.k is the capital chosen
this period (our K_t). Technology a is in LEVELS here (steady state 1), because log_linear=True takes logs of every
variable and the log of 0 does not exist.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import linearsolve as ls

# linearsolve 3.6.3 calls Series.ravel(), which pandas 3 removed: put it back (harmless on pandas 2).
if not hasattr(pd.Series, "ravel"):
    pd.Series.ravel = lambda self, *args, **kwargs: self.to_numpy().ravel()

# Calibration A (for calibration B: varphi = 5 and a shock variance of 0.0129)
p = pd.Series({"sigma": 2.0, "alpha": 0.36, "beta": 0.99, "delta": 0.028, "varphi": 2.0, "rho": 0.9})


def equations(fwd, cur, p):
    """Each line is 'left side - right side' of one equilibrium condition (it must equal 0)."""
    return np.array([
        p.beta * fwd.c**(-p.sigma) * (p.alpha * fwd.a * fwd.k**(p.alpha - 1) * fwd.n**(1 - p.alpha) + 1 - p.delta)
        - cur.c**(-p.sigma),                                                                   # (2) Euler
        (1 - p.alpha) * cur.a * cur.k**p.alpha * cur.n**(-p.alpha) - cur.c**p.sigma * cur.n**p.varphi,  # (1) labour
        cur.a * cur.k**p.alpha * cur.n**(1 - p.alpha) - cur.y,                                 # (4) production
        cur.y - cur.c - cur.i,                                                                 # (3) goods market
        cur.i + (1 - p.delta) * cur.k - fwd.k,                                                 # (6) capital
        cur.a**p.rho - fwd.a,                                                                  # (5) technology
    ])


m = ls.model(equations=equations, exo_states=["a"], endo_states=["k"], costates=["c", "n", "y", "i"], parameters=p)
m.compute_ss(guess=[1, 25, 2, 0.76, 2.7, 0.7])      # order: exo states, endo states, costates
m.approximate_and_solve(log_linear=True)

# m.p moves the states (a, k) forward; m.f gives the other variables (c, n, y, i) from the states.
# Columns are (a, k): reorder to (k_lag, a) to match the website.
P = pd.DataFrame(np.vstack([m.p[1], m.f]), index=["k", "c", "n", "y", "i"], columns=["a", "k_lag"])[["k_lag", "a"]]
print("Steady state:\n", m.ss.round(4), "\n")
print("Decision rules (log deviations):\n", P.round(4))

out = Path("libraries") / "output"
out.mkdir(parents=True, exist_ok=True)
P.rename_axis("variable").reset_index().to_csv(out / "linearsolve_coefficients.csv", index=False)
print("Saved", out / "linearsolve_coefficients.csv")
