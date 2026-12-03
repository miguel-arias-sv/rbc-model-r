"""Builds notebook/rbc_libraries_python.ipynb (Python, for Google Colab).

    python tools/build_python_notebook.py
    jupyter nbconvert --to notebook --execute --inplace notebook/rbc_libraries_python.ipynb

The second line runs the notebook so that GitHub and Colab show the results before anyone presses Run.
"""
from pathlib import Path

import nbformat as nbf

SITE = "https://miguel-arias-sv.github.io/rbc-model-r/"
cells = []
md = lambda s: cells.append(nbf.v4.new_markdown_cell(s.strip()))
code = lambda s: cells.append(nbf.v4.new_code_cell(s.strip()))

md(f"""
# A real business cycle model in Python: by hand and with a library

**Miguel Arias Rodas**. An exercise from my graduate coursework in Economics.

The same RBC model as on the website ([{SITE}]({SITE})), solved twice in Python:

1. **By hand**: the method of undetermined coefficients (one quadratic, two linear equations), in a few lines of NumPy.
2. **With a library**: [linearsolve](https://pypi.org/project/linearsolve/), which starts from the *nonlinear*
   equations and does the steady state, the log-linearization and the solution itself.

Both give the same decision rules. **To run it:** *Runtime > Run all*. Then move the sliders at the end.
""")

md("""
## The dictionary: symbols and names

| Symbol | Meaning | In this notebook |
|---|---|---|
| $\\sigma$ | utility curvature (inverse elasticity of substitution) | `sigma` |
| $\\alpha$ | capital share | `alpha` |
| $\\beta$ | discount factor | `beta` |
| $\\delta$ | depreciation rate | `delta` |
| $\\varphi$ | inverse Frisch elasticity of labour supply | `varphi` |
| $\\rho$ | persistence of technology | `rho` |
| $\\sigma_\\varepsilon^2$ | variance of the technology shock | `var_eps` |
| $K_{t-1}$ | capital **used** in period $t$ (the state) | `cur.k` in linearsolve, column `k_lag` here |
| $K_t$ | capital **chosen** in period $t$ | `fwd.k` in linearsolve, row `k` here |
| $A_t$ | technology | `a` (a level in linearsolve, steady state 1) |

Lowercase letters in the results are percent deviations from the steady state, $x_t = \\log(X_t/X_*)$.
""")

code("""
# Install linearsolve if it is missing (Colab does not have it)
try:
    import linearsolve as ls
except ImportError:
    %pip install -q linearsolve
    import linearsolve as ls

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.linalg import solve_discrete_lyapunov

# linearsolve 3.6.3 calls Series.ravel(), which pandas 3 removed: put it back (harmless on pandas 2)
if not hasattr(pd.Series, "ravel"):
    pd.Series.ravel = lambda self, *args, **kwargs: self.to_numpy().ravel()

CALIBRATION_A = dict(sigma=2.0, alpha=0.36, beta=0.99, delta=0.028, varphi=2.0, rho=0.9, var_eps=0.075)
CALIBRATION_B = dict(CALIBRATION_A, varphi=5.0, var_eps=0.0129)
VARS = ["k", "c", "n", "y", "i"]
""")

md("""
## 1. By hand: undetermined coefficients

Guess $c_t = P_{ck}k_{t-1} + P_{ca}a_t$ and $k_t = P_{kk}k_{t-1} + P_{ka}a_t$, substitute into the log-linear resource
constraint and Euler equation, and match coefficients. The $k_{t-1}$ terms give a quadratic in $P_{ck}$ (keep the root
with $|P_{kk}|<1$); the $a_t$ terms give two linear equations. The website derives every line.
""")

code("""
def solve_by_hand(p, keep_psi=True):
    sigma, alpha, beta, delta, varphi, rho = (p[x] for x in ["sigma", "alpha", "beta", "delta", "varphi", "rho"])
    KN = (alpha / (1 / beta - (1 - delta))) ** (1 / (1 - alpha))      # K*/N*
    YK = KN ** (alpha - 1); CK = YK - delta; YC = YK / CK; KC = 1 / CK
    psi = 1 - beta * (1 - delta) if keep_psi else 1.0
    g = alpha + varphi
    dk, da, dc = alpha + (1 - alpha) * alpha / g, 1 + (1 - alpha) / g, -(1 - alpha) * sigma / g
    # k_{t-1} terms: P_kk = a0 + a1 P_ck, and a quadratic in P_ck
    a0, a1 = (YC * dk + (1 - delta) * KC) / KC, (YC * dc - 1) / KC
    s, m = sigma * (1 + psi * (1 - alpha) / g), psi * (1 - alpha) * varphi / g
    roots = np.roots([-s * a1, sigma - s * a0 - m * a1, -m * a0]).real
    stable = [r for r in roots if abs(a0 + a1 * r) < 1]
    assert len(stable) == 1, "need exactly one stable root (Blanchard-Kahn)"
    P_ck = stable[0]; P_kk = a0 + a1 * P_ck
    # a_t terms: two linear equations in (P_ca, P_ka)
    M = np.array([[YC * dc - 1, -KC],
                  [sigma * (1 - rho) - psi * (1 - alpha) * sigma * rho / g,
                   -sigma * P_ck - psi * (1 - alpha) + psi * (1 - alpha) * (alpha - sigma * P_ck) / g]])
    P_ca, P_ka = np.linalg.solve(M, [-YC * da, -psi * rho * (1 + (1 - alpha) / g)])
    h_k, h_c = np.array([P_kk, P_ka]), np.array([P_ck, P_ca])
    h_n = (np.array([alpha, 1]) - sigma * h_c) / g
    h_y = np.array([alpha, 1]) + (1 - alpha) * h_n
    h_i = (h_k - (1 - delta) * np.array([1, 0])) / delta
    return pd.DataFrame([h_k, h_c, h_n, h_y, h_i], index=VARS, columns=["k_lag", "a"])

hand = solve_by_hand(CALIBRATION_A)
hand.round(4)
""")

md("""
## 2. With a library: linearsolve

You write each equilibrium condition as *left side minus right side* (it must equal zero), in its **original,
nonlinear** form. `fwd.x` is next period's value, `cur.x` this period's. With `log_linear=True` the results are
percent deviations, like the hand solution.
""")

code("""
def equations(fwd, cur, p):
    return np.array([
        p.beta * fwd.c**(-p.sigma) * (p.alpha * fwd.a * fwd.k**(p.alpha - 1) * fwd.n**(1 - p.alpha) + 1 - p.delta)
        - cur.c**(-p.sigma),                                                                   # (2) Euler
        (1 - p.alpha) * cur.a * cur.k**p.alpha * cur.n**(-p.alpha) - cur.c**p.sigma * cur.n**p.varphi,  # (1) labour
        cur.a * cur.k**p.alpha * cur.n**(1 - p.alpha) - cur.y,                                 # (4) production
        cur.y - cur.c - cur.i,                                                                 # (3) goods market
        cur.i + (1 - p.delta) * cur.k - fwd.k,                                                 # (6) capital
        cur.a**p.rho - fwd.a,                                                                  # (5) technology
    ])

def solve_with_linearsolve(p):
    params = pd.Series({x: p[x] for x in ["sigma", "alpha", "beta", "delta", "varphi", "rho"]})
    m = ls.model(equations=equations, exo_states=["a"], endo_states=["k"], costates=["c", "n", "y", "i"],
                 parameters=params)
    m.compute_ss(guess=[1, 25, 2, 0.76, 2.7, 0.7])          # order: exo states, endo states, costates
    m.approximate_and_solve(log_linear=True)
    # m.p moves the states (a, k); m.f gives c, n, y, i from the states. Columns (a, k) -> (k_lag, a)
    rules = pd.DataFrame(np.vstack([m.p[1], m.f]), index=VARS, columns=["a", "k_lag"])[["k_lag", "a"]]
    return m, rules

model, lib = solve_with_linearsolve(CALIBRATION_A)
print("Steady state (levels):")
print(model.ss.round(4).to_string())
lib.round(4)
""")

md("## 3. Side by side")

code("""
side = pd.concat({"by hand": hand, "linearsolve": lib}, axis=1)
print(f"Largest difference over all ten coefficients: {np.abs(hand.values - lib.values).max():.1e}")
side.round(4)
""")

md("""
## 4. Impulse responses and moments

The state $(k_{t-1}, a_t)$ moves with $F = \\begin{pmatrix}P_{kk} & P_{ka}\\\\ 0 & \\rho\\end{pmatrix}$. Unconditional
moments come from $\\Sigma = F\\Sigma F' + Q$ (a discrete Lyapunov equation), with no simulation.
""")

code("""
def irf(rules, rho, shock=0.01, horizon=40):
    F = np.array([[rules.loc["k", "k_lag"], rules.loc["k", "a"]], [0, rho]])
    state, out = np.array([0.0, shock]), []
    for _ in range(horizon):
        out.append(np.append(rules.values @ state, state[1]))
        state = F @ state
    return pd.DataFrame(100 * np.array(out), columns=VARS + ["a"])

def moments(rules, rho, var_eps):
    F = np.array([[rules.loc["k", "k_lag"], rules.loc["k", "a"]], [0, rho]])
    S = solve_discrete_lyapunov(F, np.diag([0, var_eps]))
    H = rules.values
    V0, V1 = H @ S @ H.T, H @ F @ S @ H.T
    sd = np.sqrt(np.diag(V0)); iy = VARS.index("y")
    return pd.DataFrame({"std. dev. (%)": 100 * sd, "relative to y": sd / sd[iy],
                         "autocorrelation": np.diag(V1) / np.diag(V0), "corr. with y": V0[:, iy] / (sd * sd[iy])},
                        index=VARS)

TITLES = dict(k="Capital k", c="Consumption c", n="Hours n", y="Output y", i="Investment i", a="Technology a (the shock)")

def plot_irfs(r, base=None):
    fig, axes = plt.subplots(2, 3, figsize=(12, 6), constrained_layout=True)
    for ax, v in zip(axes.flat, TITLES):
        ax.plot(r[v], color="#1f5f99", lw=2, label="your parameters")
        if base is not None:
            ax.plot(base[v], color="#c0504d", lw=1.5, ls="--", label="calibration A")
        ax.axhline(0, color="grey", lw=0.8); ax.set_title(TITLES[v]); ax.set_xlabel("quarters after the shock")
    axes[0, 0].set_ylabel("% deviation from steady state"); axes[1, 0].set_ylabel("% deviation from steady state")
    if base is not None:
        axes[1, 2].legend(frameon=False)
    plt.show()

irf_A = irf(lib, CALIBRATION_A["rho"])
plot_irfs(irf_A)
moments(lib, CALIBRATION_A["rho"], CALIBRATION_A["var_eps"]).round(3)
""")

md("""
## 5. Move the sliders

Each slider is one parameter, labelled with its symbol. The model is solved again with linearsolve and checked
against the hand solution every time you move one. The dashed red line is calibration A. (On the website the same
sliders run with no Python at all: [Explore with sliders](https://miguel-arias-sv.github.io/rbc-model-r/explore.html).)
""")

code("""
from ipywidgets import interact, FloatSlider

def explore(sigma, alpha, beta, delta, varphi, rho):
    p = dict(CALIBRATION_A, sigma=sigma, alpha=alpha, beta=beta, delta=delta, varphi=varphi, rho=rho)
    _, rules = solve_with_linearsolve(p)
    gap = np.abs(rules.values - solve_by_hand(p).values).max()
    print(f"linearsolve vs by hand: largest difference {gap:.1e}")
    print(rules.round(4).to_string())
    plot_irfs(irf(rules, rho), base=irf_A)

slider = lambda symbol, lo, hi, step, value: FloatSlider(min=lo, max=hi, step=step, value=value, description=symbol,
                                                          continuous_update=False, readout_format=".3f")
interact(explore,
         sigma=slider("σ", 0.5, 6, 0.1, 2), alpha=slider("α", 0.2, 0.6, 0.01, 0.36),
         beta=slider("β", 0.95, 0.995, 0.001, 0.99), delta=slider("δ", 0.01, 0.1, 0.001, 0.028),
         varphi=slider("φ", 0, 10, 0.1, 2), rho=slider("ρ", 0, 0.99, 0.01, 0.9));
""")

md(f"""
## Where to go next

- The derivation, step by step, and HP-filtered moments: [{SITE}]({SITE})
- The same model in the R package **dsge**, and a dictionary of names across tools:
  [Libraries in R and Python]({SITE}libraries.html)
- The Dynare version: [R vs MATLAB/Dynare]({SITE}r-vs-dynare.html)
""")

nb = nbf.v4.new_notebook()
nb.cells = cells
nb.metadata = {"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"},
               "language_info": {"name": "python"}, "colab": {"provenance": []}}
out = Path(__file__).resolve().parents[1] / "notebook" / "rbc_libraries_python.ipynb"
nbf.write(nb, out)
print("Wrote", out)
