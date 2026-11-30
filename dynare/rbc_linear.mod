// rbc_linear.mod
// The log-linear RBC model of this repository, written for Dynare (MATLAB or Octave).
// Variables are log deviations from the steady state, so the steady state is zero.
// Run from this folder:  dynare rbc_linear
// It writes output/rbc_linear_decision_rules.csv and output/rbc_linear_irfs.csv,
// which the page "R vs MATLAB/Dynare" compares with the R solution.

var y c k n a inv;
varexo e;
parameters sigma alpha beta delta varphi rho psi YK KC YC;

// Calibration A (for calibration B: varphi = 5, and var e = 0.0129 in the shocks block)
sigma  = 2;
alpha  = 0.36;
beta   = 0.99;
delta  = 0.028;
varphi = 2;
rho    = 0.9;

// Steady-state ratios
YK = (1/beta - (1 - delta)) / alpha;   // Y*/K* = (K*/N*)^(alpha-1)
KC = 1 / (YK - delta);                 // K*/C*
YC = YK * KC;                          // Y*/C*

// Factor of the log-linear Euler equation. Set psi = 1 to drop it (the shortcut discussed in the appendix).
psi = 1 - beta * (1 - delta);

model(linear);
  a + alpha*(k(-1) - n) = sigma*c + varphi*n;                          // (1) labour market
  0 = sigma*(c - c(+1)) + psi*(a(+1) - (1-alpha)*k + (1-alpha)*n(+1)); // (2) Euler equation
  c = YC*y - KC*k + (1-delta)*KC*k(-1);                                // (3) goods market
  y = a + alpha*k(-1) + (1-alpha)*n;                                   // (4) production
  a = rho*a(-1) + e;                                                   // (5) technology
  inv = (k - (1-delta)*k(-1)) / delta;                                 // (6) investment
end;

shocks;
  var e = 0.075;
end;

steady;
check;

// order = 1: first-order solution. Default output: decision rules, theoretical (unfiltered) moments,
// autocorrelations, and impulse responses to a ONE-STANDARD-DEVIATION shock.
// If Octave freezes while drawing the figures: graphics_toolkit('gnuplot'), or add the option nograph.
stoch_simul(order = 1, irf = 40) k c n y inv;

verbatim;
  rbc_export_results;
end;
