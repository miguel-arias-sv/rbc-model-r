// rbc_nonlinear.mod
// The same RBC model written in its original, nonlinear form. Dynare takes the first-order approximation
// itself. Each variable is the LOG of its level (y = log Y, ...), so Dynare's results are log deviations,
// directly comparable with the log-linear model and with R. The factor psi = 1 - beta(1 - delta) of the
// log-linear Euler equation appears automatically.
// Run from this folder:  dynare rbc_nonlinear

var y c k n a inv;
varexo e;
parameters sigma alpha beta delta varphi rho;

// Calibration A (for calibration B: varphi = 5, and var e = 0.0129 in the shocks block)
sigma  = 2;
alpha  = 0.36;
beta   = 0.99;
delta  = 0.028;
varphi = 2;
rho    = 0.9;

model;
  // (1) labour market
  (1-alpha)*exp(a)*exp(k(-1))^alpha*exp(n)^(-alpha) = exp(c)^sigma*exp(n)^varphi;
  // (2) Euler equation, in the form  alpha*A(+1)*K^(alpha-1)*N(+1)^(1-alpha) + 1 - delta = (1/beta)*(C(+1)/C)^sigma
  alpha*exp(a(+1))*exp(k)^(alpha-1)*exp(n(+1))^(1-alpha) + 1 - delta = (1/beta)*(exp(c(+1))/exp(c))^sigma;
  // (3) goods market
  exp(y) = exp(c) + exp(inv);
  // (4) production
  exp(y) = exp(a)*exp(k(-1))^alpha*exp(n)^(1-alpha);
  // (5) technology: log A = rho log A(-1) + e
  a = rho*a(-1) + e;
  // (6) capital accumulation
  exp(k) = exp(inv) + (1-delta)*exp(k(-1));
end;

steady_state_model;
  KN  = (alpha / (1/beta - (1 - delta)))^(1/(1 - alpha));
  CK  = KN^(alpha - 1) - delta;
  N   = ((1 - alpha)*KN^alpha / (CK*KN)^sigma)^(1/(sigma + varphi));
  a   = 0;
  n   = log(N);
  k   = log(KN*N);
  c   = log(CK*KN*N);
  y   = log(KN^alpha*N);
  inv = log(delta*KN*N);
end;

shocks;
  var e = 0.075;
end;

steady;
check;

stoch_simul(order = 1, irf = 40) k c n y inv;

verbatim;
  rbc_export_results;
end;
