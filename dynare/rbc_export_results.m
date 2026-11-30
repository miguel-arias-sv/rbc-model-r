% rbc_export_results.m
% Called at the end of rbc_linear.mod and rbc_nonlinear.mod. Writes two small CSV files to output/:
%   <model>_decision_rules.csv : coefficient of each variable on each state, x(-1), and on the shock e
%   <model>_irfs.csv           : Dynare's impulse responses (one-standard-deviation shock), log deviations
% Works in MATLAB and Octave.

outdir = 'output';
if ~exist(outdir, 'dir')
  mkdir(outdir);
end
names = {'k', 'c', 'n', 'y', 'inv'};
endo = cellstr(M_.endo_names);
states = endo(oo_.dr.state_var);

fid = fopen(fullfile(outdir, [M_.fname '_decision_rules.csv']), 'w');
fprintf(fid, 'variable,regressor,coefficient\n');
for j = 1:numel(names)
  idx = find(strcmp(endo, names{j}));
  row = find(oo_.dr.order_var == idx);
  for s = 1:numel(states)
    fprintf(fid, '%s,%s(-1),%.15g\n', names{j}, states{s}, oo_.dr.ghx(row, s));
  end
  fprintf(fid, '%s,e,%.15g\n', names{j}, oo_.dr.ghu(row, 1));
end
fclose(fid);

fid = fopen(fullfile(outdir, [M_.fname '_irfs.csv']), 'w');
fprintf(fid, 'variable,quarter,response\n');
for j = 1:numel(names)
  r = oo_.irfs.([names{j} '_e']);
  for t = 1:numel(r)
    fprintf(fid, '%s,%d,%.15g\n', names{j}, t - 1, r(t));
  end
end
fclose(fid);

fprintf('Results written to %s\n', fullfile(pwd, outdir));
