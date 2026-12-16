function ok = test() %#ok<FNDEF>

% Assure that running esfit and pepper using Levenberg-Marquardt algorithm 
% is successful and yields a good fit.

% Do not test if Optimization Toolbox is not installed
if exist('lsqnonlin','file')~=2
  ok = true;
  return
end

fitAlg = 'lsqnonlin';
dataMethod = 'fcn';

Sys.g = [2 2.1];
Sys.lw = 10;

Exp.Field = 350;
Exp.mwFreq = [9.5 10.5];

spc = pepper(Sys,Exp);

Vary.g = [0.02 0.02]; 

FitOpt.Verbosity = 0;

FitOpt.Method = [fitAlg ' ' dataMethod];
result = esfit(spc,@pepper,{Sys,Exp},{Vary},FitOpt);
rmsd = result.rmsd/max(result.fit);

ok = rmsd<1e-10;
