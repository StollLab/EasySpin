function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% Frequency sweep with pepper, g strain
clear Sys Exp
Sys.g = [2.05 2 1.95];
Sys.StrainPars = {'g(1)','g(2)','g(3)'};
Sys.StrainFWHM = [0.02 0.01 0.003];

Exp.Field = 340; % mT
Exp.mwFreq = [9 10]; % GHz

[x,y] = pepper(Sys,Exp);

data.y = y;

if ~isempty(olddata)
  ok = areequal(y/max(y),olddata.y/max(olddata.y),1e-4,'abs');
else
  ok = [];
end
