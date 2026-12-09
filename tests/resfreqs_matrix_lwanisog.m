function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% Check whether resfreqs_matrix handles lwAnisoG correctly.

clear Sys Exp
Sys.S = 1/2;
Sys.g = [2 2.05 2.1];
Sys.lwAnisoG = [10 40 100];

Exp.Field = 350;
Exp.mwFreq = [9.5 10.5];

y = pepper(Sys,Exp);
y = y/max(y);

data.y = y;

if ~isempty(olddata)
  ok = areequal(y,olddata.y,1e-3,'abs');
else
  ok = [];
end

