function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% Check whether resfreqs_matrix handles g strain correctly.


Sys.S = 1/2;
Sys.g = 2;
Sys.StrainPars = {'g'};
Sys.StrainFWHM = 0.01;

Exp.Field = 350;
Exp.mwFreq = [9.4 10];

[x,y] = pepper(Sys,Exp);
y = y/max(y);

if opt.Display
  plot(x,y,x,olddata.y);
  legend('new','old');
end
data.y = y;

if ~isempty(olddata)
  ok = areequal(y,olddata.y,1e-3,'abs');
else
  ok = [];
end

