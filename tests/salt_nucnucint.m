function [ok,data] = test(opt,olddata) %#ok<FNDEF>

%===============================================================================
% Make sure nuclear-nuclear splitting appears in ENDOR spectrum
%===============================================================================

Sys.Nucs = '1H,1H';
Sys.A = [5 10]; % MHz
Sys.nn = 0.2;
Sys.lwEndor = 0.1; % MHz

Exp.Field = 1200; % mT
Exp.rfFreq = [40 60]; % MHz
Exp.nPoints = 2000;

Opt.Method = 'matrix';

[nu,spc] = salt(Sys,Exp,Opt);

if opt.Display
  plot(olddata.nu,olddata.spc,nu,spc);
  legend('old','new');
  legend boxoff
end

data.nu = nu;
data.spc = spc;

if ~isempty(olddata)
  ok = areequal(olddata.spc,spc,1e-5,'abs');
else
  ok = [];
end

