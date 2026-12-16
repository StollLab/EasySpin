function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% Test whether salt() can handle systems
% with a mixture of magnetic and non-magnetic isotopes

Sys.Nucs = 'Ti';
Sys.A = 10;
Sys.lwEndor = 1;

Exp.Field = 350;
Exp.rfFreq = [0 50];

[rf,spec] = salt(Sys,Exp);

if opt.Display
  plot(rf,spec,rf,olddata.spec);
  legend('new','old')
end

if isempty(olddata)
  ok = [];
else
  ok = areequal(spec,olddata.spec,1e-10,'abs');
end

data.spec = spec;
