function [ok,data] = test(opt,olddata)

Sys.Nucs = '14N';
Sys.A = [-1 -1 2]*0.5+0.8;
Sys.Q = 1;

Exp.Field = 330;

% User-defined HYSCORE experiment
tau = 0.080;  % µs
t0 = 0;  % µs
p90.Flip = pi/2;
p180.Flip = pi;
[t1,t2] = ndgrid(t0+(0:199)*0.1);  % µs
Exp.Sequence = {p90 tau p90 t1 p180 t2 p90 tau};
Exp.Pathways = 'echo';
Exp.DetPhase = 0;  % as in the reference data

Opt.Verbosity = 0;
y = saffron(Sys,Exp,Opt);

data.y = y;

if ~isempty(olddata)
  ok = areequal(y,olddata.y,1e-4,'abs');
else
  ok = [];
end
