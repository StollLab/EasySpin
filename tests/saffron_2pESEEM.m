function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% Regression test: two-pulse ESEEM with ideal pulses

Sys.S = 1/2;
Sys.Nucs = '1H';
Sys.A_ = [5 2];

tau0 = 0;
dt = 0.010;  % µs
nPoints = 120;
Field = 350;  % mT

Opt.GridSize = 20;

p90.Flip = pi/2;
p180.Flip = pi;
tau = tau0 + (0:nPoints-1)*dt;
Exp.Sequence = {p90 tau p180 tau};
Exp.Field = Field;

[x1,y1] = saffron(Sys,Exp,Opt);

data.x1 = x1;
data.y1 = y1;

if ~isempty(olddata)
  ok = ...
    areequal(x1,olddata.x1,1e-4,'abs') && ...
    areequal(y1,olddata.y1,1e-4,'abs');
else
  ok = [];
end
