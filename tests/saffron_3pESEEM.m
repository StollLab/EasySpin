function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% the original data sets to compare to where created with the old saffron

Sys.S = 1/2;
Sys.Nucs = '1H';
Sys.A_ = [5 2];

dt = 0.01;
tau = 0.1;
nPoints = 120;
Field = 350;

Opt.GridSize = 20;

%--- Tests

p90.Flip = pi/2;
T = (0:nPoints-1)*dt;
Exp.Sequence = {p90 tau p90 T p90 tau};
Exp.Pathways = '+0-';
Exp.Field = Field;

[x1, y1] = saffron(Sys,Exp,Opt);

data.x1 = x1;
data.y1 = y1;

if ~isempty(olddata)
  ok = areequal(x1,olddata.x1,1e-4,'abs') && areequal(y1,olddata.y1,1e-4,'abs');
else
  ok = [];
end

