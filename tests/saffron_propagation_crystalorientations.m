function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% Spin system
Sys.S = 1/2;
Sys.g = 1.898468237763169;
Sys.Nucs = '1H';
Sys.A_ = [5 2];

% Experiment
p90.Flip = pi/2;
tau = 0.1;  % µs
T = 0.5 + (0:9)*0.01;  % µs
Exp.Sequence = {p90 tau p90 T p90 tau};
Exp.Pathways = '+0-';
Exp.Field = 350;  % mT

Exp.DetWindow = [-0.05 0.05];  % µs
Exp.DetTimeStep = 1.075e-4;  % µs
Exp.mwFreq = 9.3;  % GHz

Exp.MolFrame = [0 0 0];
Exp.SampleFrame = [0 -pi/2 0];
Opt.Method = 'fullspace';
[x1, y1] = saffron(Sys,Exp,Opt);

data.x1 = x1;
data.y1 = y1;

Exp.SampleFrame = [0 -pi/2 0; 0 0 0];
[x2, y2] = saffron(Sys,Exp,Opt);

data.x2 = x2;
data.y2 = y2;

if ~isempty(olddata)
  ok(1) = areequal(y1,olddata.y1,1e-3,'abs');
  ok(2) = areequal(y2,olddata.y2,1e-3,'abs');
else
  ok = [];
end

if opt.Display
  subplot(2,1,1);
  plot(x1{2},real(y1),x1{2},real(olddata.y1),'.')';
  subplot(2,1,2);
  plot(x2{2},real(y2),x2{2},real(olddata.y2),'.')';
end
