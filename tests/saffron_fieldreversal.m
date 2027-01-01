function ok = test() %#ok<FNDEF>

% Subspace engine, powder: with a nuclear quadrupole interaction, the
% signals of the field directions n and -n differ (complex-conjugated
% eigenvectors). A partial-sphere grid (Ci) must give the same signal as the
% full sphere (C1), for the shortcuts found by fieldReversalShortcut (two-pulse
% ESEEM: real part, HYSCORE: conjugate transpose) and for orientations computed a
% second time with the field reversed (finite pulses, sequences that are
% not mirror symmetric, point-by-point dimensions that break the symmetry
% of two-pulse ESEEM at other points: a delay increment outside the binning schemes,
% and non-linear delay values).

Sys.Nucs = '14N';
Sys.A = [1.6 1.9 2.6];  % MHz
Sys.AFrame = [0.3 0.5 0.2];
Sys.Q = [0.9 0.6];  % MHz

Base.Field = 324.9;  % mT

Opt.Method = 'subspace';
Opt.GridSize = 7;

p90.Flip = pi/2;
p180.Flip = pi;
f90 = p90; f90.tp = 0.016;  % µs
f180 = p180; f180.tp = 0.032;  % µs
dt = 0.05;  % µs

tau = (0:15)*dt;  % µs
E = Base; E.Sequence = {p90 tau p180 tau}; E.Pathways = '+-';
Exps{1} = E;
[t1,t2] = ndgrid((0:7)*dt);  % µs
E = Base; E.Sequence = {p90 0.15 p90 t1 p180 t2 p90 0.15}; E.Pathways = '+00-';
Exps{2} = E;
tau = 0.1 + (0:15)*dt;  % µs
E = Base; E.Sequence = {f90 tau f180 tau};
Exps{3} = E;
E = Base; E.Sequence = {p90 0.15 p90 0.1 p180 tau p90 0.15};
Exps{4} = E;
% Two-pulse ESEEM with a point-by-point first dimension
E2p = Base;
E2p.Pathways = '+-';
[t1,t] = ndgrid((0:3)*0.03,(0:15)*dt);  % both dimensions change the first interval
E = E2p; E.Sequence = {p90 0.12+t1+t p180 0.12+t};
Exps{5} = E;
[t1,t] = ndgrid([0 0.03 0.1 0.25],(0:15)*dt);  % uneven values
E = E2p; E.Sequence = {p90 0.12+t1+t p180 0.12+t};
Exps{6} = E;

for k = 1:numel(Exps)
  Opt.GridSymmetry = 'Ci';
  Opt.GridFrame = [0 0 0];
  [~,yPartial] = saffron(Sys,Exps{k},Opt);
  Opt.GridSymmetry = 'C1';
  [~,yFull] = saffron(Sys,Exps{k},Opt);
  ok(k) = areequal(yPartial,yFull,1e-10,'rel');
end

% without the first dimension, the shortcut applies to this experiment, so
% the cases above test that the point-by-point dimensions disable it
tau = 0.12 + (0:15)*dt;
E = E2p; E.Sequence = {p90 tau p180 tau};
Opt.GridSymmetry = 'Ci';
[~,~,info] = saffron(Sys,E,Opt);
ok(end+1) = info.reversedField=="conj";

end
