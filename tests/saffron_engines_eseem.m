function ok = test() %#ok<FNDEF>

% The subspace and full-space engines give the same signals for ESEEM and
% HYSCORE with ideal pulses (powder, S = 1/2, one 1H). The residual
% differences come from the frequency binning of the pathways in the subspace
% engine (larger buffer expansion here) and the time step of the full-space
% engine.

Sys.Nucs = '1H';
Sys.A = [2 3 9];  % MHz
Sys.g = [2.0 2.01 2.02];

p90.Flip = pi/2;
p180.Flip = pi;
tau = 0.12;  % µs
t = (0:31)*0.02;  % µs
[t1,t2] = ndgrid((0:7)*0.02);  % µs

experiments = {
  {p90 tau+t p180 tau+t},             '+-'
  {p90 tau p90 t p90 tau},            '+0-'
  {p90 tau p90 t p180 t p90 tau},     '+00-'
  {p90 tau p90 t1 p180 t2 p90 tau},   '+00-'
  };

OptS.Method = 'subspace';
OptS.GridSize = 7;
OptS.Expand = 6;
OptF.Method = 'fullspace';
OptF.GridSize = 7;

tol = 5e-3;
for k = 1:size(experiments,1)
  Exp.Field = 350;  % mT
  Exp.mwFreq = 9.8;  % GHz
  Exp.Sequence = experiments{k,1};
  Exp.Pathways = experiments{k,2};
  [~,y1,info1] = saffron(Sys,Exp,OptS);
  [~,y2,info2] = saffron(Sys,Exp,OptF);
  ok(k) = areequal(y1,y2,tol,'rel') && strcmp(info1.Method,'subspace') && ...
    strcmp(info2.Method,'fullspace'); %#ok<AGROW>
end
