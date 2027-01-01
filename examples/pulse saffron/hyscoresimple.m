% HYSCORE of S=1/2 with a 14N nucleus (saffron)
%==========================================================================

clear, clc, clf

% Spin system with S=1/2 and one 14N nucleus
Sys.Nucs = '14N';
Sys.A_ = [0.8 0.5];  % aiso and T, MHz
Sys.Q = 0.4;         % e^2Qq/h, MHz

% HYSCORE experiment: pi/2 - tau - pi/2 - t1 - pi - t2 - pi/2 - tau - echo
p90.Flip = pi/2;     % ideal pulses, rad
p180.Flip = pi;
tau = 0.080;         % µs
[t1,t2] = ndgrid((0:255)*0.120);  % swept delays, µs
Exp.Field = 330;     % mT
Exp.Sequence = {p90 tau p90 t1 p180 t2 p90 tau};
Exp.Pathways = 'echo';  % only the HYSCORE echo

% Increase number of orientations to get smooth powder average
Opt.GridSize = 181;   % 181 orientations over 90 degrees = 0.5 degrees increment

% Simulate and plot HYSCORE time-domain traces and spectrum
saffron(Sys,Exp,Opt);
