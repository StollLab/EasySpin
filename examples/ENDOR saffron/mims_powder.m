% Mims ENDOR of a 1H (saffron)
%==========================================================================
% Powder Mims ENDOR spectrum of an S=1/2 coupled to one proton. The sequence is
%   pi/2 - tau - pi/2 - T - RF pi pulse - pi/2 - tau - echo
% and the stimulated echo is recorded as a function of the RF frequency.
% The RF pulse reduces the echo at the nuclear transition frequencies, so
% the ENDOR lines appear as dips. Blind spots in the spectrum appear at
% couplings of n/tau (n = 0, 1, 2, ...).

clear, clc

% Spin system: S=1/2 with one 1H
Sys.Nucs = '1H';
Sys.A = [-2 4];      % hyperfine coupling, MHz
Sys.lwEndor = 0.05;  % ENDOR line width, MHz

% Pulses
p90.Flip = pi/2;     % ideal microwave pulse, rad
pRF.Channel = 'rf';  % RF pulse
pRF.Flip = pi;       % rad
pRF.tp = 20;         % µs

% Experiment
tau = 0.1;           % µs
T = 0;               % µs
Exp.Field = 350;     % mT
Exp.Sequence = {p90 tau p90 T pRF 0 p90 tau};
Exp.Pathways = 'echo';     % only the stimulated echo
Exp.rfFreq = 11:0.02:19;   % swept RF frequency, MHz

Opt.GridSize = 91;   % fine powder integration grid

% Simulate and plot
saffron(Sys,Exp,Opt);
