% Davies ENDOR of a 1H (saffron)
%==========================================================================
% Powder Davies ENDOR spectrum of an S=1/2 coupled to one proton. The sequence is
%   pi - T - RF pi pulse - pi/2 - tau - pi - tau - echo
% The first microwave pulse is selective and inverts only a narrow part of
% the EPR line. The RF pulse reduces the inversion at the nuclear
% transition frequencies, so the ENDOR lines appear as peaks on the
% negative (inverted) echo. Davies ENDOR works best for couplings larger
% than about 1/tp of the inversion pulse.
%
% Sys.lwAnisoG gives the EPR line an inhomogeneous width, so the spins have
% a spread of resonance frequencies, and for many of them the first pulse
% inverts one hyperfine line but not the other. Without Sys.lwAnisoG, the
% pulse inverts both hyperfine lines equally, and the ENDOR spectrum is flat.

clear, clc

% Spin system: S=1/2 with one 1H
Sys.g = 2;
Sys.Nucs = '1H';
Sys.A = [-4 8];      % hyperfine coupling, MHz
Sys.lwAnisoG = 20;   % inhomogeneous EPR line width (Gaussian FWHM), MHz
Sys.lwEndor = 0.2;   % ENDOR line width, MHz

% Pulses
pInv.Flip = pi;      % selective inversion pulse, rad
pInv.tp = 0.2;       % µs
p90.Flip = pi/2;     % rad
p90.tp = 0.1;        % µs
p180.Flip = pi;      % rad
p180.tp = 0.2;       % µs
pRF.Channel = 'rf';  % RF pulse
pRF.Flip = pi;       % rad
pRF.tp = 20;         % µs

% Experiment
T = 1.0;             % µs; hardly matters here, since relaxation is not modeled
tau = 0.3;           % µs
Exp.Field = 350.1;   % mT
Exp.mwFreq = 9.8;    % GHz
Exp.Sequence = {pInv T pRF T p90 tau p180 tau};
Exp.Pathways = 'echo';   % only the echo at the end of the sequence
Exp.rfFreq = 8:0.05:22;  % swept RF frequency, MHz

Opt.GridSize = 181;  % fine powder integration grid

% Simulate and plot
saffron(Sys,Exp,Opt);
