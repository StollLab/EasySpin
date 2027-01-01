% User-defined HYSCORE experiment with rectangular pulses (saffron)
%==========================================================================
% This example defines a HYSCORE experiment with finite-length rectangular
% pulses yourself, instead of using the predefined 'HYSCORE': the pulse
% sequence in Exp.Sequence, with arrays of values for the swept delays t1
% and t2. The arrays are generated with ndgrid, so that t1 changes along the
% first and t2 along the second dimension of the output. Sys.lwAnisoG gives
% the inhomogeneous width of the EPR line, so that the pulses excite spins
% with a spread of resonance offsets.

clear
Sys.Nucs = '14N';
Sys.A = [3 2]; % MHz
Sys.Q = 1; % MHz
Sys.lwAnisoG = 100; % MHz, inhomogeneous EPR line width

tau = 0.1; % µs
dt = 0.08; % µs

p90.Flip = pi/2; % rad
p90.tp = 0.01; % µs

p180.Flip = pi; % rad
p180.tp = 0.01; % µs

Exp.Field = 350; % mT

% Pulse sequence: pi/2 - tau - pi/2 - t1 - pi - t2 - pi/2 - tau
[t1,t2] = ndgrid((0:100)*dt,(0:100)*dt); % µs
Exp.Sequence = {p90 tau p90 t1 p180 t2 p90 tau};
Exp.Pathways = '+00-'; % echo pathways of HYSCORE, as in the predefined 'HYSCORE'
Exp.DetPhase = pi/2; % rad, real positive echo as in the predefined 'HYSCORE'

Opt.GridSize = 91;

saffron(Sys,Exp,Opt);
