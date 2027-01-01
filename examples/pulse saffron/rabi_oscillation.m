% Rabi oscillation (saffron)
%==========================================================================
% This example simulates the Rabi oscillation of a single spin, by sweeping
% the length of a pulse and detecting a single point at its end.
clear

% Spin System
Sys.S = 1/2;

% experiment setup
Pulse.Type = 'rectangular';
Pulse.tp = 0.001:0.001:0.099; % swept pulse length, µs
Pulse.Amplitude = 30; % MHz

Exp.Sequence = {Pulse};
Exp.mwFreq = 9.5; % GHz
Exp.Field = mhz2mt(9500);  % mT, resonance field for g = gfree at 9.5 GHz
Exp.MolFrame = [0 0 0]; % single orientation, molecular frame = lab frame

Exp.DetWindow = 0;
Exp.DetOperator = {'z1'};

saffron(Sys,Exp);
ylim([-1 1])
