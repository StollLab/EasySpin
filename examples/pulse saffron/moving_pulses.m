% Moving a pulse in a sequence (saffron)
%==========================================================================
% This example shows how to move a pulse: the delay before it gets longer,
% and the delay after it gets shorter by the same time. The results are
% shown as the trajectory of a single spin that is on resonance with the
% pulses.

clear

% Spin System
Sys.S = 1/2;

Pulse90.Type = 'rectangular';
Pulse90.Flip = pi/2; % rad
Pulse90.tp = 0.025; % µs

Pulse180.Type = 'rectangular';
Pulse180.Flip = pi; % rad
Pulse180.tp = 0.05; % µs

% Create a pi/2 - t1 - pi - t2 - pi - tau sequence, and move the center
% pulse to the back in 100 ns steps
t1 = 0.1:0.1:0.9; % µs
t2 = 1 - t1;      % constant time between the first and the last pulse
Exp.Sequence = {Pulse90 t1 Pulse180 t2 Pulse180 1};
Exp.mwFreq = 9.5; % GHz
Exp.Field = mhz2mt(9500);  % mT, resonance field for g = gfree at 9.5 GHz
Exp.MolFrame = [0 0 0]; % single orientation, molecular frame = lab frame

% Detection during the whole sequence
Exp.DetWindow = 'sequence';
Exp.DetOperator = 'z1';

% Run simulation and plot
saffron(Sys,Exp);
