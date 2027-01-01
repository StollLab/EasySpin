function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% One indirect dimension over a flip angle, Sz detected over the whole
% sequence (single orientation)

orig_state = warning;
warning('off','all');

% System ------------------------
Sys.S = 1/2;

% Experiment -------------------
Pulse.Type = 'rectangular';
Pulse.tp = 0.1;
Pulse.Flip = pi;

Pulse1 = Pulse;
Pulse1.Flip = pi + (0:2)*0.05;
Exp.Sequence = {Pulse1 0.5 Pulse};
Opt.IntTimeStep = 0.0001; % µs

Exp.mwFreq = 33.5;
Exp.Field = mhz2mt(33500);  % mT, resonance field for g = gfree
Exp.MolFrame = [0 0 0];  % single orientation
Exp.DetWindow = 'sequence';
Exp.DetTimeStep = 1e-4;  % µs

Exp.DetPhase = 0;

% Options ---------------------------
Exp.DetOperator = {'z1'};
Opt.SimFreq = 32;

[t1, signal1] = saffron(Sys,Exp,Opt);

data.t1 = t1;
data.signal1 = signal1;

if ~isempty(olddata)
  ok = areequal(signal1(:),olddata.signal1(:),1e-4,'abs');
else
  ok = [];
end

warning(orig_state);
