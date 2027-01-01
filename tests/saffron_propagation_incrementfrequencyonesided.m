function ok = test() %#ok<FNDEF>

% Sweep of one edge of the frequency band of a chirp pulse, Sz detected over
% the whole sequence, against single simulations of each band

% System ------------------------
Sys.S = 1/2;

% Experiment -------------------
Pulse.Type = 'quartersin/linear';
Pulse.trise = 0.015; % µs
Pulse.Qcrit = 7;
Pulse.Frequency = 1000* [-0.1 0.1];
Pulse.tp = 0.1;

bands = {[-100 100] [-100.05 100] [-100.1 100]};  % MHz
Exp.mwFreq = 33.5;
Exp.Field = mhz2mt(33500);  % mT, resonance field for g = gfree
Exp.MolFrame = [0 0 0];  % single orientation
Exp.DetWindow = 'sequence';

% Options ---------------------------
Exp.DetOperator = {'z1'};
% simulation frame at the microwave frequency: long time steps
Opt.SimFreq = 33.5;



% Sweep and single simulations --------
PulseS = Pulse;
PulseS.Frequency = bands;
Exp.Sequence = {PulseS 0.5 Pulse};
[~, signal] = saffron(Sys,Exp,Opt);
for k = 1:3
  PulseS.Frequency = bands{k};
  Exp.Sequence = {PulseS 0.5 Pulse};
  signal1 = saffron(Sys,Exp,Opt);
  ok(k) = areequal(signal(k,:),reshape(signal1,1,[]),1e-4,'abs'); %#ok<AGROW>
end




