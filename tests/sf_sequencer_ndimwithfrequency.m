function ok = test() %#ok<FNDEF>

Pulse.Type = 'rectangular';
Pulse.tp = 0.1;
Pulse.Flip = pi;

Exp.Field = 1240; 
Exp.TimeStep = 0.0001; % µs
Exp.mwFreq = 33.5;
Exp.DetWindow = 'sequence';

Opt.SimFreq = 32;

% Two ways of sweeping a single frequency: an array of numbers, and a cell
% array with the two (equal) band edges. They give the same results.
PulseS = Pulse;
PulseS.Frequency = [0 0.05 0.1];
Exp.Sequence = {PulseS 0.5 Pulse};

[~, Vary1] = runprivate('sf_buildevents',Exp,Opt);

PulseS.Frequency = {[0 0] [0.05 0.05] [0.1 0.1]};
Exp.Sequence = {PulseS 0.5 Pulse};

[~, Vary2] = runprivate('sf_buildevents',Exp,Opt);


ok = isequal(Vary1,Vary2);
