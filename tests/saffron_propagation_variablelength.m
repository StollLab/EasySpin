function ok = test() %#ok<FNDEF>

% Detected transients whose length (number of points) changes in a sweep are
% not supported. The propagation stops at the first point whose length
% differs, with an error that names the workaround. Sweeps that keep the
% detected length constant work.

Sys.S = 1/2;

Pulse.Type = 'rectangular';
Pulse.tp = 0.02;  % µs
Pulse.Flip = pi/2;

Exp.Field = mhz2mt(9500);  % mT, resonance field for g = gfree at 9.5 GHz
Exp.mwFreq = 9.5;  % GHz
Exp.MolFrame = [0 0 0];  % single orientation
Exp.DetOperator = {'z1'};

% Whole-sequence detection with a swept delay
E = Exp;
E.Sequence = {Pulse 0.1+(0:2)*0.05};
E.DetWindow = 'sequence';
ok(1) = throwsWith(@() saffron(Sys,E),'one simulation per point');

% Whole-sequence detection with a swept pulse length
PulseS = Pulse;
PulseS.tp = 0.02 + (0:2)*0.01;  % µs
E.Sequence = {PulseS 0.1};
ok(2) = throwsWith(@() saffron(Sys,E),'one simulation per point');

% Whole-sequence detection with a swept pulse phase: constant length
PulseS = Pulse;
PulseS.Phase = (0:2)*pi/2;
E.Sequence = {PulseS 0.1};
[~,y] = saffron(Sys,E);
ok(3) = isnumeric(y) && size(y,1)==3;

% A detection window has a fixed length
E = Exp;
E.Sequence = {Pulse 0.1+(0:2)*0.05};
E.DetWindow = [0 0.05];  % µs
[~,y] = saffron(Sys,E);
ok(4) = isnumeric(y) && size(y,1)==3;

end

function ok = throwsWith(fcn,str)
try
  fcn();
  ok = false;
catch err
  ok = contains(err.message,str);
end
end
