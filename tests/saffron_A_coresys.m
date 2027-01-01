function ok = test() %#ok<FNDEF>

% Check for a fixed bug, where saffron crashed if Sys.A_ was given and the
% excitation window of ideal pulses (Opt.IdealPulses) triggered the removal
% of a nucleus for coreSys.

Sys.S = 1/2;
Sys.Nucs = '1H,1H';
Sys.lwEndor = 0.1;

Exp.Field = 350;

Sys.A_ = [200 20; 3 2];

p90.Flip = pi/2;
p90.tp = 0.02;  % µs, excitation window 1/tp = 50 MHz
RF.Channel = 'rf';
RF.Flip = pi;
RF.tp = 20;  % µs
tau = 444;  % µs
Exp.Sequence = {p90 tau p90 0 RF 0 p90 tau};
Exp.Pathways = '+00-';
Exp.rfFreq = linspace(13,16.4,1001);  % MHz
Exp.mwFreq = 9.7;
Opt.IdealPulses = true;

[x,y] = saffron(Sys,Exp,Opt);

ok = true;
