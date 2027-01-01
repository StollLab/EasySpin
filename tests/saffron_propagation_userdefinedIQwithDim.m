function ok = test() %#ok<FNDEF>

% User-defined IQ waveforms along indirect dimensions (Dim with 'p1.IQ')
% give the same signals as the built pulses with incremented phases, for
% one and for two indirect dimensions, and for row and column cell arrays
% of waveforms (single orientation, Sz detected in the lab frame)

orig_state = warning;
warning('off','all');

% System ------------------------
Sys.S = 1/2;


% Pulse -------------------
Pulse.Type = 'rectangular';
Pulse.TimeStep = 0.0001;
Pulse.Flip = pi;
Pulse.Frequency = 1000* 0.100;
Pulse.tp = 0.1;

% Experiment with pulses internally defined -------------------
Exp.Sequence = {Pulse 0.5 Pulse};
Opt.IntTimeStep = 0.0001; % µs
Exp.mwFreq = 33.5;
Exp.Field = mhz2mt(33600);  % mT, resonance field for g = gfree
Exp.MolFrame = [0 0 0];  % single orientation
Exp.DetWindow = 'sequence';

% Detection -------------------------
Exp.DetOperator = {'z1'};
Exp.DetFreq = 0;

Exp1 = Exp;
PulseS = Pulse;
PulseS.Phase = [0 pi];
Exp1.Sequence{1} = PulseS;


% Options ---------------------------
Opt.SimFreq = 32;

% Function Call -----------------------------

signal1 = saffron(Sys,Exp1,Opt);

% Build custom IQ
Pulse.Phase = 0;
[t,IQ1] = pulse(Pulse);
Opt.dt = Opt.IntTimeStep;
[t1, IQ1] = rfmixer(t,IQ1,Exp.mwFreq,'IQshift',Opt);

Pulse.Phase = pi;
[t,IQ2] = pulse(Pulse);
Opt.dt = Opt.IntTimeStep;
[t2, IQ2] = rfmixer(t,IQ2,Exp.mwFreq,'IQshift',Opt);

PulseIQ.IQ = {IQ1 IQ2};
PulseIQ.t = {t1 t2};

%  Exp with userdefined IQ
Exp2 = Exp;
Exp2.Sequence{1} = PulseIQ;

signal2 = saffron(Sys,Exp2,Opt);

% Second dimension over the delay: detection after the last pulse, so that
% the detected transients have the same length for all points
Pulse3 = Pulse;
Pulse3.Phase = 0;
Exp3 = Exp;
Exp3.DetWindow = [0 0.05];  % µs
[PulseS.Phase,t] = ndgrid([0 pi],0.5+(0:4)*0.05);
Exp3.Sequence = {PulseS t Pulse3};

signal3 = saffron(Sys,Exp3,Opt);

Exp4 = Exp3;
k = ndgrid(1:2,1:5);  % waveform number, changes along the first dimension
waveforms = {IQ1 IQ2};
times = {t1 t2};
PulseIQ.IQ = waveforms(k);
PulseIQ.t = times(k);

Exp4.Sequence{1} = PulseIQ;

signal4 = saffron(Sys,Exp4,Opt);


ok = [areequal(signal1,signal2,1e-4,'abs') areequal(signal3,signal4,1e-4,'abs')];

warning(orig_state);
