function ok = test() %#ok<FNDEF>

% Signal phases do not depend on the pulse timing or on the simulation
% frame: the microwave carrier is phase-continuous over the sequence.
% Single orientation. (Transient echoes are tested in
% saffron_propagation_phasereference.)

tol = 0.5;  % degrees
ok = [];

Sys.S = 1/2;

P90.Type = 'rectangular';
P90.tp = 0.010;  % µs
P90.Flip = pi/2;  % rad
P180 = P90;
P180.Flip = pi;

Exp.mwFreq = 9.5;  % GHz
Exp.Field = mhz2mt(9500);  % mT, resonance field for g = gfree
Exp.MolFrame = [0 0 0];  % single orientation

% Two-pulse echo, single point at the echo: the echo phase is the same for
% sub-ns changes of tau and for different simulation frames
tau = 0.2 + [0 0.0003 0.0006];  % µs
SimFreq = [7 7.3];  % GHz
Exp.DetWindow = 0;
phi = zeros(numel(SimFreq),numel(tau));
for iFreq = 1:numel(SimFreq)
  Opt.SimFreq = SimFreq(iFreq);
  for iTau = 1:numel(tau)
    Exp.Sequence = {P90 tau(iTau) P180 tau(iTau)+P90.tp/2};
    signal = saffron(Sys,Exp,Opt);
    phi(iFreq,iTau) = angle(signal);
  end
end
ok(end+1) = phasediff(phi,phi(1)) < tol;

% Same echo phase with a fixed time step in simulation frames with very
% different carrier frequencies (each propagation step uses the field at
% its middle, otherwise the pulses lag by pi*carrierfrequency*dt)
Exp.DetWindow = [-0.002 0.002];
Exp.Sequence = {P90 tau(1) P180 tau(1)+P90.tp/2};
OptFixed.Method = 'fullspace';
OptFixed.IntTimeStep = 5e-6;  % µs
SimFreqFixed = [6 8.5];  % GHz, 3.5 and 1 GHz below Exp.mwFreq
phi = zeros(1,numel(SimFreqFixed));
for iFreq = 1:numel(SimFreqFixed)
  OptFixed.SimFreq = SimFreqFixed(iFreq);
  [~,signal] = saffron(Sys,Exp,OptFixed);
  [~,idx] = max(abs(signal));
  phi(iFreq) = angle(signal(idx));
end
ok(end+1) = phasediff(phi,phi(1)) < tol;

% Single-point FID after a delay: same phase in different simulation frames
Exp.DetWindow = 0;
Exp.Sequence = {0.1003 P90 0.1171};
phi = zeros(1,3);
SimFreq = [7 7.3 7.5];
for iFreq = 1:numel(SimFreq)
  Opt.SimFreq = SimFreq(iFreq);
  signal = saffron(Sys,Exp,Opt);
  phi(iFreq) = angle(signal);
end
ok(end+1) = phasediff(phi,phi(1)) < tol;

% Sz after two pi/2 pulses depends on their relative phase, which must not
% depend on the simulation frame
Exp.Sequence = {P90 0.1003 P90};
Exp.DetOperator = {'z1'};
Sz = zeros(1,2);
SimFreq = [7 7.3];
for iFreq = 1:numel(SimFreq)
  Opt.SimFreq = SimFreq(iFreq);
  signal = saffron(Sys,Exp,Opt);
  Sz(iFreq) = real(signal);
end
ok(end+1) = abs(Sz(1)-Sz(2)) < 1e-2;

% Single points of a Hermitian detection operator (Sx) are real, and Sx
% and S+ do not depend on the simulation frame
Exp.Sequence = {P90 0.0537};
Exp.DetOperator = {'x1','+1'};
Sx = zeros(1,2);
Sp = zeros(1,2);
for iFreq = 1:numel(SimFreq)
  Opt.SimFreq = SimFreq(iFreq);
  signal = saffron(Sys,Exp,Opt);
  ok(end+1) = isreal(signal(1)) || abs(imag(signal(1))) < 1e-12; %#ok<AGROW>
  Sx(iFreq) = real(signal(1));
  Sp(iFreq) = signal(2);
end
ok(end+1) = abs(Sp(2)-Sp(1)) < 0.02*abs(Sp(1)) && abs(Sx(2)-Sx(1)) < 0.04*abs(Sp(1));

% User-supplied IQ (lab frame, upconverted on the time axis of the pulse)
% acts like the built pulse, in different simulation frames
clear Opt
Opt.IntTimeStep = 4e-6;  % µs
Exp = rmfield(Exp,'DetOperator');
P45 = P90;
P45.Flip = pi/4;
P45.TimeStep = Opt.IntTimeStep;
[t,IQ] = pulse(P45);
OptMix.dt = Opt.IntTimeStep;
[t,IQ] = rfmixer(t,IQ,Exp.mwFreq,'IQshift',OptMix);
P45user.IQ = IQ;
P45user.t = t;
signalBuilt = zeros(1,2);
signalUser = zeros(1,2);
for iFreq = 1:numel(SimFreq)
  Opt.SimFreq = SimFreq(iFreq);
  Exp.Sequence = {P90 0.1003 P45 0.01};
  signalBuilt(iFreq) = saffron(Sys,Exp,Opt);
  Exp.Sequence = {P90 0.1003 P45user 0.01};
  signalUser(iFreq) = saffron(Sys,Exp,Opt);
end
ok(end+1) = phasediff(angle([signalBuilt signalUser]),angle(signalBuilt(1))) < tol && ...
  max(abs(abs(signalUser)-abs(signalBuilt))) < 0.02*abs(signalBuilt(1));

% A pulse lasts exactly tp, and a pi/2 pulse on resonance turns the
% magnetization fully into the transverse plane (signals are normalized by
% Tr(D'*D): Sz starts at -1, and |<S+>| = 1/2 in the transverse plane)
clear Opt
Exp.Sequence = {P90};
Exp.DetWindow = 'sequence';
Exp.DetOperator = {'+1','z1'};
[t,signal] = saffron(Sys,Exp);
ok(end+1) = abs(t(end)-P90.tp) < 1e-12;
ok(end+1) = abs(signal(1,2)+1) < 1e-12 && abs(abs(signal(end,1))-1/2) < 1e-3 && ...
  abs(signal(end,2)) < 1e-3;

% A pulse shorter than the time step is an error (simulation frame at
% Exp.mwFreq, where the pulse shape is not shifted)
Opt.SimFreq = 9.5;  % GHz
Opt.IntTimeStep = 5e-4;  % µs
Pshort = P90;
Pshort.tp = 3e-4;  % µs
Exp.Sequence = {Pshort 0.01};
warnState = warning('off','all');
try
  saffron(Sys,Exp,Opt);
  ok(end+1) = false;
catch err
  ok(end+1) = contains(err.message,'shorter than the integration time step');
end
warning(warnState);

end

function d = phasediff(phi,phi0)
% largest phase difference in degrees, taking 2*pi periodicity into account
d = max(abs(rad2deg(angle(exp(1i*(phi(:)-phi0))))));
end
