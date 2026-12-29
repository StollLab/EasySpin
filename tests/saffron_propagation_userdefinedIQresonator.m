function ok = test()  %#ok<FNDEF>

% Resonator with a user-defined waveform: a waveform in the lab frame gives
% the same signal as the pulse defined by its parameters, after the
% resonator and with compensation for it (single orientation, with a
% resonance offset, state after the pulse). Also, a waveform whose time axis
% does not start at 0, and a resonator in the frame of the carrier, with a
% longer time step.

tol = 1e-3;

Sys.g = 2;

Exp.mwFreq = 9.5;  % GHz
Exp.Field = mhz2mt(9530,Sys.g);  % mT, 30 MHz off resonance
Exp.MolFrame = [0 0 0];
Exp.DetOperator = {'z1','+1'};

Opt.IntTimeStep = 5e-6;  % µs

% Frequency-swept pulse, defined by its parameters
Pulse.Type = 'quartersin/linear';
Pulse.trise = 0.02;  % µs
Pulse.tp = 0.1;  % µs
Pulse.Frequency = [-60 100];  % MHz
Pulse.Amplitude = 12;  % MHz

% The same pulse as a waveform in the lab frame, i.e. with the carrier
Pulse.TimeStep = 1e-5;  % µs
[t,IQ] = pulse(Pulse);
Waveform.t = t;
Waveform.IQ = IQ.*exp(2i*pi*Exp.mwFreq*1e3*t);

ExpR = Exp;
ExpR.ResonatorFrequency = 9.45;  % GHz
ExpR.ResonatorQL = 150;

noResonator = simulate(Sys,Exp,Opt,Pulse);
ok(1) = areequal(simulate(Sys,Exp,Opt,Waveform),noResonator,tol,'abs');

ExpR.ResonatorMode = 'simulate';
withResonator = simulate(Sys,ExpR,Opt,Pulse);
ok(2) = areequal(simulate(Sys,ExpR,Opt,Waveform),withResonator,tol,'abs');
ok(3) = max(abs(withResonator-noResonator))>0.1;  % the resonator matters here

ExpR.ResonatorMode = 'compensate';
ok(4) = areequal(simulate(Sys,ExpR,Opt,Waveform),simulate(Sys,ExpR,Opt,Pulse),tol,'abs');

% Time axis that does not start at 0. With the resonator, only the
% polarization is compared: the phase of the coherence depends on whether
% resonator() gets an even or odd number of samples.
ExpR.ResonatorMode = 'simulate';
Waveform.t = t + 0.30013;  % µs
Waveform.IQ = IQ.*exp(2i*pi*Exp.mwFreq*1e3*Waveform.t);
y = simulate(Sys,ExpR,Opt,Waveform);
ok(5) = areequal(y(1),withResonator(1),tol,'abs');
ok(6) = areequal(simulate(Sys,Exp,Opt,Waveform),noResonator,tol,'abs');

% Simulation frame at the carrier. Only the polarization is compared: the
% lengthened pulse ends up to one time step early, which shifts the phase of
% the coherence.
Opt = struct('SimFreq',Exp.mwFreq,'IntTimeStep',2.5e-4);  % GHz, µs
Pulse = rmfield(Pulse,'TimeStep');
y = simulate(Sys,ExpR,Opt,Pulse);
ok(7) = areequal(y(1),withResonator(1),tol,'abs');

end

function y = simulate(Sys,Exp,Opt,Pulse)
Exp.Sequence = {Pulse 0.05};
y = saffron(Sys,Exp,Opt);
y = y(:);
end
