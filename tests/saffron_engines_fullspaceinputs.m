function ok = test() %#ok<FNDEF>

% Pulses given as IQ waveforms without a flip angle, and indirect dimensions
% over frequency bands of pulses: the subspace engine is chosen and gives
% the signals of the full-space engine

Sys.Nucs = '1H';
Sys.A = [2 3 9];  % MHz

Pulse.Type = 'rectangular';
Pulse.tp = 0.02;  % µs
Pulse.Flip = pi/2;

Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.MolFrame = [0 0 0];  % single orientation
Opt.IntTimeStep = 1e-4;  % µs

% Pulse given as an IQ waveform (upconverted to the carrier), without Flip
OptIQ = Opt;
OptIQ.IntTimeStep = 1e-6;  % µs, resolves the lab-frame waveform
[t,IQ] = pulse(setfield(Pulse,'TimeStep',OptIQ.IntTimeStep)); %#ok<SFLD>
[t,IQ] = rfmixer(t,IQ,Exp.mwFreq,'IQshift',struct('dt',OptIQ.IntTimeStep));
IQPulse.IQ = IQ;
IQPulse.t = t;
E = Exp;
E.Sequence = {IQPulse 0.1};
[~,y,info] = saffron(Sys,E,OptIQ);
[~,yFull] = saffron(Sys,E,setfield(OptIQ,'Method','fullspace')); %#ok<SFLD>
ok(1) = strcmp(info.Method,'subspace');
ok(2) = areequal(y,yFull,2e-3,'rel');

% Sweep of the frequency band of a chirp: both engines, and the two band
% edges against single points
Chirp.Type = 'rectangular/linear';
Chirp.tp = 0.1;  % µs
Chirp.Frequency = {[-20 20] [-25 25] [-30 30]};  % MHz
Chirp.Flip = pi/2;
OptC = Opt;
OptC.IntTimeStep = 2e-6;  % µs, resolves the chirp
E = Exp;
E.Sequence = {Chirp 0.1};
[~,y1,info] = saffron(Sys,E,OptC);
[~,yFull] = saffron(Sys,E,setfield(OptC,'Method','fullspace')); %#ok<SFLD>
ok(3) = strcmp(info.Method,'subspace');
ok(4) = areequal(y1,yFull,2e-3,'rel');
for k = 1:3
  Chirp1 = Chirp;
  Chirp1.Frequency = Chirp.Frequency{k};
  E.Sequence = {Chirp1 0.1};
  y2(k) = saffron(Sys,E,OptC); %#ok<AGROW>
end
ok(5) = areequal(y2,y1,1e-10,'rel');

% A rectangular pulse without Flip, Amplitude or IQ is still an error
E = Exp;
E.Sequence = {rmfield(Pulse,'Flip') 0.1};
ok(6) = throwsWith(@() saffron(Sys,E,Opt),'Flip');

end

function ok = throwsWith(fcn,str)
try
  fcn();
  ok = false;
catch err
  ok = contains(err.message,str);
end
end
