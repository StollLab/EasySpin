function ok = test(opt) %#ok<FNDEF>

% Shaped microwave pulses in the subspace engine
% - agreement with the full-space engine: chirp, sech/tanh and Gaussian
%   pulses, with pulse phases and frequency offsets, transients, phase
%   cycles, stepped delays, user-defined waveforms, indirect dimensions over
%   shape parameters, frequency bands and waveforms, 14N, S = 1, ENDOR
% - powder: field-reversed partners against the full sphere
% - inhomogeneous line (Sys.lwAnisoG) against an explicit average
% - engine choice with relaxation, Opt.IdealPulses and a resonator

sub = struct('Method','subspace');
full = struct('Method','fullspace');

Sys.g = 2;
Sys.Nucs = '1H';
Sys.A = [3 8];  % MHz

Exp.Field = 340;  % mT
Exp.mwFreq = mt2mhz(Exp.Field,Sys.g)/1e3 + 0.01;  % GHz, 10 MHz off resonance
Exp.MolFrame = [0.2 0.7 0];

chirp = struct('Type','quartersin/linear','tp',0.08,'trise',0.02,'Frequency',[-60 50],'Flip',pi,'Phase',0.4);
sech = struct('Type','sech/tanh','tp',0.1,'beta',8,'Frequency',[-40 40],'Qcrit',4);
gauss = struct('Type','gaussian','tp',0.04,'tFWHM',0.02,'Flip',pi/2,'Frequency',6,'Phase',1);
rect = struct('Flip',pi/2,'tp',0.016);

err = [];
tol = 3e-3;  % relative to the largest signal
compare = @(Sys,Exp) difference(Sys,Exp,sub,full);

% Echo transient
E = Exp;
E.Sequence = {gauss 0.2 chirp 0.2};
E.DetWindow = [-0.05 0.05];
err(1) = compare(Sys,E);

% Phase cycle
E.PhaseCycle = [0 0 0; pi 0 pi; 0 pi/2 pi; pi pi/2 0];
err(2) = compare(Sys,E);

% Delays with nuclear modulation, 14N, detection frame
SysN.g = 2;
SysN.Nucs = '14N';
SysN.A = [1.6 1.9 2.6];  % MHz
SysN.Q = [0.9 0.6];  % MHz
E = Exp;
tau = 0.1 + (0:4)*0.05;  % µs
E.Sequence = {rect tau sech tau};
E.DetFreq = Exp.mwFreq - 0.003;
err(3) = compare(SysN,E);

% Pulse parameters, also of the shape and of the frequency band
E = Exp;
variants = cell(1,5);
[variants{:}] = deal(chirp);
variants{1}.Frequency = {[-60 50] [-70 55] [-80 60]};  % MHz
variants{2}.Frequency = {[-60 50] [-60 58] [-60 66]};
variants{3}.trise = chirp.trise + (0:2)*0.005;  % µs
variants{4}.tp = chirp.tp + (0:2)*0.02;  % µs
variants{5}.Flip = chirp.Flip - (0:2)*pi/8;
for k = 1:numel(variants)
  E.Sequence = {rect 0.2 variants{k} 0.2};
  E.DetFreq = Exp.mwFreq - 0.003;
  err(end+1) = compare(Sys,E); %#ok<AGROW>
end

% Built pulses against user-defined waveforms (subspace engine), also with
% different lengths along a dimension
iq = @(Pulse) waveform(Pulse,Exp.mwFreq);
E = Exp;
chirps = chirp;
chirps.tp = chirp.tp + [0 0.02];  % µs
E.Sequence = {rect 0.2 chirps 0.2};
E.DetFreq = Exp.mwFreq - 0.003;
[~,y0] = saffron(Sys,E,sub);
long = chirp;
long.tp = chirp.tp + 0.02;
W1 = iq(chirp);
W2 = iq(long);
E.Sequence{3} = struct('IQ',{{W1.IQ W2.IQ}},'t',{{W1.t W2.t}});
[~,y1] = saffron(Sys,E,sub);
err(end+1) = max(abs(y1-y0))/max(abs(y0));

% The same along two dimensions, length and flip angle
[chirps.tp,chirps.Flip] = ndgrid(chirp.tp+[0 0.02],chirp.Flip-[0 pi/4]);
E.Sequence{3} = chirps;
[~,y0] = saffron(Sys,E,sub);
IQ = cell(2,2);
t = cell(2,2);
for i1 = 1:2
  for i2 = 1:2
    p = chirp;
    p.tp = chirp.tp + (i1-1)*0.02;
    p.Flip = chirp.Flip - (i2-1)*pi/4;
    W = iq(p);
    IQ{i1,i2} = W.IQ;
    t{i1,i2} = W.t;
  end
end
E.Sequence{3} = struct('IQ',{IQ},'t',{t});
[~,y1] = saffron(Sys,E,sub);
err(end+1) = max(abs(y1(:)-y0(:)))/max(abs(y0(:)));

% S = 1, crystal, on resonance with one transition: transition moments
Sys1.S = 1;
Sys1.D = 300;  % MHz
E = Exp;
E.MolFrame = [0 0.3 0];
B = resfields(Sys1,struct('mwFreq',E.mwFreq,'Field',[250 450],'MolFrame',E.MolFrame));
E.Field = B(1);
selective = struct('Type','gaussian','tp',0.2,'tFWHM',0.1,'Amplitude',2);
E.Sequence = {selective};
E1 = difference(Sys1,E,sub,struct('Method','fullspace','SimFreq',9));

% ENDOR with a shaped inversion pulse
E = Exp;
invert = struct('Type','gaussian','tp',0.2,'tFWHM',0.1,'Flip',pi,'Frequency',-12);
rf = struct('Channel','rf','tp',5,'Flip',pi);
E.Sequence = {invert 0.5 rf 0.5 rect 0.2 rect 0.2};
E.rfFreq = 11 + (0:4)*1.5;  % MHz
E.Pathways = '00+-';
err(end+1) = compare(Sys,E);

ok = [err<tol, E1<1e-2];
if opt.Display, disp([err E1]); end

% Powder, 14N: partial-sphere grid with field-reversed partners
E = rmfield(Exp,'MolFrame');
E.Sequence = {gauss 0.1 chirp 0.1};
SysN.AFrame = [0.3 0.5 0.2];
Opt = struct('Method','subspace','GridSize',7,'GridFrame',[0 0 0]);
Opt.GridSymmetry = 'Ci';
[~,yCi,info] = saffron(SysN,E,Opt);
Opt.GridSymmetry = 'C1';
[~,yC1] = saffron(SysN,E,Opt);
ok(end+1) = info.reversedField=="compute" && areequal(yCi,yC1,1e-10,'rel');

% Inhomogeneous line: explicit average over the microwave frequency, with
% the signals detected in the same frame
E = Exp;
E.Sequence = {gauss 0.2 chirp 0.2};
SysL = Sys;
SysL.lwAnisoG = 10;  % MHz
[~,y,info] = saffron(SysL,E,sub);
sigma = SysL.lwAnisoG/(2*sqrt(log(2)));
x = linspace(-4,4,81);
w = exp(-x.^2)/sum(exp(-x.^2));
yAv = 0;
for k = 1:numel(x)
  Ek = E;
  Ek.Field = E.Field + mhz2mt(x(k)*sigma,Sys.g);
  [~,yk] = saffron(Sys,Ek,sub);
  yAv = yAv + w(k)*yk;
end
ok(end+1) = strcmp(info.Method,'subspace') && areequal(y,yAv,tol,'rel');

% Engine choice: relaxation during shaped pulses needs the full-space
% engine, unless it is off for them or the subspace engine is requested
SysR = Sys;
SysR.T1 = 10;  % µs
SysR.T2 = 2;  % µs
[~,~,info] = saffron(Sys,E);
ok(end+1) = strcmp(info.Method,'subspace');
[~,~,info] = saffron(SysR,E);
ok(end+1) = strcmp(info.Method,'fullspace') && contains(info.MethodReason,'relaxation');
[~,~,info] = saffron(SysR,E,struct('Relaxation',[0 1 0 1]));
ok(end+1) = strcmp(info.Method,'subspace');
[~,~,info] = saffron(SysR,E,sub);
ok(end+1) = strcmp(info.Method,'subspace');

% Not supported
ok(end+1) = throwsWith(@() saffron(Sys,E,struct('IdealPulses',true)),'IdealPulses');
E.ResonatorFrequency = E.mwFreq;
E.ResonatorQL = 100;
ok(end+1) = throwsWith(@() saffron(Sys,E,sub),'resonator');

end

% Largest difference of the signals of two methods, relative to the signal
function d = difference(Sys,Exp,Opt1,Opt2)
[~,y1] = saffron(Sys,Exp,Opt1);
[~,y2] = saffron(Sys,Exp,Opt2);
d = max(abs(y1(:)-y2(:)))/max(abs(y2(:)));
end

% Lab-frame waveform of a pulse
function W = waveform(Pulse,mwFreq)
Pulse.TimeStep = 5e-6;  % µs
[t,IQ] = pulse(Pulse);
W.t = t;
W.IQ = IQ.*exp(2i*pi*mwFreq*1e3*t);
end

function ok = throwsWith(fcn,str)
try
  fcn();
  ok = false;
catch err
  ok = contains(err.message,str);
end
end
