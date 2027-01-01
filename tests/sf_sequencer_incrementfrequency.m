function ok = test()

orig_state = warning;
warning('off','all');

% This test makes sure that a swept 'Frequency' (in MHz) gives the correct
% waveforms.

TimeStep = 0.0001;
Flip = pi;
InitFrequency  = 1000; % in MHz
df = -50; % frequency increment
tp = 0.01;

Pulse.Type = 'rectangular';
Pulse.tp = tp;
Pulse.Flip = Flip;
Pulse.Frequency = InitFrequency;

% For manually calling pulse --------
Manual.Type = 'rectangular';  
Manual.TimeStep = TimeStep;
Manual.tp = tp;
Manual.Flip = Flip;
% pulse(Manual)
% -------------

Exp.Sequence = {Pulse 0.5 Pulse};
Exp.Field = 1240; 
Opt.IntTimeStep = TimeStep; % µs

Opt.SimFreq = 0;

% First Test - Change one pulse along one dimension -----------------------
f = InitFrequency + (0:2)*df;
PulseS = Pulse;
PulseS.Frequency = f;
Exp.Sequence = {PulseS 0.5 Pulse};
Exp.mwFreq = 0;

[~, Vary1] = runprivate('sf_buildevents',Exp,Opt);

Seq1IQs = Vary1.Pulses{1}.IQs;

IQs = cell(3,1);
for i = 1:3
  Manual.Frequency = (InitFrequency + (i-1)*df);
  [~,IQs{i}] = pulse(Manual);
end

% Second Test - Change both pulses in the same dimension ------------------
Exp.Sequence = {PulseS 0.5 PulseS};

[~, Vary2] = runprivate('sf_buildevents',Exp,Opt);

Seq2IQs1 = Vary2.Pulses{1}.IQs;
Seq2IQs2 = Vary2.Pulses{2}.IQs;


% Third Test - Two-dimensional --------------------------------------------
PulseS.Frequency = f + (0:2).'*2*df;  % MHz, dimension 1 in steps of 2*df
Exp.Sequence = {PulseS 0.5 Pulse};

[~, Vary3] = runprivate('sf_buildevents',Exp,Opt);

Seq3IQs = Vary3.Pulses{1}.IQs;

IQs3 = cell(3,3);
for i = 1:3
  for j = 1:3
  Manual.Frequency = (InitFrequency + (i-1)*2*df + (j-1)*df);
  [~,IQs3{i,j}] = pulse(Manual);
  end
end

% -------------------------------------------------------------------------

ok = [isequal(IQs(:),Seq1IQs(:)) isequal(IQs(:),Seq2IQs1(:)) isequal(IQs(:),Seq2IQs2(:)) isequal(IQs3,Seq3IQs)];

plot = false; 

if plot
  for i = 1:9
    figure(i+10)
    clf
    hold on
    plot(real(IQs3{i}))
    plot(real(Seq3IQs{i}))
  end
end

warning(orig_state);