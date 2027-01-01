function ok = test() %#ok<FNDEF>

orig_state = warning;
warning('off','all');

Pulse.Type = 'sech/uniformQ';  

Pulse.beta = 10;
Pulse.n = [6 6];
Pulse.Frequency = 1000* [0.95 1.05];
Pulse.Flip = pi;
Pulse.tp = 0.1;

PulseS = Pulse;
PulseS.n = {[6 6] [6 4] [6 2]};
Exp.Sequence = {PulseS 0.5 Pulse};
Exp.Field = 1240;
Exp.mwFreq = 0;
Opt.IntTimeStep = 0.0001; % µs

Exp.DetWindow = 'sequence';


Opt.SimFreq = 0;

[~, Vary1] = runprivate('sf_buildevents',Exp,Opt);

Seq1IQs = Vary1.Pulses{1}.IQs;


Pulse.n = [6 6];
Pulse.TimeStep = 0.0001;
Pulse.tp = 0.1;
Pulse.Frequency = [0.95 1.05]*1000;
Pulse.Flip = pi;
% pulse(Pulse)

IQs = cell(1,3);
for i = 1:3
  Pulse.n(2) = 6 - (i-1)*2;
  [~,IQs{i}] = pulse(Pulse);
end

ok = isequal(IQs(:),Seq1IQs(:));

warning(orig_state);