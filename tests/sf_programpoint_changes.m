function ok = test()

% Pulse program at a point of the indirect dimensions: changes of delays,
% pulse fields, the RF carrier and user-defined waveforms

nPoints = [2 3 4];
[a,b,c] = ndgrid(0:1,0:2,0:3);
waveforms = {1 2 3; 4 5 6};
times = {10 20 30; 40 50 60};
p1.Flip = pi/2 + 0.1*c;
p1.tp = 0.1;  % µs
p1.Frequency = arrayfun(@(c) [0 3*c],c,'UniformOutput',false);
p2.IQ = repmat(waveforms,[1 1 4]);
p2.t = repmat(times,[1 1 4]);
rf.Channel = 'rf';
rf.tp = 10;  % µs
rf.Amplitude = 0.04;  % MHz
Exp.Sequence = {p1 0.3+0.1*a+0.05*b+0.01*c p2 0.5-0.01*c rf 0.2+a.*b};
Exp.rfFreq = 12 + b;  % MHz
P = runprivate('sf_pulseprogram',Exp);

tol = 1e-12;
ok(1) = isequal([P.Dims.nPoints],nPoints) && isequal(P.Coupled.dims,[1 2]);

% First point: as given
P0 = runprivate('sf_programpoint',P,1:3,[1 1 1]);
ok(2) = isequal(P0.delays,[0.3 0.5 0.2]) && P0.rfCarrier==12 && ...
  P0.Pulses{1}.Flip==pi/2 && isequal(P0.Pulses{2}.IQ,{1}) && isempty(P0.Dims) && isempty(P0.Coupled);

% All dimensions: changes of the same delay add up
P1 = runprivate('sf_programpoint',P,1:3,[2 3 4]);
ok(3) = areequal(P1.delays,[0.3+0.1+0.1+0.03 0.5-0.03 2.2],tol,'abs');
ok(4) = P1.rfCarrier==14;
ok(5) = isequal(P1.Pulses{1}.Frequency,[0 9]) && areequal(P1.Pulses{1}.Flip,pi/2+0.3,tol,'abs');
ok(6) = isequal(P1.Pulses{2}.IQ,{6}) && isequal(P1.Pulses{2}.t,{60});

% Some dimensions: the others are kept
P2 = runprivate('sf_programpoint',P,3,2);
ok(7) = isequaln(P2.Dims,P.Dims(1:2)) && P2.rfCarrier==12 && areequal(P2.delays,[0.31 0.49 0.2],tol,'abs');

% One of two coupled dimensions: linear change along the other one
P3 = runprivate('sf_programpoint',P,[1 3],[2 1]);
C = P3.Dims.Changes;
C = C(strcmp({C.name},'delay 3'));
ok(8) = isempty(P3.Coupled) && areequal(C.values,[0;1;2],tol,'abs') && areequal(C.step,1,tol,'abs');

% Waveforms along a single dimension
p2.IQ = {1 2 3};
p2.t = {10 20 30};
Exp = struct('Sequence',{{p2 0.2}});
P = runprivate('sf_pulseprogram',Exp);
P4 = runprivate('sf_programpoint',P,1,3);
ok(9) = isequal(P4.Pulses{1}.IQ,{3}) && isequal(P4.Pulses{1}.t,{30});

end
