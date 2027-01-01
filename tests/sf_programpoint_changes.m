function ok = test()

% Pulse program at a point of the indirect dimensions: changes of delays,
% pulse fields, the RF carrier and user-defined waveforms

p1.Flip = pi/2;
p1.tp = 0.1;  % µs
p2.Flip = pi;
p2.IQ = {1 2 3; 4 5 6};
p2.t = {10 20 30; 40 50 60};
rf.Channel = 'rf';
rf.tp = 10;  % µs
rf.B2 = 1;  % mT
Exp.Sequence = {p1 0.3 p2 0.5 rf 0.2};
Exp.rfFreq = 12;  % MHz
Exp.nPoints = [2 3 4];
Exp.Dim1 = {'d1' 0.1; 'p2.IQ' []};
Exp.Dim2 = {'d1' 0.05; 'p2.IQ' []; 'rfFreq' 1};
Exp.Dim3 = {'p1.Frequency(2)' 3; 'p1.Flip' 0.1; 'p2.Position' 0.01};
P = runprivate('sf_pulseprogram',Exp);

tol = 1e-12;

% First point: as given
P0 = runprivate('sf_programpoint',P,1:3,[1 1 1]);
ok(1) = isequal(P0.delays,P.delays) && isequal(P0.rfCarrier,P.rfCarrier) && ...
  P0.Pulses{1}.Flip==p1.Flip && isequal(P0.Pulses{2}.IQ,{1}) && isempty(P0.Dims);

% All dimensions: changes of the same delay add up
P1 = runprivate('sf_programpoint',P,1:3,[2 3 4]);
ok(2) = areequal(P1.delays,[0.3+0.1+0.1+0.03 0.5-0.03 0.2],tol,'abs');
ok(3) = P1.rfCarrier==14;
ok(4) = isequal(P1.Pulses{1}.Frequency,[0 9]) && areequal(P1.Pulses{1}.Flip,pi/2+0.3,tol,'abs');
ok(5) = isequal(P1.Pulses{2}.IQ,{6}) && isequal(P1.Pulses{2}.t,{60});

% Some dimensions: the others are kept
P2 = runprivate('sf_programpoint',P,3,2);
ok(6) = isequaln(P2.Dims,P.Dims(1:2)) && P2.rfCarrier==12 && areequal(P2.delays,[0.31 0.49 0.2],tol,'abs');

% Waveforms along a single dimension, as a column
p2.IQ = {1;2;3};
p2.t = {10;20;30};
Exp.Sequence{3} = p2;
Exp = rmfield(Exp,{'Dim2','Dim3'});
Exp.nPoints = 3;
Exp.Dim1 = {'p2.IQ' []};
P = runprivate('sf_pulseprogram',Exp);
P3 = runprivate('sf_programpoint',P,1,3);
ok(7) = isequal(P3.Pulses{2}.IQ,{3}) && isequal(P3.Pulses{2}.t,{30});

end
