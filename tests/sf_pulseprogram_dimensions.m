function ok = test()

% Parsing of the parameters in Exp.Dim1, Exp.Dim2, ... by sf_pulseprogram:
% changes at each point, step, and axis

p1.Flip = pi/2;
p1.tp = 0.1;  % µs
p1.Type = 'sech/uniformQ';
p1.n = [6 8];
p1.Frequency = [-50 50];  % MHz
p2.Flip = pi;
rf.Channel = 'RF';
rf.tp = 10;  % µs
rf.B2 = 1;  % mT
Exp.Sequence = {p1 0.3 p2 0.5 rf 0.2};
Exp.rfFreq = 12;  % MHz
Exp.nPoints = 3;

% Defaults
P = runprivate('sf_pulseprogram',rmfield(Exp,'nPoints'));
ok(1) = isequal(P.isPulse,[1 0 1 0 1 0]) && isequal(P.isRF,[0 0 1]) && ...
  isequal(P.delays,[0.3 0.5 0.2]) && P.rfCarrier==12 && isempty(P.Dims);
ok(2) = strcmp(P.Pulses{2}.Channel,'mw') && strcmp(P.Pulses{3}.Channel,'rf') && ...
  P.Pulses{2}.tp==0 && isequal(P.Pulses{2}.Frequency,[0 0]) && P.Pulses{2}.Phase==0 && strcmp(P.Pulses{2}.Type,'rectangular');

% One parameter: line of Exp.Dim1, type, field, element, changes, step, axis
cases = {
  {'d2' 0.1},                     'delay',     '',          [], [0;0.1;0.2],        0.1, [0.5 0.6 0.7]
  {'d2' [0 0.1 0.2]},             'delay',     '',          [], [0;0.1;0.2],        0.1, [0.5 0.6 0.7]
  {' d2 ' [0;0.1;0.3]},           'delay',     '',          [], [0;0.1;0.3],        NaN, [0.5 0.6 0.8]
  {'d2' [0.1 0.2 0.3]},           'delay',     '',          [], [0.1;0.2;0.3],      NaN, [0.6 0.7 0.8]
  {'p2.Flip' -1},                 'pulse',     'Flip',      [], [0;-1;-2],          -1,  pi-[0 1 2]
  {'p1.t' 0.1},                   'pulse',     'tp',        [], [0;0.1;0.2],        0.1, [0.1 0.2 0.3]
  {'p1.n(2)' 2},                  'pulse',     'n',         2,  [0;2;4],            2,   [8 10 12]
  {'p1.Frequency' 5},             'pulse',     'Frequency', [], [0;5;10],           5,   [-50 -45 -40]
  {'p1.Frequency' [0 5]},         'pulse',     'Frequency', [], [0 0;0 5;0 10],     NaN, [50 55 60]
  {'p1.Frequency' [0 0;1 2;3 4]}, 'pulse',     'Frequency', [], [0 0;1 2;3 4],      NaN, [-50 -49 -47]
  {'p1.Frequency(2)' [0 5 10]},   'pulse',     'Frequency', 2,  [0;5;10],           5,   [50 55 60]
  {'rfFreq' 0.5},                 'rfCarrier', '',          [], [0;0.5;1],          0.5, [12 12.5 13]
  };
tol = 1e-12;
for k = 1:size(cases,1)
  Exp.Dim1 = cases{k,1};
  P = runprivate('sf_pulseprogram',Exp);
  C = P.Dims.Changes;
  ok(end+1) = strcmp(C.type,cases{k,2}) && strcmp(C.field,cases{k,3}) && isequal(C.element,cases{k,4}) && ...
    areequal(C.values,cases{k,5},tol,'abs') && isequaln(C.step,cases{k,6}) && ...
    areequal(P.Dims.axis,cases{k,7},tol,'abs'); %#ok<AGROW>
end

% Moved pulse: delays before and after it
Exp.Dim1 = {'p2.Position' 0.1};
P = runprivate('sf_pulseprogram',Exp);
C = P.Dims.Changes;
ok(end+1) = isequal([C.index],[1 2]) && areequal([C.values],[0 0;0.1 -0.1;0.2 -0.2],tol,'abs') && ...
  isequal([C.step],[0.1 -0.1]) && areequal(P.Dims.axis,[0 0.1 0.2],tol,'abs');

% Several parameters, several dimensions
Exp.nPoints = [3 2];
Exp.Dim1 = {'d1, d2' 0.1; 'p2.Flip' 0.2};
Exp.Dim2 = {'rfFreq' 1};
P = runprivate('sf_pulseprogram',Exp);
ok(end+1) = isequal({P.Dims(1).Changes.target},{'d1','d2','p2.Flip'}) && strcmp(P.Dims(1).label,'d1,d2') && ...
  isequal([P.Dims.nPoints],[3 2]);

% Errors in pulses
iq = struct('IQ',[1 1 1],'t',[0 1 2]);
errorCases = {
  setfield(iq,'Channel','rf'),       'only available for microwave pulses' %#ok<*SFLD>
  rmfield(iq,'t'),                   'time axis is missing'
  setfield(iq,'IQ',ones(2,3)),       'single waveform'
  rmfield(rf,'tp'),                  'need a pulse length'
  setfield(p1,'Frequency',[0 1 2]),  'a range [start end]'
  [p1 p1],                           'Simultaneous pulses'
  };
for k = 1:size(errorCases,1)
  try
    runprivate('sf_pulseprogram',struct('Sequence',{{errorCases{k,1} 0.1}}));
    ok(end+1) = false; %#ok<AGROW>
  catch err
    ok(end+1) = contains(err.message,errorCases{k,2}); %#ok<AGROW>
  end
end

% Errors in parameters of indirect dimensions
Exp = rmfield(Exp,'Dim2');
Exp.nPoints = 3;
errorCases = {
  {'d4' 0.1},                  'delay d4 does not exist'
  {'p4.Flip' 0.1},             'pulse p4 does not exist'
  {'p1' 0.1},                  'is not a parameter'
  {'x1' 0.1},                  'is not a parameter'
  {'p1.n(3)' 1},               'does not exist'
  {'p2.Amplitude' 1},          'Change p2.Flip instead'
  {'p2.IQ' []},                'one waveform'
  {'p1.Position' 0.1},         'needs a delay before and after it'
  {'p2.Flip' [0 1]},           'does not match'
  {'p1.Frequency' [0 1 2]},    'must be a step'
  {'d1'},                      'must be a cell array'
  {'mwFreq' 1},                'not supported'
  };
for k = 1:size(errorCases,1)
  Exp.Dim1 = errorCases{k,1};
  try
    runprivate('sf_pulseprogram',Exp);
    ok(end+1) = false; %#ok<AGROW>
  catch err
    ok(end+1) = contains(err.message,errorCases{k,2}); %#ok<AGROW>
  end
end

end
