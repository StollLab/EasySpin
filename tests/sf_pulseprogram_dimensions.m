function ok = test()

% Parsing of swept values by sf_pulseprogram: changes at each point, step,
% axis, and parts that are not a sum over the dimensions

p1.Flip = pi/2;
p1.tp = 0.1;  % µs
p1.Type = 'sech/uniformQ';
p1.n = [6 8];
p1.Frequency = [-50 50];  % MHz
p2.Flip = pi;
rf.Channel = 'RF';
rf.tp = 10;  % µs
rf.Amplitude = 0.04;  % MHz
Exp.Sequence = {p1 0.3 p2 0.5 rf 0.2};
Exp.rfFreq = 12;  % MHz

% Defaults
P = runprivate('sf_pulseprogram',Exp);
ok(1) = isequal(P.isPulse,[1 0 1 0 1 0]) && isequal(P.isRF,[0 0 1]) && ...
  isequal(P.delays,[0.3 0.5 0.2]) && P.rfCarrier==12 && isempty(P.Dims) && isempty(P.Coupled);
ok(2) = strcmp(P.Pulses{2}.Channel,'mw') && strcmp(P.Pulses{3}.Channel,'rf') && ...
  P.Pulses{2}.tp==0 && isequal(P.Pulses{2}.Frequency,[0 0]) && P.Pulses{2}.Phase==0 && strcmp(P.Pulses{2}.Type,'rectangular');

% One swept quantity: element of the sequence (0: rfFreq), pulse field,
% values, type, element, changes, step, axis
cases = {
  4, '',          [0.5 0.6 0.7],             'delay',     [], [0;0.1;0.2],  0.1, [0.5 0.6 0.7]
  4, '',          [0.5;0.6;0.8],             'delay',     [], [0;0.1;0.3],  NaN, [0.5 0.6 0.8]
  3, 'Flip',      pi-[0 1 2],                'pulse',     [], [0;-1;-2],    -1,  pi-[0 1 2]
  1, 'tp',        [0.1 0.2 0.3],             'pulse',     [], [0;0.1;0.2],  0.1, [0.1 0.2 0.3]
  1, 'n',         {[6 8] [6 10] [6 12]},     'pulse',     2,  [0;2;4],      2,   1:3
  1, 'Frequency', {[-50 50] [-45 55] [-40 60]}, 'pulse',  [], [0;5;10],     5,   [-50 -45 -40]
  1, 'Frequency', {[-50 50] [-50 55] [-50 60]}, 'pulse',  2,  [0;5;10],     5,   1:3
  0, '',          [12 12.5 13],              'rfCarrier', [], [0;0.5;1],    0.5, [12 12.5 13]
  };
tol = 1e-12;
for k = 1:size(cases,1)
  E = Exp;
  e = cases{k,1};
  if e==0
    E.rfFreq = cases{k,3};
  elseif isempty(cases{k,2})
    E.Sequence{e} = cases{k,3};
  else
    E.Sequence{e}.(cases{k,2}) = cases{k,3};
  end
  P = runprivate('sf_pulseprogram',E);
  C = P.Dims.Changes;
  % an element that does not change is not listed
  ok(end+1) = isscalar(C) && strcmp(C.type,cases{k,4}) && strcmp(C.field,cases{k,2}) && ...
    isequal(C.element,cases{k,5}) && areequal(C.values,cases{k,6},tol,'abs') && ...
    areequal(C.step,cases{k,7},tol,'abs')==~isnan(cases{k,7}) && isnan(C.step)==isnan(cases{k,7}) && ...
    areequal(P.Dims.axis,cases{k,8},tol,'abs'); %#ok<AGROW>
end

% Moved pulse: delays before and after it
t = 0.3 + (0:2)*0.1;  % µs
E = Exp;
E.Sequence([2 4]) = {t 0.8-t};
P = runprivate('sf_pulseprogram',E);
C = P.Dims.Changes;
ok(end+1) = isequal([C.index],[1 2]) && areequal([C.values],[0 0;0.1 -0.1;0.2 -0.2],tol,'abs') && ...
  areequal([C.step],[0.1 -0.1],tol,'abs') && areequal(P.Dims.axis,t,tol,'abs');

% Several quantities, two dimensions, also with a dimension of length 1
[t,nu] = ndgrid(0.3+(0:2)*0.1,[12 13]);
E = Exp;
E.Sequence{2} = t;
E.Sequence{3}.Flip = pi + t;
E.Sequence{4} = t + nu/10;
E.rfFreq = nu;
P = runprivate('sf_pulseprogram',E);
ok(end+1) = isequal({P.Dims(1).Changes.name},{'delay 1','Flip of pulse 2','delay 2'}) && ...
  isequal({P.Dims(2).Changes.name},{'Exp.rfFreq','delay 2'}) && isempty(P.Coupled) && ...
  isequal([P.Dims.nPoints],[3 2]) && strcmp(P.Dims(1).label,'delay 1 (µs)');
E = Exp;
E.Sequence{2} = reshape(0.3:0.1:0.5,1,1,3);
P = runprivate('sf_pulseprogram',E);
ok(end+1) = isequal([P.Dims.nPoints],3);

% Product of two sweeps
[x,T] = ndgrid([0 0.5 1],[1 2]);
E = Exp;
E.Sequence{2} = x.*T;
P = runprivate('sf_pulseprogram',E);
ok(end+1) = isscalar(P.Coupled) && areequal(P.Coupled.values,x.*(T-1),tol,'abs') && ...
  isequal(P.Coupled.dims,[1 2]) && areequal(P.Dims(1).Changes.values,[0;0.5;1],tol,'abs') && ...
  strcmp(P.Dims(1).label,'point number');

% Errors in pulses
iq = struct('IQ',[1 1 1],'t',[0 1 2]);
errorCases = {
  setfield(iq,'Channel','rf'),       'only available for microwave pulses' %#ok<*SFLD>
  rmfield(iq,'t'),                   'time axis is missing'
  setfield(iq,'IQ',ones(2,3)),       'single waveform'
  rmfield(rf,'tp'),                  'need a pulse length'
  setfield(p1,'Frequency',{[0 1 2]}),  'a range [start end]'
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

end
