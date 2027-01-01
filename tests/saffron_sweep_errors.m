function ok = test()  %#ok<FNDEF>

% Checks of swept values given as arrays

Sys.S = 1/2;
p90.Flip = pi/2;
p180.Flip = pi;
t = 0.1:0.1:0.5;
[t1,t2] = ndgrid(0.1:0.1:0.3,0.1:0.1:0.4);
Exp.Field = 350;  % mT
set_ = @(S,f,v) setfield(S,f,v); %#ok<SFLD>

bands = (0:10:30).' + [-20 20];  % MHz
[tBands,~] = ndgrid(0.1:0.1:0.4,1:2);
chirp = struct('Type','quartersin/linear','trise',0.01,'tp',0.05,'Flip',pi);
wave = struct('IQ',ones(1,11),'t',(0:10)*1e-3);

errorCases = {
  {p90 t p180 t(1:3)}                          'same size'
  {p90 t1 p180 t2.'}                           'use ndgrid'
  {p90 t1 p180 t(1:3)}                         'use ndgrid'
  {p90 0.3-t p180 0.1}                         'length of delay 1 cannot be negative'
  {set_(p90,'tp',t-0.3) 0.1 p180 0.1}          'length of pulse 1 cannot be negative'
  {p90 [0.1 NaN] p180 0.1}                     'finite real numbers'
  {p90 0.1 set_(p180,'Frequency',{[1 2] 3}) 0.1}   'same number of values'
  {p90 0.1 set_(p180,'Frequency',{'a' 'b'}) 0.1}   'same number of values'
  {p90 [] p180 0.1}                            'nonnegative numbers'
  {p90 0.1 set_(p180,'Frequency',bands) 0.1}   'one band per cell'
  {p90 t p180 0.1 set_(p180,'Frequency',bands) 0.1}    'one band per cell'
  {p90 tBands set_(chirp,'Frequency',bands) 0.1}       'one band per cell'
  {set_(p90,'TimeStep',[1 2]*1e-4) 0.1 p180 0.1}       'TimeStep cannot be swept'
  {set_(p90,'mwFreq',[9 10]) t p180 0.1}               'mwFreq cannot be swept'
  {set_(p90,'Type',{'gaussian' 'sinc'}) 0.1}           'Type cannot be swept'
  {set_(p90,'Type',["gaussian" "sinc"]) 0.1}           'Type cannot be swept'
  {set_(wave,'Phase',t) 0.1}                   'Phase has no effect'
  {set_(wave,'Phase',1) 0.1}                   'Phase and Amplitude have no effect'
  {set_(wave,'Amplitude',5) 0.1}               'Phase and Amplitude have no effect'
  {struct('IQ',{{1 1}},'t',{{[0 1] [0 1] [0 1]}}) 0.1}  'one per waveform'
  };
ok = logical([]);
for k = 1:size(errorCases,1)
  E = Exp;
  E.Sequence = errorCases{k,1};
  ok(end+1) = contains(errorMessage(Sys,E),errorCases{k,2}); %#ok<AGROW>
end

% Field and microwave frequency cannot be swept
for f = {'Field','mwFreq'}
  E = Exp;
  E.Sequence = {p90 t(1:3) p180 0.1};
  E.(f{1}) = [1 2 3];
  ok(end+1) = contains(errorMessage(Sys,E),['Exp.' f{1} ' must be a single number']); %#ok<AGROW>
end

% The detection window must start after the last pulse at all points
for w = {-0.2,[-0.2 0.2]}
  E = Exp;
  E.mwFreq = 9.8;  % GHz
  E.DetWindow = w{1};  % µs
  E.Sequence = {p90 flip(t) p180 flip(t)};
  ok(end+1) = contains(errorMessage(Sys,E),'extends into a pulse'); %#ok<AGROW>
  E.Sequence = {p90 flip(t)+0.1 p180 flip(t)+0.1};
  for method = {'subspace','fullspace'}
    ok(end+1) = isempty(errorMessage(Sys,E,struct('Method',method{1},'GridSize',7))); %#ok<AGROW>
  end
end

% The old fields for sweeps are not supported anymore
E = Exp;
E.Sequence = {p90 0.1 p180 0.1};
E.nPoints = 5;
ok(end+1) = contains(errorMessage(Sys,E),'Exp.nPoints is only used by predefined');
for f = {'Dim','Dim1','Dim12'}
  E = Exp;
  E.Sequence = {p90 0.1 p180 0.1};
  E.(f{1}) = {'d2' 0.1};
  ok(end+1) = contains(errorMessage(Sys,E),['Exp.' f{1} ' is no longer supported']); %#ok<AGROW>
end

% Swept RF carrier without RF pulse
E = Exp;
E.Sequence = {p90 0.1 p180 0.1};
E.rfFreq = 10:20;
ok(end+1) = contains(errorMessage(Sys,E),'no RF pulses');

% Rounding errors in calculated delays are not negative delays
E = Exp;
E.Sequence = {p90 t p180 (0.3+0.2)-t(5)-eps+0*t};
ok(end+1) = isempty(errorMessage(Sys,E));

% Nutation: a swept length of a pulse with an Amplitude can start at zero,
% but a single pulse needs a length
nut.Amplitude = 10;  % MHz
nut.tp = 0:0.025:0.1;  % µs
E = Exp;
E.mwFreq = 9.8;  % GHz
E.MolFrame = [0 0 0];
E.Pathways = '0+-';
E.Sequence = {nut 1 p90 0.2 p180 0.2};
Sys.g = E.mwFreq*1e9*planck/bmagn/(E.Field*1e-3);  % on resonance
[~,y] = saffron(Sys,E);
ok(end+1) = areequal(y/y(1),cos(2*pi*nut.Amplitude*nut.tp),1e-6,'abs');
ok(end+1) = contains(errorMessage(Sys,E,struct('Method','fullspace')),'sweep that starts at zero');
E.Sequence{1}.tp = 0;
ok(end+1) = contains(errorMessage(Sys,E),'flip angle (Flip) is missing');

% The full-space engine cannot change between ideal and finite pulses
E.Sequence = {struct('Flip',pi/2,'tp',[0 0.01 0.02]) 0.2 p180 0.2};
E = rmfield(E,'Pathways');
ok(end+1) = contains(errorMessage(Sys,E,struct('Method','fullspace')),'zero at some points');

end

% Message of the error that saffron gives, empty if there is none
function msg = errorMessage(Sys,Exp,Opt)
if nargin<3, Opt = struct; end
msg = '';
try
  [~] = saffron(Sys,Exp,Opt);
catch err
  msg = err.message;
end
end
