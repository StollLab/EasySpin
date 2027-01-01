% sf_pulseprogram  Parse the pulse sequence and its indirect dimensions
%
%   Program = sf_pulseprogram(Exp)
%
%   Reads Exp.Sequence, Exp.nPoints and Exp.Dim1, Exp.Dim2, ..., and checks
%   their syntax. This is the only function that interprets these fields.
%   The rest of saffron (both engines, axes, plots, checks) uses its output.
%   The program at a point of the indirect dimensions is obtained with
%   sf_programpoint.
%
%   Each line of Exp.DimN lists one or more parameters, separated by commas,
%   and how they change:
%     'dK'             length of delay K (µs)
%     'pK.Position'    position of pulse K: the delay before it gets longer
%                      and the delay after it shorter
%     'pK.Field'       field of pulse K ('t' is the same as 'tp')
%     'pK.Field(i)'    element i of this field
%     'pK.IQ'          user-defined waveform of pulse K, one per point
%     'rfFreq'         RF carrier frequency (MHz)
%   A single number is the change per step. A vector gives the change at each
%   point, relative to the value in Exp.Sequence. For 'pK.Frequency', a row
%   [start end] gives the changes of the two band edges per step, and an
%   nPoints x 2 array their changes at each point; a vector with one change
%   per point must be a column.
%
%   Input:
%     Exp  experiment structure, with fields
%       Sequence    pulse sequence: cell array of pulses (structures) and
%                   delays (µs)
%       nPoints     number of points of each indirect dimension, optional
%       Dim1, Dim2, ...   incrementation scheme
%       rfFreq      RF carrier frequency (MHz), optional
%       tau, T, t1, t2, dt, tprf   only checked: parameters of predefined
%                   experiments, not allowed here
%
%   Output:
%     Program  structure with fields
%       isPulse       true for pulses, false for delays, one per element of
%                     Exp.Sequence, row
%       Pulses        pulses as given, 1 x nPulses cell array, with these
%                     fields always present:
%         Channel       'mw' (default) or 'rf'
%         Type          default 'rectangular'
%         tp            length (µs), default 0; for a user-defined waveform
%                       (IQ), the length of its time axis t (of the longest
%                       one, if there is one per point)
%         Frequency     [start end], equal for a single frequency, default 0
%         Phase         default 0
%                     For user-defined waveforms, IQ and t are cell arrays,
%                     with one element per point or a single one.
%       isRF          true for RF pulses, 1 x nPulses
%       delays        lengths of the delays (µs), 1 x nDelays
%       rfCarrier     RF carrier frequency (MHz), 0 if Exp.rfFreq is not
%                     given (the frequencies of RF pulses are then absolute)
%       Dims          indirect dimensions, 1 x nDims structure array, with
%                     fields
%         nPoints       number of points
%         axis          values of the first parameter at each point, 1 x
%                       nPoints; its changes for a 'Position'; empty for an
%                       'IQ'; the first band edge that changes for a
%                       'Frequency'
%         label         parameters in the first line, e.g. 'd1,d2'
%         Changes       structure array, one element per changed quantity
%                       in the order given ('pK.Position' gives two, for the
%                       delays before and after the pulse), with fields
%           target        parameter as given, e.g. 'p2.Position'
%           type          'delay', 'pulse' or 'rfCarrier'
%           index         number of the delay or pulse, [] for 'rfCarrier'
%           field         pulse field, '' for other types
%           element       element of the pulse field, [] for all elements
%           values        change at each point, nPoints x 1; nPoints x 2
%                         for different changes of the two band edges of a
%                         'Frequency'; empty for an 'IQ'
%           step          change per step if the changes are linear and start
%                         at 0, NaN otherwise

function Program = sf_pulseprogram(Exp)

Sequence = Exp.Sequence;
if ~iscell(Sequence) || isempty(Sequence)
  error('Exp.Sequence must be a cell array of pulses and delays.');
end

% Parameters of predefined experiments have no effect on a user-defined
% sequence (sf_predefinedexperiments removes them from Exp)
for f = {'tau','T','t1','t2','dt','tprf'}
  if isfield(Exp,f{1}) && ~isempty(Exp.(f{1}))
    error(['Exp.%s is only used by predefined experiments. In a user-defined experiment, give ' ...
      'delays and pulses in Exp.Sequence, and increments in Exp.Dim1, Exp.Dim2, ...'],f{1});
  end
end

Program.isPulse = reshape(cellfun(@isstruct,Sequence),1,[]);

% Pulses
pulsePositions = find(Program.isPulse);
nPulses = numel(pulsePositions);
Program.Pulses = cell(1,nPulses);
Program.isRF = false(1,nPulses);
for k = 1:nPulses
  Program.Pulses{k} = parsePulse(Sequence{pulsePositions(k)},k);
  Program.isRF(k) = strcmp(Program.Pulses{k}.Channel,'rf');
end

% Delays
delayPositions = find(~Program.isPulse);
Program.delays = zeros(1,numel(delayPositions));
for k = 1:numel(delayPositions)
  delay = Sequence{delayPositions(k)};
  if ~isnumeric(delay) || ~isscalar(delay) || ~isreal(delay) || ~(delay>=0)
    error('Delays in Exp.Sequence must be single nonnegative numbers (in µs).');
  end
  Program.delays(k) = delay;
end

% RF carrier
Program.rfCarrier = 0;
if isfield(Exp,'rfFreq')
  if ~isnumeric(Exp.rfFreq) || ~isscalar(Exp.rfFreq) || ~isreal(Exp.rfFreq) || ~(Exp.rfFreq>0)
    error('Exp.rfFreq (RF carrier frequency, in MHz) must be a single positive number.');
  end
  Program.rfCarrier = Exp.rfFreq;
end

% Indirect dimensions
Dims = struct('nPoints',{},'axis',{},'label',{},'Changes',{});
nPoints = [];
if isfield(Exp,'nPoints'), nPoints = Exp.nPoints; end
if isfield(Exp,'Dim')
  error('Exp.Dim is not supported. Number the dimensions, e.g. Exp.Dim1.');
end
% Every Exp.DimN needs its number of points
for f = fieldnames(Exp).'
  dimField = f{1};
  d = str2double(regexp(dimField,'(?<=^Dim)\d+$','match','once'));  % NaN for other fields
  if d>numel(nPoints) && ~isempty(Exp.(dimField))
    error(['Exp.%s is given, but Exp.nPoints has %d element(s). Give the number of points ' ...
      'of each indirect dimension in Exp.nPoints.'],dimField,numel(nPoints));
  end
end
for d = 1:numel(nPoints)
  dimField = sprintf('Dim%d',d);
  dimName = ['Exp.' dimField];
  if ~isfield(Exp,dimField)
    error('%s is missing. Exp.nPoints has %d element(s), one per indirect dimension.',dimName,numel(nPoints));
  end
  Lines = Exp.(dimField);
  if ~iscell(Lines) || size(Lines,2)~=2 || isempty(Lines)
    error('%s must be a cell array with parameters and their changes, e.g. {''d1'' 0.1}.',dimName);
  end
  Changes = [];
  for iLine = 1:size(Lines,1)
    targets = strtrim(regexp(char(Lines{iLine,1}),',','split'));
    for k = 1:numel(targets)
      [newChanges,ax] = parseTarget(targets{k},Lines{iLine,2},nPoints(d),dimName,Program);
      if isempty(Changes)  % first parameter
        Dims(d).axis = ax;
        Dims(d).label = strjoin(targets,',');
      end
      Changes = [Changes newChanges]; %#ok<AGROW>
    end
  end
  Dims(d).nPoints = nPoints(d);
  Dims(d).Changes = Changes;
end
Program.Dims = Dims;

end


%-------------------------------------------------------------------------------
% parsePulse  Check a pulse and add the defaults
%
%   Pulse = parsePulse(Pulse,k)
%
%   Input:
%     Pulse  pulse structure, element of Exp.Sequence
%     k      pulse number, for error messages
%
%   Output:
%     Pulse  pulse structure with defaults, see sf_pulseprogram
function Pulse = parsePulse(Pulse,k)

if ~isscalar(Pulse)
  error('Simultaneous pulses (struct arrays in Exp.Sequence) are not supported yet.');
end
isGiven = @(f) isfield(Pulse,f) && ~isempty(Pulse.(f));

% Custom excitation operators are not supported (all pulses act on the
% total electron spin)
if isfield(Pulse,'Operator')
  error('Pulse field Operator is not supported. Pulses act on all electron spins; select spins by their resonance frequencies instead.');
end

% Unknown fields, e.g. misspelled ones
knownFields = {'Channel','Type','tp','Flip','Amplitude','Qcrit','B2','Phase','Frequency',...
  'IQ','t',...  % user-defined waveform
  'TimeStep','tFWHM','trunc','zerocross','beta','n','nwurst','trise',...  % pulse shapes, see pulse()
  'A0','x0','FWHM','An','Bn',...
  'FrequencyResponse','ResonatorFrequency','ResonatorQL','mwFreq'};  % resonator compensation in pulse()
for f = reshape(setdiff(fieldnames(Pulse),knownFields),1,[])
  if ~isGiven(f{1}), continue; end
  match = strcmpi(f{1},knownFields);
  if any(match)
    hint = sprintf('Use %s instead (field names are case-sensitive).',strjoin(knownFields(match),' or '));
  else
    hint = sprintf('The pulse fields are: %s.',strjoin(knownFields,', '));
  end
  error('Pulse %d: unknown field %s. %s',k,f{1},hint);
end
if isGiven('t') && ~isfield(Pulse,'IQ')
  error('Pulse %d: t is the time axis of a user-defined waveform (IQ). Give the pulse length in tp.',k);
end

if ~isGiven('Channel'), Pulse.Channel = 'mw'; end
Pulse.Channel = lower(char(Pulse.Channel));
if ~any(strcmp(Pulse.Channel,{'mw','rf'}))
  error('Pulse %d: Channel must be ''mw'' or ''rf''.',k);
end
isRF = strcmp(Pulse.Channel,'rf');

% Length, and user-defined waveforms
if ~isfield(Pulse,'IQ')
  if ~isGiven('tp'), Pulse.tp = 0; end
  if isRF && Pulse.tp<=0
    error('Pulse %d: RF pulses need a pulse length (tp>0).',k);
  end
else
  if isRF
    error('Pulse %d: user-defined waveforms (IQ) are only available for microwave pulses.',k);
  end
  if ~isGiven('t')
    error('Pulse %d has a user-defined waveform (IQ), but its time axis is missing. Give it in Pulse.t.',k);
  end
  if ~iscell(Pulse.IQ), Pulse.IQ = {Pulse.IQ}; end
  if ~iscell(Pulse.t), Pulse.t = {Pulse.t}; end
  if ~all(cellfun(@(IQ) isnumeric(IQ) && isvector(IQ),Pulse.IQ),'all')
    error(['Pulse %d: Pulse.IQ must be a single waveform (a vector), or a cell array of waveforms ' ...
      'for an indirect dimension. To change its phase in a phase cycle, use Exp.PhaseCycle.'],k);
  end
  Pulse.tp = max(cellfun(@(t) t(end)-t(1),Pulse.t),[],'all');
end

if ~isGiven('Phase'), Pulse.Phase = 0; end
if ~isGiven('Frequency'), Pulse.Frequency = 0; end
if numel(Pulse.Frequency)>2
  error('Pulse %d: Frequency must be a single frequency or a range [start end].',k);
end
Pulse.Frequency = [Pulse.Frequency(1) Pulse.Frequency(end)];
if ~isGiven('Type'), Pulse.Type = 'rectangular'; end
Pulse.Type = char(Pulse.Type);

end


%-------------------------------------------------------------------------------
% parseTarget  Parse a parameter of an indirect dimension and its changes
%
%   [Changes,ax] = parseTarget(target,v,n,dimName,Program)
%
%   Input:
%     target   parameter, e.g. 'd2', 'p1.Frequency(2)', 'p3.Position'
%     v        its changes, as given in Exp.DimN
%     n        number of points of the dimension
%     dimName  'Exp.Dim1', 'Exp.Dim2', ..., for error messages
%     Program  pulse program; uses Pulses, isPulse, isRF, delays, rfCarrier
%
%   Output:
%     Changes  structure array, see sf_pulseprogram
%     ax       values of the parameter at each point, 1 x n, see
%              sf_pulseprogram
function [Changes,ax] = parseTarget(target,v,n,dimName,Program)

Changes = struct('target',target,'type','','index',[],'field','','element',[],'values',[],'step',NaN);

% RF carrier
if strcmp(target,'rfFreq')
  if ~any(Program.isRF)
    error('%s changes rfFreq, but the sequence has no RF pulses.',dimName);
  end
  if Program.rfCarrier==0
    error('%s sweeps the RF carrier frequency rfFreq, so Exp.rfFreq (MHz) is needed.',dimName);
  end
  Changes.type = 'rfCarrier';
  [Changes.values,Changes.step] = pointValues(v,n,dimName);
  ax = Program.rfCarrier + Changes.values.';
  return
end
if any(strcmp(target,{'mwFreq','Field'}))
  error('%s: indirect dimensions over Exp.%s are not supported yet.',dimName,target);
end

% Delays
tok = regexp(target,'^d(\d+)$','tokens','once');
if ~isempty(tok)
  Changes.type = 'delay';
  Changes.index = str2double(tok{1});
  if Changes.index<1 || Changes.index>numel(Program.delays)
    error('%s: delay %s does not exist.',dimName,target);
  end
  [Changes.values,Changes.step] = pointValues(v,n,dimName);
  ax = Program.delays(Changes.index) + Changes.values.';
  return
end

% Pulses
tok = regexp(target,'^p(\d+)\.(\w+)(\(\d+\))?$','tokens','once');
if isempty(tok)
  error(['%s: ''%s'' is not a parameter that can be changed. Use e.g. ''d1'' for a delay, ' ...
    '''p1.Flip'' for a pulse parameter, ''p2.Position'', or ''rfFreq''.'],dimName,target);
end
iPulse = str2double(tok{1});
field = tok{2};
element = str2double(tok{3}(2:end-1));
if isnan(element), element = []; end
if iPulse<1 || iPulse>numel(Program.Pulses)
  error('%s: pulse p%d does not exist.',dimName,iPulse);
end
Pulse = Program.Pulses{iPulse};

% A moved pulse lengthens the delay before it and shortens the one after it
if strcmp(field,'Position')
  pulsePositions = find(Program.isPulse);
  neighbors = pulsePositions(iPulse) + [-1 +1];
  if neighbors(1)<1 || neighbors(2)>numel(Program.isPulse) || any(Program.isPulse(neighbors))
    error('%s: moving pulse p%d needs a delay before and after it in Exp.Sequence.',dimName,iPulse);
  end
  Changes.type = 'delay';
  Changes.index = pulsePositions(iPulse) - iPulse;  % number of delays before the pulse
  [Changes.values,Changes.step] = pointValues(v,n,dimName);
  ax = Changes.values.';
  Changes(2) = Changes;
  Changes(2).index = Changes(1).index + 1;
  Changes(2).values = -Changes(1).values;
  Changes(2).step = -Changes(1).step;
  return
end

Changes.type = 'pulse';
Changes.index = iPulse;
Changes.field = field;
Changes.element = element;

% User-defined waveforms: one per point
hasIQ = isfield(Pulse,'IQ');
if strcmp(field,'IQ')
  if ~hasIQ || numel(Pulse.IQ)<n || numel(Pulse.t)<n
    error('%s: pulse p%d needs one waveform and one time axis per point, in the cell arrays Pulse.IQ and Pulse.t.',dimName,iPulse);
  end
  ax = zeros(1,0);
  return
end
if hasIQ
  error('%s: pulse p%d has a user-defined waveform, so only its IQ and its Position can be changed, not %s.',dimName,iPulse,field);
end

if strcmp(field,'t'), field = 'tp'; Changes.field = field; end
isGiven = @(f) isfield(Pulse,f) && isnumeric(Pulse.(f)) && ~isempty(Pulse.(f));
if ~isGiven(field)
  % suggest the field that sets the pulse strength, e.g. Amplitude for Flip
  hint = '';
  strengthFields = {'Flip','Amplitude','Qcrit','B2'};
  if any(strcmp(field,strengthFields))
    k = find(cellfun(isGiven,strengthFields),1);
    if ~isempty(k), hint = sprintf(' Change p%d.%s instead.',iPulse,strengthFields{k}); end
  end
  error('%s: field %s of pulse p%d is not set and cannot be changed.%s',dimName,field,iPulse,hint);
end
start = Pulse.(field);

% Frequency: different changes of the two band edges
if strcmp(field,'Frequency') && isempty(element) && ~iscolumn(v)
  if isequal(size(v),[1 2])
    Changes.values = (0:n-1).'*v;
  elseif isequal(size(v),[n 2])
    Changes.values = v;
  else
    error(['%s: the values for %s must be a step (a number, or [start end] for the band edges), ' ...
      'or one value per point (a column, or one row [start end] per point).'],dimName,target);
  end
  [~,iEdge] = max(any(Changes.values~=0,1));  % first edge that changes
  ax = start(iEdge) + Changes.values(:,iEdge).';
  return
end

if ~isempty(element) && (element<1 || element>numel(start))
  error('%s: %s does not exist, since %s of pulse p%d has %d element(s).',dimName,target,field,iPulse,numel(start));
end
[Changes.values,Changes.step] = pointValues(v,n,dimName);
if isempty(element), element = 1; end
ax = start(element) + Changes.values.';

end


%-------------------------------------------------------------------------------
% pointValues  Changes of a parameter at each point of a dimension
%
%   [values,step] = pointValues(v,n,dimName)
%
%   Input:
%     v        change per step (number), or change at each point (vector)
%     n        number of points
%     dimName  'Exp.Dim1', 'Exp.Dim2', ..., for error messages
%
%   Output:
%     values   change at each point, n x 1
%     step     change per step if the changes are linear and start at 0, NaN
%              otherwise
function [values,step] = pointValues(v,n,dimName)
if ~isnumeric(v)
  error('%s: the changes of the parameters must be numbers.',dimName);
end
if isscalar(v)
  values = v*(0:n-1).';
  step = v;
  return
end
if numel(v)~=n
  error('%s: the number of values (%d) does not match Exp.nPoints (%d) of this dimension.',dimName,numel(v),n);
end
values = v(:);
step = NaN;
if values(1)==0 && all(abs(diff(values,2))<=1e-12*max(abs(values)))
  step = values(2);
end
end
