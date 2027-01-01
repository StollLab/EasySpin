% sf_pulseprogram  Parse the pulse sequence and its indirect dimensions
%
%   Program = sf_pulseprogram(Exp)
%
%   Reads Exp.Sequence and Exp.rfFreq, and checks their syntax. This is the
%   only function that interprets these fields (the swept values with
%   sf_findsweeps).
%   The rest of saffron (both engines, axes, plots, checks) uses its output.
%   The program at a point of the indirect dimensions is obtained with
%   sf_programpoint.
%
%   Arrays instead of numbers for delays, pulse fields and Exp.rfFreq are
%   sweeps. The size of the arrays is the size of the output, see
%   sf_findsweeps. Each array dimension is an indirect dimension.
%
%   Input:
%     Exp  experiment structure, with fields
%       Sequence    pulse sequence: cell array of pulses (structures) and
%                   delays (µs), with arrays for swept values
%       rfFreq      RF carrier frequency (MHz), or an array for a sweep,
%                   optional
%       tau, T, t1, t2, dt, tprf, nPoints   only checked: parameters of
%                   predefined experiments, not allowed here
%
%   Output:
%     Program  structure with fields
%       isPulse       true for pulses, false for delays, one per element of
%                     Exp.Sequence, row
%       Pulses        pulses at the first point, 1 x nPulses cell array, with
%                     the fields as given and these always present:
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
%       delays        lengths of the delays (µs) at the first point, 1 x
%                     nDelays
%       rfCarrier     RF carrier frequency (MHz) at the first point, 0 if
%                     Exp.rfFreq is not given (the frequencies of RF pulses
%                     are then absolute)
%       Dims          indirect dimensions, 1 x nDims structure array, with
%                     fields
%         nPoints       number of points
%         axis          axis of this dimension, 1 x nPoints: values of the
%                       first quantity (rfFreq, then in the order of the
%                       sequence) that changes along this dimension only
%                       (for a band that moves, its start), or the point
%                       numbers if there is no such quantity
%         label         description of the axis, e.g. 'delay 2 (µs)' or
%                       'point number'
%         Changes       structure array, one element per changed quantity,
%                       starting with the quantity of the axis. A dimension
%                       without changes has a change of zero. With fields
%           name          description, e.g. 'delay 2' or 'Flip of pulse 1'
%           type          'delay', 'pulse' or 'rfCarrier'
%           index         number of the delay or pulse, [] for 'rfCarrier'
%           field         pulse field, '' for other types
%           element       element of the pulse field, [] for all elements
%           values        change at each point, nPoints x 1; empty for
%                         user-defined waveforms (field 'IQ')
%           step          change per step if the changes are linear and start
%                         at 0, NaN otherwise
%                     The changes along several dimensions add up.
%       Coupled       parts of swept quantities that are not a sum of changes
%                     along the dimensions, e.g. for a product of two sweeps;
%                     they come on top of the changes in Dims. Structure
%                     array, empty if there are none, with the same fields as
%                     Changes (without step), where values is an array over
%                     all points, and
%           dims          dimensions along which this part changes
%           scale         largest magnitude of the quantity, for rounding errors
%       sweptLength   true for pulses whose length tp changes, 1 x nPulses

function Program = sf_pulseprogram(Exp)

Sequence = Exp.Sequence;
if ~iscell(Sequence) || isempty(Sequence)
  error('Exp.Sequence must be a cell array of pulses and delays.');
end

% Swept values, given as arrays. From here on, the sequence and the RF
% frequency are those at the first point.
rfFreq = [];
if isfield(Exp,'rfFreq'), rfFreq = Exp.rfFreq; end
[Sequence,rfFreq,Sweeps,nPoints] = sf_findsweeps(Sequence,rfFreq);

% Parameters of predefined experiments have no effect on a user-defined
% sequence (sf_predefinedexperiments removes them from Exp)
for f = {'tau','T','t1','t2','dt','tprf','nPoints'}
  if isfield(Exp,f{1}) && ~isempty(Exp.(f{1}))
    error(['Exp.%s is only used by predefined experiments. In a user-defined experiment, give ' ...
      'the values of delays and pulses in Exp.Sequence, as arrays for a sweep.'],f{1});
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
    error('Delays in Exp.Sequence must be nonnegative numbers (in µs), or arrays of them for a sweep.');
  end
  Program.delays(k) = delay;
end

% RF carrier
Program.rfCarrier = 0;
if isfield(Exp,'rfFreq')
  if ~isnumeric(rfFreq) || ~isscalar(rfFreq) || ~isreal(rfFreq) || ~(rfFreq>0)
    error('Exp.rfFreq (RF carrier frequency, in MHz) must be a positive number, or an array of them for a sweep.');
  end
  Program.rfCarrier = rfFreq;
end
if ~any(Program.isRF) && any(strcmp({Sweeps.type},'rfCarrier'))
  error('Exp.rfFreq is swept, but the sequence has no RF pulses.');
end

% Indirect dimensions
Program.Dims = struct('nPoints',{},'axis',{},'label',{},'Changes',{});
Program.Coupled = struct('name',{},'type',{},'index',{},'field',{},'element',{},'values',{},'dims',{},'scale',{});
if ~isempty(Sweeps)
  Program = sweepDimensions(Program,Sweeps,nPoints);
end

% Pulses with a swept length
Program.sweptLength = arrayfun(@(k) any(sf_gridchange(Program,'pulse',k,'tp'),'all'),1:nPulses);

end


%-------------------------------------------------------------------------------
% sweepDimensions  Indirect dimensions from swept values
%
%   Program = sweepDimensions(Program,Sweeps,nPoints)
%
%   Input:
%     Program  pulse program with empty Dims and Coupled, see sf_pulseprogram
%     Sweeps   swept quantities, from sf_findsweeps
%     nPoints  number of points of each dimension
%
%   Output:
%     Program  pulse program with Dims and Coupled
function Program = sweepDimensions(Program,Sweeps,nPoints)

nDims = numel(nPoints);
NoChanges = struct('name',{},'type',{},'index',{},'field',{},'element',{},'values',{},'step',{});
Dims = struct('nPoints',num2cell(nPoints),'axis',[],'label','','Changes',NoChanges);

for S = Sweeps
  Change = struct('name',S.name,'type',S.type,'index',S.index,'field',S.field,...
    'element',S.element,'values',[],'step',NaN);

  % User-defined waveforms
  if strcmp(S.field,'IQ')
    for d = S.dims
      Dims(d).Changes(end+1) = Change;
    end
    continue
  end

  scale = max(abs(S.values),[],'all');
  [first,Lines,residual,coupledDims] = sf_splitsweep(S.values,nPoints,scale);
  changing = find(arrayfun(@(L) any(L.values),Lines));
  for d = changing
    Change.values = Lines(d).values;
    Change.step = Lines(d).step;
    % The first quantity that changes along this dimension only gives the
    % axis. It is put first in Changes.
    if isempty(Dims(d).axis) && isscalar(changing) && isempty(residual) && isempty(S.element)
      Dims(d).axis = first + Change.values.';
      Dims(d).label = axisDescription(S);
      Dims(d).Changes = [Change Dims(d).Changes];
    else
      Dims(d).Changes(end+1) = Change;
    end
  end
  if ~isempty(residual)
    C = rmfield(Change,'step');
    C.values = residual;
    C.dims = coupledDims;
    C.scale = scale;
    Program.Coupled(end+1) = C;
  end
end

for d = 1:nDims
  if isempty(Dims(d).Changes)
    % No change along the first line of this dimension: all values are the
    % same, or the changes are only in Coupled. Add a change of zero, since
    % each dimension has at least one.
    S = Sweeps(1);
    if strcmp(S.field,'IQ')
      S = struct('name','Phase of pulse 1','type','pulse','index',1,'field','Phase','element',[],'values',NaN);
    end
    Dims(d).Changes = struct('name',S.name,'type',S.type,'index',S.index,'field',S.field,...
      'element',S.element,'values',zeros(nPoints(d),1),'step',0);
    if all(S.values==S.values(1),'all')
      Dims(d).axis = repmat(S.values(1),1,nPoints(d));
      Dims(d).label = axisDescription(S);
    end
  end
  if isempty(Dims(d).axis)
    Dims(d).axis = 1:nPoints(d);
    Dims(d).label = 'point number';
  end
end
Program.Dims = Dims;

end


%-------------------------------------------------------------------------------
% axisDescription  Name and unit of a swept quantity
%
%   str = axisDescription(Sweep)
%
%   Input:
%     Sweep  swept quantity, see sf_findsweeps; uses type, field, name
%
%   Output:
%     str    description, e.g. 'delay 2 (µs)'
function str = axisDescription(Sweep)
units = struct('tp','µs','Flip','rad','Phase','rad','Amplitude','MHz','Frequency','MHz',...
  'B2','mT','tFWHM','µs','trise','µs','zerocross','µs');
str = Sweep.name;
if strcmp(Sweep.type,'delay')
  str = sprintf('%s (µs)',str);
elseif strcmp(Sweep.type,'rfCarrier')
  str = sprintf('%s (MHz)',str);
elseif isfield(units,Sweep.field)
  str = sprintf('%s (%s)',str,units.(Sweep.field));
end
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
  if (isGiven('Phase') && any(Pulse.Phase~=0)) || isGiven('Amplitude')
    error(['Pulse %d: Phase and Amplitude have no effect on a user-defined waveform (IQ). ' ...
      'Include them in the waveform, and use Exp.PhaseCycle for phase cycles.'],k);
  end
  if ~iscell(Pulse.IQ), Pulse.IQ = {Pulse.IQ}; end
  if ~iscell(Pulse.t), Pulse.t = {Pulse.t}; end
  if ~all(cellfun(@(IQ) isnumeric(IQ) && isvector(IQ),Pulse.IQ),'all')
    error(['Pulse %d: Pulse.IQ must be a single waveform (a vector), or a cell array of waveforms ' ...
      'for a sweep. To change its phase in a phase cycle, use Exp.PhaseCycle.'],k);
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

