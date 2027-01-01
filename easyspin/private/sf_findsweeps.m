% sf_findsweeps  Find the swept values in a pulse sequence
%
%   [Sequence,rfFreq,Sweeps,nPoints] = sf_findsweeps(Sequence,rfFreq)
%
%   A delay, a pulse field or the RF carrier frequency is swept if it is
%   given as an array instead of a single number. All swept arrays have the
%   same size, which is the size of the output: element (i,j,...) of each
%   array is the value at point (i,j,...).
%     - vectors give one indirect dimension, and all of them change together
%       (rows and columns are equivalent)
%     - arrays from ndgrid give several indirect dimensions
%   Dimensions of length 1 are removed.
%
%   Pulse fields that consist of several numbers need one cell per point,
%   e.g. {[10 20] [20 30]} for a band. Two numbers in Frequency are a band
%   and two numbers in n the orders of the two flanks, not two points. Use
%   cells for two points, e.g. Frequency = {10 20}. Bands given as the rows of
%   an N x 2 matrix give an error.
%
%   User-defined waveforms (IQ) are swept with a cell array of waveforms, of
%   time axes (t), or both. The other fields of such a pulse have no effect,
%   so sweeping them gives an error, as do arrays in fields that cannot be
%   swept (e.g. Type).
%
%   Lengths that are negative by a rounding error are set to zero. Arrays of
%   different sizes and invalid values give an error.
%
%   Input:
%     Sequence  pulse sequence (Exp.Sequence), cell array
%     rfFreq    RF carrier frequency (Exp.rfFreq, MHz), or []
%
%   Output:
%     Sequence  pulse sequence at the first point
%     rfFreq    RF carrier frequency at the first point
%     Sweeps    swept quantities, rfFreq first and then in the order of the
%               sequence, structure array with fields
%       type      'delay', 'pulse' or 'rfCarrier'
%       index     number of the delay or pulse, [] for 'rfCarrier'
%       field     pulse field, '' for other types
%       element   element of the pulse field, [] for all elements. A field
%                 with several numbers gives one sweep per element, except
%                 a band that only moves.
%       values    values at all points, array of size nPoints; empty for
%                 user-defined waveforms (field 'IQ')
%       dims      dimensions that change the waveform, only for 'IQ'
%       name      description for messages
%     nPoints   number of points of each indirect dimension, [] without sweep

function [Sequence,rfFreq,Sweeps,nPoints] = sf_findsweeps(Sequence,rfFreq)

% Pulse fields that can be swept. Those in listFields are lists of numbers.
numberFields = {'tp','Flip','Amplitude','Qcrit','B2','Phase','Frequency',...
  'tFWHM','trunc','zerocross','beta','n','nwurst','trise'};
twoNumberFields = {'Frequency','n'};
listFields = {'A0','x0','FWHM','An','Bn'};
% Pulse fields with a single value that cannot be swept
fixedFields = {'Type','Channel','TimeStep','mwFreq','ResonatorFrequency','ResonatorQL'};

% Collect the arrays as given (field array)
Found = struct('type',{},'index',{},'field',{},'name',{},'array',{});
if isnumeric(rfFreq) && numel(rfFreq)>1
  Found(end+1) = struct('type','rfCarrier','index',[],'field','','name','Exp.rfFreq','array',rfFreq);
  rfFreq = rfFreq(1);
end
iPulse = 0;
iDelay = 0;
bandMatrices = [];  % elements of Found that are N x 2 arrays of frequencies
for e = 1:numel(Sequence)
  element = Sequence{e};
  if isstruct(element)
    iPulse = iPulse + 1;
    if ~isscalar(element), continue; end  % error in sf_pulseprogram
    for f = reshape(intersect(fieldnames(element),fixedFields,'stable'),1,[])
      value = element.(f{1});
      if ischar(value), nValues = size(value,1); else, nValues = numel(value); end
      if nValues>1
        error('Pulse %d: %s cannot be swept and needs a single value. Run one simulation per value.',iPulse,f{1});
      end
    end
    hasIQ = isfield(element,'IQ');
    if hasIQ
      % A single waveform can have several time axes, and vice versa
      IQ = element.IQ;
      if ~iscell(IQ), IQ = {IQ}; end
      nAxes = 1;
      if isfield(element,'t') && iscell(element.t), nAxes = numel(element.t); end
      if numel(IQ)>1 && (~isfield(element,'t') || ~any(nAxes==[1 numel(IQ)]))
        error('Pulse %d: give one time axis (t) for all waveforms (IQ), or one per waveform.',iPulse);
      end
      if isscalar(IQ) && nAxes>1, IQ = repmat(IQ,size(element.t)); end
      if numel(IQ)>1
        Found(end+1) = struct('type','pulse','index',iPulse,'field','IQ',...
          'name',sprintf('IQ of pulse %d',iPulse),'array',{IQ}); %#ok<*AGROW>
      end
    end
    for f = reshape(intersect(fieldnames(element),[numberFields listFields],'stable'),1,[])
      field = f{1};
      value = element.(field);
      if iscell(value)
        if isempty(value), continue; end
        swept = numel(value)>1;
        firstValue = value{1};
      else
        swept = isnumeric(value) && numel(value)>1 && ~any(strcmp(field,listFields)) && ...
          ~(numel(value)==2 && any(strcmp(field,twoNumberFields)));
        if ~swept, continue; end
        if strcmp(field,'tp'), value = clipLength(value); end
        firstValue = value(1);
      end
      if swept && hasIQ
        error('Pulse %d: %s has no effect on a user-defined waveform (IQ) and cannot be swept. Give one waveform per point in IQ.',...
          iPulse,field);
      end
      if swept
        if strcmp(field,'Frequency') && isnumeric(value) && size(value,2)==2 && ismatrix(value)
          bandMatrices(end+1) = numel(Found)+1;
        end
        Found(end+1) = struct('type','pulse','index',iPulse,'field',field,...
          'name',sprintf('%s of pulse %d',field,iPulse),'array',{value});
      end
      Sequence{e}.(field) = firstValue;
    end
  else
    iDelay = iDelay + 1;
    if isnumeric(element), element = clipLength(element); end
    Sequence{e} = element;
    if isnumeric(element) && numel(element)>1
      Found(end+1) = struct('type','delay','index',iDelay,'field','',...
        'name',sprintf('delay %d',iDelay),'array',element);
      Sequence{e} = element(1);
    end
  end
end

Sweeps = struct('type',{},'index',{},'field',{},'element',{},'values',{},'dims',{},'name',{});
nPoints = [];
if isempty(Found), return; end

% An N x 2 array of frequencies can be two dimensions, from ndgrid, or a
% mistake for N bands [start end]. It is a mistake if the pulse is
% frequency-swept, so that single frequencies make no sense. For other
% microwave pulses, it is taken as a mistake if there is no other array of
% this size. Other RF pulses never have a band.
for k = bandMatrices
  isPulse = cellfun(@isstruct,Sequence);
  Pulses = Sequence(isPulse);
  Pulse = Pulses{Found(k).index};
  frequencySwept = isfield(Pulse,'Type') && contains(char(Pulse.Type),'/') && ~endsWith(char(Pulse.Type),'/none');
  isRF = isfield(Pulse,'Channel') && strcmpi(Pulse.Channel,'rf');
  others = Found([1:k-1 k+1:end]);
  sameSize = arrayfun(@(F) isequal(size(F.array),size(Found(k).array)),others);
  if frequencySwept || (~isRF && ~any(sameSize))
    error(['%s is an array with two columns. For a sweep of bands [start end], give a cell array with one band per cell, ' ...
      'e.g. num2cell(bands,2). For a two-dimensional sweep of a single frequency, use num2cell(frequencies).'],Found(k).name);
  end
end

% Size of the grid
isVector = @(s) nnz(s>1)==1;
first = Found(1);
sizeFirst = size(first.array);
for F = Found
  s = size(F.array);
  if isVector(s) && isVector(sizeFirst)
    sameSize = prod(s)==prod(sizeFirst);
  else
    sameSize = isequal(s,sizeFirst);
  end
  if ~sameSize
    error(['All swept values need arrays of the same size, but %s has size %s and %s has size %s. ' ...
      'For sweeps along different dimensions, use ndgrid, e.g. [t1,t2] = ndgrid(0:0.1:1,0:0.1:2).'],...
      first.name,sizeString(sizeFirst),F.name,sizeString(s));
  end
end
nPoints = sizeFirst(sizeFirst>1);

% Values on the grid
for F = Found
  array = reshape(F.array,[nPoints 1]);
  Sweep = struct('type',F.type,'index',F.index,'field',F.field,'element',[],'values',[],'dims',[],'name',F.name);
  if strcmp(F.field,'IQ')
    [Sequence,Sweep.dims] = waveformSweep(array,Sequence,F.index,nPoints);
    Sweeps(end+1) = Sweep;
    continue
  end
  if iscell(array)
    nElements = cellfun(@numel,array);
    if ~all(cellfun(@isnumeric,array),'all') || any(nElements(:)~=nElements(1)) || nElements(1)==0
      error('%s: each cell must contain the same number of values, e.g. one band [start end] per point.',F.name);
    end
    values = cell(1,nElements(1));
    for k = 1:nElements(1)
      values{k} = cellfun(@(v) double(v(k)),array);
    end
  else
    values = {double(array)};
  end
  for k = 1:numel(values)
    if ~isreal(values{k}) || ~all(isfinite(values{k}),'all')
      error('%s: the swept values must be finite real numbers.',F.name);
    end
  end
  if strcmp(F.type,'delay') || strcmp(F.field,'tp')
    if any(values{1}<0,'all')
      error('The length of %s cannot be negative, but it reaches %g µs.',erase(F.name,'tp of '),min(values{1},[],'all'));
    end
  elseif strcmp(F.type,'rfCarrier') && any(values{1}<=0,'all')
    error('Exp.rfFreq (RF carrier frequency, in MHz) must be positive.');
  end
  % A band that only moves changes both of its edges in the same way
  if strcmp(F.field,'Frequency') && numel(values)==2
    bandwidth = values{2} - values{1};
    scale = max(abs([values{:}]),[],'all');
    if all(abs(bandwidth-bandwidth(1))<=1e-12*scale,'all'), values(2) = []; end
  end
  for k = 1:numel(values)
    Sweep.values = values{k};
    if numel(values)>1, Sweep.element = k; end
    Sweeps(end+1) = Sweep;
  end
end

end

%-------------------------------------------------------------------------------
% waveformSweep  Arrange user-defined waveforms along the dimensions
%
%   [Sequence,dims] = waveformSweep(IQ,Sequence,iPulse,nPoints)
%
%   Finds the dimensions along which the waveforms or their time axes
%   change, and keeps one waveform per point along these dimensions.
%
%   Input:
%     IQ        waveforms, cell array of size nPoints
%     Sequence  pulse sequence; uses the time axes t of pulse iPulse
%     iPulse    number of the pulse
%     nPoints   number of points of each dimension
%
%   Output:
%     Sequence  pulse sequence, with cell arrays IQ and t in pulse iPulse,
%               whose array dimensions are the indirect dimensions (length 1
%               along dimensions that do not change the waveform)
%     dims      dimensions that change the waveform
function [Sequence,dims] = waveformSweep(IQ,Sequence,iPulse,nPoints)
position = find(cellfun(@isstruct,Sequence),iPulse);
position = position(end);
t = Sequence{position}.t;
if ~iscell(t), t = {t}; end
if isscalar(t), t = repmat(t,[nPoints 1]); end
t = reshape(t,[nPoints 1]);
dims = [];
for d = 1:numel(nPoints)
  idx = repmat({':'},1,numel(nPoints));
  idx{d} = 1;
  copies = ones(1,max(2,numel(nPoints)));
  copies(d) = size(IQ,d);
  IQ1 = IQ(idx{:});
  t1 = t(idx{:});
  if isequaln(repmat(IQ1,copies),IQ) && isequaln(repmat(t1,copies),t)
    IQ = IQ1;
    t = t1;
  else
    dims(end+1) = d;
  end
end
Sequence{position}.IQ = IQ;
Sequence{position}.t = t;
end

%-------------------------------------------------------------------------------
function str = sizeString(s)
str = strjoin(compose('%d',s),'x');
end

%-------------------------------------------------------------------------------
% clipLength  Set lengths that are negative by a rounding error to zero
%
%   t = clipLength(t)
%
%   Lengths (µs) calculated from others, e.g. T-t1, can be slightly negative
%   instead of zero.
function t = clipLength(t)
t(t<0 & t>-1e-9) = 0;
end
