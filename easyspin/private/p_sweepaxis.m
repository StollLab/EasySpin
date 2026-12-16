% p_sweepaxis  Swept quantity and sweep range from Exp.Field, Exp.mwFreq, Exp.rfFreq
%
%   [SweepAxis,SweepRange,Exp] = p_sweepaxis(Exp,Axes)
%   [SweepAxis,SweepRange,Exp,xValues] = p_sweepaxis(Exp,Axes,allowVector)
%
%   Input:
%     Exp         experiment structure
%     Axes        cell array of the quantities that can be swept, out of
%                 'Field' (mT), 'mwFreq' (GHz) and 'rfFreq' (MHz)
%     allowVector true if the swept quantity can be given as a vector of
%                 axis values (default false)
%
%   Output:
%     SweepAxis   the swept quantity, one of Axes
%     SweepRange  sweep range [min max], or [] if the swept quantity is not
%                 given (automatic range)
%     Exp         experiment structure, with the sweep range in the field
%                 of the swept quantity
%     xValues     the axis values given as a vector (row), [] otherwise
%
%   Each quantity in Axes is either fixed (a single value) or swept (a range
%   [min max]). The swept quantity is the one given as a range. If none is
%   given as a range, it is the only one of Axes that is not given, and its
%   range is to be determined automatically. All other quantities in Axes
%   must be given as single values. Empty fields count as not given.
%
%   With allowVector, the swept quantity can also be given as a vector of
%   three or more strictly increasing or decreasing values, e.g. the
%   abscissa from eprload. The values need not be evenly spaced. The
%   returned Exp has the range [min max] in its place, and Exp.nPoints set
%   to the number of points of an evenly spaced simulation grid over this
%   range, with the median spacing of the values (at most 10 points per
%   value). The caller simulates on
%   this grid and interpolates the spectrum onto xValues. If Exp.nPoints is
%   given, it must equal the number of values. Callers must call
%   p_sweepaxis before adding a default for Exp.nPoints.
%
%   Negative values are allowed in a field range only. Fixed fields must
%   not be negative, and fixed frequencies must be positive.
%
%   The older sweep range fields Exp.Range, Exp.CenterSweep, Exp.mwRange
%   and Exp.mwCenterSweep are still accepted, with a warning. Range and
%   CenterSweep give the range of the first quantity in Axes, mwRange and
%   mwCenterSweep the range of the mw frequency. The returned Exp has the
%   range in the new field and the old fields removed. CenterSweep has
%   precedence over Range, and mwCenterSweep over mwRange.
%
%   Also rejects obsolete fields, and checks Exp.nPoints if present.

function [SweepAxis,SweepRange,Exp,xValues] = p_sweepaxis(Exp,Axes,allowVector)

if nargin<3, allowVector = false; end
xValues = [];

% Obsolete fields
if isfield(Exp,'Orientations')
  error('Exp.Orientations is no longer supported, use Exp.SampleFrame instead.');
end
if isfield(Exp,'CrystalOrientation')
  error('Exp.CrystalOrientation is no longer supported, use Exp.SampleFrame/Exp.MolFrame instead.');
end
if isfield(Exp,'Mode')
  error('Exp.Mode is no longer supported. Use Exp.mwMode instead.');
end

% Older sweep range fields: Range and CenterSweep belong to the first
% quantity in Axes, mwRange and mwCenterSweep to the mw frequency (if it
% can be swept). Each is converted to a range in the new field. Empty or
% NaN values count as not given.
oldFields = {'CenterSweep','Range'; 'mwCenterSweep','mwRange'};
newFields = {Axes{1},'mwFreq'};
for p = 1:size(oldFields,1)
  csField = oldFields{p,1};
  rangeField = oldFields{p,2};
  newField = newFields{p};
  oldField = '';
  for f = {csField,rangeField}  % CenterSweep has precedence
    if isfield(Exp,f{1})
      value = Exp.(f{1});
      if ~isempty(value) && ~(isnumeric(value) && all(isnan(value(:))))
        oldField = f{1};
        break
      end
    end
  end
  if ~isempty(oldField)
    value = Exp.(oldField);
    if ~isnumeric(value) || numel(value)~=2
      error('Exp.%s must be a two-element array.',oldField);
    end
    if strcmp(oldField,csField)
      value = value(1) + [-1 1]*value(2)/2;
    end
    if ~any(strcmp(Axes,newField))
      warning('EasySpin:SweepRangeFields',...
        'Exp.%s is obsolete and is ignored.',oldField);
    elseif isfield(Exp,newField) && ~isempty(Exp.(newField))
      error('Exp.%s and Exp.%s cannot be used together. Use Exp.%s = [min max] (%s) only.',...
        oldField,newField,newField,unitof(newField));
    else
      Exp.(newField) = reshape(value,1,2);
      warning('EasySpin:SweepRangeFields',...
        ['Exp.%s is obsolete and will be removed in a future release. ',...
         'Its range is used as Exp.%s = [%g %g] (%s). Use Exp.%s instead.'],...
        oldField,newField,value(1),value(2),unitof(newField),newField);
    end
  end
  Exp = rmfield(Exp,intersect({csField,rangeField},fieldnames(Exp)));
end

% Number of points
if isfield(Exp,'nPoints')
  nPoints = Exp.nPoints;
  if ~isnumeric(nPoints) || ~isscalar(nPoints) || ~isreal(nPoints) || ~isfinite(nPoints) || ...
      nPoints~=round(nPoints) || nPoints<2
    error('Problem with Exp.nPoints. Needs to be an integer not smaller than 2.');
  end
end

% Classify each quantity as not given, fixed or swept
nAxes = numel(Axes);
isGiven = false(1,nAxes);
isSwept = false(1,nAxes);
for k = 1:nAxes
  ax = Axes{k};
  isGiven(k) = isfield(Exp,ax) && ~isempty(Exp.(ax));
  if ~isGiven(k), continue; end
  value = Exp.(ax);
  isVector = isnumeric(value) && isvector(value) && numel(value)>2;
  if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value(:))) || ...
      (numel(value)>2 && ~(allowVector && isVector))
    if allowVector
      error('Exp.%s must be a single value, a range [min max] or a vector of values, in %s.',ax,unitof(ax));
    else
      error('Exp.%s must be a single value or a range [min max], in %s.',ax,unitof(ax));
    end
  end
  isSwept(k) = numel(value)>=2;
  if isSwept(k)
    if isVector
      % Monotonic, to catch e.g. a data vector given in place of the axis
      if ~all(diff(value)>0) && ~all(diff(value)<0)
        error('The values in Exp.%s must be strictly increasing or strictly decreasing.',ax);
      end
    elseif value(1)>=value(2)
      error('In the range Exp.%s = [min max], min must be smaller than max.',ax);
    end
    if ~strcmp(ax,'Field') && min(value)<0
      error('The range in Exp.%s cannot contain negative values.',ax);
    end
  elseif strcmp(ax,'Field')
    if value<0
      error('Exp.Field cannot be negative. Negative fields are only supported in field sweeps, Exp.Field = [min max].');
    end
  elseif value<=0
    error('Exp.%s must be positive.',ax);
  end
end

% Determine swept quantity
axesList = sprintf(' and Exp.%s',Axes{:});
axesList = axesList(6:end);
if sum(isSwept)>1
  error('Only one of %s can be a range [min max].',axesList);
end
if any(isSwept)
  SweepAxis = Axes{isSwept};
  value = Exp.(SweepAxis);
  if numel(value)>2
    % Vector of axis values, possibly unevenly spaced (e.g. measured fields).
    % The simulation runs on an evenly spaced grid over the same range, with
    % the median spacing of the values as step, so that gaps or a few close
    % values do not change the resolution much. The caller interpolates the
    % spectrum onto the values. The grid is limited to 10 points per value,
    % in case most values are much closer than the rest.
    N = numel(value);
    if isfield(Exp,'nPoints') && Exp.nPoints~=N
      error('Exp.nPoints is %d, but Exp.%s has %d values. Omit Exp.nPoints.',...
        Exp.nPoints,SweepAxis,N);
    end
    xValues = reshape(value,1,N);
    SweepRange = [min(xValues) max(xValues)];
    step = median(abs(diff(xValues)));
    Exp.nPoints = min(round(diff(SweepRange)/step) + 1, 10*N);
    Exp.(SweepAxis) = SweepRange;
    logmsg(1,'  %s given as a vector of %d values, simulated on %d points',...
      SweepAxis,N,Exp.nPoints);
  end
  SweepRange = reshape(Exp.(SweepAxis),1,2);
else
  if all(isGiven)
    if nAxes==1
      error('Exp.%s must be a range [min max], in %s.',Axes{1},unitof(Axes{1}));
    else
      error('%s are both single values. Give the swept one as a range [min max].',axesList);
    end
  end
  if sum(~isGiven)>1
    error('Give %s, one of them as a range [min max].',axesList);
  end
  SweepAxis = Axes{~isGiven};
  SweepRange = [];
end
idxMissing = find(~isGiven & ~strcmp(Axes,SweepAxis),1);
if ~isempty(idxMissing)
  error('Exp.%s is missing.',Axes{idxMissing});
end

if isempty(SweepRange)
  logmsg(1,'  %s sweep, automatic range',SweepAxis);
else
  logmsg(1,'  %s sweep, range [%0.8g %0.8g] %s',SweepAxis,SweepRange(1),SweepRange(2),unitof(SweepAxis));
end

end

function unit = unitof(ax)
switch ax
  case 'Field', unit = 'mT';
  case 'mwFreq', unit = 'GHz';
  case 'rfFreq', unit = 'MHz';
end
end
