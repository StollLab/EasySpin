% sf_programpoint  Pulse program at a point of indirect dimensions
%
%   Program = sf_programpoint(Program,dims,idx)
%
%   Applies the changes of some or all indirect dimensions at one point to
%   the pulses, the delays and the RF carrier. The changes along several
%   dimensions, and several changes of the same quantity, add up.
%
%   Quantities that are not a sum of changes along the dimensions have an
%   additional part (Program.Coupled). With the dimensions dims fixed, this
%   part gives changes along the other dimensions that depend on idx. They
%   are added to Program.Dims, and only what is still not a sum stays in
%   Program.Coupled.
%
%   Input:
%     Program  pulse program, from sf_pulseprogram
%     dims     indirect dimensions to apply, vector
%     idx      index of the point along each of them, vector
%
%   Output:
%     Program  pulse program at this point, without the dimensions dims. A
%              pulse with one user-defined waveform per point has only the
%              waveform of this point (cell arrays IQ and t) and its length
%              tp. The fields axis and label of the remaining dimensions are
%              not updated.

function Program = sf_programpoint(Program,dims,idx)

% Index of the user-defined waveform of each pulse along each dimension, 0
% for dimensions that do not change it
waveformIndex = zeros(numel(Program.Pulses),numel(Program.Dims));

for j = 1:numel(dims)
  k = idx(j);
  for C = Program.Dims(dims(j)).Changes
    if strcmp(C.field,'IQ')
      waveformIndex(C.index,dims(j)) = k;
    else
      Program = applyChange(Program,C,C.values(k));
    end
  end
end

% User-defined waveforms: the array dimensions of the waveforms and time axes
% are the indirect dimensions, of length 1 along dimensions that do not
% change them
for p = find(any(waveformIndex,2)).'
  sub = num2cell(max(waveformIndex(p,:),1));
  Program.Pulses{p}.IQ = Program.Pulses{p}.IQ(sub{:});
  t = Program.Pulses{p}.t(sub{:});
  Program.Pulses{p}.t = t;
  Program.Pulses{p}.tp = t{1}(end) - t{1}(1);
end

nPoints = [Program.Dims.nPoints];
Program.Dims(dims) = [];

% Parts that are not a sum over the dimensions
if ~isempty(Program.Coupled)
  Coupled = Program.Coupled;
  Program.Coupled(:) = [];
  point = repmat({':'},1,numel(nPoints));
  point(dims) = num2cell(idx);
  nPoints(dims) = [];
  for C = Coupled
    Change = rmfield(C,{'dims','scale'});
    [first,Lines,residual,coupledDims] = sf_splitsweep(C.values(point{:}),nPoints,C.scale);
    Program = applyChange(Program,C,first);
    for d = 1:numel(nPoints)
      if any(Lines(d).values)
        Change.values = Lines(d).values;
        Change.step = Lines(d).step;
        Program.Dims(d).Changes(end+1) = Change;
      end
    end
    if ~isempty(residual)
      C.values = residual;
      C.dims = coupledDims;
      Program.Coupled(end+1) = C;
    end
  end
end

end

%-------------------------------------------------------------------------------
% applyChange  Add a change to a delay, a pulse field or the RF carrier
%
%   Program = applyChange(Program,C,change)
%
%   Input:
%     Program  pulse program, see sf_pulseprogram
%     C        changed quantity; uses type, index, field, element
%     change   change, number
%
%   Output:
%     Program  pulse program with the changed quantity
function Program = applyChange(Program,C,change)
switch C.type
  case 'delay'
    Program.delays(C.index) = Program.delays(C.index) + change;
  case 'rfCarrier'
    Program.rfCarrier = Program.rfCarrier + change;
  case 'pulse'
    value = Program.Pulses{C.index}.(C.field);
    if isempty(C.element)
      value = value + change;
    else
      value(C.element) = value(C.element) + change;
    end
    Program.Pulses{C.index}.(C.field) = value;
end
end
