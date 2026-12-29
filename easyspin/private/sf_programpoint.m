% sf_programpoint  Pulse program at a point of indirect dimensions
%
%   Program = sf_programpoint(Program,dims,idx)
%
%   Applies the changes of some or all indirect dimensions at one point to
%   the pulses, the delays and the RF carrier. The changes along several
%   dimensions, and several changes of the same quantity, add up.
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
%              tp.

function Program = sf_programpoint(Program,dims,idx)

% Index of the user-defined waveform of each pulse along each dimension, 0
% for dimensions that do not change it
waveformIndex = zeros(numel(Program.Pulses),numel(Program.Dims));

for j = 1:numel(dims)
  k = idx(j);
  for C = Program.Dims(dims(j)).Changes
    switch C.type
      case 'delay'
        Program.delays(C.index) = Program.delays(C.index) + C.values(k);
      case 'rfCarrier'
        Program.rfCarrier = Program.rfCarrier + C.values(k);
      case 'pulse'
        if strcmp(C.field,'IQ')
          waveformIndex(C.index,dims(j)) = k;
          continue
        end
        value = Program.Pulses{C.index}.(C.field);
        if isempty(C.element)
          value = value + C.values(k,:);
        else
          value(C.element) = value(C.element) + C.values(k);
        end
        Program.Pulses{C.index}.(C.field) = value;
    end
  end
end

% User-defined waveforms: with a single dimension, the arrays of waveforms
% and time axes are vectors of any orientation; with several, their array
% dimensions are the indirect dimensions
for p = find(any(waveformIndex,2)).'
  sub = nonzeros(waveformIndex(p,:));
  if ~isscalar(sub), sub = max(waveformIndex(p,:),1); end
  sub = num2cell(sub);
  Program.Pulses{p}.IQ = Program.Pulses{p}.IQ(sub{:});
  t = Program.Pulses{p}.t(sub{:});
  Program.Pulses{p}.t = t;
  Program.Pulses{p}.tp = t{1}(end) - t{1}(1);
end

Program.Dims(dims) = [];

end
