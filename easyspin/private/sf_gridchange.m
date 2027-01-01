% sf_gridchange  Change of a quantity at all points of the indirect dimensions
%
%   change = sf_gridchange(Program,type,index,field,element)
%
%   Adds up the changes of a delay, a pulse field or the RF carrier along all
%   dimensions (Program.Dims) and the part that is not a sum over the
%   dimensions (Program.Coupled).
%
%   Input:
%     Program   pulse program, from sf_pulseprogram
%     type      'delay', 'pulse' or 'rfCarrier'
%     index     number of the delay or pulse, [] for 'rfCarrier'
%     field     pulse field (not 'IQ'), '' for other types, default ''
%     element   element of the pulse field, default 1
%
%   Output:
%     change    change relative to Program at each point, one array dimension
%               per indirect dimension (length 1 along dimensions that do not
%               change the quantity); 0 if it does not change

function change = sf_gridchange(Program,type,index,field,element)

if nargin<4, field = ''; end
if nargin<5, element = 1; end
isQuantity = @(C) strcmp(C.type,type) && isequal(C.index,index) && strcmp(C.field,field) && ...
  (isempty(C.element) || C.element==element);

change = 0;
for d = 1:numel(Program.Dims)
  for C = Program.Dims(d).Changes
    if isQuantity(C)
      change = change + reshape(C.values,[ones(1,d-1) numel(C.values) 1 1]);
    end
  end
end
for C = Program.Coupled
  if isQuantity(C), change = change + C.values; end
end

end
