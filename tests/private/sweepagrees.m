% sweepagrees  Compare a saffron sweep with simulations of its single points
%
%   ok = sweepagrees(Sys,Exp,Opt,tol)
%
%   Exp.Sequence and Exp.rfFreq contain arrays of values for a sweep with
%   one or more dimensions (single-point detection, one detection operator).
%   Each point is also simulated on its own. ok is true if the sweep has the
%   size of the arrays and agrees with these simulations within the relative
%   tolerance tol.

function ok = sweepagrees(Sys,Exp,Opt,tol)

[~,y] = saffron(Sys,Exp,Opt);

nPoints = 1;
for e = [Exp.Sequence sweptFields(Exp)]
  if isstruct(e{1}), values = sweptFields(e{1}); else, values = e; end
  for v = values
    if (iscell(v{1}) && numel(v{1})>1) || numel(v{1})>2, nPoints = size(v{1}); end
  end
end
if isvector(y) && nnz(nPoints>1)==1, nPoints = size(y)*(numel(y)==prod(nPoints)); end

y1 = zeros(size(y));
for i = 1:numel(y)
  E = Exp;
  for k = 1:numel(E.Sequence)
    if isstruct(E.Sequence{k})
      for f = fieldnames(E.Sequence{k}).'
        E.Sequence{k}.(f{1}) = pick(E.Sequence{k}.(f{1}),i);
      end
    else
      E.Sequence{k} = pick(E.Sequence{k},i);
    end
  end
  if isfield(E,'rfFreq'), E.rfFreq = pick(E.rfFreq,i); end
  y1(i) = saffron(Sys,E,Opt);
end
ok = isequal(size(y),nPoints) && areequal(y,y1,tol,'rel');

end

% Values of all fields that can contain arrays
function values = sweptFields(S)
if isfield(S,'Sequence')
  values = {};
  if isfield(S,'rfFreq'), values = {S.rfFreq}; end
else
  values = struct2cell(rmfield(S,intersect(fieldnames(S),{'Type','Channel'}))).';
end
end

% Value at point i; text, single values and fixed bands stay as they are
function v = pick(v,i)
if iscell(v)
  v = v{i};
elseif isnumeric(v) && numel(v)>2
  v = v(i);
end
end
