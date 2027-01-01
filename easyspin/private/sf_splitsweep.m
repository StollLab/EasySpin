% sf_splitsweep  Split the values of a sweep into changes along each dimension
%
%   [first,Lines,residual,dims] = sf_splitsweep(V,nPoints,scale)
%
%   Writes the values V of a quantity on the grid of the indirect dimensions
%   as a sum,
%
%     V(i,j,...) = first + change1(i) + change2(j) + ... + residual(i,j,...)
%
%   where the changes are those along the first line of each dimension (the
%   other indices are 1). The residual is zero if the quantity is a sum of
%   sweeps along the dimensions, e.g. T-t1 or tau1+tau2-t1. It is needed for
%   other combinations, e.g. a product such as fraction.*tau2.
%
%   Input:
%     V         values, array of size nPoints
%     nPoints   number of points of each dimension
%     scale     largest magnitude of the quantity, sets the rounding error
%               below which differences are neglected
%
%   Output:
%     first     value at the first point
%     Lines     structure array, one element per dimension, with fields
%       values    change at each point, nPoints(d) x 1
%       step      change per step if the changes are linear (0 for a single
%                 point), NaN otherwise
%     residual  array of size nPoints, or [] if it is zero
%     dims      dimensions along which the residual changes

function [first,Lines,residual,dims] = sf_splitsweep(V,nPoints,scale)

tol = 1e-12*scale;
nDims = numel(nPoints);
first = V(1);
residual = reshape(V,[nPoints 1 1]) - first;
Lines = struct('values',cell(1,nDims),'step',NaN);
changes = cell(1,nDims);
for d = 1:nDims
  idx = repmat({1},1,nDims);
  idx{d} = ':';
  values = reshape(residual(idx{:}),[],1);
  n = nPoints(d);
  values(abs(values)<=tol) = 0;
  step = NaN;
  if n==1
    step = 0;
  else
    % evenly spaced values, without the rounding errors of the input
    meanStep = values(end)/(n-1);
    linear = meanStep*(0:n-1).';
    if all(abs(values-linear)<=tol)
      step = meanStep;
      values = linear;
    end
  end
  Lines(d).values = values;
  Lines(d).step = step;
  changes{d} = reshape(values,[ones(1,d-1) n 1 1]);
end
for d = 1:nDims
  residual = residual - changes{d};
end
if all(abs(residual(:))<=4*tol)
  residual = [];
  dims = [];
else
  % dimensions that matter for the residual
  dims = find(arrayfun(@(d) any(abs(residual-min(residual,[],d))>4*tol,'all'),1:nDims));
end

end
