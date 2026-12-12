% histcnd  Histogram counts for multidimensional data
%
%   n = histcnd(x,edges)
%
%   Counts the rows of x in the bins defined by edges.
%
%   x      data, one row per point, one column per dimension (at least two)
%   edges  cell array with one vector of increasing bin edges per column of x
%
%   n      array of counts, with numel(edges{j})-1 bins along dimension j.
%          n(k1,k2,...) counts the rows of x with edges{j}(kj) <= x(i,j) <
%          edges{j}(kj+1) for all j. The last bin along each dimension also
%          includes its right edge. Values outside the edges and NaN values
%          are not counted.

function n = histcnd(x,edges)

dims = cellfun(@numel,edges) - 1;
idx = zeros(size(x));
for j = 1:numel(edges)
  idx(:,j) = discretize(x(:,j),edges{j});
end
idx = idx(all(~isnan(idx),2),:); % remove points outside the edges
n = accumarray(idx,1,dims);

end
