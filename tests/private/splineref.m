% splineref   Reference cubic spline interpolation for testing esspline1d/2d
%
%   yi = splineref(y,EndCon,xi)
%
% Interpolates the rows of y, defined over 1:size(y,2), at the points xi.
% EndCon is 0 (not-a-knot), 1 (zero end slopes) or 2 (periodic). For periodic
% end conditions, the first and last columns of y must be identical.

function yi = splineref(y,EndCon,xi)

[nRows,n] = size(y);

switch EndCon
  case 0
    yi = spline(1:n,y,xi);
  case 1
    yi = spline(1:n,[zeros(nRows,1) y zeros(nRows,1)],xi);
  case 2
    % Repeat the data periodically. The effect of the outer ends decays by a
    % factor of 2-sqrt(3) = 0.27 per knot, so it is negligible after 40 knots.
    period = n-1;
    nPad = ceil(40/period);  % number of added periods on each side
    yrep = repmat(y(:,1:period),1,2*nPad+1);
    x = (1:size(yrep,2)) - nPad*period;
    yi = spline(x,yrep,xi);
end

end
