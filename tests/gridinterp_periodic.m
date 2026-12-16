function ok = test(opt) %#ok<FNDEF>

% Interpolate a smooth function over grids that are periodic in phi, and compare
% to the exact function values

GridSymmetry = {'C4h','C2h','Ci','C1'};
GridSize = 19;

% Tolerances are tight enough to detect wrong end conditions along phi (cubic)
% and rows that are shifted along phi (cubic and linear)
InterpType = {'G3','L1'};  % cubic, linear
tol = [3e-4 5e-2];

% Smooth function with a nonzero slope along phi at phi = 0, and with different
% values on the upper and the lower hemisphere
fun = @(phi,theta) 1 + sin(theta).^4.*cos(4*phi-0.7) + cos(theta);

for k = numel(GridSymmetry):-1:1
  grid = sphgrid(GridSymmetry{k},GridSize);
  gridParams = [grid.n GridSize grid.closedPhi grid.nOctants grid.maxPhi];
  y = fun(grid.phi,grid.theta);

  % Interpolation points, including phi = 0, phi = maxPhi and the equator. Leave
  % out the regions around the poles, where the grid has too few points along
  % phi to resolve the function.
  if strcmp(GridSymmetry{k},'C1')
    maxTheta = 3*pi/4;  % full sphere
  else
    maxTheta = pi/2;
  end
  [phi,theta] = ndgrid(linspace(0,grid.maxPhi,200),linspace(pi/4,maxTheta,41));
  phi = phi(:).';
  theta = theta(:).';
  yref = fun(phi,theta);

  for t = numel(InterpType):-1:1
    yi = runprivate('gridinterp',y,gridParams,phi,theta,InterpType{t});
    ok(t,k) = areequal(yi,yref,tol(t),'abs');

    if opt.Display
      subplot(numel(GridSymmetry),2,2*(k-1)+t);
      plot(phi*180/pi,yi-yref,'.');
      title(sprintf('%s %s: max. error %g',GridSymmetry{k},InterpType{t},max(abs(yi-yref))));
      xlabel('phi (deg)');
      ylabel('interp. - exact');
    end
  end
end
ok = ok(:).';

end
