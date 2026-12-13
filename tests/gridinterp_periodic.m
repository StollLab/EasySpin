function ok = test(opt) %#ok<FNDEF>

% Interpolate a smooth function over grids that are periodic in phi, and compare
% to the exact function values

GridSymmetry = {'C2h','C4h'};
n = [2 4];  % rotational symmetry around z
GridSize = 19;
tol = [1e-4 1e-3];  % tight enough to detect wrong end conditions along phi

for k = numel(GridSymmetry):-1:1
  % Smooth function with a nonzero slope along phi at phi = 0
  fun = @(phi,theta) 1 + sin(theta).^n(k).*cos(n(k)*phi-0.7);

  grid = sphgrid(GridSymmetry{k},GridSize);
  gridParams = [grid.n GridSize grid.closedPhi grid.nOctants grid.maxPhi];
  y = fun(grid.phi,grid.theta);

  % Interpolation points, including phi = 0, phi = maxPhi and the equator. Leave
  % out the region around the pole, where the grid has too few points along phi
  % to resolve the function.
  [phi,theta] = ndgrid(linspace(0,grid.maxPhi,50),linspace(pi/4,pi/2,20));
  phi = phi(:).';
  theta = theta(:).';

  yi = runprivate('gridinterp',y,gridParams,phi,theta,'G3');
  yref = fun(phi,theta);

  ok(k) = areequal(yi,yref,tol(k),'abs');

  if opt.Display
    subplot(2,1,k);
    plot(yi-yref);
    title(sprintf('%s: max. error %g',GridSymmetry{k},max(abs(yi-yref))));
    ylabel('interpolated - exact');
  end
end

end
