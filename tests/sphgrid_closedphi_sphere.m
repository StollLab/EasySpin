function ok = test() %#ok<FNDEF>

% Make sure both open- and closed-phi grids work for C1 and Ci

n = 10;

% A closed-phi grid has one additional point (at phi = 2*pi) for each theta,
% except at the poles
GridSymmetry = {'C1','Ci'};
nAdditional = [2*n-3 n-1];

for k = numel(GridSymmetry):-1:1
  go = sphgrid(GridSymmetry{k},n,'');   % open-phi grid
  gc = sphgrid(GridSymmetry{k},n,'c');  % closed-phi grid

  ok(1,k) = gc.n==go.n+nAdditional(k);

  % No point occurs twice
  angles = round([gc.phi; gc.theta].',9);
  ok(2,k) = size(unique(angles,'rows'),1)==gc.n;

  % Total weight is identical for each theta
  [~,~,io] = unique(round(go.theta,9));
  [~,~,ic] = unique(round(gc.theta,9));
  ok(3,k) = areequal(accumarray(ic(:),gc.weights(:)),accumarray(io(:),go.weights(:)),1e-10,'rel');
end
ok = ok(:).';

end
