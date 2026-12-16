function ok = test() %#ok<FNDEF>

% Compare esspline2d to consecutive 1D reference splines along the two
% dimensions, for all combinations of end conditions

rng(1);
tol = 1e-12;

dataSizes = [7 5; 3 6; 4 3; 2 4];

idx = 0;
for s = 1:size(dataSizes,1)
  nr = dataSizes(s,1);
  nc = dataSizes(s,2);

  % Interpolation points: corners, one inner knot, and random points
  ri = [1 1 nr nr 2 1+(nr-1)*rand(1,50)];
  ci = [1 nc 1 nc 2 1+(nc-1)*rand(1,50)];

  for EndCon1 = 0:2  % along columns
    for EndCon2 = 0:2  % along rows
      z = rand(nr,nc);
      if EndCon1==2
        z(nr,:) = z(1,:);
      end
      if EndCon2==2
        z(:,nc) = z(:,1);
      end

      zi = runprivate('esspline2d',z,ri,ci,[EndCon1 EndCon2]);

      % Interpolate along rows to all ci, then along columns to all ri. This
      % gives all combinations of ri and ci; the diagonal has the matching pairs.
      zc = splineref(z,EndCon2,ci);
      zrc = splineref(zc.',EndCon1,ri);
      zref = diag(zrc).';

      idx = idx + 1;
      ok(idx) = areequal(zi,zref,tol,'rel');
    end
  end
end

% Default end condition is not-a-knot along both dimensions
zi = runprivate('esspline2d',z,ri,ci);
zi0 = runprivate('esspline2d',z,ri,ci,[0 0]);
ok(end+1) = areequal(zi,zi0);

end
