function ok = test() %#ok<FNDEF>

% CF3 radical, with three identical A tensors related by rotations around z. The
% actual symmetry is D3d.

Sys.S = 1/2;
Sys.g = 2;
Sys.Nucs = '19F,19F,19F';
Sys.A = repmat([80 87 262]*2.8,3,1);  % MHz

% The C2 axes are along y for the first set of frames, and along x for the second set
firstAngle = [0 90];  % deg
for i = numel(firstAngle):-1:1
  alpha = firstAngle(i) + [0; 120; 240];  % deg
  Sys.AFrame = deg2rad([alpha repmat([17.8 0],3,1)]);

  % Geometric analysis does not recognize that the tensors are identical
  SysG = Sys;
  ok(i,1) = strcmp(hamsymm(SysG),'Ci');

  % Eigenvalue analysis (if this gives Ci, then the added zero term doesn't force
  % eigenvalue analysis anymore, and all tests that rely on this are ineffective)
  SysE = Sys;
  SysE.B1 = [0 0 0];
  [pointGroup,R_M2S] = hamsymm(SysE);
  ok(i,2) = strcmp(pointGroup,'D3d') && symmetryvalid(Sys,pointGroup,R_M2S);
end
