function ok = test() %#ok<FNDEF>

% Axial tensor with unique axis along its x, y, or z axis: The z axis of the
% symmetry frame must be along the unique axis.

frames = [0 0 0; 0.3 0.7 1.1];  % non-tilted and tilted
principalValues = [2.2 2 2; 2 2.2 2; 2 2 2.2];

for f = 2:-1:1
  R_M2g = erot(frames(f,:));
  for iAxis = 3:-1:1
    Sys.g = principalValues(iAxis,:);
    Sys.gFrame = frames(f,:);
    [pointGroup,R_M2S] = hamsymm(Sys);
    isParallel = abs(R_M2S(3,:)*R_M2g(iAxis,:).')>1-1e-10;
    ok(f,iAxis) = strcmp(pointGroup,'Dinfh') && isParallel;
  end
end
