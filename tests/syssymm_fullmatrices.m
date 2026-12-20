function ok = test() %#ok<FNDEF>

% Tensors given by principal values and Euler angles, and as full matrices, must give
% the same point group and equivalent symmetry frames. The full matrices are
% additionally tilted.

% Inequivalent electrons and nuclei, C2 axis along y
Sys1.S = [1 1];
Sys1.g = [2 2.1 2.2; 2 2 2.3];
Sys1.gFrame = [0 0.2 0; 0 0.7 0];
Sys1.D = [100 200 -300; -50 -50 100];
Sys1.DFrame = [0 0.4 0; 0 0 0];
Sys1.ee = [10 20 40];
Sys1.eeFrame = [0 0.1 0];
Sys1.Nucs = '14N,63Cu';
Sys1.A = [10 20 30 1 1 4; 5 5 9 1 2 3];
Sys1.AFrame = [0 0.3 0 0 0.6 0; 0 0 0 0 0.9 0];
Sys1.Q = [-1 -2 3; -3 -3 6];
Sys1.QFrame = [0 0.8 0; 0 0.2 0];
Sys1.sigma = [1 2 3; 1 1 2];
Sys1.sigmaFrame = [0 1.1 0; 0 0.1 0];
Sys1.nn = [1 2 5];
Sys1.nnFrame = [0 0.5 0];

% Equivalent electrons and nuclei
Sys2.S = [1/2 1/2];
Sys2.g = [2 2.1 2.2; 2 2.1 2.2];
Sys2.gFrame = [0 0.4 0; 0 -0.4 0];
Sys2.ee = [10 10 -20];
Sys2.Nucs = '1H,1H';
Sys2.A = [10 20 30 1 2 4; 1 2 4 10 20 30];
Sys2.AFrame = [0 0.5 0 0 0.2 0; 0 -0.2 0 0 -0.5 0];

% Three equivalent nuclei, related by C3 rotations around z
Sys3.S = 1/2;
Sys3.g = [2 2 2.1];
Sys3.Nucs = '1H,1H,1H';
Sys3.A = repmat([10 20 30],3,1);
Sys3.AFrame = [0 0.3 0.2; 2*pi/3 0.3 0.2; 4*pi/3 0.3 0.2];

systems = {'C2h',Sys1; 'D2h',Sys2; 'S6',Sys3};
R_tilt = erot([0.3 0.7 1.1]);

for s = size(systems,1):-1:1
  [expectedGroup,Sys] = systems{s,:};
  SysFull = fullmatrices(Sys,R_tilt);

  [pointGroup,R_M2S] = symmetry(Sys);
  ok(s,1) = strcmp(pointGroup,expectedGroup) && symmetryvalid(Sys,pointGroup,R_M2S);

  [pointGroup,R_M2S] = symmetry(SysFull);
  ok(s,2) = strcmp(pointGroup,expectedGroup) && symmetryvalid(SysFull,pointGroup,R_M2S);

  % After removing the tilt, the frame must be valid for the original system
  ok(s,3) = symmetryvalid(Sys,pointGroup,R_M2S*R_tilt.');
end

end

function [pointGroup,R_M2S] = symmetry(Sys)
[Sys,err] = runprivate('validatespinsys',Sys);
error(err);
[pointGroup,R_M2S] = runprivate('syssymm',Sys);
end

% Convert all tensors to full matrices, and tilt the entire spin system
function Sys = fullmatrices(Sys,R_tilt)
for field = {'g','D','ee','A','Q','sigma','nn'}
  if ~isfield(Sys,field{1}), continue; end
  principalValues = Sys.(field{1});
  [nRows,nCols] = size(principalValues);
  angles = zeros(nRows,nCols);
  frameField = [field{1} 'Frame'];
  if isfield(Sys,frameField)
    angles = Sys.(frameField);
    Sys = rmfield(Sys,frameField);
  end
  M = zeros(3*nRows,nCols);
  for r = 1:nRows
    for c = 1:3:nCols
      R = erot(angles(r,c:c+2))*R_tilt;
      M(3*r-2:3*r,c:c+2) = R.'*diag(principalValues(r,c:c+2))*R;
    end
  end
  Sys.(field{1}) = M;
end
end
