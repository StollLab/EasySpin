function ok = test() %#ok<FNDEF>

% Make sure each type of interaction tensor is taken into account, for all electrons
% and nuclei. If a single tensor is rhombic and everything else is isotropic, the
% point group is D2h, and the symmetry frame is the tensor frame.

Sys0.S = [1 1];
Sys0.g = [2 2 2; 2 2 2];
Sys0.D = zeros(2,3);  % MHz
Sys0.ee = [30 30 30];  % MHz
Sys0.Nucs = '14N,14N';
Sys0.A = 5*ones(2,6);  % MHz
Sys0.Q = zeros(2,3);  % MHz
Sys0.sigma = zeros(2,3);
Sys0.nn = [1 1 1];  % MHz

pv = [1 2 4];  % rhombic principal values
angles = [0.3 0.7 1.1];  % rad

% field, row, columns, scale (large for sigma and nn, to get detectable energy shifts)
tensors = {
  'g',     1, 1:3, 1
  'g',     2, 1:3, 1
  'D',     1, 1:3, 100
  'D',     2, 1:3, 100
  'ee',    1, 1:3, 10
  'A',     1, 1:3, 10
  'A',     2, 1:3, 10
  'A',     1, 4:6, 10
  'A',     2, 4:6, 10
  'Q',     1, 1:3, 1
  'Q',     2, 1:3, 1
  'sigma', 1, 1:3, 0.1
  'sigma', 2, 1:3, 0.1
  'nn',    1, 1:3, 1
  };

nTensors = size(tensors,1);
ok = false(nTensors+1,2);
for t = 1:nTensors
  [field,row,cols,scale] = tensors{t,:};
  Sys = Sys0;
  Sys.(field)(row,cols) = scale*pv;
  Sys.([field 'Frame']) = zeros(size(Sys.(field)));
  Sys.([field 'Frame'])(row,cols) = angles;

  [pointGroup,R_M2S] = hamsymm(Sys);
  ok(t,1) = strcmp(pointGroup,'D2h') && areequal(R_M2S,erot(angles),1e-10,'abs');

  Sys.B1 = zeros(2,3);  % zero term, forces eigenvalue analysis
  [pointGroup,R_M2S] = hamsymm(Sys);
  ok(t,2) = strcmp(pointGroup,'D2h') && areequal(R_M2S,erot(angles),1e-10,'abs');
end

% D for S=1/2 and Q for I=1/2 have no effect
Sys = struct('S',1/2,'g',2,'D',100*[-1 -2 3]);
ok(nTensors+1,1) = strcmp(hamsymm(Sys),'O3');
Sys = struct('S',1/2,'g',2,'Nucs','1H','A',5,'Q',[-1 -2 3]);
ok(nTensors+1,2) = strcmp(hamsymm(Sys),'O3');
