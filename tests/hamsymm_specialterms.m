function ok = test() %#ok<FNDEF>

% Crystal-field terms and higher-order Zeeman terms

% Crystal field acting on orbital angular momentum
SysCF = struct('S',1/2,'g',2,'L',1,'soc',100);

% Higher-order Zeeman terms, linear (Ham1**) and quadratic (Ham2**) in the field
SysHam = struct('S',3/2,'g',2);

% Rank-2 components of an axial tensor with its unique axis along a general direction n
n = ang2vec(0.4,0.9);
axial = [sqrt(3)/2*(n(1)^2-n(2)^2), sqrt(3)*n(1)*n(3), (3*n(3)^2-1)/2, ...
  sqrt(3)*n(2)*n(3), sqrt(3)*n(1)*n(2)];

% point group, spin system, field, coefficients (q = k,...,-k)
systems = {
  'O3',    SysCF,  'CF2',    [0 0 0 0 0]
  'Dinfh', SysCF,  'CF2',    [0 0 5 0 0]
  'D2h',   SysCF,  'CF2',    [2 0 5 0 0]
  'Dinfh', SysHam, 'Ham132', [0 0 1 0 0]
  'Dinfh', struct('S',3/2), 'Ham112', axial  % can't be combined with Sys.g
  'D2h',   SysHam, 'Ham222', [1 0 1 0 0]
  'D3d',   SysHam, 'Ham134', [0 1 0 0 0 0 0 0 0]
  'D4h',   SysHam, 'Ham134', [1 0 0 0 1 0 0 0 0]
  'D3d',   SysHam, 'Ham134', [0 0 0 0 1 0 0 1 0]  % C2 axis along x
  'Oh',    SysHam, 'Ham134', [sqrt(5) 0 0 0 sqrt(7) 0 0 0 0]
  'O3',    SysHam, 'Ham133', [0 1 0 2 0 0 0]  % not part of the Hamiltonian (odd l)
  'O3',    SysHam, 'Ham122', [1 0 2 0 0]  % not part of the Hamiltonian (odd lB+lS)
  };

for s = size(systems,1):-1:1
  [expectedGroup,Sys,field,coeffs] = systems{s,:};
  Sys.(field) = coeffs;
  [pointGroup,R_M2S] = hamsymm(Sys);
  ok(s) = strcmp(pointGroup,expectedGroup) && symmetryvalid(Sys,pointGroup,R_M2S);
end
