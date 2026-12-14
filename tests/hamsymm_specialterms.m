function ok = test() %#ok<FNDEF>

% Crystal-field terms and higher-order Zeeman terms

% Crystal field acting on orbital angular momentum
SysCF = struct('S',1/2,'g',2,'L',1,'soc',100);

% Higher-order Zeeman terms, linear (Ham1**) and quadratic (Ham2**) in the field
SysHam = struct('S',3/2,'g',2);

% point group, spin system, field, coefficients (q = k,...,-k)
systems = {
  'O3',    SysCF,  'CF2',    [0 0 0 0 0]
  'Dinfh', SysCF,  'CF2',    [0 0 5 0 0]
  'D2h',   SysCF,  'CF2',    [2 0 5 0 0]
  'Dinfh', SysHam, 'Ham132', [0 0 1 0 0]
  'D2h',   SysHam, 'Ham222', [1 0 1 0 0]
  'D3d',   SysHam, 'Ham134', [0 1 0 0 0 0 0 0 0]
  'D4h',   SysHam, 'Ham134', [1 0 0 0 1 0 0 0 0]
  };

for s = size(systems,1):-1:1
  [expectedGroup,Sys,field,coeffs] = systems{s,:};
  Sys.(field) = coeffs;
  [pointGroup,R_M2S] = hamsymm(Sys);
  ok(s) = strcmp(pointGroup,expectedGroup) && symmetryvalid(Sys,pointGroup,R_M2S);
end
