function ok = test() %#ok<FNDEF>

% Rings of n equivalent nuclei with full A tensors, related by n-fold rotation
% around z. If one principal axis of A is perpendicular to z, there are vertical
% mirror planes, otherwise there are none. The C2 axes are perpendicular to these planes.

% point group, number of nuclei, Euler angles of first A tensor (deg)
systems = {
  'D3d', 3, [0 20 0]   % C2 axis along y
  'D3d', 3, [90 20 0]  % C2 axis along x
  'S6',  3, [0 20 25]
  'D4h', 4, [0 30 0]
  'C4h', 4, [0 30 25]
  };

Apv = [10 20 40];  % MHz

for s = size(systems,1):-1:1
  [expectedGroup,n,angles] = systems{s,:};
  Sys.Nucs = strjoin(repmat({'1H'},1,n),',');
  Sys.A = zeros(3*n,3);
  for i = 1:n
    R_M2A = erot(deg2rad(angles + [360/n*i 0 0]));
    Sys.A((i-1)*3+(1:3),:) = R_M2A.'*diag(Apv)*R_M2A;
  end
  [pointGroup,R_M2S] = hamsymm(Sys);
  ok(s) = strcmp(pointGroup,expectedGroup) && symmetryvalid(Sys,pointGroup,R_M2S);
end
