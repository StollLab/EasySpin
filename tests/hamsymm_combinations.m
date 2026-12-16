function ok = test() %#ok<FNDEF>

% Check point group and symmetry frame for all types of combinations of axial and
% rhombic tensors, using g and the A tensors of two nuclei

z = [0 0 0];  % not tilted
xz = [0 0.5 0];  % rotated around y
xz2 = [0 0.9 0];
yz = [pi/2 0.5 0];  % z axis in yz plane
xy = [0.5 pi/2 0];  % z axis in xy plane
aboutz = [0.5 0 0];
aboutx = [pi/2 0.5 -pi/2];
gen = [0.3 0.5 0.7];  % general tilt

gAx = [2 2 2.3];  gAxX = [2.3 2 2];  gRh = [2 2.1 2.3];
AxX = [40 10 10];  AxY = [10 40 10];  AxZ = [10 10 40];  % axial
Rh = [10 20 40];  % rhombic
Iso = [10 10 10];

% point group, g, A1, A1Frame, A2, A2Frame
systems = {
  % Dinfh + Dinfh
  'Dinfh', gAx,  AxZ, z,       Iso, z
  'Dinfh', gAxX, AxZ, [0 pi/2 0], Iso, z
  'D2h',   gAxX, AxZ, z,       Iso, z
  'C2h',   gAx,  AxZ, gen,     Iso, z
  % D2h + Dinfh, and Dinfh + D2h
  'D2h',   gRh,  AxX, z,       Iso, z
  'D2h',   gRh,  AxY, z,       Iso, z
  'D2h',   gRh,  AxZ, z,       Iso, z
  'C2h',   gRh,  AxZ, xy,      Iso, z
  'C2h',   gRh,  AxZ, xz,      Iso, z
  'C2h',   gRh,  AxZ, yz,      Iso, z
  'Ci',    gRh,  AxZ, gen,     Iso, z
  'D2h',   gAx,  Rh,  z,       Iso, z
  'C2h',   gAx,  Rh,  xz,      Iso, z
  % D2h + D2h
  'D2h',   gRh,  Rh,  [0 pi/2 0], Iso, z
  'D2h',   gRh,  Rh,  [pi/2 pi/2 0], Iso, z
  'C2h',   gRh,  Rh,  aboutx,  Iso, z
  'C2h',   gRh,  Rh,  xz,      Iso, z
  'C2h',   gRh,  Rh,  aboutz,  Iso, z
  'Ci',    gRh,  Rh,  gen,     Iso, z
  % C2h + Dinfh (C2 axis of C2h is along y)
  'C2h',   gAx,  AxZ, xz,      AxY, z
  'C2h',   gAx,  AxZ, xz,      AxZ, xz2
  'Ci',    gAx,  AxZ, xz,      AxZ, yz
  % C2h + D2h (C2 axis of C2h is along y)
  'C2h',   gAx,  AxZ, xz,      Rh,  z
  'C2h',   gAx,  AxZ, xz,      Rh,  xz2
  'Ci',    gAx,  AxZ, xz,      Rh,  aboutz
  % Ci + Dinfh, Ci + D2h
  'Ci',    gRh,  AxZ, gen,     AxZ, z
  'Ci',    gRh,  AxZ, gen,     Rh,  z
  };

Sys.Nucs = '1H,1H';
tilts = {z,[0.4 0.8 1.2]};  % overall tilt of all tensors

nSystems = size(systems,1);
ok = false(nSystems,numel(tilts),2);
for s = 1:nSystems
  for t = 1:numel(tilts)
    R = erot(tilts{t});
    tilted = @(angles) eulang(erot(angles)*R);
    Sys.g = systems{s,2};
    Sys.gFrame = tilted(z);
    Sys.A = [systems{s,3}; systems{s,5}];
    Sys.AFrame = [tilted(systems{s,4}); tilted(systems{s,6})];

    % Geometric analysis
    [pointGroup,R_M2S] = hamsymm(Sys);
    ok(s,t,1) = strcmp(pointGroup,systems{s,1}) && symmetryvalid(Sys,pointGroup,R_M2S);

    % Eigenvalue analysis (can give a lower symmetry, but it must be valid)
    SysE = Sys;
    SysE.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
    [pointGroup,R_M2S] = hamsymm(SysE);
    ok(s,t,2) = symmetryvalid(Sys,pointGroup,R_M2S);
  end
end

end
