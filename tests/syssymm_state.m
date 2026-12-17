function ok = test() %#ok<FNDEF>

% Point group for spin systems with a non-equilibrium state, which can have a lower
% symmetry than the Hamiltonian

ok = [];

% Triplet states
Sys = struct('S',1,'g',2,'D',[900 100]);
Sys.initState = {[0.2 0.3 0.5],'xyz'};
check('D2h');
Sys.D = 900;
check('D2h');
Sys.initState = {[0.3 0.3 0.4],'xyz'};
check('Dinfh');

% States that are given via the eigenstates have the symmetry of the Hamiltonian
Sys.initState = {[0.2 0.3 0.5],'eigen'};
check('Dinfh');
Sys.initState = {[0.2 0.3 0.5],'zerofield'};
check('Dinfh');

% Polarization along z is not invariant under C2 rotations around x and y. For an axial
% system, Dinfh is returned nevertheless, since it is the only axial point group.
Sys.initState = {diag([0.6 0.3 0.1]),'uncoupled'};
check('Dinfh');
Sys.D = [900 100];
check('C2h');

% Isotropic states
Sys.initState = {eye(3)/3,'uncoupled'};
check('D2h');
Sys = struct('S',[1/2 1/2],'g',[2; 2.01],'J',10,'initState','singlet');
check('O3');

% State of the electron spins only
Sys = struct('S',1,'g',2,'Nucs','1H','A',[5 5 10]);
Sys.initState = {[0.2 0.3 0.5],'xyz'};
check('D2h');

% Two equivalent nuclei, which are swapped by C2 rotations around x and z
Sys = struct('S',1/2,'g',2,'Nucs','1H,1H','A',[10 20 30; 10 20 30]);
Sys.AFrame = [0 0.5 0; 0 -0.5 0];
spins = [1/2 1/2 1/2];
Iz1 = sop(spins,[2 3]);
Iz2 = sop(spins,[3 3]);
Sys.initState = {eye(8)+0.1*Iz1,'uncoupled'};
check('Ci');
Sys.initState = {eye(8)+0.1*(Iz1+Iz2),'uncoupled'};
check('C2h');
Sys.initState = {eye(8)+0.1*(Iz1-Iz2),'uncoupled'};
check('C2h');

% Same, with orbital angular momentum
Sys.L = 1;
Sys.soc = 100;  % MHz
spins = [spins 1];
Sys.initState = {eye(24)+0.1*(sop(spins,[2 3])+sop(spins,[3 3])),'uncoupled'};
check('C2h');

% Three equivalent nuclei, cyclically permuted by C3 rotations. Polarization in radial
% direction is not invariant under C2 rotations, but the one in tangential direction is.
phi = [0 2*pi/3 4*pi/3];
Sys = struct('S',1/2,'g',2,'Nucs','1H,1H,1H','A',repmat([10 20 30],3,1));
Sys.AFrame = [phi; 0.3 0.3 0.3; 0 0 0].';
spins = [1/2 1/2 1/2 1/2];
radial = eye(16);
tangential = eye(16);
for n = 1:3
  Ix = sop(spins,[n+1 1]);
  Iy = sop(spins,[n+1 2]);
  radial = radial + 0.1*(cos(phi(n))*Ix+sin(phi(n))*Iy);
  tangential = tangential + 0.1*(-sin(phi(n))*Ix+cos(phi(n))*Iy);
end
Sys.initState = {radial,'uncoupled'};
check('S6');
Sys.initState = {tangential,'uncoupled'};
check('D3d');

  function check(expectedGroup)
    [vSys,err] = runprivate('validatespinsys',Sys);
    error(err);
    [pointGroup,R_M2S] = runprivate('syssymm',vSys);
    ok(end+1) = strcmp(pointGroup,expectedGroup) && symmetryvalid(vSys,pointGroup,R_M2S);
  end

end
