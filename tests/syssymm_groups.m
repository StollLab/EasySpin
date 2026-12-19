function ok = test() %#ok<FNDEF>

% Point group for a range of spin systems, with all types of terms that can affect the
% symmetry, and with equivalent spins

gA = [2 2 2.2];
gR = [2 2.1 2.2];
twist = [0 0.5 0; 0 -0.5 0];  % two tensor frames related by C2 rotations around x and z
systems = cell(0,2);  % expected point group, spin system

% Second-rank tensors
systems(end+1,:) = {'O3',    struct('g',2)};
systems(end+1,:) = {'Dinfh', struct('g',gA)};
systems(end+1,:) = {'D2h',   struct('g',gR)};
systems(end+1,:) = {'D2h',   struct('S',1,'g',2,'D',[900 100])};
Sys = struct('g',gR,'Nucs','14N','A',[10 20 90],'Q',[-1 -2 3]);
systems(end+1,:) = {'D2h',   Sys};
Sys.AFrame = [0 0.5 0];
Sys.QFrame = [0 0.5 0];
systems(end+1,:) = {'C2h',   Sys};
Sys.AFrame = [0.1 0.5 0.3];
Sys.QFrame = [0.1 0.5 0.3];
systems(end+1,:) = {'Ci',    Sys};

% Two nuclei that are swapped by C2 rotations if they are equivalent. If not, only the
% C2 axis along y is left.
H2 = struct('g',2,'Nucs','1H,1H','A',[10 20 30; 10 20 30],'AFrame',twist);
systems(end+1,:) = {'D2h',   H2};
Sys = H2; Sys.Nucs = '1H,2H';
systems(end+1,:) = {'C2h',   Sys};
Sys = H2; Sys.n = [1 2];
systems(end+1,:) = {'C2h',   Sys};
Sys = H2; Sys.gnscale = [1 1.1];
systems(end+1,:) = {'C2h',   Sys};
Sys = H2; Sys.A(2,:) = [10 20 30.1];
systems(end+1,:) = {'C2h',   Sys};
Sys = H2; Sys.A(2,:) = 2*Sys.A(1,:);
systems(end+1,:) = {'C2h',   Sys};
Sys = H2; Sys.nn = [-1 -1 2];
systems(end+1,:) = {'D2h',   Sys};
Sys.nnFrame = [0 0.2 0];
systems(end+1,:) = {'C2h',   Sys};

% More than two equivalent nuclei
CF3 = struct('g',2,'Nucs','19F,19F,19F','A',repmat([80 87 262],3,1));
CF3.AFrame = deg2rad([0 18 0; 120 18 0; 240 18 0]);
systems(end+1,:) = {'D3d',   CF3};
CuN4 = struct('g',gA,'Nucs','63Cu,14N,14N,14N,14N','A',[50 50 500; repmat([30 35 45],4,1)]);
CuN4.AFrame = deg2rad([0 0 0; 0 90 0; 90 90 0; 180 90 0; 270 90 0]);
systems(end+1,:) = {'D4h',   CuN4};
rng(1);
Sys = struct('g',gR,'Nucs','1H,1H,1H,1H,1H,1H','A',repmat([1 2 5],6,1),'AFrame',3*rand(6,3));
systems(end+1,:) = {'Ci',    Sys};

% Equivalent electrons
E2 = struct('S',[1/2 1/2],'g',[gR; gR],'gFrame',twist,'ee',[10 10 -20]);
systems(end+1,:) = {'D2h',   E2};
Sys = E2; Sys.g(2,:) = [2 2.1 2.21];
systems(end+1,:) = {'C2h',   Sys};
Sys = E2; Sys.S = [1/2 1];
systems(end+1,:) = {'C2h',   Sys};
Sys = E2; Sys.Nucs = '1H'; Sys.A = [5 5 5 8 8 8];
systems(end+1,:) = {'C2h',   Sys};
Sys = E2; Sys.Nucs = '1H,1H'; Sys.A = [5 5 5 8 8 8; 8 8 8 5 5 5];
systems(end+1,:) = {'D2h',   Sys};

% Antisymmetric exchange along z. It changes sign under C2 rotations around x and y, but
% also if the two electrons are swapped.
Sys = struct('S',[1/2 1/2],'g',[2; 2],'ee',[10 5 0; -5 20 0; 0 0 40]);
systems(end+1,:) = {'D2h',   Sys};
Sys.g(2) = 2.1;
systems(end+1,:) = {'C2h',   Sys};

% Higher-order terms
cubicB4 = [5 0 0 0 1 0 0 0 0];
systems(end+1,:) = {'D4h',   struct('S',5/2,'g',2,'D',[500 0],'B4',cubicB4)};
Cubic = struct('S',2,'g',2,'B4',cubicB4);
systems(end+1,:) = {'Oh',    Cubic};
Sys = Cubic; Sys.Nucs = '1H,1H'; Sys.A = [3; 3]; Sys.nn = 1;
systems(end+1,:) = {'Oh',    Sys};
Sys.A = H2.A; Sys.AFrame = H2.AFrame;
systems(end+1,:) = {'D2h',   Sys};
Sys = struct('S',[2 2],'g',[2; 2],'B4',[cubicB4; 5 0 0 0 2 0 0 0 0],'J',100);
systems(end+1,:) = {'D4h',   Sys};

% Anisotropic line widths
systems(end+1,:) = {'D2h',   struct('g',2,'lwAnisoG',[10 20 40])};
systems(end+1,:) = {'D2h',   struct('g',[2.2 2 2],'lwAnisoG',[10 10 40])};

% Strains. Independent changes of gx and gy with equal widths have a C4 axis only.
Sys = struct('g',gA);
Sys.StrainPars = {'g(1)','g(2)','g(3)'};
Sys.StrainFWHM = [0.01 0.02 0.03];
systems(end+1,:) = {'D2h',   Sys};
Sys.StrainFWHM = [0.01 0.01 0.03];
systems(end+1,:) = {'D4h',   Sys};
Sys.StrainCorr = [1 1 0; 1 1 0; 0 0 1];
systems(end+1,:) = {'Dinfh', Sys};

% Isotropic strain of the A tensor of one of two otherwise equivalent nuclei
Sys = H2;
Sys.StrainPars = {'A(1,1)','A(1,2)','A(1,3)'};
Sys.StrainFWHM = [1 1 1];
Sys.StrainCorr = ones(3);
systems(end+1,:) = {'C2h',   Sys};

% Transition dipole moment
systems(end+1,:) = {'Dinfh', struct('g',2,'tdm',[0.3 0.7])};
systems(end+1,:) = {'D2h',   struct('g',gA,'tdm','x')};
systems(end+1,:) = {'C2h',   struct('g',gA,'tdm',[0 0.5])};

nSystems = size(systems,1);
ok = false(nSystems,1);
for s = 1:nSystems
  [Sys,err] = runprivate('validatespinsys',systems{s,2});
  error(err);
  [pointGroup,R_M2S] = runprivate('syssymm',Sys);
  ok(s) = strcmp(pointGroup,systems{s,1}) && symmetryvalid(Sys,pointGroup,R_M2S);
end
