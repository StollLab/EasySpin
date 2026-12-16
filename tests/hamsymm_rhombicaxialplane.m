function ok = test() %#ok<FNDEF>

% Symmetry detection test:
%  one axial and one rhombic tensor, axial axis in a D2h plane

rng(1);

Sys.S = 1/2;
Sys.Nucs = '1H';
Sys.g = [2 2 3];
Sys.A = [3 2 1];
Sys.gFrame = [rand+pi/10 pi/2 0];
G = hamsymm(Sys);
ok(1) = strcmp(G,'C2h');

Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
G = hamsymm(Sys);
ok(2) = strcmp(G,'C2h');
