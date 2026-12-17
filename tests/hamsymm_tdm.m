function ok = test() %#ok<FNDEF>

% The transition dipole moment is not part of the Hamiltonian, so it must not affect
% the symmetry

Sys.S = 1;
Sys.g = 2;
Sys.D = [300 30];  % MHz
Sys.DFrame = [0.3 0.7 1.1];
[pointGroup0,R_M2S0] = hamsymm(Sys);

Sys.tdm = [1 2 3];
[pointGroup,R_M2S] = hamsymm(Sys);

ok(1) = strcmp(pointGroup,pointGroup0) && strcmp(pointGroup,'D2h');
ok(2) = areequal(R_M2S,R_M2S0,1e-10,'abs');
