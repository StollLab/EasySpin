function ok = test() %#ok<FNDEF>

% With a transition dipole moment (photoselection), the full sphere is needed,
% independent of the symmetry of the Hamiltonian

Sys.S = 1;
Sys.g = 2;
Sys.D = [300 30];  % MHz
Sys.DFrame = [0.3 0.7 1.1];
Sys.tdm = 'z';

[pointGroup,R_M2S] = hamsymm(Sys);
ok(1) = strcmp(pointGroup,'C1');
ok(2) = areequal(R_M2S,eye(3),1e-10,'abs');
