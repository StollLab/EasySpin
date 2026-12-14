function ok = test() %#ok<FNDEF>

% Spin system in which every possible interaction tensor is rhombic

Sys.S = [1 1];
Sys.g = [2 2.1 2.2; 2 2.1 2.2];
Sys.D = [-100 -200 300; -100 -200 300];  % MHz
Sys.ee = [10 20 30];  % MHz
Sys.Nucs = '14N,14N';
Sys.A = [1 2 3 1 2 3; 1 2 3 1 2 3];  % MHz
Sys.Q = [-1 -2 3; -1 -2 3];  % MHz
Sys.sigma = [1 2 3; 1 2 3]*1e-5;
Sys.nn = [0.1 0.2 0.3];  % MHz

ok(1) = strcmp(hamsymm(Sys),'D2h');

Sys.gFrame = [0.3 0.4 0.5; 0 0 0];
ok(2) = strcmp(hamsymm(Sys),'Ci');
