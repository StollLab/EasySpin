function ok = test() %#ok<FNDEF>

Sys = struct('S',1/2,'g',[2 2 2]);
G = hamsymm(Sys);
ok(1) = strcmp(G,'O3');
Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
G = hamsymm(Sys);
ok(2) = strcmp(G,'O3');
