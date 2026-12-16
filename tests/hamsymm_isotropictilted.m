function ok = test() %#ok<FNDEF>

% Isotropic, tilted frame

rng(1);

Sys = struct('S',1/2,'g',[2 2 2],'gFrame',rand(1,3));
G = hamsymm(Sys);
ok(1) = strcmp(G,'O3');

Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
G = hamsymm(Sys);
ok(2) = strcmp(G,'O3');
