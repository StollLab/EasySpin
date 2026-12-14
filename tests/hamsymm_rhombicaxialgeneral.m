function ok = test() %#ok<FNDEF>

% Axial+D2h, general tilt

rng(1);

Sys = struct('S',1/2,'Nucs','1H','g',[2 2 3],'A',[3 2 1],'gFrame',rand(1,3)+pi/10);
G = hamsymm(Sys);
ok(1) = strcmp(G,'Ci');

Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
G = hamsymm(Sys);
ok(2) = strcmp(G,'Ci');
