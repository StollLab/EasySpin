function ok = test() %#ok<FNDEF>

% D2h+D2h, general tilt

rng(1);

Sys = struct('S',1/2,'Nucs','1H','g',[2 2.5 3],'A',[3 2 1],'AFrame',rand(1,3)+pi/30);
G = hamsymm(Sys);
ok(1) = strcmp(G,'Ci');

Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
G = hamsymm(Sys);
ok(2) = strcmp(G,'Ci');
