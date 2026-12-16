function ok = test() %#ok<FNDEF>

% D2h+D2h, collinear

Sys = struct('S',1/2,'Nucs','1H','g',[2 2.5 3],'A',[3 2 1]);
G = hamsymm(Sys);
ok(1) = strcmp(G,'D2h');

Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
G = hamsymm(Sys);
ok(2) = strcmp(G,'D2h');
