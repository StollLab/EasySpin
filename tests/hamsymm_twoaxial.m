function ok = test() %#ok<FNDEF>

% Two axial, collinear tensors

Sys = struct('S',1/2,'Nucs','1H','g',[2 2 3],'A',[3 3 1]);
G = hamsymm(Sys);
ok(1) = strcmp(G,'Dinfh');

Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
G = hamsymm(Sys);
ok(2) = strcmp(G,'Dinfh');
