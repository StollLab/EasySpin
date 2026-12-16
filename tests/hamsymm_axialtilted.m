function ok = test() %#ok<FNDEF>

% Axial, tilted frame

rng(1);

Sys = struct('S',1/2,'g',[2 2 3],'gFrame',rand(1,3));
ok(1) = strcmp(hamsymm(Sys),'Dinfh');

Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
ok(2) = strcmp(hamsymm(Sys),'Dinfh');
