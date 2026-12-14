function ok = test() %#ok<FNDEF>

% S=1, axial zero-field splitting

Sys = struct('S',1,'g',2,'D',[100 0]);
ok(1) = strcmp(hamsymm(Sys),'Dinfh');

Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
ok(2) = strcmp(hamsymm(Sys),'Dinfh');
