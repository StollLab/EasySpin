function ok = test() %#ok<FNDEF>

% Small misalignments between tensors must not be neglected, except those due to
% rounded input angles.

Sys.S = 1;
Sys.g = [2 2.2];
Sys.D = 600;  % MHz

Sys.DFrame = [0 0.1*pi/180 0];
ok(1) = strcmp(hamsymm(Sys),'C2h');

Sys.DFrame = [0 1.5708 0];  % rounded pi/2
ok(2) = strcmp(hamsymm(Sys),'D2h');

Sys.DFrame = [0 3.14159 0];  % rounded pi
ok(3) = strcmp(hamsymm(Sys),'Dinfh');
