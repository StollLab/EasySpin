function ok = test() %#ok<FNDEF>

% 2x Axial, tilted general
rng(1);

AFrame = pi*rand(1,3);

Sys = struct('S',1/2,'Nucs','1H','g',[2 2 3],'A',[3 3 10],'AFrame',AFrame);
G = hamsymm(Sys);
ok(1) = strcmp(G,'C2h');

Sys.B1 = [0 0 0];  % zero term, forces eigenvalue analysis
G = hamsymm(Sys);
% The eigenvalue analysis doesn't find the C2h frame, since it is not along any of
% the tensor frames. It therefore returns Ci.
ok(2) = strcmp(G,'C2h') || strcmp(G,'Ci');
