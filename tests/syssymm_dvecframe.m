function ok = test() %#ok<FNDEF>

% Antisymmetric exchange (Sys.dvec) combined with a tilted coupling frame (Sys.eeFrame)

Sys.S = [1/2 1/2];
Sys.g = [2 2 2.02; 2 2 2.02];
Sys.J = 300;
Sys.dip = [100 30];
Sys.dvec = [0 0 80];

% Frames aligned: the antisymmetric part is along z, as are all tensor axes
[pointGroup,R_M2S] = hamsymm(Sys);
ok(1) = strcmp(pointGroup,'D2h') && symmetryvalid(Sys,pointGroup,R_M2S);

% Coupling frame rotated around y: only the C2 axis along y remains. This rotation reverses
% dvec, and so does swapping the two equivalent electrons.
Sys.eeFrame = [0 0.8 0];
[pointGroup,R_M2S] = hamsymm(Sys);
ok(2) = strcmp(pointGroup,'C2h') && symmetryvalid(Sys,pointGroup,R_M2S);

% General tilt
Sys.eeFrame = [0.4 0.8 0.3];
[pointGroup,R_M2S] = hamsymm(Sys);
ok(3) = strcmp(pointGroup,'Ci') && symmetryvalid(Sys,pointGroup,R_M2S);

% The same coupling, given as full matrix in the molecular frame
R_M2ee = erot(Sys.eeFrame);
dip = Sys.dip(1)*[1 1 -2] + Sys.dip(2)*[1 -1 0];
d = Sys.dvec(3);
ee = Sys.J*eye(3) + diag(dip) + [0 d 0; -d 0 0; 0 0 0];
SysFull = struct('S',Sys.S,'g',Sys.g,'ee',R_M2ee.'*ee*R_M2ee);
ok(4) = strcmp(hamsymm(SysFull),pointGroup);

% Everything tilted in the same way: same symmetry as for aligned frames
Sys.gFrame = [Sys.eeFrame; Sys.eeFrame];
[pointGroup,R_M2S] = hamsymm(Sys);
ok(5) = strcmp(pointGroup,'D2h') && symmetryvalid(Sys,pointGroup,R_M2S);

end
