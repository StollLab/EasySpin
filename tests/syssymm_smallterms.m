function ok = test() %#ok<FNDEF>

% Small terms that lower the symmetry must not be neglected in the presence of much
% larger ones

largeD = 1e6*[-1 -1 2];  % MHz

% Small rhombicity of g
Sys = struct('S',1,'g',[2 2.001 2.003],'D',largeD);
ok(1) = strcmp(group(Sys),'D2h');

% Small tetragonal Stevens operator term
Sys = struct('S',2,'g',2,'D',largeD,'B4',[0.01 0 0 0 0 0 0 0 0]);
ok(2) = strcmp(group(Sys),'D4h');

% Small axial Stevens operator term next to a large cubic one of different rank
Sys = struct('S',3,'g',2,'B4',1e6*[5 0 0 0 1 0 0 0 0],'B6',1e-4*[0 0 0 0 0 0 1 0 0 0 0 0 0]);
ok(3) = strcmp(group(Sys),'D4h');

% Weakly polarized state
Sys = struct('S',1,'g',2);
Sys.initState = {(eye(3)+1e-7*(sop(1,'x')^2-sop(1,'y')^2))/3,'uncoupled'};
ok(4) = strcmp(group(Sys),'D2h');

% Small g strain next to large D strain
Sys = struct('S',1,'g',[2 2 2],'D',1000);
Sys.StrainPars = {'D'};
Sys.StrainFWHM = 500;
ok(5) = strcmp(group(Sys),'Dinfh');
Sys.StrainPars = {'D','g(1)','g(2)','g(3)'};
Sys.StrainFWHM = [500 1e-6 2e-6 3e-6];
ok(6) = strcmp(group(Sys),'D2h');
Sys.StrainFWHM = [500 1e-6 1e-6 3e-6];
ok(7) = strcmp(group(Sys),'D4h');

end

function pointGroup = group(Sys)
[Sys,err] = runprivate('validatespinsys',Sys);
error(err);
pointGroup = runprivate('syssymm',Sys);
end
