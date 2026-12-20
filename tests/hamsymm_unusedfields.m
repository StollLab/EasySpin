function ok = test() %#ok<FNDEF>

% Fields that are empty, unused, zero, or not part of the spin Hamiltonian must not affect
% the result (and not crash)

Sys0 = struct('S',1/2,'g',[2 2 2.2]);
Sys1 = struct('S',1/2,'g',[2 2 2.2],'Nucs','1H','A',[1 1 3]);

% spin system, field, value
systems = {
  Sys0, 'ee',    []
  Sys0, 'ee',    [1 2 3]
  Sys0, 'A',     []
  Sys0, 'Q',     []
  Sys0, 'sigma', []
  Sys0, 'nn',    []
  Sys1, 'ee',    []
  Sys1, 'nn',    []
  Sys1, 'nn',    0
  Sys0, 'gFrame', []
  Sys0, 'B1',    [0 0 0]
  Sys0, 'B4',    zeros(1,9)
  Sys0, 'lwAnisoG', [10 20 40]
  Sys0, 'initState', [0.8 0.3; 0.3 0.2]
  };

for s = size(systems,1):-1:1
  [Sys,field,value] = systems{s,:};
  Sys.(field) = value;
  ok(s) = strcmp(hamsymm(Sys),'Dinfh');
end

% Strains are not part of the spin Hamiltonian
Sys = Sys0;
Sys.StrainPars = {'g(1)','g(2)'};
Sys.StrainFWHM = [0.01 0.02];
ok(end+1) = strcmp(hamsymm(Sys),'Dinfh');

% The frame of an isotropic tensor has no effect
ok(end+1) = strcmp(hamsymm(struct('g',[2 2 2],'gFrame',[0.3 0.7 1.1])),'O3');
