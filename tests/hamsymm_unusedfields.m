function ok = test() %#ok<FNDEF>

% Empty or unused interaction fields must not affect the result (and not crash)

Sys0 = struct('S',1/2,'g',[2 2 2.2]);
Sys1 = struct('S',1/2,'g',[2 2 2.2],'Nucs','1H','A',[1 1 3]);

% spin system, unused field, value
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
  };

for s = size(systems,1):-1:1
  [Sys,field,value] = systems{s,:};
  Sys.(field) = value;
  ok(s) = strcmp(hamsymm(Sys),'Dinfh');
end
