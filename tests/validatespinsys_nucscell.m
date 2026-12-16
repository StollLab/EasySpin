function ok = test() %#ok<FNDEF>

% Sys.Nucs given as a cell array is parsed like a comma-separated string
% (whitespace removed, comma lists in entries split, string entries allowed)

Sys0 = struct('S',1/2,'Nucs','1H,14N,63Cu','A',[1 2 3]');
Q0 = runprivate('validatespinsys',Sys0);

nucsInputs = {{'1H','14N','63Cu'}, {' 1H','14N,63Cu'}, {"1H","14N","63Cu"}};
for k = 1:numel(nucsInputs)
  Sys = Sys0;
  Sys.Nucs = nucsInputs{k};
  Q = runprivate('validatespinsys',Sys);
  ok(k) = isequal(Q.Nucs,Q0.Nucs) && isequal(Q.I,Q0.I) && isequal(Q.gn,Q0.gn); %#ok<AGROW>
end
