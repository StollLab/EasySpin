function ok = test() %#ok<FNDEF>

% resfreqs_matrix and resfreqs_perturb reject a single value in Exp.mwFreq,
% and accept an omitted or empty one

Sys = struct('g',2,'Nucs','1H','A',10);
Exp = struct('Field',340,'mwFreq',9.5);

fcns = {@resfreqs_matrix,@resfreqs_perturb};
for k = numel(fcns):-1:1
  try
    fcns{k}(Sys,Exp);
    ok(k) = false;
  catch err
    ok(k) = contains(err.message,'Exp.mwFreq cannot be a single value');
  end
end

Exp.mwFreq = [];
ok(3) = ~isempty(resfreqs_matrix(Sys,Exp));
ok(4) = ~isempty(resfreqs_perturb(Sys,rmfield(Exp,'mwFreq')));

end
