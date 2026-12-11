function ok = test() %#ok<FNDEF>

% resfields, resfields_eig and resfields_perturb reject a vector of field
% values: they take only a field range [min max]

Sys = struct('g',2,'Nucs','1H','A',10);
Exp = struct('mwFreq',9.5,'Field',linspace(330,350,11));

fcns = {@resfields,@resfields_eig,@resfields_perturb};
for k = numel(fcns):-1:1
  try
    fcns{k}(Sys,Exp);
    ok(k) = false;
  catch err
    ok(k) = contains(err.message,'single value or a range [min max]');
  end
end

end
