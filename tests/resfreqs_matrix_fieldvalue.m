function ok = test() %#ok<FNDEF>

% resfreqs_matrix and resfreqs_perturb reject an Exp.Field that is not a
% single value, e.g. a field range

Sys = struct('g',2,'Nucs','1H','A',10);
Fields = {[300 400], linspace(300,400,11)};

fcns = {@resfreqs_matrix,@resfreqs_perturb};
k = 0;
for f = 1:numel(fcns)
  for b = 1:numel(Fields)
    k = k + 1;
    try
      fcns{f}(Sys,struct('Field',Fields{b}));
      ok(k) = false; %#ok<AGROW>
    catch err
      ok(k) = contains(err.message,'Exp.Field must be a single value'); %#ok<AGROW>
    end
  end
end

end
