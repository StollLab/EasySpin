function ok = test() %#ok<FNDEF>

% esfit with an unevenly spaced experimental field axis as Exp.Field: the
% fit works, and a field vector whose length differs from the data is
% rejected

Sys = struct('g',2,'lw',1);
B = 330 + 20*linspace(0,1,201).^1.3;  % uneven, as for measured fields
Exp = struct('mwFreq',9.5,'Field',B);
[~,spc] = pepper(Sys,Exp);

Sys0 = Sys;
Sys0.g = 2.001;
Vary.g = 0.005;

FitOpt.Method = 'levmar fcn';
FitOpt.Verbosity = 0;
result = esfit(spc,@pepper,{Sys0,Exp},{Vary},FitOpt);
ok(1) = areequal(result.pfit,Sys.g,1e-5,'abs');

Exp.Field = B(1:2:end);
try
  esfit(spc,@pepper,{Sys0,Exp},{Vary},FitOpt);
  ok(2) = false;
catch err
  ok(2) = contains(err.message,'Exp.Field has 101 values, but the data vector has 201 elements');
end

end
