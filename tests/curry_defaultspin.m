function ok = test() %#ok<FNDEF>

% The electron spin is 1/2 if Sys.S is not given

Sys.g = [2 2.1 2.3];
Exp.Field = [1000 5000];
Exp.Temperature = 2;
Opt.Output = 'mu';
mu = curry(Sys,Exp,Opt);
Sys.S = 1/2;
ok = areequal(mu,curry(Sys,Exp,Opt),1e-10,'rel');
