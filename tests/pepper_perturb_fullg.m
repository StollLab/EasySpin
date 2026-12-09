function ok = test(opt) %#ok<FNDEF>

% test full gmatrix spec with perturbation theory
Sys.g = [2 0 0; 0 2.05 0; 0 0 2.1];
Sys.lwpp = 1;
Exp.mwFreq = 9.7;
Exp.Field = [318 358];

Opt.Method = 'matrix';
[x0,y0] = pepper(Sys,Exp,Opt);

Opt.Method = 'perturb1';
[x1,y1] = pepper(Sys,Exp,Opt);

Opt.Method = 'perturb2';
[x2,y2] = pepper(Sys,Exp,Opt);

if opt.Display
  plot(x0,y0,x1,y1,x2,y2);
end

ok = areequal(y0,y1,5e-3,'abs') && areequal(y0,y2,5e-3,'abs');
