function ok = test(opt) %#ok<FNDEF>

% An explicit field range in Exp.Field reproduces the automatic range
%-----------------------------------------------------
Sys.g = [2.008 2.0061 2.0027];
Sys.Nucs = '14N';
Sys.A = [16 16 86];
Sys.lw = 0.1;
Sys.tcorr = 1e-7;

mw = 9.7;

Exp = struct('mwFreq',mw);
[x0,y0] = chili(Sys,Exp);

Exp.Field = [min(x0) max(x0)];
[x1,y1] = chili(Sys,Exp);

thr = 1e-12;
ok = areequal(x0,x1,thr,'rel') && areequal(y0,y1,thr,'rel');
