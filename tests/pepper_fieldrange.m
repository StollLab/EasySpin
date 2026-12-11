function ok = test() %#ok<FNDEF>

% An explicit field range in Exp.Field reproduces the automatic range
%-----------------------------------------------------

Sys = struct('g',[2 2.1 2.2],'lw',1);

mw = 35;

% Automatic range
Exp = struct('mwFreq',mw);
[x0,y0] = pepper(Sys,Exp);

% Explicit range
Exp.Field = [min(x0) max(x0)];
[x1,y1] = pepper(Sys,Exp);

ok = areequal(x0,x1,1e-10,'rel') && areequal(y0,y1,1e-10,'rel');
