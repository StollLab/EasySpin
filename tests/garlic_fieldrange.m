function ok = test() %#ok<FNDEF>

% An explicit field range in Exp.Field reproduces the automatic range
%-----------------------------------------------------

Sys = struct('g',2,'Nucs','1H','lw',[0,0.01],'A',50);

mw = 9.7;

Exp = struct('mwFreq',mw);
[x0,y0] = garlic(Sys,Exp);

Exp.Field = [min(x0) max(x0)];
[x1,y1] = garlic(Sys,Exp);

ok = areequal(x0,x1,1e-10,'rel') && areequal(y0,y1,1e-10,'rel');
