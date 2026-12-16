function ok = test() %#ok<FNDEF>

% A field axis vector in Exp.Field gives the same spectrum as the
% corresponding range and number of points

Sys = struct('g',2,'Nucs','14N','A',40,'lw',0.1);

Exp = struct('mwFreq',9.5,'Field',[335 344],'nPoints',401);
[x0,y0] = garlic(Sys,Exp);
Exp = struct('mwFreq',9.5,'Field',x0);
[x1,y1] = garlic(Sys,Exp);

ok = areequal(x0,x1,1e-12,'rel') && areequal(y0,y1,1e-10,'rel');

end
