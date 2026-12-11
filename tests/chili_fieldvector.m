function ok = test() %#ok<FNDEF>

% A field axis vector in Exp.Field gives the same spectrum as the
% corresponding range and number of points

Sys = struct('g',[2.008 2.006 2.003],'tcorr',1e-9,'lw',0.1);

Exp = struct('mwFreq',9.5,'Field',[336 340],'nPoints',201);
[x0,y0] = chili(Sys,Exp);
Exp = struct('mwFreq',9.5,'Field',x0);
[x1,y1] = chili(Sys,Exp);

ok = areequal(x0,x1,1e-12,'rel') && areequal(y0,y1,1e-10,'rel');

end
