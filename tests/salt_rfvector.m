function ok = test() %#ok<FNDEF>

% An rf frequency axis vector in Exp.rfFreq gives the same spectrum as the
% corresponding range and number of points

Sys = struct('g',2,'Nucs','1H','A',[2 5],'lwEndor',0.2);

Exp = struct('Field',340,'mwFreq',9.5,'rfFreq',[10 20],'nPoints',501);
[x0,y0] = salt(Sys,Exp);
Exp = rmfield(Exp,'nPoints');
Exp.rfFreq = x0;
[x1,y1] = salt(Sys,Exp);

ok = areequal(x0,x1,1e-12,'rel') && areequal(y0,y1,1e-10,'rel');

end
