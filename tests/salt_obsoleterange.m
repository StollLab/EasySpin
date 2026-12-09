function ok = test() %#ok<FNDEF>

% Older sweep range field Exp.Range gives the same spectrum as Exp.rfFreq

Sys = struct('g',2,'Nucs','1H','A',[2 5],'lwEndor',0.2);
Exp = struct('Field',340,'mwFreq',9.5);

Exp.rfFreq = [10 20];
[x1,y1] = salt(Sys,Exp);

Exp = rmfield(Exp,'rfFreq');
Exp.Range = [10 20];
warnState = warning('off','EasySpin:SweepRangeFields');
[x2,y2] = salt(Sys,Exp);
warning(warnState);

ok = areequal(x1,x2,1e-12,'abs') && areequal(y1,y2,1e-12,'rel');

end
