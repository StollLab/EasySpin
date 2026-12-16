function ok = test() %#ok<FNDEF>

% Older sweep range fields (Exp.CenterSweep, Exp.mwRange) give the same
% spectra as the ranges in Exp.Field and Exp.mwFreq

Sys = struct('g',[2.0 2.05 2.1],'lw',1);

warnState = warning('off','EasySpin:SweepRangeFields');

% Field sweep
[x1,y1] = pepper(Sys,struct('mwFreq',9.5,'Field',[300 350]));
[x2,y2] = pepper(Sys,struct('mwFreq',9.5,'CenterSweep',[325 50]));
ok(1) = areequal(x1,x2,1e-12,'abs') && areequal(y1,y2,1e-12,'rel');

% Frequency sweep
[x1,y1] = pepper(Sys,struct('Field',335,'mwFreq',[9.2 9.9]));
[x2,y2] = pepper(Sys,struct('Field',335,'mwRange',[9.2 9.9]));
ok(2) = areequal(x1,x2,1e-12,'abs') && areequal(y1,y2,1e-12,'rel');

warning(warnState);

end
