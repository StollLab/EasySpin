function ok = test() %#ok<FNDEF>

% esfit works with the obsolete Exp.CenterSweep in the start values

Sys = struct('g',2,'lw',1);
Exp = struct('mwFreq',9.5,'Field',[330 350],'nPoints',201);
[~,spc] = pepper(Sys,Exp);

Sys0 = Sys;
Sys0.g = 2.001;
Exp0 = struct('mwFreq',9.5,'CenterSweep',[340 20]);

FitOpt.Method = 'levmar fcn';
FitOpt.Verbosity = 0;
warnState = warning('off','EasySpin:SweepRangeFields');
result = esfit(spc,@pepper,{Sys0,Exp0},{struct('g',0.005)},FitOpt);
warning(warnState);

ok = areequal(result.pfit,Sys.g,1e-5,'abs');

end
