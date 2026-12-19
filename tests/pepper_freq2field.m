function ok = test() %#ok<FNDEF>

% Opt.Freq2Field is rejected

Sys.g = 2;
Sys.lw = 1;
Exp.mwFreq = 9.5;
Exp.Field = [330 350];
Opt.Freq2Field = 0;

try
  [~] = pepper(Sys,Exp,Opt);  % request output to avoid plotting
  ok = false;
catch err
  ok = contains(err.message,'Freq2Field');
end
