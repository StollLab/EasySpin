function ok = test() %#ok<FNDEF>

% Negative magnetic field is rejected

Sys.g = 2;
Sys.lw = 1;
Exp.Field = -340;
Exp.mwFreq = [9 10];

try
  [~] = pepper(Sys,Exp);  % request output to avoid plotting
  ok = false;
catch err
  ok = contains(err.message,'Exp.Field cannot be negative');
end
