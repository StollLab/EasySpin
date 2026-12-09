function ok = test() %#ok<FNDEF>

% Zero magnetic field is rejected in frequency sweeps

Sys.g = [2 2.1 2.2];
Sys.lw = 1;
Sys.tcorr = 1e-9;
Exp.Field = 0;
Exp.mwFreq = [9 10];
Par.Model = 'diffusion';
Par.dtSpin = 1e-9;
Par.nSteps = 10;
Par.nTraj = 1;

try
  cardamom(Sys,Exp,Par);
  ok = false;
catch err
  ok = contains(err.message,'Exp.Field cannot be zero');
end
