function ok = test() %#ok<FNDEF>

% Unsupported Sys fields are rejected

Sys0.g = [2 2.1 2.2];
Sys0.Nucs = '14N';
Sys0.A = [20 20 100];  % MHz
Sys0.lw = 1;  % mT
Sys0.tcorr = 1e-9;  % s
Exp.mwFreq = 9.5;  % GHz
Exp.Field = [300 350];  % mT
Par.Model = 'diffusion';
Par.dtSpin = 1e-9;  % s
Par.nSteps = 10;
Par.nTraj = 1;

fields = {'n','Q'};
values = {2,[-1 -1 2]};

for k = numel(fields):-1:1
  Sys = Sys0;
  Sys.(fields{k}) = values{k};
  try
    cardamom(Sys,Exp,Par);
    ok(k) = false;
  catch err
    ok(k) = contains(err.message,['Sys.' fields{k} ' ']);
  end
end

end
