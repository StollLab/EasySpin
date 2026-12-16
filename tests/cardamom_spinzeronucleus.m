function ok = test() %#ok<FNDEF>

% A spin-zero nucleus does not affect the spectrum

Sys.g = [2.009 2.006 2.002];
Sys.tcorr = 5e-9;  % s
Sys.lw = [0 0.1];  % mT
Sys12C = Sys;
Sys12C.Nucs = '12C';
Sys12C.A = [20 20 100];  % MHz

Exp.mwFreq = 9.4;  % GHz
Exp.Field = [330 340];  % mT

Par.Model = 'diffusion';
Par.dtSpatial = 1e-9;  % s
Par.dtSpin = 1e-9;  % s
Par.nSteps = 100;
Par.nTraj = 5;
Par.nOrients = 5;

Method = {'fast','ISTOs'};
for k = 1:2
  Opt.Method = Method{k};
  rng(1)
  [~,y0] = cardamom(Sys,Exp,Par,Opt);
  rng(1)
  [~,y] = cardamom(Sys12C,Exp,Par,Opt);
  ok(k) = areequal(y,y0,1e-10,'rel');
end

end
