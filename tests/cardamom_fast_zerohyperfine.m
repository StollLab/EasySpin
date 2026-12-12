function ok = test() %#ok<FNDEF>

% A nucleus without hyperfine coupling only scales the spectrum by 2I+1

Sys.g = [2.009 2.006 2.002];
Sys.tcorr = 5e-9;  % s
Sys.lw = [0 0.1];  % mT

Exp.mwFreq = 9.4;  % GHz
Exp.Field = [330 340];  % mT

Par.Model = 'diffusion';
Par.dtSpatial = 1e-9;  % s
Par.dtSpin = 1e-9;  % s
Par.nSteps = 100;
Par.nTraj = 5;
Par.nOrients = 5;

Opt.Method = 'fast';

rng(1)
[~,y0] = cardamom(Sys,Exp,Par,Opt);

Nucs = {'15N','14N'};
nStates = [2 3];
for k = 1:2
  Sys.Nucs = Nucs{k};
  Sys.A = [0 0 0];
  rng(1)
  [~,y] = cardamom(Sys,Exp,Par,Opt);
  ok(k) = areequal(y,nStates(k)*y0,1e-10,'rel');
end

end
