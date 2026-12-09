function ok = test(opt) %#ok<FNDEF>

% Test D strain against an explicit loop over a distribution
% of D values.

Sys.S = 1;
Sys.g = 2;
Sys.D = 200;
Sys.StrainPars = {'D'};
Sys.StrainFWHM = 50;
Sys.lwpp = 0.2;

Exp.mwFreq = 9.517;  % GHz
Exp.Field = [325 355];  % mT
Exp.Harmonic = 0;

Opt.GridSize = 121;

% Simulation using D strain
[B,spc_DStrain] = pepper(Sys,Exp,Opt);

% Generate explicit distribution over D
D = Sys.D + linspace(-1,1,21)*1.5*Sys.StrainFWHM;
w = gaussian(D,Sys.D,Sys.StrainFWHM);
w = w/sum(w);

% Loop over D distribution, simulate spectra and add them
spc_explicit = 0;
Sys = rmfield(Sys,{'StrainPars','StrainFWHM'});
for k = 1:numel(D)
  Sys.D = D(k);
  spc_explicit = spc_explicit + w(k)*pepper(Sys,Exp,Opt);
end

ok = areequal(spc_DStrain,spc_explicit,0.03,'rel');

if opt.Display
  plot(B,spc_DStrain,B,spc_explicit)
end
