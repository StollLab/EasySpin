function ok = test(opt) %#ok<FNDEF>

% The spectrum of a nearly perfectly ordered sample must be equal to the crystal spectrum.
% The non-equilibrium state is not invariant under time reversal, so that opposite
% orientations have different spectra.

Sys.S = 1;
Sys.g = 2;
Sys.D = [300 50];  % MHz
Sys.lw = 4;  % mT
Sys.initState = {eye(3)+0.5*sop(1,'x')+0.3*sop(1,'z')+0.4*sop(1,'z')^2,'uncoupled'};

Exp.mwFreq = 9.5;  % GHz
Exp.Field = [310 370];  % mT
Exp.Harmonic = 0;
Exp.mwMode = {'z','unpolarized'};  % no dependence on rotation around the field

beta0 = 1.1;
gamma0 = 0.4;
ExpCrystal = Exp;
ExpCrystal.MolFrame = [0 beta0 gamma0];
[B,spcCrystal] = pepper(Sys,ExpCrystal);

% Narrow distribution (von Mises-Fisher) of the direction of the sample z axis in the
% molecular frame, centered at the direction in the crystal
cosAngle = @(beta,gamma) cos(beta)*cos(beta0) + sin(beta)*sin(beta0).*cos(gamma-gamma0);
Exp.Ordering = @(alpha,beta,gamma) exp(800*(cosAngle(beta,gamma)-1));
spc = pepper(Sys,Exp,struct('GridSize',[31 3]));

ok = areequal(spc,spcCrystal,0.05,'rel');

if opt.Display
  plot(B,spcCrystal,B,spc);
  xlabel('magnetic field (mT)');
  legend('crystal','ordered');
  title(sprintf('deviation %0.4f',max(abs(spc-spcCrystal))/max(abs(spcCrystal))));
end

end
