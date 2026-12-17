function ok = test(opt) %#ok<FNDEF>

% The spectrum of a spin system with axial symmetry must not depend on the
% orientation of the symmetry axis in the molecular frame, with and without
% interpolation.

Sys.g = [2 2 2.2];
Sys.lw = 1;  % mT

Exp.mwFreq = 9.5;  % GHz
Exp.Field = [300 350];  % mT
Exp.Harmonic = 0;

gridSizes = {[91 1],[19 4]};

for k = numel(gridSizes):-1:1
  Opt.GridSize = gridSizes{k};
  Sys.gFrame = [0 0 0];
  [B,spc0] = pepper(Sys,Exp,Opt);
  Sys.gFrame = [0.3 0.9 0.2];
  spc1 = pepper(Sys,Exp,Opt);
  ok(k) = areequal(spc1,spc0,1e-5,'rel');

  if opt.Display
    subplot(numel(gridSizes),1,k);
    plot(B,spc0,B,spc1);
    xlabel('magnetic field (mT)');
    legend('not tilted','tilted');
    title(sprintf('GridSize = [%d %d]',Opt.GridSize));
  end
end
