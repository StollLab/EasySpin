function ok = test(opt) %#ok<FNDEF>

% The spectrum of a partially ordered sample must not depend on the orientation
% of the grid frame, with and without interpolation.

Sys.g = [2 2.1 2.2];
Sys.lw = 1;  % mT

Exp.mwFreq = 9.5;  % GHz
Exp.Field = [300 350];  % mT
Exp.Harmonic = 0;
Exp.Ordering = 3;

Opt.GridSymmetry = 'Ci';
gridSizes = {[31 1],[16 3]};

for k = numel(gridSizes):-1:1
  Opt.GridSize = gridSizes{k};
  Opt.GridFrame = [0 0 0];
  [B,spc0] = pepper(Sys,Exp,Opt);
  Opt.GridFrame = [0.3 0.9 0.2];
  spc1 = pepper(Sys,Exp,Opt);
  ok(k) = areequal(spc1,spc0,0.01,'rel');

  if opt.Display
    subplot(numel(gridSizes),1,k);
    plot(B,spc0,B,spc1);
    xlabel('magnetic field (mT)');
    legend('not tilted','tilted');
    title(sprintf('GridSize = [%d %d]',Opt.GridSize));
  end
end
