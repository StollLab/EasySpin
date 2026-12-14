function ok = test() %#ok<FNDEF>

% The range of plotted nuclear frequencies must not depend on the orientation of the
% tensors in the molecular frame.

B0 = 350;  % mT

% g, A (MHz), frame of both tensors
systems = {
  [2 2 2.2], [1 1 3], [0 0 0]  % reference
  [2 2.2 2], [1 3 1], [0 0 0]
  [2.2 2 2], [3 1 1], [0 0 0]
  [2 2 2.2], [1 1 3], [0.4 0.8 0]
  };

hFig = figure('Visible','off');
for s = size(systems,1):-1:1
  Sys = struct('S',1/2,'Nucs','1H');
  [Sys.g,Sys.A,Sys.gFrame] = systems{s,:};
  Sys.AFrame = Sys.gFrame;
  nucfrq2d(Sys,B0);

  % Ridges are the only lines with many points
  hLines = findobj(hFig,'Type','line');
  isRidge = arrayfun(@(h)numel(h.XData)>3,hLines);
  nu = [hLines(isRidge).XData];
  nu = nu(nu>0);
  nuRange(s,:) = [min(nu) max(nu)];  % MHz
end
close(hFig);

ok = diff(nuRange(1,:))>0.5;  % reference covers a range of frequencies
for s = size(systems,1):-1:2
  ok(s) = areequal(nuRange(s,:),nuRange(1,:),1e-6,'rel');
end
