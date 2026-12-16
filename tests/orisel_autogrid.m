function ok = test() %#ok<FNDEF>

% With automatically determined grid symmetry and grid frame, the orientations with
% resonance at the unique axis of an axial g tensor must be covered, independent of
% the orientation of this axis in the molecular frame.

% g, gFrame
systems = {
  [2 2 2.2], [0 0 0]
  [2.2 2 2], [0 0 0]
  [2 2.2 2], [0 0 0]
  [2 2 2.2], [0.4 0.8 0]
  [2.2 2 2], [0.4 0.8 0.3]
  };

Exp.mwFreq = 9.5;  % GHz
Exp.Field = unitconvert(Exp.mwFreq*1e3,'MHz->mT',2.2);  % mT, on resonance for g = 2.2
Exp.ExciteWidth = 200;  % MHz

% Reference: field along the unique axis (the largest weight is slightly off this axis,
% since the transition rate increases with the tilt angle)
Sys = struct('S',1/2,'g',[2 2 2.2]);
ExpRef = Exp;
ExpRef.Orientations = [0;0];
maxWeight = orisel(Sys,ExpRef);

for s = size(systems,1):-1:1
  [Sys.g,Sys.gFrame] = systems{s,:};
  weights = orisel(Sys,Exp);
  ok(s) = areequal(max(weights(:)),maxWeight,1e-3,'rel');
end
