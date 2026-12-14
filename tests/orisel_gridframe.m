function ok = test() %#ok<FNDEF>

% Orientation of the grid given in Opt.GridFrame

Sys = struct('S',1/2,'g',[2 2 2.2],'gFrame',[0.4 0.8 0]);
Exp = struct('mwFreq',9.5,'Field',308.5,'ExciteWidth',200);  % GHz, mT, MHz
Opt.GridSize = 20;

weights0 = orisel(Sys,Exp,Opt);  % automatic grid symmetry and frame

% Outputs of hamsymm (matrix) give the same result as the automatic grid
[Opt.GridSymmetry,Opt.GridFrame] = hamsymm(Sys);
weights = orisel(Sys,Exp,Opt);
ok(1) = areequal(weights,weights0,1e-10,'rel');

% Euler angles
Opt.GridFrame = Sys.gFrame;
weights = orisel(Sys,Exp,Opt);
ok(2) = areequal(weights,weights0,1e-10,'rel');

% Without GridFrame, the grid is aligned with the molecular frame
Opt.GridSymmetry = 'D2h';
Opt.GridFrame = [];
weights1 = orisel(Sys,Exp,Opt);
Opt.GridFrame = [0 0 0];
weights2 = orisel(Sys,Exp,Opt);
ok(3) = areequal(weights1,weights2,1e-10,'rel');

% GridFrame without GridSymmetry is an error
Opt.GridSymmetry = '';
try
  orisel(Sys,Exp,Opt);
  ok(4) = false;
catch err
  ok(4) = contains(err.message,'GridSymmetry');
end
