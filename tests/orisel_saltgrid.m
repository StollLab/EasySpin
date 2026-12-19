function ok = test() %#ok<FNDEF>

% The automatic grid must be the same as the one used by salt, also if the line widths
% have a lower symmetry than the Hamiltonian. Otherwise, the weights can't be used as
% Opt.OriWeights in salt.

Sys0 = struct('S',1/2,'g',[2 2 2.2],'Nucs','1H','A',[-1 -1 2]*1.5,'lwEndor',0.1);

Sys{1} = Sys0;
Sys{1}.lwAnisoG = [20 200 50];  % orthorhombic
Sys{2} = Sys0;
Sys{2}.gFrame = [0.4 0.8 0];  % tilted relative to lwAnisoG
Sys{2}.AFrame = [0.4 0.8 0];
Sys{2}.lwAnisoG = [20 200 50];
Sys{3} = Sys0;
Sys{3}.lwAnisoG = 50;
Sys{3}.tdm = 'x';  % not relevant without photoselection

Exp = struct('mwFreq',9.5,'Field',325,'ExciteWidth',50,'rfFreq',[12 16]);
Opt = struct('GridSize',10);

for k = numel(Sys):-1:1
  weights = orisel(Sys{k},Exp,Opt);

  % Calculate weights for the orientations used by salt
  gridOpt = struct('GridSize',Opt.GridSize,'GridSymmetry','','GridFrame',[],...
    'disorderedSample',true,'partiallyOrderedSample',false);
  gridExp = runprivate('p_gridsetup',Sys{k},Exp,gridOpt);
  saltExp = Exp;
  saltExp.Orientations = [gridExp.phi; gridExp.theta];
  saltWeights = orisel(Sys{k},saltExp);
  ok(k) = numel(weights)==numel(saltWeights) && areequal(weights,saltWeights,1e-10,'rel');
end

% salt accepts the weights
Opt.OriWeights = orisel(Sys{1},Exp,Opt);
[~,spec] = salt(Sys{1},Exp,Opt);
ok(end+1) = all(isfinite(spec)) && any(spec);
