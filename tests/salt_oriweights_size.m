function ok = test() %#ok<FNDEF>

% With Opt.Nuclei, the automatic grid of salt can have a lower symmetry than the one of
% orisel. salt must then reject the weights with a helpful error message, and following
% the advice in this message must work.

Sys.S = 1/2;
Sys.g = [2 2 2.2];
Sys.Nucs = '1H,1H';
Sys.A = [2 2 8; 2 2 8];
Sys.AFrame = [0 pi/5 0; 0 -pi/5 0];
Sys.lwEndor = 0.1;

Exp = struct('mwFreq',9.5,'Field',320,'ExciteWidth',500,'rfFreq',[5 25]);

Opt.GridSize = 10;
weights = orisel(Sys,Exp,Opt);
methods = {'matrix','perturb'};
for k = numel(methods):-1:1
  saltOpt = struct('Method',methods{k},'GridSize',Opt.GridSize,'Nuclei',1,'OriWeights',weights);
  try
    salt(Sys,Exp,saltOpt);
    ok(k,1) = false;
  catch err
    ok(k,1) = contains(err.message,'orisel') && contains(err.message,'GridSymmetry');
  end

  % Use the same grid for both functions
  Opt.GridSymmetry = 'C1';
  Opt.GridFrame = [0 0 0];
  saltOpt.GridSymmetry = Opt.GridSymmetry;
  saltOpt.GridFrame = Opt.GridFrame;
  saltOpt.OriWeights = orisel(Sys,Exp,Opt);
  [~,spec] = salt(Sys,Exp,saltOpt);
  ok(k,2) = all(isfinite(spec)) && any(spec);
end

end
