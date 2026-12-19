function ok = test(opt) %#ok<FNDEF>

% Equivalent nuclei must not increase the grid symmetry for nucleus-selective subspectra.
% With perturbation theory, separate transitions depend on the states of individual nuclei.

Sys = struct('g',[2 2.02 2.05],'Nucs','1H,1H','A',[20 30 120; 20 30 120],'lwpp',0.5);
Sys.AFrame = [0 pi/5 0; 0 -pi/5 0];
Exp = struct('mwFreq',9.5,'Field',[320 350],'Harmonic',0,'nPoints',400);

methods = {'perturb','hybrid'};
for m = numel(methods):-1:1
  Opt = struct('Method',methods{m},'GridSize',[31 4],'separate','transitions');
  [B,spc] = pepper(Sys,Exp,Opt);
  Opt.GridSymmetry = 'Ci';
  Opt.GridFrame = eye(3);
  [B,spcCi] = pepper(Sys,Exp,Opt);
  ok(m) = areequal(spc,spcCi,0.02,'rel');

  if opt.Display
    subplot(numel(methods),1,m);
    plot(B,spcCi,B,spc,'--');
    title(methods{m});
  end
end
