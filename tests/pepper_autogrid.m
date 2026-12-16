function ok = test(opt) %#ok<FNDEF>

% Powder spectra with automatically determined grid symmetry and grid frame must
% agree with spectra calculated over a full hemisphere. This makes sure that the
% conventions of hamsymm, sphgrid and the grid setup are consistent.

% Unique axis not along z
Systems{1} = struct('S',1/2,'g',[2.2 2 2]);

% Rhombic, tilted
Systems{2} = struct('S',1/2,'g',[2 2.1 2.2],'gFrame',[0.4 0.8 0.3]);

% C2h, tilted
Systems{3} = struct('S',1,'g',[2 2 2.1],'gFrame',[0.4 0.8 0.3],'D',300,'DFrame',[0.4 1.3 0.3]);

% D3d, with C2 axis along x
Systems{4} = struct('S',2,'g',2,'B2',[0 0 50 0 0],'B4',[0 0 0 0 0 0 0 3 0]);

Exp.mwFreq = 9.5;  % GHz
Exp.Harmonic = 0;
Range = {[300 350],[300 350],[290 350],[250 430]};  % mT

Opt.GridSize = [21 5];
OptCi = Opt;
OptCi.GridSymmetry = 'Ci';
OptCi.GridFrame = [0 0 0];

for s = numel(Systems):-1:1
  Sys = Systems{s};
  Sys.lw = 1;  % mT
  Exp.Field = Range{s};
  [B,spc] = pepper(Sys,Exp,Opt);
  [B,spcCi] = pepper(Sys,Exp,OptCi);
  ok(s) = areequal(spc,spcCi,0.01,'rel');

  if opt.Display
    subplot(numel(Systems),1,s);
    plot(B,spcCi,B,spc,'--');
    legend('Ci grid','automatic grid');
    title(sprintf('system %d, %s: max. rel. deviation %.4f',s,hamsymm(Sys),max(abs(spc-spcCi))/max(spcCi)));
  end
end
