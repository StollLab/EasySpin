function ok = test(opt) %#ok<FNDEF>

% Equivalent nuclei must not increase the grid symmetry for nucleus-selective spectra: only
% one nucleus included, or separate subspectra for each nucleus

Sys = struct('g',[2 2.1 2.3],'Nucs','1H,1H','A',[2 3 12; 2 3 12],'lwEndor',0.5);
Sys.AFrame = [0 pi/5 0; 0 -pi/5 0];
Exp = struct('Field',330,'mwFreq',9.7,'rfFreq',[5 25],'nPoints',400);

cases = {
  struct('Method','matrix','Nuclei',1)
  struct('Method','perturb1','Nuclei',2)
  struct('Method','perturb1','separate','transitions')
  };

for c = numel(cases):-1:1
  Opt = cases{c};
  Opt.GridSize = [31 4];
  [rf,spc] = salt(Sys,Exp,Opt);
  Opt.GridSymmetry = 'Ci';
  Opt.GridFrame = eye(3);
  [rf,spcCi] = salt(Sys,Exp,Opt);
  ok(c) = areequal(spc,spcCi,0.02,'rel');

  if opt.Display
    subplot(numel(cases),1,c);
    plot(rf,spcCi,rf,spc,'--');
    title(sprintf('case %d',c));
  end
end
