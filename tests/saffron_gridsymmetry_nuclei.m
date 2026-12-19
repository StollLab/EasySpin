function ok = test(opt) %#ok<FNDEF>

% Equivalent nuclei must not increase the grid symmetry if only one of them is included

Sys = struct('g',[2 2.1 2.3],'Nucs','1H,1H','A',[2 3 12; 2 3 12]);
Sys.AFrame = [0 pi/5 0; 0 -pi/5 0];
Exp = struct('Sequence','2pESEEM','Field',330,'dt',0.01,'nPoints',100,'tau',0.1);

for n = 2:-1:1
  Opt = struct('GridSize',31,'Nuclei',n,'SimulationMode','fast');
  [t,V] = saffron(Sys,Exp,Opt);
  Opt.GridSymmetry = 'Ci';
  Opt.GridFrame = eye(3);
  [t,VCi] = saffron(Sys,Exp,Opt);
  modulationDepth = max(real(VCi)) - min(real(VCi));
  ok(n) = areequal(V,VCi,0.02*modulationDepth,'abs');

  if opt.Display
    subplot(2,1,n);
    plot(t,real(VCi),t,real(V),'--');
    title(sprintf('nucleus %d',n));
  end
end
