function ok = test(opt) %#ok<FNDEF>

% Fast method with A frame or g frame tilted relative to the molecular frame:
% compare to chili

Sys.g = [2.009 2.006 2.002];
Sys.Nucs = '14N';
Sys.A = unitconvert([6 6 36]/10,'mT->MHz');
Sys.tcorr = 5e-9;  % s
Sys.lw = [0 0.1];  % mT

Exp.mwFreq = 9.4;  % GHz
Exp.Field = [328 343];  % mT

Par.dtSpatial = 1e-9;  % s
Par.dtSpin = Par.dtSpatial;
Par.nSteps = 150;
Par.nTraj = 50;
Par.Model = 'diffusion';

Opt.Method = 'fast';

tiltedFrame = {'AFrame','gFrame'};
for k = 1:2
  Sys_ = Sys;
  Sys_.(tiltedFrame{k}) = [0.3 pi/3 0.5];

  rng(1)
  [Bcard,ycard] = cardamom(Sys_,Exp,Par,Opt);
  ycard = ycard/max(ycard);

  [Bchili,ychili] = chili(Sys_,Exp);
  ychili = ychili/max(ychili);

  rmsd = sqrt(mean((ycard-ychili).^2));
  ok(k) = rmsd<=0.05;

  if opt.Display
    subplot(2,1,k)
    plot(Bcard,ycard,Bchili,ychili)
    xlabel('B (mT)')
    legend('cardamom','chili')
    title(sprintf('tilted %s, rmsd %g',tiltedFrame{k},rmsd))
  end
end

end
