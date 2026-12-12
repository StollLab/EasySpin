function ok = test(opt) %#ok<FNDEF>

% Fast method for a nucleus with I~=1: compare to chili

rng(1)

Sys.g = [2.009 2.006 2.002];
Sys.Nucs = '15N';
Sys.A = unitconvert([6 36]/10,'mT->MHz');
Sys.tcorr = 5e-9;  % s
Sys.lw = [0 0.1];  % mT

Exp.mwFreq = 9.4;  % GHz

Par.dtSpatial = 1e-9;  % s
Par.dtSpin = Par.dtSpatial;
Par.nSteps = 150;
Par.nTraj = 50;
Par.Model = 'diffusion';

Opt.Method = 'fast';

[Bcard,ycard] = cardamom(Sys,Exp,Par,Opt);
ycard = ycard/max(ycard);

[Bchili,ychili] = chili(Sys,Exp);
ychili = ychili/max(ychili);

rmsd = sqrt(mean((ycard-ychili).^2));
ok = rmsd<=0.1;

if opt.Display
  plot(Bcard,ycard,Bchili,ychili)
  xlabel('B (mT)')
  legend('cardamom','chili')
  title(sprintf('rmsd %g',rmsd))
end

end
