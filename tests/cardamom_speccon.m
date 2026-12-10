function ok = test(opt) %#ok<FNDEF>

% Check cardamom with spectral convergence check (Opt.specCon) against chili,
% for the spiral grid and for user-supplied orientations. Both need more than
% two iterations, during which the number of orientations is doubled.

Sys.g = [2.009, 2.006, 2.002];
Sys.Nucs = '14N';
Sys.A = unitconvert([6, 36]/10,'mT->MHz');  % MHz
Sys.tcorr = 5e-9;  % s
Sys.lw = [0.0, 0.1];  % mT

Exp.mwFreq = 9.4;  % GHz

Par.dtSpatial = 1e-9;  % s
Par.dtSpin = 1e-9;  % s
Par.nSteps = 150;
Par.nTraj = 50;
Par.Model = 'diffusion';

Opt.Method = 'fast';
Opt.specCon = true;

[Bchili,ychili] = chili(Sys,Exp);
ychili = ychili/max(ychili);

% Spiral grid with Sobol-sequence orientations
rng(1)
Par.nOrients = 10;
[B1,y1] = cardamom(Sys,Exp,Par,Opt);
y1 = y1/max(y1);

% User-supplied orientations
rng(1)
Par.nOrients = 6;
Par.Orients = [linspace(0,2*pi,6); acos(linspace(-1,1,6))];
[B2,y2] = cardamom(Sys,Exp,Par,Opt);
y2 = y2/max(y2);

tol = 0.1;
rmsd = @(y) sqrt(mean((y-ychili).^2));
ok(1) = rmsd(y1)<=tol;
ok(2) = rmsd(y2)<=tol;

if opt.Display
  plot(Bchili,ychili,B1,y1,B2,y2);
  legend('chili','cardamom, spiral grid','cardamom, Par.Orients');
  title(sprintf('rmsd %.3f, %.3f',rmsd(y1),rmsd(y2)));
end

end
