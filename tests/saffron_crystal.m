function ok = test()

% Assure saffron doesn't crash when asked to simulate spectra for
% a crystal with space group with multiple sites per unit cell.

Sys.Nucs = '1H';
Sys.A = [5 20];
Sys.lwEndor = 0.5;

Exp2.MolFrame = [pi/3 pi/6 pi/4];
Exp2.SampleFrame = [pi/9 pi/5 0];
Exp2.CrystalSymmetry = 'P212121';

p90.Flip = pi/2;
p180.Flip = pi;
tau = 0.080;  % µs
[t1,t2] = ndgrid((0:255)*0.120);  % µs
Exp2.Sequence = {p90 tau p90 t1 p180 t2 p90 tau};
Exp2.Pathways = '+00-';
Exp2.Field = 330;

Opt.Verbosity = 0;
[x,y] = saffron(Sys,Exp2,Opt);

ok = true;
