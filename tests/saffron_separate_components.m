function ok = test()

Sys1.g = 2;
Sys1.Nucs = 'Cl';
Sys1.A = [2 5];

Sys2.g = 2;
Sys2.Nucs = 'Cl,Cl';
Sys2.A = [2 5; 1 3];

p90.Flip = pi/2;
p180.Flip = pi;
tau = (0:199)*0.010;  % µs
Exp.Sequence = {p90 tau p180 tau};
Exp.Pathways = '+-';
Exp.Field = 350;

Opt.Verbosity = 0;
Opt.separate = 'components';

[t,V] = saffron(Sys1,Exp,Opt);
ok(1) = size(V,1)==2;  % 1 component with 2 isotopologues

[t,V] = saffron(Sys2,Exp,Opt);
ok(2) = size(V,1)==4;  % 1 component with 4 isotopologues
