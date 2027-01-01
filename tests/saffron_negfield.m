function ok = test()

% Negative magnetic field is rejected

Sys.Nucs = '1H';
Sys.A = 5;  % MHz
Exp.Field = -340;  % mT
p90.Flip = pi/2;
p180.Flip = pi;
tau = (0:9)*0.01;  % µs
Exp.Sequence = {p90 tau p180 tau};

try
  saffron(Sys,Exp);
  ok = false;
catch err
  ok = contains(err.message,'Exp.Field cannot be negative');
end
