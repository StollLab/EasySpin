function ok = test(opt)

% Check whether symmetry is correctly handled

p90.Flip = pi/2;
tau = 0.001;  % µs
T = (0:300)*0.008;  % µs
Exp.Sequence = {p90 tau p90 T p90 tau};
Exp.Pathways = '+0-';
Exp.Field = 324.9;

Sys.Nucs = '1H';
Sys.A = [3 3 12];

Sys.AFrame = [0 0 0];
[x,y1] = saffron(Sys,Exp);
Sys.AFrame = [167 -78 -47]*pi/180;
[x,y2] = saffron(Sys,Exp);

if opt.Display
  xlabel('time (µs)');
  plot(x,real(y1),'r',x,real(y2),'b');
  legend('non tilted','tilted');
  title(mfilename)
end

ok = areequal(y1,y2,1e-3,'rel');
