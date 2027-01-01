function ok = test(opt)

% saffron support for full hyperfine matrices

p90.Flip = pi/2;
tau = 0.001;  % µs
T = (0:511)*0.010;  % µs
Exp.Sequence = {p90 tau p90 T p90 tau};
Exp.Pathways = '+0-';
Exp.Field = 350;

Opt.GridSymmetry = 'Ci';
Opt.GridFrame = [0 0 0];

Sys.Nucs = '1H';
Sys.lwEndor = 0.1;

Adiag = [2 5 10];
AFrame = [20 60 0]*pi/180;
Ra = erot(AFrame);
A = Ra.'*diag(Adiag)*Ra;

Sys.A = A;
[x,y1]=saffron(Sys,Exp,Opt);

Sys.A = Adiag;
Sys.AFrame = AFrame;
[x,y2]=saffron(Sys,Exp,Opt);

y1=real(y1);
y2=real(y2);

if (opt.Display)
  plot(x,y1,'r',x,y2,'b');
  xlabel('time (µs)');
  legend('diag,angle','full matrix');
  title(mfilename)
end

ok = areequal(y1,y2,1e-10,'rel');
