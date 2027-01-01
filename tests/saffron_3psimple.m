function [ok,data] = test(opt,olddata)

p90.Flip = pi/2;
tau = 0.001;  % µs
T = (0:1000)*0.050;  % µs
Exp.Sequence = {p90 tau p90 T p90 tau};
Exp.Pathways = '+0-';
Exp.Field = 324.9;

Sys.Nucs = '14N';
nuI = larmorfrq(Sys.Nucs,Exp.Field);
Delta = +0;
Sys.A = (2+Delta)*nuI + [-1 2]*0*nuI;
Sys.Q = [4*0.1*nuI, 0.6];

Opt.Verbosity = 0;
[x,y] = saffron(Sys,Exp,Opt);
y = y/max(abs(y));

if (opt.Display)
  xlabel('time (µs)');
  if ~isempty(olddata)
    subplot(3,1,[1 2]);
    plot(x,y,'r',x,olddata.y,'b');
    legend('new','old');
    title(mfilename);
    subplot(3,1,3);
    plot(x,y-olddata.y,'r');
    title('residuals');
  end
end

data.y = y;
data.x = x;

if isempty(olddata)
  ok = [];
else
  ok = areequal(olddata.y,y,1e-10,'rel');
end
