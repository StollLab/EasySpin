function [ok,data] = test(opt,olddata)

Sys.Nucs = '1H';
Sys.A = [2 9];

p90.Flip = pi/2;
p180.Flip = pi;
tau = 0.100;  % µs
T = (0:511)*0.010;  % µs
Exp.Sequence = {p90 tau p90 T p180 T p90 tau};
Exp.Pathways = '+00-';
Exp.DetPhase = pi/2;  % positive echo
Exp.Field = 350;

Opt.Verbosity = 0;
[x,y] = saffron(Sys,Exp,Opt);
y = y/max(abs(y));

if opt.Display
  xlabel('time (µs)');
  if ~isempty(olddata)
    subplot(3,1,[1 2]);
    plot(x,real(y),'r',x,real(olddata.y),'b');
    legend('new','old');
    title(mfilename);
    subplot(3,1,3);
    plot(x,real(y-olddata.y),'r');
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
