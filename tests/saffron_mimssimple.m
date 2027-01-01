function [ok,data] = test(opt,olddata)

p90.Flip = pi/2;
RF.Channel = 'rf';
RF.Flip = pi;
RF.tp = 20;  % µs
Exp.Sequence = {p90 0.1 p90 0 RF 0 p90 0.1};
Exp.Pathways = '+00-';
Exp.Field = 325;
Exp.rfFreq = larmorfrq('1H',Exp.Field) + linspace(-10,10,1001);  % MHz

Sys.Nucs = '1H';
Sys.A = [1 1 5];
Sys.lwEndor = 0.1;

Opt.Verbosity = 0;
[x,y] = saffron(Sys,Exp,Opt);
y = y/max(abs(y));

if (opt.Display)
  if ~isempty(olddata)
    subplot(3,1,[1 2]);
    plot(x,y,'r',x,olddata.y,'b');
    axis tight
    legend('new','old');
    title(mfilename);
    subplot(3,1,3);
    plot(x,olddata.y-y);
    axis tight
    xlabel('time (µs)');
  end
end

data.y = y;
data.x = x;

if isempty(olddata)
  ok = [];
else
  ok = areequal(olddata.y,y,1e-10,'rel');
end
