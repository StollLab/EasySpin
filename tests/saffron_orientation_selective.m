function [ok,data] = test(opt,olddata)

p90 = struct('Flip',pi/2,'tp',0.005);  % µs, excitation window 1/tp = 200 MHz
p180 = struct('Flip',pi,'tp',0.005);
tau = 0.001 + (0:127)*0.015;  % µs
Exp.Sequence = {p90 tau p180 tau};
Exp.Pathways = '+-';
Exp.mwFreq = 9.5;
Opt.IdealPulses = true;
Exp.Field = 323; % resonance within g range

Sys.Nucs = '1H';
Sys.A = [1 6];
Sys.g = [2 2.2];

Opt.GridSize = 91;

[x,y] = saffron(Sys,Exp,Opt);

data.x = x;
data.y = y;

if (opt.Display)
  if ~isempty(olddata)
    subplot(3,1,[1 2]);
    plot(x',real(y)','r',x',real(olddata.y)','b');
    axis tight
    legend('new','old');
    title(mfilename);
    subplot(3,1,3);
    plot(x',real(olddata.y-y)');
    axis tight
    xlabel('time (µs)');
  end
end

if ~isempty(olddata)
  ok = areequal(y,olddata.y,1e-4,'abs');
else
  ok = [];
end

