function [ok,data] = test(opt,olddata) %#ok<FNDEF>

% Cu natural abundance mixture

Sys.S = 1/2;
Sys.g = [2 2.2];
Sys.Nucs = '(63,65)Cu';
Sys.A = [50 400];
Sys.Abund = [1 1];
Sys.lwpp = 0.3;

Exp.mwFreq = 9.5;
Exp.Field = [280 350];
Exp.nPoints = 1e4;

Opt.GridSize = 61;
Opt.Method = 'perturb';
[x,y] = pepper(Sys,Exp,Opt);

if (opt.Display)
  if ~isempty(olddata)
    subplot(4,1,[1 2 3]);
    plot(x,olddata.y/max(olddata.y),'k',x,y/max(y),'r');
    legend('old','new');
    subplot(4,1,4);
    plot(x,y/max(y)-olddata.y/max(olddata.y));
  else
    plot(x,y);
  end
  xlabel('magnetic field [mT]');
  ylabel('intensity [a.u.]');
  title('pepper: Cu+N natural isotope mixture');
end

data.y = y;

if ~isempty(olddata)
  ok = areequal(y/max(y),olddata.y/max(olddata.y),1e-5,'abs');
else
  ok = [];
end
