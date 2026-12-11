function [ok,data] = test(opt,olddata) %#ok<FNDEF>

%=======================================================
% Fast motional regime: specifying the correlation time
%=======================================================

Spins.g = [2.0088 2.0061 2.0027];
Spins.Nucs = '14N';
Spins.A = unitconvert([5.8 5.8 30.8]/10,'mT->MHz'); % G -> MHz

Spins.tcorr = 2e-9;

Exp.mwFreq = 9.7;
Exp.Field = [341 350];
[x,y] = garlic(Spins,Exp);

data.x = x;
data.y = y;

if ~isempty(olddata)
  ok = areequal(x,olddata.x,1e-10,'abs') & areequal(y,olddata.y,1e-6,'rel');
else
  ok = [];
end

if opt.Display
  subplot(2,1,1);
  plot(olddata.x,olddata.y,'k',x,data.y,'r');
  xlabel('magnetic field [mT]'); axis tight
  subplot(2,1,2);
  plot(x,data.y-olddata.y,'r');
  pause;
end
