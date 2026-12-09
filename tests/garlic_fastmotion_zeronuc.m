function ok = test() %#ok<FNDEF>

%=======================================================
% Fast motional regime: check whether it runs without nuclei
%=======================================================

Spins.g = [2.01 2.00 1.99];
Spins.tcorr = 2e-9;
Exp = struct('mwFreq',9.7);
Exp.Field = [341.5 351.5];
[x,y] = garlic(Spins,Exp);

ok = true;