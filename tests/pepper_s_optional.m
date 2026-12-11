function ok = test() %#ok<FNDEF>

% The S field in the spin system structure is optional.
% Default is 1/2.

Sys = struct('g',[2 2 2.2],'lw',3);
Exp = struct('mwFreq',9.5,'Field',[280 350]);

[~] = pepper(Sys,Exp);

ok = true;
