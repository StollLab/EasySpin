function ok = test() %#ok<FNDEF>

% Calling syntax

Sys = struct('S',1/2,'g',[2 2 2.2],'lw',3);
Exp = struct('mwFreq',9.5,'Field',[280 350]);
Opt = struct('Verbosity',0);

spc = pepper(Sys,Exp);
[B,spc] = pepper(Sys,Exp);
[B,spc,info] = pepper(Sys,Exp);

ok(1) = isstruct(info);

spc = pepper(Sys,Exp,Opt);
[B,spc] = pepper(Sys,Exp,Opt);
[B,spc,info] = pepper(Sys,Exp,Opt);

spc = pepper(Sys,Exp,[]); % empty options structure

spc = pepper(Sys,Exp,struct); % empty options structure

ok(2) = true;
