function ok = test() %#ok<FNDEF>

% Powder field sweep with looping transitions: the summed spectrum is the same
% for all settings of Opt.separate

Sys1.S = 1;
Sys1.D = [12000 1000];  % MHz
Sys1.lw = 5;  % mT
Sys2 = Sys1;
Sys2.D = [11000 800];  % MHz

Exp.mwFreq = 9.5;  % GHz
Exp.Field = [0 800];  % mT

tol = 1e-10;

[~,ref1] = pepper(Sys1,Exp);
[~,ref2] = pepper(Sys2,Exp);

Opt.separate = "";  % string instead of character array
[~,spec] = pepper(Sys1,Exp,Opt);
ok(1) = areequal(spec,ref1,tol,'rel');

Opt.separate = 'components';
[~,spec] = pepper({Sys1,Sys2},Exp,Opt);
ok(2) = areequal(spec,[ref1;ref2],tol,'rel');

Opt.separate = 'transitions';
[~,spec,info] = pepper(Sys1,Exp,Opt);
nTransitions = size(unique(info.Transitions,'rows'),1);
ok(3) = size(spec,1)==nTransitions && areequal(sum(spec,1),ref1,tol,'rel');

end
