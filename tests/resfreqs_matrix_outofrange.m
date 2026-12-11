function ok = test() %#ok<FNDEF>

% Test transition selection for resfreqs_matrix

Sys.S = 1;
Sys.D = 3*30e3*[1 0.2];
Sys.lwpp = 2000;

Exp.mwFreq = [0 3000];
nu = resfreqs_matrix(Sys,Exp);
ok(1) = numel(nu)==3;

Exp.mwFreq = [30 80];
nu = resfreqs_matrix(Sys,Exp);
ok(2) = numel(nu)==2;

Exp.mwFreq = [100 200];
nu = resfreqs_matrix(Sys,Exp);
ok(3) = numel(nu)==1;

Exp.mwFreq = [200 400];
nu = resfreqs_matrix(Sys,Exp);
ok(4) = numel(nu)==0;

Exp.mwFreq = [10 20];
nu = resfreqs_matrix(Sys,Exp);
ok(5) = numel(nu)==0;
