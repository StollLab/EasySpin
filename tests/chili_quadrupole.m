function ok = test(opt) %#ok<FNDEF>

% Nuclear quadrupole interaction: compare to pepper in the rigid limit, for a tilted Q
% tensor given by principal values and Euler angles and as a full matrix

Sys = struct('g',[2.01 2.003],'Nucs','14N','A',[20 60],'lw',25);
Sys.Q = [-12 -12 24];  % MHz
Sys.QFrame = [0 0.6 0];
Exp = struct('Field',339,'mwFreq',[9.36 9.68],'Harmonic',0,'nPoints',400);

[nu,spcp] = pepper(Sys,Exp);

Sys.tcorr = 1e-6;  % s, close to rigid limit
Opt.LLMK = [8 7 2 2];
[nu,spc] = chili(Sys,Exp,Opt);
ok(1) = areequal(spc,spcp,0.04,'rel');

SysFull = rmfield(Sys,'QFrame');
R_Q2M = erot(Sys.QFrame).';
SysFull.Q = R_Q2M*diag(Sys.Q)*R_Q2M.';
[nu,spcFull] = chili(SysFull,Exp,Opt);
ok(2) = areequal(spcFull,spc,1e-3,'rel');  % limited by solver convergence

% The fast method does not support Sys.Q
Opt.LiouvMethod = 'fast';
try
  chili(Sys,Exp,Opt);
  ok(3) = false;
catch
  ok(3) = true;
end

if opt.Display
  plot(nu,spcp,nu,spc,nu,spcFull,'--');
  legend('pepper','chili','chili, full Q');
end
