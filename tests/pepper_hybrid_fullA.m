function ok = test(opt) %#ok<FNDEF>

% Hybrid method with only some of the nuclei in the core: full A and Q matrices must
% give the same spectrum as principal values and Euler angles

Sys = struct('S',1/2,'g',[2 2.1 2.2],'Nucs','1H,1H,14N');
Sys.A = [10 20 60; 100 120 200; 30 40 80];
Sys.AFrame = [0.1 0.5 0.2; 0.7 1.1 0.4; 1.3 0.3 0.9];
Sys.Q = [0 0 0; 0 0 0; -10 -20 30];
Sys.QFrame = [0 0 0; 0 0 0; 0.4 0.8 0.6];

SysFull = rmfield(Sys,{'AFrame','QFrame'});
SysFull.A = [];
SysFull.Q = [];
for n = 1:3
  R_A2M = erot(Sys.AFrame(n,:)).';
  SysFull.A = [SysFull.A; R_A2M*diag(Sys.A(n,:))*R_A2M.'];
  R_Q2M = erot(Sys.QFrame(n,:)).';
  SysFull.Q = [SysFull.Q; R_Q2M*diag(Sys.Q(n,:))*R_Q2M.'];
end

% Field sweep and frequency sweep
Exps{1} = struct('mwFreq',9.5,'Field',[300 345]);
Exps{2} = struct('Field',330,'mwFreq',[9.1 10.4]);
lwpp = [0.2 5];  % mT, MHz
Opt = struct('Method','hybrid','HybridCoreNuclei',2);

for k = 2:-1:1
  Exps{k}.Harmonic = 0;
  Exps{k}.SampleFrame = [0.2 0.6 0.3];
  Sys.lwpp = lwpp(k);
  SysFull.lwpp = lwpp(k);
  [x,spc] = pepper(Sys,Exps{k},Opt);
  [x,spcFull] = pepper(SysFull,Exps{k},Opt);
  ok(k) = areequal(spcFull,spc,1e-6,'rel');

  if opt.Display
    subplot(2,1,k);
    plot(x,spc,x,spcFull,'--');
  end
end
