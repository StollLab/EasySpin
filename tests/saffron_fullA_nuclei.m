function ok = test(opt) %#ok<FNDEF>

% If only some of the nuclei are included in the ESEEM calculation, full A matrices must
% give the same signal as principal values and Euler angles

Sys = struct('S',1/2,'g',[2 2.1 2.2],'Nucs','1H,1H,1H');
Sys.A = [100 120 200; 2 4 12; 3 4 8];
Sys.AFrame = [0.1 0.5 0.2; 0.7 1.1 0.4; 1.3 0.3 0.9];

SysFull = rmfield(Sys,'AFrame');
SysFull.A = [];
for n = 1:3
  R_A2M = erot(Sys.AFrame(n,:)).';
  SysFull.A = [SysFull.A; R_A2M*diag(Sys.A(n,:))*R_A2M.'];
end

p90 = struct('Flip',pi/2,'tp',1/50);  % µs, excitation window 1/tp = 50 MHz
p180 = struct('Flip',pi,'tp',1/50);
tau = (0:99)*0.01;  % µs
Exp.Field = 330;  % mT
Exp.Sequence = {p90 tau p180 tau};
Exp.Pathways = '+-';
Exp.mwFreq = 9.7;
Exp.SampleFrame = [0.2 0.6 0.3];

% Automatic exclusion of nucleus 1, and user-specified nuclei
Opts = {struct,struct('Nuclei',2),struct('Nuclei',[3 2]),struct('Nuclei',[2 1])};
for k = numel(Opts):-1:1
  Opts{k}.Method = 'subspace';
  Opts{k}.IdealPulses = true;
  [t,V] = saffron(Sys,Exp,Opts{k});
  [t,Vfull] = saffron(SysFull,Exp,Opts{k});
  modulationDepth = max(real(V)) - min(real(V));
  ok(k) = modulationDepth>0.01*max(abs(V)) && areequal(Vfull,V,1e-6*modulationDepth,'abs');

  if opt.Display
    subplot(numel(Opts),1,k);
    plot(t,real(V),t,real(Vfull),'--');
  end
end
