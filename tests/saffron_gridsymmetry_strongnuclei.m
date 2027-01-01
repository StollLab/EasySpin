function ok = test(opt) %#ok<FNDEF>

% The automatic exclusion of strongly coupled nuclei can exclude only some of a set of
% equivalent nuclei. The grid must have the lower symmetry of the resulting signal.

% Three 1H that are related by a C3 axis along z. The largest matrix elements are 12, 9.5
% and 9.5 MHz, so that only the first one exceeds the excitation window.
Sys = struct('S',1/2,'g',2,'Nucs','1H,1H,1H','A',[]);
for phi = [0 2*pi/3 4*pi/3]
  R = erot(phi,0,0);
  Sys.A = [Sys.A; R.'*diag([12 2 2])*R];
end

p90 = struct('Flip',pi/2,'tp',1/11);  % µs, excitation window 1/tp = 11 MHz
p180 = struct('Flip',pi,'tp',1/11);
tau = (0:99)*0.01;  % µs
Exp.Field = 330;  % mT
Exp.Sequence = {p90 tau p180 tau};
Exp.Pathways = '+-';
Exp.mwFreq = 9.24;

Opt = struct('GridSize',31,'Method','subspace','IdealPulses',true);
[t,V] = saffron(Sys,Exp,Opt);
Opt.GridSymmetry = 'Ci';
Opt.GridFrame = eye(3);
[t,VCi] = saffron(Sys,Exp,Opt);

modulationDepth = max(real(VCi)) - min(real(VCi));
ok = areequal(V,VCi,0.02*modulationDepth,'abs');

if opt.Display
  plot(t,real(VCi),t,real(V),'--');
  legend('Ci grid','automatic grid');
end
