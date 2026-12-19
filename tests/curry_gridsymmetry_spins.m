function ok = test() %#ok<FNDEF>

% Equivalent electron spins must not increase the grid symmetry for spin-selective magnetic
% moments

Sys = struct('S',[1/2 1/2],'g',[2 2.2 3; 2 2.2 3],'J',3e4);
Sys.gFrame = [0 pi/5 0; 0 -pi/5 0];
Exp = struct('Field',[1000 5000],'Temperature',2);

for s = 2:-1:1
  Opt = struct('GridSize',31,'Output','mu','Spins',s);
  mu = curry(Sys,Exp,Opt);
  Opt.GridSymmetry = 'Ci';
  Opt.GridFrame = eye(3);
  muCi = curry(Sys,Exp,Opt);
  ok(s) = areequal(mu,muCi,1e-3,'rel');
end
