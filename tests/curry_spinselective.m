function ok = test() %#ok<FNDEF>

% Spin-selective magnetic moments and susceptibilities (Opt.Spins)

tol = 1e-8;

% Two exchange-coupled electron spins with isotropic g and exchange, so that
% the results don't depend on orientation
Sys.S = [7/2 1/2];
Sys.g = [2 2.1];
Sys.ee = -2*5*30e3;  % MHz
Sys.TIP = 1e-8;  % m^3 mol^-1

T = 4;  % K
B = [10 300 1000 3000];  % mT

Exp.Temperature = T;
Exp.Field = B;
Opt.Output = 'mu chi';
Opt.GridSize = 2;

[mu,chi] = curry(Sys,Exp,Opt);
Opt.Spins = 1;
[mu1,chi1] = curry(Sys,Exp,Opt);
Opt.Spins = 2;
[mu2,chi2] = curry(Sys,Exp,Opt);

% Spin contributions must add up to the total (TIP is only in the total)
ok(1) = areequal(mu1+mu2,mu,tol,'rel');
ok(2) = areequal(chi1+chi2+Sys.TIP/avogadro,chi,tol,'rel');

% Reference: expectation value of the magnetic moment of spin 2, with the
% full spin Hamiltonian
[H0,~,~,muzM] = ham(Sys);
[~,~,mu2zM] = ham_ez(Sys,2);
H0 = H0*1e6*planck;  % MHz -> J
c = 1e9*planck;  % MHz/mT -> J/T
muzM = muzM*c;
mu2zM = mu2zM*c;
mu2ref = zeros(size(mu2));
for k = 1:numel(B)
  [V,E] = eig(H0 - B(k)/1e3*muzM);
  E = diag(E);
  pop = exp(-(E-E(1))/(boltzm*T));
  pop = pop/sum(pop);
  mu2ref(k) = real(diag(V'*mu2zM*V)).'*pop;
end
ok(3) = areequal(mu2,mu2ref,tol,'rel');

% Sum rule with anisotropic, tilted g tensor, over a powder grid
Sys.g = [2 2 2; 1.9 2.0 2.2];
Sys.gFrame = [0 0 0; 0.3 0.6 0.2];
Opt = rmfield(Opt,'Spins');
Opt.GridSize = 7;
[mu,chi] = curry(Sys,Exp,Opt);
Opt.Spins = 1;
[mu1,chi1] = curry(Sys,Exp,Opt);
Opt.Spins = 2;
[mu2,chi2] = curry(Sys,Exp,Opt);
ok(4) = areequal(mu1+mu2,mu,tol,'rel');
ok(5) = areequal(chi1+chi2+Sys.TIP/avogadro,chi,tol,'rel');
