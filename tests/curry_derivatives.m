function ok = test() %#ok<FNDEF>

% Check the magnetic moment and the analytical susceptibility against numerical
% derivatives of the free energy and of the magnetic moment

Sys.S = [3/2 1/2];
Sys.g = [1.9 2.0 2.3; 2 2.1 2.2];
Sys.gFrame = [0.3 0.7 1.1; 0.2 0.5 0.9];
Sys.D = [20e3 3e3; 0 0];  % MHz
Sys.DFrame = [0.4 0.8 1.3; 0 0 0];
Sys.J = 1e4;  % MHz
Sys.dip = [1e3 2e3 -3e3];  % MHz
Sys.Nucs = '14N';
Sys.A = [100 200 300 10 20 30];  % MHz
Sys.AFrame = [0.5 1 1.5 0.1 0.2 0.3];

Exp.MolFrame = [0 0 0];  % crystal, field along molecular z axis
Exp.SampleFrame = [0 0 0];
Exp.Field = [0 300 5000];  % mT
Exp.Temperature = [0.5 10 300];  % K
T = Exp.Temperature;

% Five-point finite-difference stencils for first and second derivatives
d1 = [1 -8 0 8 -1]/12;
d2 = [-1 16 -30 16 -1]/12;

% mu = -dF/dB and chi = -mu0*d2F/dB2, with the free energy F = -kT ln(Z)
[mu,chi] = curry(Sys,Exp,struct('Output','mu chi'));
[H0,~,~,muzM] = ham(Sys);
H0 = H0*1e6*planck;  % MHz -> J
muzM = muzM*1e9*planck;  % MHz/mT -> J/T
muF = zeros(size(mu));
chiF = zeros(size(chi));
for iT = 1:numel(T)
  kT = boltzm*T(iT);
  h = 0.01*kT/bmagn;  % field step, T
  for iB = 1:numel(Exp.Field)
    F = zeros(5,1);
    for k = 1:5
      E = eig(H0 - (Exp.Field(iB)/1e3+(k-3)*h)*muzM);
      F(k) = min(E) - kT*log(sum(exp(-(E-min(E))/kT)));
    end
    muF(iB,iT) = -d1*F/h;
    chiF(iB,iT) = -mu0*d2*F/h^2;
  end
end
ok(1) = areequal(mu,muF,1e-6,'rel');
ok(2) = areequal(chi,chiF,1e-6,'rel');

% chi = mu0*dmu/dB, for the total and the spin-selective moments of the
% crystal, and for the total moment of a powder
h = 0.01;  % field step, mT
Spins = {[],1,2,[]};
for s = 1:numel(Spins)
  Opt = struct('Output','chi','Spins',Spins{s});
  if s==numel(Spins)  % powder
    Exp = rmfield(Exp,{'MolFrame','SampleFrame'});
    Opt.GridSize = 5;
  end
  chi = curry(Sys,Exp,Opt);
  Opt.Output = 'mu';
  Exp_ = Exp;
  mu = zeros([size(chi) 5]);
  for k = 1:5
    Exp_.Field = Exp.Field + (k-3)*h;
    mu(:,:,k) = curry(Sys,Exp_,Opt);
  end
  dmudB = sum(mu.*reshape(d1,1,1,5),3)/(h*1e-3);
  ok(end+1) = areequal(chi,mu0*dmudB,1e-6,'rel'); %#ok<AGROW>
end
