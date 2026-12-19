function ok = test() %#ok<FNDEF>

% Compare magnetic moments and susceptibilities with closed-form expressions

tol = 1e-10;
Exp.MolFrame = [0 0 0];  % crystal, field along molecular z axis
Exp.SampleFrame = [0 0 0];

% S=1/2 with isotropic g (Brillouin function), including negative fields
Sys = struct('S',1/2,'g',2.0023);
Exp.Field = [-7000 -100 0 1 300 7000];  % mT
Exp.Temperature = [0.3 1 4.2 77 300];  % K
[mu,chi] = curry(Sys,Exp,struct('Output','mu chi'));
B = Exp.Field(:)/1e3;  % T
T = Exp.Temperature;
m0 = Sys.g*bmagn/2;
x = m0*B./(boltzm*T);
ok(1) = areequal(mu,m0*tanh(x),tol,'rel');
ok(2) = areequal(chi,mu0*m0^2./(boltzm*T).*sech(x).^2,tol,'rel');

% S=1 with D>0 at zero field, parallel and perpendicular susceptibilities
% (Kahn, Molecular Magnetism, VCH 1993, chapter 2), including T = 0
Sys = struct('S',1,'g',2,'D',5*30e3);
Exp.Field = 0;
Exp.Temperature = [0 0.5 2 10 50 300];
T = Exp.Temperature;
D = Sys.D*1e6*planck;  % MHz -> J
y = exp(-D./(boltzm*T));
chipar = mu0*2*(Sys.g*bmagn)^2./(boltzm*T).*y./(1+2*y);
chipar(T==0) = 0;
chiperp = mu0*2*(Sys.g*bmagn)^2/D*(1-y)./(1+2*y);
Opt.Output = 'chi';
chiz = curry(Sys,Exp,Opt);
Exp.SampleFrame = [0 pi/2 0];
chix = curry(Sys,Exp,Opt);
ok(3) = areequal(chiz,chipar,tol,'rel');
ok(4) = areequal(chix,chiperp,tol,'rel');

% Exchange-coupled dimer of two S=1/2 at zero field, H = -2J S1.S2, including
% T = 0 (Bleaney-Bowers equation, Proc. R. Soc. Lond. A 214, 451 (1952),
% https://doi.org/10.1098/rspa.1952.0181)
J = -4*30e3;  % MHz
Sys = struct('S',[1/2 1/2],'g',[2 2],'ee',-2*J);
Exp.SampleFrame = [0 0 0];
Exp.Temperature = [0 1 5 20 100 300];
T = Exp.Temperature;
J = J*1e6*planck;  % MHz -> J
chiBB = mu0*2*(2*bmagn)^2./(boltzm*T)./(3+exp(-2*J./(boltzm*T)));
chiBB(T==0) = 0;
chi = curry(Sys,Exp,Opt);
ok(5) = areequal(chi,chiBB,tol,'rel');

% Two uncoupled S=1/2 with nearly identical g values: levels much closer than kT
Sys = struct('S',[1/2 1/2],'g',[2 2*(1+1e-8)],'ee',0);
Exp.Field = 1000;  % mT
Exp.Temperature = [1 300 1e4];  % K
B = Exp.Field/1e3;  % T
T = Exp.Temperature;
chi = curry(Sys,Exp,Opt);
chiref = 0;
for g = Sys.g
  m0 = g*bmagn/2;
  chiref = chiref + mu0*m0^2./(boltzm*T).*sech(m0*B./(boltzm*T)).^2;
end
ok(6) = areequal(chi,chiref,tol,'rel');
