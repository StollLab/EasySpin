function ok = test() %#ok<FNDEF>

% Relaxation in the subspace engine applies to any sequence: T2 during
% intervals with electron coherence, T1 during intervals with populations.
% The two-pulse echo decays as exp(-2*tau/T2), as in the full-space engine
% (T2 acts on electron coherences).

% two-pulse echo, single orientation, no modulation (isotropic A, high field)
S.Nucs = '1H';
S.A = 0;
S.T2 = 0.5;  % µs
p90.Flip = pi/2;
p180.Flip = pi;
E.Field = 350;  % mT
E.mwFreq = 9.8;  % GHz
E.MolFrame = [0 0 0];
E.CrystalSymmetry = 1;
tau = 0.1 + (0:7)*0.05;  % µs
E.Sequence = {p90 tau p180 tau};
E.Pathways = '+-';
[x,yP] = saffron(S,E,struct('Method','subspace'));
[~,yT] = saffron(S,E,struct('Method','fullspace'));
ok(1) = areequal(real(yP),0.5*exp(-2*x/S.T2),1e-6,'rel');
ok(2) = areequal(real(yT),real(yP),1e-3,'rel');
