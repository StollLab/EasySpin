function ok = test() %#ok<FNDEF>

% Sys.initState: equivalent states given in different forms and bases give
% the same resonance fields and intensities

Exp.mwFreq = 9.5;
Exp.Field = [250 400];

% Population vector in the uncoupled basis vs diagonal density matrix,
% electron-only state vs full state
Sys = struct('S',1/2,'g',[2 2.1 2.2],'Nucs','1H','A',[10 20 30]);
pop = [0.7 0.3];
Sys.initState = {pop,'uncoupled'};
[B1,I1] = resfields(Sys,Exp);
Sys.initState = diag(kron(pop,[1 1]/2));
[B2,I2] = resfields(Sys,Exp);
ok(1) = areequal(B1,B2,1e-6,'abs') && areequal(I1,I2,1e-10,'rel');

% Eigenbasis vs uncoupled basis, with the field along zMol: the lowest
% level is mS = -1/2
Sys = struct('S',1/2,'g',2);
Sys.initState = {[0.8 0.2],'eigen'};
[B1,I1] = resfields(Sys,Exp);
Sys.initState = {[0.2 0.8],'uncoupled'};
[B2,I2] = resfields(Sys,Exp);
ok(2) = areequal(B1,B2,1e-6,'abs') && areequal(I1,I2,1e-10,'rel');

% Higher-order spin Hamiltonian: zero-field basis vs density matrix
% constructed from the zero-field eigenstates
Sys = struct('S',1,'Ham022',[100 0 300 0 50]);
Sys.Ham110 = -sqrt(3)*2*bmagn/(planck*1e9);  % g = 2
pop = [0.1 0.5 0.4];
Sys.initState = {pop,'zerofield'};
[B1,I1] = resfields(Sys,Exp);
[V,E] = eig(ham(Sys,zeros(1,3)));
[~,idx] = sort(real(diag(E)));
V = V(:,idx);
Sys.initState = V*diag(pop)*V';
[B2,I2] = resfields(Sys,Exp);
ok(3) = areequal(B1,B2,1e-6,'abs') && areequal(I1,I2,1e-8,'rel');
