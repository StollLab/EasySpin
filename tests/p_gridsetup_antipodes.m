function ok = test() %#ok<FNDEF>

% For a non-equilibrium state that is not invariant under time reversal, the grid must
% include the opposite direction of each direction

Sys = struct('S',1,'g',2,'D',[900 100],'DFrame',[0.4 0.7 0.2]);
Sys.initState = {eye(3)+0.5*sop(1,'x'),'uncoupled'};

Opt0.disorderedSample = true;
Opt0.partiallyOrderedSample = false;
Opt0.GridSymmetry = '';
Opt0.GridFrame = [];
Opt0.GridSize = [7 1];

[Exp,Opt,nOrientations] = runprivate('p_gridsetup',Sys,struct,Opt0);
n = nOrientations/2;
vecs = ang2vec(Exp.phi,Exp.theta);
ok(1) = Opt.antipodes;
ok(2) = areequal(vecs(:,n+1:end),-vecs(:,1:n),1e-10,'abs');
ok(3) = areequal(Exp.MolFrame(:,2:3),-[Exp.theta; Exp.phi].',1e-10,'abs');
ok(4) = areequal(sum(Exp.OriWeights),4*pi,1e-10,'rel');
ok(5) = areequal(Exp.OriWeights(1:n),Exp.OriWeights(n+1:end),1e-10,'rel');
ok(6) = Opt.GridParams(1)==n;

% Time-even state
SysEven = Sys;
SysEven.initState = {[0.2 0.3 0.5],'xyz'};
[~,Opt,nOrientations] = runprivate('p_gridsetup',SysEven,struct,Opt0);
ok(7) = ~Opt.antipodes && nOrientations==Opt.GridParams(1);

% Populations of zero-field eigenstates are time-even. Coherences depend on the arbitrary
% phases of the eigenstates, so that no symmetry can be used.
SysZF = Sys;
SysZF.initState = {diag([0.2 0.3 0.5]),'zerofield'};
[~,Opt] = runprivate('p_gridsetup',SysZF,struct,Opt0);
ok(8) = ~Opt.antipodes && strcmp(Opt.GridSymmetry,'D2h');
SysZF.initState = {diag([0.2 0.3 0.5])+[0 0.1i 0; -0.1i 0 0; 0 0 0],'zerofield'};
[~,Opt] = runprivate('p_gridsetup',SysZF,struct,Opt0);
ok(9) = Opt.antipodes && strcmp(Opt.GridSymmetry,'Ci');

% A user-specified grid is used as given
OptUser = Opt0;
OptUser.GridSymmetry = 'D2h';
OptUser.GridFrame = [0 0 0];
[~,Opt,nOrientations] = runprivate('p_gridsetup',Sys,struct,OptUser);
ok(10) = ~Opt.antipodes && nOrientations==Opt.GridParams(1);

% Crystal
OptCrystal = Opt0;
OptCrystal.disorderedSample = false;
[~,Opt] = runprivate('p_gridsetup',Sys,struct('SampleFrame',[0 0 0]),OptCrystal);
ok(11) = ~Opt.antipodes;
