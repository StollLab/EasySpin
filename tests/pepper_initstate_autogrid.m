function ok = test(opt) %#ok<FNDEF>

% Powder spectra of systems with non-equilibrium state must be correct with the
% automatically determined grid, independent of the symmetries of the Hamiltonian and
% of the state. Compare to full-sphere grid.

tilt = [0.4 0.8 0.3];

% Spin-polarized triplets
Triplet = struct('S',1,'g',2,'D',300,'DFrame',tilt,'lw',1);
Systems{1} = Triplet;
Systems{1}.initState = {[0.3 0.6 0.1],'xyz'};
Systems{2} = Triplet;
Systems{2}.initState = {[0.2 0.4 0.4],'zerofield'};
Systems{3} = Triplet;
Systems{3}.initState = 'T0';

% g and D frames have the same z axis, but different x and y axes
Systems{4} = Triplet;
Systems{4}.g = [2 2 2.02];
Systems{4}.DFrame = [0.6 0 0];
Systems{4}.initState = {[0.3 0.6 0.1],'xyz'};

% Spin-correlated radical pairs
Pair = struct('S',[1/2 1/2],'g',[2.00;1.99],'ee',[1 1 -2]*100,'eeFrame',tilt,'lw',1);
Systems{5} = Pair;
Systems{5}.initState = 'singlet';

% Density matrix with symmetry axis not along any tensor axis
n = [1 0.5 0.3]/norm([1 0.5 0.3]);
S1n = n(1)*sop(Pair.S,'xe') + n(2)*sop(Pair.S,'ye') + n(3)*sop(Pair.S,'ze');
S2n = n(1)*sop(Pair.S,'ex') + n(2)*sop(Pair.S,'ey') + n(3)*sop(Pair.S,'ez');
Systems{6} = Pair;
Systems{6}.initState = eye(4)/4 - S1n*S2n;  % invariant under time reversal
Systems{7} = Pair;
Systems{7}.initState = eye(4)/4 - S1n*S2n + S1n/4;  % not invariant

% Isotropic Hamiltonian, state without rotational symmetry along x, y, or z
Systems{8} = struct('S',[1/2 1/2],'g',[2.00;1.99],'J',50,'lw',1);
Systems{8}.initState = Systems{6}.initState;

% Rhombic Hamiltonian, state shares only the C2 axis along z
Systems{9} = Systems{4};
Systems{9}.g = [2 2.01 2.02];

% Rhombic Hamiltonian, state shares no axis
Systems{10} = Systems{6};
Systems{10}.ee = [1 3 -4]*50;

% Tetragonal Hamiltonian, rhombic state
Systems{11} = struct('S',2,'g',2,'B2',[0 0 30 0 0],'B4',[2 0 0 0 0 0 0 0 0],'lw',1);
Systems{11}.initState = sop(2,'x')^2;

Exp = struct('mwFreq',9.5,'Field',[320 360],'Harmonic',0);
Opt.GridSize = [13 4];
OptC1 = Opt;
OptC1.GridSymmetry = 'C1';
OptC1.GridFrame = [0 0 0];

for s = numel(Systems):-1:1
  [B,spc] = pepper(Systems{s},Exp,Opt);
  [B,spcC1] = pepper(Systems{s},Exp,OptC1);
  ok(s) = areequal(spc,spcC1,0.02,'rel');

  if opt.Display
    subplot(numel(Systems),1,s);
    plot(B,spcC1,B,spc,'--');
    legend('full sphere','automatic grid');
    title(sprintf('system %d: max. rel. deviation %.4f',s,max(abs(spc-spcC1))/max(abs(spcC1))));
  end
end
