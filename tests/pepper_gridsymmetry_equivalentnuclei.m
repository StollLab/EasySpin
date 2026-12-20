function ok = test(opt) %#ok<FNDEF>

% Equivalent nuclei increase the symmetry of the Hamiltonian, but the non-equilibrium state
% and the line widths can have lower symmetry. Compare the spectra obtained with the
% automatically determined grid to the ones from a full-sphere grid.

Sys = struct('S',1/2,'g',2,'Nucs','1H,1H','A',[10 20 60; 10 20 60]);
Sys.AFrame = [0 0.5 0; 0 -0.5 0];

% State that involves only one of the two nuclei (singlet with the electron)
spins = [1/2 1/2 1/2];
SI = sop(spins,'xxe') + sop(spins,'yye') + sop(spins,'zze');
Systems{1} = Sys;
Systems{1}.lwpp = 0.4;
Systems{1}.initState = {(eye(8)-4*full(SI))/8,'uncoupled'};

% Anisotropic line width that shares only one C2 axis (z) with the Hamiltonian
Systems{2} = Sys;
Systems{2}.AFrame = [0.3 0.5 0; 0.3 -0.5 0];
Systems{2}.lwAnisoG = [10 20 160];

Exp = struct('mwFreq',9.5,'Field',[336 342],'Harmonic',0);
Opt.GridSize = [13 4];
OptC1 = Opt;
OptC1.GridSymmetry = 'C1';
OptC1.GridFrame = [0 0 0];

for s = numel(Systems):-1:1
  [B,spc] = pepper(Systems{s},Exp,Opt);
  [B,spcC1] = pepper(Systems{s},Exp,OptC1);
  deviation = max(abs(spc-spcC1))/max(abs(spcC1));
  ok(s) = deviation<0.01;

  if opt.Display
    subplot(numel(Systems),1,s);
    plot(B,spcC1,B,spc,'--');
    title(sprintf('system %d: deviation %0.4f',s,deviation));
    fprintf('system %d: deviation %0.4f\n',s,deviation);
  end
end
