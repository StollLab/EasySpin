function ok = test(opt) %#ok<FNDEF>

% Spectra of partially ordered samples with automatically determined grid must be equal to
% the ones from a full-sphere grid, for an ordering function without any symmetry

Exp.mwFreq = 9.5;  % GHz
Exp.Harmonic = 0;
Exp.nPoints = 500;
Exp.SampleFrame = [0.2 0.8 0.5];
Exp.Ordering = @(alpha,beta,gamma) exp(2*cos(beta)+sin(beta).*cos(gamma-0.3)+0.5*sin(beta).*sin(alpha));

Opt.GridSize = [19 3];
OptC1 = Opt;
OptC1.GridSymmetry = 'C1';
OptC1.GridFrame = [0 0 0];

% Thermal equilibrium: rhombic and axial g tensor, with tilted frame
Sys{1} = struct('S',1/2,'g',[2 2.05 2.2],'gFrame',[0.3 0.5 0.1]);
Field{1} = [300 350];  % mT
Sys{2} = struct('S',1/2,'g',[2 2 2.2],'gFrame',[0.4 0.7 0]);
Field{2} = [300 350];

% Non-equilibrium states that are not invariant under time reversal: polarization along a
% general direction, and along the axis of an axial system
Sys{3} = struct('S',1,'g',2,'D',[900 100],'DFrame',[0.3 0.5 0.1]);
Sys{3}.initState = {eye(3)+0.5*sop(1,'x')+0.4*sop(1,'z')^2,'uncoupled'};
Field{3} = [290 390];
Sys{4} = struct('S',1,'g',2,'D',900);
Sys{4}.initState = {eye(3)+0.5*sop(1,'z')+0.4*sop(1,'z')^2,'uncoupled'};
Field{4} = [290 390];

for s = numel(Sys):-1:1
  Sys{s}.lw = 2;  % mT
  Exp.Field = Field{s};
  [B,spc] = pepper(Sys{s},Exp,Opt);
  spcC1 = pepper(Sys{s},Exp,OptC1);
  ok(s) = areequal(spc,spcC1,0.015,'rel');

  if opt.Display
    subplot(2,2,s);
    plot(B,spcC1,B,spc,'--');
    xlabel('magnetic field (mT)');
    title(sprintf('deviation %0.4f',max(abs(spc-spcC1))/max(abs(spcC1))));
    legend('C1','automatic');
  end
end

% At thermal equilibrium, opposite orientations have the same spectrum. Only the sum of
% their populations matters.
Exp.Field = Field{1};
Exp.Ordering = @(beta) exp(2*cos(beta));
spc1 = pepper(Sys{1},Exp,Opt);
Exp.Ordering = @(beta) cosh(2*cos(beta));
spc2 = pepper(Sys{1},Exp,Opt);
ok(end+1) = areequal(spc1,spc2,1e-3,'rel');

end
