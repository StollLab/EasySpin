function ok = test(opt) %#ok<FNDEF>

% Powder spectra with automatically determined grid must be equal to the ones from a
% full-sphere grid, for random combinations of interactions, equivalent nuclei, line
% widths, strains, non-equilibrium states, and photoselection

rs = RandStream('mt19937ar','Seed',4);
nSystems = 20;

Exp0 = struct('mwFreq',9.5,'Harmonic',0,'nPoints',500);
Opt.GridSize = [13 3];
OptC1 = Opt;
OptC1.GridSymmetry = 'C1';
OptC1.GridFrame = [0 0 0];

for s = nSystems:-1:1
  [Sys,Exp] = randomsystem(rs,Exp0);
  [B,spc] = pepper(Sys,Exp,Opt);
  [B,spcC1] = pepper(Sys,Exp,OptC1);
  deviation = max(abs(spc-spcC1))/max(abs(spcC1));
  ok(s) = deviation<0.02;

  if opt.Display
    subplot(4,5,s);
    plot(B,spcC1,B,spc,'--');
    title(sprintf('%d: deviation %0.4f',s,deviation));
    fprintf('%2d: deviation %0.4f, fields: %s\n',s,deviation,strjoin(fieldnames(Sys),' '));
  end
end

end


function [Sys,Exp] = randomsystem(rs,Exp)

% Returns one of the elements of a cell array
choose = @(list)list{randi(rs,numel(list))};

% Frames: aligned (more likely), same y axis, or general
frames = {[0 0 0],[0 0 0],[0 0 0],[0 0.6 0],[0.4 0.7 1.1]};

isTriplet = rand(rs)<0.5;
Sys.g = choose({2,[2 2 2.01],[2 2.005 2.01]});
Sys.gFrame = choose(frames);
if isTriplet
  Sys.S = 1;
  Sys.D = choose({300,[300 60]});
  Sys.DFrame = choose(frames);
  Exp.Field = [315 365];
else
  Sys.S = 1/2;
  Exp.Field = [330 346];
  % Two nuclei, with tensors that are related by C2 rotations about x and z
  Sys.Nucs = '1H,1H';
  Sys.A = [10 20 60; 10 20 60];
  Sys.AFrame = [0 0.5 0; 0 -0.5 0];
end

% Line widths
Sys.lwAnisoG = choose({25,[20 30 50]});  % MHz
if rand(rs)<0.3
  Sys.StrainPars = {'g(1)'};
  Sys.StrainFWHM = 0.01;
end

% State of all spins. If there are nuclei, only the first one is correlated with the
% electron. The polarization along the last axis is not invariant under time reversal.
if isTriplet || rand(rs)<0.6
  spins = Sys.S;
  if isfield(Sys,'Nucs'), spins = [spins 1/2 1/2]; end
  axes = erot(choose(frames)).';
  for c = 3:-1:1
    Sn{c} = 0;
    In{c} = 0;
    for k = 1:3
      Sn{c} = Sn{c} + axes(k,c)*sop(spins,[1 k]);
      if numel(spins)>1
        In{c} = In{c} + axes(k,c)*sop(spins,[2 k]);  % first nucleus only
      end
    end
  end
  polarization = choose({0,0.1});
  rho = eye(prod(2*spins+1)) + 0.2*Sn{1}^2 + 0.5*Sn{2}^2 + polarization*Sn{3};
  if numel(spins)>1
    rho = rho + 0.4*(Sn{1}*In{1}+Sn{2}*In{2}+Sn{3}*In{3});
  end
  Sys.initState = {full(rho),'uncoupled'};
end

% Photoselection
if rand(rs)<0.4
  Sys.tdm = choose({'x','z',[1 0 1],[1 2 3]});
  Exp.lightBeam = choose({'perpendicular','parallel'});
  Exp.lightScatter = 0.2;
end

end
