function ok = test(opt) %#ok<FNDEF>

% ENDOR powder spectra with automatically determined grid must be equal to the ones from a
% full-sphere grid, if line widths or the non-equilibrium state lower the symmetry

% Anisotropic line width with lower symmetry than the Hamiltonian
Sys = struct('S',1/2,'g',2,'Nucs','1H','A',[2 2 8],'lwEndor',0.2);
Sys.lwAnisoG = [10 100 400];  % MHz
Exp = struct('mwFreq',9.5,'Field',342,'rfFreq',[8 22],'nPoints',400,'ExciteWidth',50);
cases{1,1} = Sys;
cases{1,2} = Exp;

% Triplet with rhombic state
Sys = struct('S',1,'g',2,'D',400,'Nucs','1H','A',[2 2 8],'lwEndor',0.2);
Sys.initState = {[0.2 0.7 0.1],'xyz'};
Exp = struct('mwFreq',9.5,'Field',335,'rfFreq',[2 26],'nPoints',400,'ExciteWidth',100);
cases{2,1} = Sys;
cases{2,2} = Exp;

% Triplet with states that are not invariant under time reversal. Intensities are not
% linear in the state, so both field directions are needed.
Sys.initState = {eye(3)/3 + 0.05*sop(1,'x')^2 + 0.2*sop(1,'z'),'uncoupled'};
cases{3,1} = Sys;
cases{3,2} = Exp;
Sys.initState = {eye(3)/3 + 0.05*sop(1,'x')^2 + 0.2*sop(1,'y') + 0.1*sop(1,'z'),'uncoupled'};
cases{4,1} = Sys;
cases{4,2} = Exp;

for c = size(cases,1):-1:1
  for preSelect = [0 1]
    Opt = struct('GridSize',[31 3],'OriPreSelect',preSelect);
    OptC1 = Opt;
    OptC1.GridSymmetry = 'C1';
    OptC1.GridFrame = [0 0 0];
    % evalc suppresses the warning about strong orientation selection, which is not relevant
    % here, since both grids have the same spacing
    evalc('[rf,spc] = salt(cases{c,:},Opt);');
    evalc('[rf,spcC1] = salt(cases{c,:},OptC1);');
    deviation = max(abs(spc-spcC1))/max(abs(spcC1));
    ok(c,preSelect+1) = deviation<0.02;

    if opt.Display
      subplot(size(cases,1),2,2*c-1+preSelect);
      plot(rf,spcC1,rf,spc,'--');
      title(sprintf('case %d, OriPreSelect %d: deviation %0.4f',c,preSelect,deviation));
      fprintf('case %d, OriPreSelect %d: deviation %0.4f\n',c,preSelect,deviation);
    end
  end
end
