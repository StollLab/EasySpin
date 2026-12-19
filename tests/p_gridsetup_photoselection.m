function ok = test() %#ok<FNDEF>

% The transition dipole moment affects the grid symmetry only if there is photoselection

beam = struct('lightBeam','parallel');
ok(1) = strcmp(gridsymmetry('z',beam),'Dinfh');
ok(2) = strcmp(gridsymmetry('x',beam),'D2h');
ok(3) = strcmp(gridsymmetry([1 0 1],beam),'C2h');

% No light
ok(4) = strcmp(gridsymmetry('x',struct),'Dinfh');
ok(5) = strcmp(gridsymmetry('x',struct('lightBeam','')),'Dinfh');

end

function symmetry = gridsymmetry(tdm,Exp)
Sys = struct('S',1,'g',2,'D',900,'tdm',tdm);
Opt = struct('disorderedSample',true,'partiallyOrderedSample',false,'GridSize',5);
Opt.GridSymmetry = '';
Opt.GridFrame = [];
[~,Opt] = runprivate('p_gridsetup',Sys,Exp,Opt);
symmetry = Opt.GridSymmetry;
end
