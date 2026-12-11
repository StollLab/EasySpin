function ok = test(opt) %#ok<FNDEF>

% Test photoselection. A spectrum with isotropic light excitation
% (experimentally not possible) should be equal to the weighted sum of 
% spectra with excitation with E-field perpendicular and parallel to B0.

Triplet.S = 1;
Triplet.D = [900 160];  % MHz
Triplet.lwpp = 1;  % mT
Triplet.initState = {[1 0 1],'zerofield'};
Triplet.tdm = 'y';  % transition dipole moment along yMol

Exp.mwFreq = 9.5;  % GHz
Exp.Field = [280 400];  % mT
Exp.Harmonic = 0;

Opt.GridSymmetry = 'D2h';
Opt.GridFrame = [0 0 0];

iso = 0.2;
Exp.lightScatter = iso;  % isotropic contribution

Exp.lightBeam = '';
[~,spc_iso] = pepper(Triplet,Exp,Opt);
Exp.lightBeam = 'perpendicular';
[~,spc_perp] = pepper(Triplet,Exp,Opt);
Exp.lightBeam = 'parallel';
[B,spc_para] = pepper(Triplet,Exp,Opt);

spc_sum = (spc_para+2*spc_perp) - 2*iso*spc_iso;

if opt.Display
  plot(B,spc_iso,B,spc_sum)
end

ok = areequal(spc_iso,spc_sum,1e-10,'rel');

end
