function ok = test() %#ok<FNDEF>

% For a crystal, the spectra of the individual transitions have the correct
% intensities and add up to the full spectrum

Sys.Nucs = '1H';
Sys.A = [2 2 5];  % MHz
Sys.lwEndor = 0.1;  % MHz

Exp.Field = 350;  % mT
Exp.rfFreq = [10 20];  % MHz
Exp.MolFrame = [0 0 0];
Exp.SampleFrame = [0 pi/6 0];

Opt.Method = 'matrix';
spec = salt(Sys,Exp,Opt);

Opt.Transitions = [1 2];
spec12 = salt(Sys,Exp,Opt);
Opt.Transitions = [3 4];
spec34 = salt(Sys,Exp,Opt);

ok = areequal(spec12+spec34,spec,1e-10,'rel');

end
