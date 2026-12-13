function ok = test(opt) %#ok<FNDEF>

% Fast-motional regime: the rotational dynamics can be given in any of the
% fields tcorr, logtcorr, Diff and logDiff. Anisotropic diffusion is rejected.

Sys0.g = [2.0088 2.0061 2.0027];
Sys0.Nucs = '14N';
Sys0.A = [16 16 86];  % MHz
Sys0.lw = [0 0.05];  % mT
Exp.mwFreq = 9.5;  % GHz
Exp.Field = [335 342];  % mT

tcorr = 1e-9;  % s
Diff = 1/6/tcorr;  % s^-1
fields = {'tcorr','logtcorr','Diff','logDiff'};
values = {tcorr,log10(tcorr),Diff,log10(Diff)};
for k = 1:4
  Sys = Sys0;
  Sys.(fields{k}) = values{k};
  [B,spec(k,:)] = garlic(Sys,Exp);  %#ok
end
specIso = garlic(Sys0,Exp);

tol = 1e-8;
for k = 2:4
  ok(k-1) = areequal(spec(k,:),spec(1,:),tol,'rel');  %#ok
end

% The dynamics affects the spectrum
ok(4) = ~areequal(spec(1,:),specIso,1e-2,'rel');

% tcorr = 0 is the isotropic limit
Sys = Sys0;
Sys.tcorr = 0;
ok(5) = areequal(garlic(Sys,Exp),specIso,tol,'rel');

% Anisotropic diffusion
Sys = Sys0;
Sys.Diff = [1 3]*1e8;
try
  garlic(Sys,Exp);
  ok(6) = false;
catch err
  ok(6) = contains(err.message,'isotropic');
end

if opt.Display
  plot(B,spec,B,specIso);
  legend([fields {'isotropic limit'}]);
  xlabel('magnetic field (mT)');
end

end
