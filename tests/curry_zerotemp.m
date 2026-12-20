function ok = test(opt) %#ok<FNDEF>

% Magnetic moment and susceptibility at zero temperature

Exp.Field = [0 1 1000];  % mT
Exp.Temperature = [1e-7 0];  % K, zero not first
Opt.Output = 'muBM chimol chimolT';

% S=1/2: degenerate ground level at zero field
Sys1.S = 1/2;
Sys1.g = 2;
[mu1,chi1,chiT1] = curry(Sys1,Exp,Opt);

% Zero moment at zero field (equally populated ground doublet), saturated
% moment g*S = 1 Bohr magneton at high field
ok(1) = areequal(mu1(1,2),0,1e-12,'abs');
ok(2) = areequal(mu1(3,2),1,1e-9,'rel');
ok(3) = areequal(mu1(2:3,2),mu1(2:3,1),1e-9,'rel');

% Infinite susceptibility at zero field, zero at nonzero field; chi*T at zero
% field is the Curie constant at all temperatures
ok(4) = chi1(1,2)==Inf;
ok(5) = all(chi1(2:3,2)==0);
ok(6) = areequal(chiT1(1,:),chiT1(1,[1 1]),1e-12,'rel');

% S=1 with D>0: non-degenerate ground level, finite susceptibility
Sys2.S = 1;
Sys2.g = [2 2.1];
Sys2.D = 30e3;  % MHz
[mu2,chi2] = curry(Sys2,Exp,Opt);
ok(7) = areequal(mu2(:,2),mu2(:,1),1e-9,'rel');
ok(8) = areequal(chi2(:,2),chi2(:,1),1e-9,'rel');

% S=1 with D<0 at zero field: degenerate ground level ms=+-1 with infinite
% susceptibility along z, but finite (Van Vleck) susceptibility perpendicular
% to z, where the ground level has no magnetic moment
Sys3.S = 1;
Sys3.g = 2;
Sys3.D = -150e3;  % MHz
Exp3.Field = 0;
Exp3.Temperature = [1e-3 0];
Exp3.MolFrame = [0 0 0];
Exp3.SampleFrame = [0 pi/2 0];
chix = curry(Sys3,Exp3,struct('Output','chi'));
chixVV = mu0*(Sys3.g*bmagn)^2/(abs(Sys3.D)*1e6*planck);
ok(9) = areequal(chix,chixVV*[1 1],1e-9,'rel');
Exp3.SampleFrame = [0 0 0];
chiz = curry(Sys3,Exp3,struct('Output','chi'));
ok(10) = chiz(2)==Inf;

if opt.Display
  disp([mu1 chi1 chiT1]);
  disp([mu2 chi2]);
  disp([chix chiz]);
end
