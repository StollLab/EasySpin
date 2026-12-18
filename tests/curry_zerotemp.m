function ok = test(opt) %#ok<FNDEF>

% Magnetic moment and susceptibility at zero temperature, for a degenerate
% (S=1/2 at zero field) and a non-degenerate (S=1 with D>0) ground level

Exp.Field = [0 1 1000];  % mT
Exp.Temperature = [1e-7 0];  % K, zero not first
Opt.Output = 'muBM chimol';

Sys1.S = 1/2;
Sys1.g = 2;
Sys2.S = 1;
Sys2.g = [2 2.1];
Sys2.D = 30e3;  % MHz

Methods = {'operator','partitionfunction'};
ok = false(1,0);
for m = 1:numel(Methods)
  Opt.Method = Methods{m};
  [mu1,chi1] = curry(Sys1,Exp,Opt);
  [mu2,chi2] = curry(Sys2,Exp,Opt);

  % S=1/2: zero moment at zero field (equally populated ground doublet),
  % saturated moment g*S = 1 Bohr magneton at high field
  ok(end+1) = areequal(mu1(1,2),0,1e-12,'abs');
  ok(end+1) = areequal(mu1(3,2),1,1e-9,'rel');

  % Zero-temperature values are the limit of very low temperatures
  ok(end+1) = areequal(mu1(:,2),mu1(:,1),1e-3,'rel');
  ok(end+1) = areequal(chi1(:,2),chi1(:,1),1e-3,'rel');
  ok(end+1) = areequal(mu2(:,2),mu2(:,1),1e-9,'rel');
  ok(end+1) = areequal(chi2(:,2),chi2(:,1),1e-9,'rel');

  if opt.Display
    fprintf('%s\n',Methods{m});
    disp([mu1 chi1]);
    disp([mu2 chi2]);
  end
end
