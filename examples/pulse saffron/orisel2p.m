% Orientation-selective two-pulse ESEEM (saffron)
%==========================================================================
% If the EPR spectrum is broader than the excitation bandwidth of the
% pulses, only some orientations contribute to the echo, and the ESEEM
% spectrum depends on the magnetic field. To include this, give an
% anisotropic g tensor (Sys.g), the microwave frequency (Exp.mwFreq) and
% the pulse lengths (tp).
%
% The example simulates two-pulse ESEEM spectra at a series of fields
% across the EPR spectrum in two ways:
% - with finite pulses (default), which is more accurate
% - with Opt.IdealPulses = true, which approximates the pulses as ideal,
%   with an excitation window of width 1/tp. This is much faster here,
%   since the EPR line is broad (Sys.lwAnisoG).
% The peak positions are very similar, but the relative intensities differ.
% The dashed line indicates the 1H Larmor frequency.

clear, clf, clc

% Spin system: axial g tensor, one proton
Sys.g = [2 2.2];  % gx = gy = 2, gz = 2.2
Sys.Nucs = '1H';
Sys.A = [1 6];  % MHz
Sys.lwAnisoG = [1 1 1]*20;  % EPR line width, MHz

% Two-pulse ESEEM with swept delay
p90.Flip = pi/2;  % rad
p90.tp = 0.016;  % µs, excitation window 1/tp = 62.5 MHz
p180.Flip = pi;  % rad
p180.tp = 0.016;  % µs
tau = 0.1 + (0:511)*0.015;  % µs

Exp.mwFreq = 9.5;  % GHz
Exp.Sequence = {p90 tau p180 tau};
Exp.Pathways = '+-';  % two-pulse echo

Opt.GridSize = 91;

% Fields from g = 2.2 (308.5 mT) to g = 2 (339.4 mT)
Fields = 309:3:339;  % mT
nu1H = larmorfrq('1H',Fields);  % 1H Larmor frequency at each field, MHz

idealPulses = [false true];
titles = {'finite pulses','ideal pulses with excitation window'};
for m = 1:2
  Opt.IdealPulses = idealPulses(m);

  spc = [];
  t = tic;
  for k = 1:numel(Fields)
    Exp.Field = Fields(k);
    [~,~,info] = saffron(Sys,Exp,Opt);
    spc(k,:) = abs(info.fd);
  end
  fprintf('%s: %.1f s\n',titles{m},toc(t));

  subplot(1,2,m);  % each spectrum is scaled to the same height
  stackplot(info.f,spc,{'maxabs',4},Fields,compose('%1.0f mT',Fields));
  hold on
  plot(nu1H,Fields,'k--');  % dashed line: 1H Larmor frequency
  hold off
  xlim([0 max(info.f)]);
  xlabel('\nu (MHz)');
  title(titles{m});
end
