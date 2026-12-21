% Orientation-selective 19F Mims ENDOR at 263 GHz (saffron)
%==========================================================================
% Mims ENDOR of a nitroxide-like radical (S=1/2, rhombic g) with two 19F
% nuclei at a distance of about 8 Angstrom, at 263 GHz (9.4 T). At this
% field, the g anisotropy spreads the EPR spectrum over about 30 mT, and
% finite microwave pulses excite only the molecules whose orientation
% puts them in resonance at the chosen field. The ENDOR spectrum then
% changes with the field: at the low-field edge (g_x), the static field is
% perpendicular to the dipolar axis z, at the high-field edge (g_z) along it.
%
% Besides the dipolar hyperfine couplings, the 19F nuclei have a chemical
% shift anisotropy (Sys.sigma), which shifts the lines noticeably at this
% field, and a small coupling to each other (Sys.nn). Since the NMR
% transitions of the two fluorines lie close together and share levels,
% saffron computes the RF pulse for all nuclear levels together.
%
% Reference: A. Kehl, M. Bennati, J. Magn. Reson. 392 (2026) 108180,
% doi:10.1016/j.jmr.2026.108180

clear, clc

% Spin system: S=1/2 with two 19F
Sys.g = [2.0084 2.0060 2.0022];
Sys.Nucs = '19F,19F';
Sys.A = [-0.145 -0.145 0.29; -0.12 -0.12 0.24];  % dipolar couplings, MHz
sigma = [-60 -40 100]*1e-6;  % shielding anisotropy (traceless)
Sys.sigma = 1 - [sigma; sigma];  % shielding factors
Sys.nn = 0.01;            % 19F-19F coupling, MHz
Sys.lwAnisoG = 30;        % inhomogeneous EPR line width, MHz
Sys.lwEndor = 0.01;       % ENDOR line width, MHz

% Experiment: Mims ENDOR with selective microwave pulses
p90.Flip = pi/2;
p90.tp = 0.032;      % µs
RF.Channel = 'rf';
RF.tp = 40;          % µs
RF.Flip = pi;
tau = 0.3;           % µs
Exp.mwFreq = 263;    % GHz
Exp.Sequence = {p90 tau p90 0.5 RF 0.5 p90 tau};
Exp.Pathways = '+00-';  % stimulated echo
Exp.DetPhase = -pi/2;   % stimulated echo along the real axis
Exp.nPoints = 121;

Opt.GridSize = 31;

% Fields at the g_x and g_z edges of the EPR spectrum
B = planck*Exp.mwFreq*1e9/bmagn./Sys.g([1 3])*1e3;  % mT

% The 19F Larmor frequency differs by about 1 MHz between the two fields,
% so the RF range is centered at each field separately.
nuF = larmorfrq('19F',B);  % MHz
Exp.Dim1 = {'rfFreq',0.005};

endor = cell(1,2);
for k = 1:2
  Exp.Field = B(k);
  Exp.rfFreq = nuF(k) - 0.3;  % MHz
  [rf,y] = saffron(Sys,Exp,Opt);
  endor{k} = real(y(1)-y);  % change of the echo by the RF pulse
  endor{k} = endor{k}/max(abs(endor{k}));
end
dnu = rf - nuF(end);  % RF offset from the Larmor frequency

plot(dnu,endor{1},dnu,endor{2});
axis tight
grid on
xlabel('RF frequency - \nu(^{19}F) (MHz)');
ylabel('ENDOR effect (normalized)');
legend('g_x edge','g_z edge');
title('19F Mims ENDOR at 263 GHz');
