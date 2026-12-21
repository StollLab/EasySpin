% Mims ENDOR of a 2H with nuclear quadrupole interaction (saffron)
%==========================================================================
% Powder Mims ENDOR spectrum of an S=1/2 coupled to a deuteron (I=1). The
% nuclear quadrupole interaction splits each of the two hyperfine lines at
% nu_D -+ A/2 into a doublet, with a splitting that depends on the
% orientation and vanishes at some orientations. There, the two NMR
% transitions of an electron spin manifold, which share the level mI = 0,
% lie closer together than the RF pulse can tell apart, and saffron
% computes the RF pulse for all three nuclear levels together instead of
% for each transition on its own.
%
% Reference: A. Schweiger, G. Jeschke, Principles of Pulse Electron
% Paramagnetic Resonance, Oxford University Press, 2001.

clear, clc

% Spin system: S=1/2 with one 2H
Sys.Nucs = '2H';
Sys.A = [-0.3 -0.3 0.6];  % hyperfine coupling, MHz
Sys.Q = [0.2 0.1];        % e^2qQ/h (MHz) and asymmetry parameter
Sys.lwEndor = 0.02;       % ENDOR line width, MHz

% Experiment: Mims ENDOR with an RF pi pulse for a bare deuteron
p90.Flip = pi/2;
RF.Channel = 'rf';
RF.tp = 20;          % µs
RF.Flip = pi;
tau = 0.4;           % µs
Exp.Field = 350;     % mT
Exp.Sequence = {p90 tau p90 0.5 RF 0.5 p90 tau};
Exp.Pathways = '+00-';  % stimulated echo
Exp.DetPhase = -pi/2;   % stimulated echo along the real axis
Exp.rfFreq = 1.6;    % MHz
Exp.nPoints = 141;
Exp.Dim1 = {'rfFreq',0.01};

Opt.GridSize = 19;

% Simulate with and without the quadrupole interaction
[rf,yQ] = saffron(Sys,Exp,Opt);
Sys0 = rmfield(Sys,'Q');
[~,y0] = saffron(Sys0,Exp,Opt);

% ENDOR effect: change of the echo by the RF pulse
endorQ = real(yQ(1)-yQ);
endor0 = real(y0(1)-y0);

plot(rf,endorQ,rf,endor0);
axis tight
grid on
xlabel('RF frequency (MHz)');
ylabel('ENDOR effect');
legend('with quadrupole interaction','without','Location','north');
title('Mims ENDOR, 2H');
