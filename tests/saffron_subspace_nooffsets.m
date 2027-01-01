function ok = test() %#ok<FNDEF>

% Subspace engine with finite pulses: without inhomogeneous line, the
% signal is that of a single resonance offset of zero, the limit of a
% vanishingly narrow line (Sys.lwAnisoG)

Sys.Nucs = '1H';
Sys.A = [2 6];  % MHz

Exp.Field = 340;  % mT
p90 = struct('Flip',pi/2,'tp',0.004);
p180 = struct('Flip',pi,'tp',0.008);
tau = 0.15 + (0:3)*0.02;  % µs
Exp.Sequence = {p90 tau p180 tau};

[~,y0] = saffron(Sys,Exp);

Sys.lwAnisoG = 1e-9*[1 1 1];  % MHz
[~,yNarrow] = saffron(Sys,Exp);

ok = areequal(y0,yNarrow,1e-10,'rel');
