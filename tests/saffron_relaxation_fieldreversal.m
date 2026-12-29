function ok = test() %#ok<FNDEF>

% Subspace engine: powder signals with relaxation during all or only some of
% the delays (Opt.Relaxation), for a nucleus with quadrupole interaction. A
% half-sphere grid (Ci) needs the field-reversed orientations and must give
% the same signal as the full sphere (C1).
% - HYSCORE with ideal pulses: the signal of the reversed orientations is the
%   conjugate transpose, if relaxation is the same along both dimensions
% - with relaxation during only one of the two incremented delays, this
%   does not hold, and the reversed orientations have to be computed

Sys.Nucs = '14N';
Sys.A = [1 1 2.5];  % MHz
Sys.AFrame = [0 0.4 0];
Sys.Q = [-0.3 -0.7 1.0];  % MHz
Sys.QFrame = [0.3 0.7 0.2];
Sys.T1 = 1.5;  % µs
Sys.T2 = 3;  % µs

p90.Flip = pi/2;
p180.Flip = pi;
Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.Sequence = {p90 0.12 p90 0.1 p180 0.1 p90 0.12};
Exp.Dim1 = {'d2' 0.1};  % µs
Exp.Dim2 = {'d3' 0.1};  % µs
Exp.nPoints = [6 6];
Exp.Pathways = '+00-';
Exp.DetPhase = pi/2;

Opt.Method = 'subspace';
Opt.GridSize = 7;
Opt.GridFrame = [0 0 0];

relaxation = {false, true, [0 0 0 1 0 1 0 0], [0 0 0 1 0 0 0 0], [0 1 0 0 0 1 0 1]};
handling = ["conjtranspose" "conjtranspose" "conjtranspose" "compute" "compute"];
for k = 1:numel(relaxation)
  Opt.Relaxation = relaxation{k};
  Opt.GridSymmetry = 'Ci';
  [~,yPartial,info] = saffron(Sys,Exp,Opt);
  Opt.GridSymmetry = 'C1';
  [~,yFull] = saffron(Sys,Exp,Opt);
  ok(1,k) = areequal(yPartial,yFull,1e-10,'rel'); %#ok<AGROW>
  ok(2,k) = info.reversedField==handling(k); %#ok<AGROW>
end
ok = ok(:).';

end
