function ok = test() %#ok<FNDEF>

% Subspace engine: number of resonance offsets in the average over the
% inhomogeneous EPR line (Sys.lwAnisoG) for transients, with finite pulses.
% Each pathway is computed only at the times when the line has not dephased
% it, so the number of offsets does not increase with the window length.
% - the number of offsets is the same for a short and a long window
% - the long transient agrees with single-point detection at each time, to
%   about Opt.OffsetTolerance
% - same with an anisotropic line, with zero width for some orientations,
%   and with an incremented delay
% - no signal and no false echoes after the line has dephased all pathways
% - the signals of separate pathways add up to the total signal

Sys.Nucs = '1H';
Sys.A = [2 6];  % MHz
Sys.lwAnisoG = 20;  % MHz
p90 = struct('Flip',pi/2,'tp',0.016);  % µs
p180 = struct('Flip',pi,'tp',0.032);  % µs
Exp.Field = 340;  % mT
Exp.mwFreq = Exp.Field*gfree*bmagn/planck/1e12;  % on resonance, GHz
Exp.Sequence = {p90 0.3 p180 0.3};
Exp.DetTimeStep = 0.01;  % µs
Opt.Method = 'subspace';
Opt.GridSize = 7;
tol = 5e-6;  % a few times the default Opt.OffsetTolerance, 1e-6

% number of offsets
Exp.DetWindow = [-0.1 1];  % µs
[~,~,infoShort] = saffron(Sys,Exp,Opt);
Exp.DetWindow = [-0.1 5];  % µs
[t,y,infoLong] = saffron(Sys,Exp,Opt);
ok(1) = infoLong.nOffsets==infoShort.nOffsets && infoLong.nOffsets>1;

% no signal after all pathways are dephased
ok(2) = max(abs(y))>0.1 && all(abs(y(t>0.5))<1e-6*max(abs(y)));

% comparison to single-point detection: around the echo, and across the
% times at which the pathways have dephased
ok(3) = agreesWithPoints(Sys,Exp,Opt,t,y,1:3:45,tol);

% anisotropic line, zero width perpendicular to zM: signal at all times
SysZ = Sys;
SysZ.lwAnisoG = [0 0 40];  % MHz
Exp.DetWindow = [-0.1 1];  % µs
[t,y] = saffron(SysZ,Exp,Opt);
ok(4) = agreesWithPoints(SysZ,Exp,Opt,t,y,1:9:numel(t),tol);

% incremented delay, which moves the echo through the window
ExpD = Exp;
ExpD.Dim1 = {'d1' 0.2};  % µs
ExpD.nPoints = 3;
[~,yD] = saffron(Sys,ExpD,Opt);
for k = 1:ExpD.nPoints
  ExpK = Exp;
  ExpK.Sequence{2} = Exp.Sequence{2} + (k-1)*0.2;
  [~,yK] = saffron(Sys,ExpK,Opt);
  ok(4+k) = max(abs(yK))>0.1 && areequal(yD(k,:),yK,tol,'rel'); %#ok<AGROW>
end

% separate pathways
[~,y] = saffron(Sys,Exp,Opt);
Opt.separate = 'pathways';
[~,yS] = saffron(Sys,Exp,Opt);
ok(8) = size(yS,1)==3 && areequal(sum(yS,1),y,tol,'rel');

end

% Compare the points idx of the transient y(t) to single-point detection,
% with a much smaller error of the offset average
function ok = agreesWithPoints(Sys,Exp,Opt,t,y,idx,tol)
Opt.OffsetTolerance = 1e-10;
yPoints = zeros(1,numel(idx));
for i = 1:numel(idx)
  Exp.DetWindow = t(idx(i));
  [~,yPoints(i)] = saffron(Sys,Exp,Opt);
end
ok = max(abs(yPoints-y(idx)))<=tol*max(abs(y));
end
