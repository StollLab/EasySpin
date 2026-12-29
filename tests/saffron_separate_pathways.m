function ok = test()  %#ok<FNDEF>

% Opt.separate = 'pathways': transients of the individual coherence pathways
% - each row is the signal with Exp.Pathways set to that pathway, and the
%   rows add up to the total signal
% - finite and ideal pulses, inhomogeneous line, relaxation, detection
%   phase and frame, powder with field-reversed partners
% - indirect dimensions, also with pathways that vanish at some points
% - several components, a single pathway, no contributing pathway
% - errors where it is not supported

tol = 1e-10;
ok = false(1,0);

Sys.g = [2.004 2.005 2.007];
Sys.Nucs = '14N';
Sys.A = [1 1 2];  % MHz
Sys.Q = [-0.4 -0.6 1];  % MHz

Exp.Field = 350;  % mT
Exp.mwFreq = 9.82;  % GHz
Exp.DetWindow = [0.02 0.3];  % µs
Exp.DetTimeStep = 0.02;  % µs

Opt.GridSize = 7;

p90 = struct('Flip',pi/2);
p90f = struct('Flip',pi/2,'tp',0.01);  % µs
p120 = struct('Flip',2*pi/3);

% Finite pulses, relaxation, detection phase and frame
SysR = Sys;
SysR.T1 = 1;  % µs
SysR.T2 = 0.3;  % µs
E = Exp;
E.Sequence = {p90f 0.05 p90f 0.12 p90f};
E.DetPhase = 0.4;
E.DetFreq = Exp.mwFreq + 0.004;  % GHz
[ok(end+1),info] = compare(SysR,E,Opt,tol);
ok(end+1) = size(info.Pathways,1)==9;

% Ideal pulses, without and with inhomogeneous line. Two pathways of the
% second sequence have the same echo time.
E = Exp;
E.Sequence = {p90 0.1 p120 0.1};
ok(end+1) = compare(Sys,E,Opt,tol);
SysL = Sys;
SysL.lwAnisoG = 5;  % MHz
E.Sequence = {p90 0.1 p90 0.1 p90};
ok(end+1) = compare(SysL,E,Opt,tol);

% FID: a single pathway
E = Exp;
E.Sequence = {p90};
[ok(end+1),info] = compare(Sys,E,Opt,tol);
ok(end+1) = isequal(info.Pathways,'-');

% Two incremented delays
E = Exp;
E.Sequence = {p90 0.05 p120 0.1};
E.nPoints = [2 3];
E.Dim1 = {'d1' 0.02};  % µs
E.Dim2 = {'d2' 0.03};  % µs
ok(end+1) = compare(SysL,E,Opt,tol);

% Incremented delay and flip angle of an ideal pulse. All pathways except
% '--' vanish at the first point (no pulse), and '--' at the last one (pi).
E.Sequence = {p120 0.05 p120 0.1};
E.nPoints = [3 2];
E.Dim1 = {'p2.Flip' [-2*pi/3 -pi/6 pi/3]};
E.Dim2 = {'d1' 0.02};  % µs
[ok(end+1),info,y] = compare(SysL,E,Opt,tol);
ok(end+1) = isequal(info.Pathways,['+-';'--';'0-']) && ...
  areequal(info.EchoTimes(1),-0.05,1e-12,'abs') && all(isnan(info.EchoTimes(2:3)));
zeroAtPoint = squeeze(max(abs(y),[],[3 4]))<1e-10;  % pathways x flip angles
ok(end+1) = isequal(zeroAtPoint,logical([1 0 0; 0 0 1; 1 0 1]));

% Two components: pathway signals are summed over the components
Sys2 = struct('g',2.003,'weight',0.5);
E = Exp;
E.Sequence = {p90 0.1 p120 0.1};
ok(end+1) = compare({Sys,Sys2},E,Opt,tol);

% S = 1, transition-selective approximation
SysT = struct('S',1,'g',2,'D',[100 10]);  % MHz
pA = struct('Amplitude',20,'tp',0.01);  % MHz, µs
E.Sequence = {pA 0.1 pA 0.1};
OptT = Opt;
OptT.Method = 'subspace';
ok(end+1) = compare(SysT,E,OptT,tol);

% No contributing pathway: no rows
E = Exp;
E.Sequence = {struct('Flip',pi)};
Opt.separate = 'pathways';
[t,y,info] = saffron(Sys,E,Opt);
ok(end+1) = isequal(size(y),[0 numel(t)]) && isempty(info.Pathways);

% Not supported: single points, binning, full-space engine
E.Sequence = {p90 0.1 p90 0.1};
ok(end+1) = fails(Sys,setfield(E,'DetWindow',0),Opt,'transient detection'); %#ok<SFLD>
ok(end+1) = fails(Sys,E,setfield(Opt,'Binning',true),'binning'); %#ok<SFLD>
ok(end+1) = fails(Sys,E,setfield(Opt,'Method','fullspace'),'subspace engine'); %#ok<SFLD>

end

% Compare the separate signals with one simulation per pathway, and their
% sum with the total signal
function [ok,info,y] = compare(Sys,Exp,Opt,tol)
[~,yTotal] = saffron(Sys,Exp,Opt);
OptS = Opt;
OptS.separate = 'pathways';
[~,y,info] = saffron(Sys,Exp,OptS);
nPathways = size(info.Pathways,1);
if isrow(yTotal), sizeTotal = numel(yTotal); else, sizeTotal = size(yTotal); end
ok = isequal(size(y),[nPathways sizeTotal]) && ...
  areequal(reshape(sum(y,1),size(yTotal)),yTotal,tol,'rel');
scale = max(abs(y(:)));
for k = 1:nPathways
  Exp.Pathways = info.Pathways(k,:);
  [~,yk] = saffron(Sys,Exp,Opt);
  ok = ok && areequal(reshape(y(k,:),size(yTotal)),yk,tol*scale,'abs');
end
end

% Whether the simulation errors with a message that contains msg
function ok = fails(Sys,Exp,Opt,msg)
ok = false;
try
  saffron(Sys,Exp,Opt);
catch err
  ok = contains(err.message,msg);
end
end
