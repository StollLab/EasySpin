function ok = test()  %#ok<FNDEF>

% Transient detection (Exp.DetWindow = [start end]) in the subspace engine:
% the same signals and time axes as the full-space engine
% - ideal and rectangular pulses, windows from before to after the end of
%   the sequence, default time step
% - several pathways, two nuclei with quadrupole coupling, powder
% - relaxation, also only during some delays, and detection frame
% - with incremented delays (binned and stepped), and with a dimension that
%   changes a pulse
% - single-point detection gives the points of the transient
% - by default, the exact transient for a few points of a delay
% - with an inhomogeneous line (Sys.lwAnisoG): average of transients of the
%   full-space engine over resonance offsets; exact decay for ideal pulses

Sys.g = 2.005;
Sys.Nucs = '1H';
Sys.A = [2 6];  % MHz

Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz, spins 2.5 MHz off resonance
Exp.MolFrame = [0.3 0.6 0.2];
Exp.CrystalSymmetry = 1;
Exp.DetTimeStep = 0.01;  % µs

p90 = struct('Flip',pi/2);
p180 = struct('Flip',pi);
p90f = struct('Flip',pi/2,'tp',0.01);  % µs
p180f = struct('Flip',pi,'tp',0.02);  % µs

sub = struct('Method','subspace');
direct = struct('Method','subspace','Binning',false);
binned = struct('Method','subspace','Binning',true,'Expand',9);  % fine bins, since there are few points
full = struct('Method','fullspace','SimFreq',9.7);
tol = 1e-3;
ok = false(1,0);

% Two-pulse sequences: ideal pulses, window around the end of the last delay
E = Exp;
E.Sequence = {p90 0.2 p180 0.2};
E.DetWindow = [-0.1 0.153];  % not a multiple of the time step
[t,y,info] = saffron(Sys,E);
[tFull,yFull] = saffron(Sys,E,full);
ok(end+1) = strcmp(info.Method,'subspace') && isrow(y) && ...
  areequal(t,tFull,1e-12,'abs') && areequal(y,yFull,tol,'rel');

% Rectangular pulses, final pulse, three pulses with all pathways, direct
% and binned
E = Exp;
E.Sequence = {p90f 0.12 p90f 0.1 p90f};
E.DetWindow = [0.02 0.4];
yFull = saffron(Sys,E,full);
ok(end+1) = areequal(saffron(Sys,E,direct),yFull,tol,'rel');
ok(end+1) = areequal(saffron(Sys,E,binned),yFull,1e-2,'rel');

% The points of the transient are those of single-point detection
[t,y] = saffron(Sys,E,direct);
E.DetWindow = t(7);
ok(end+1) = areequal(saffron(Sys,E,sub),y(7),1e-10,'rel');

% Default time step: the same time axis with both engines
E = rmfield(E,'DetTimeStep');
E.DetWindow = [0 0.02];
t = saffron_axis(Sys,E,sub);
tFull = saffron_axis(Sys,E,struct('Method','fullspace'));
ok(end+1) = areequal(t,tFull,1e-12,'abs');

% Powder, anisotropic g, two nuclei with a quadrupole coupling
SysQ.g = [2.004 2.005 2.007];
SysQ.Nucs = '1H,14N';
SysQ.A = [2 6 3; 1 1 2];  % MHz
SysQ.Q = [0 0 0; -0.4 -0.6 1];  % MHz
E = rmfield(Exp,{'MolFrame','CrystalSymmetry'});
E.Sequence = {p90f 0.1 p180f 0.1};
E.DetWindow = [-0.05 0.1];
grid = {'GridSize',7};
yFull = saffron(SysQ,E,struct('Method','fullspace',grid{:}));
ySub = saffron(SysQ,E,struct('Method','subspace','Binning',false,grid{:}));
ok(end+1) = areequal(ySub,yFull,5e-3,'rel');

% Relaxation, with all delays and without the last one, and detection frame
SysR = Sys;
SysR.T1 = 1;  % µs
SysR.T2 = 0.3;  % µs
E = Exp;
E.Sequence = {p90 0.2 p180 0.1};
E.DetWindow = [0 0.2];
E.DetFreq = Exp.mwFreq + 0.004;  % GHz
for relaxation = {true,[1 1 1 0]}
  yFull = saffron(SysR,E,setfield(full,'Relaxation',relaxation{1})); %#ok<SFLD>
  ySub = saffron(SysR,E,setfield(direct,'Relaxation',relaxation{1})); %#ok<SFLD>
  yBin = saffron(SysR,E,setfield(binned,'Relaxation',relaxation{1})); %#ok<SFLD>
  ok(end+1) = areequal(ySub,yFull,tol,'rel') && areequal(yBin,yFull,1e-2,'rel'); %#ok<AGROW>
end

% Incremented delay, with each choice of binned dimensions
E = Exp;
E.Sequence = {p90f 0.1 p180f 0.1};
E.Dim1 = {'d1,d2' 0.03};  % µs
E.nPoints = 5;
E.DetWindow = [-0.05 0.05];
[xFull,yFull] = saffron(Sys,E,full);
for binning = {[false false],[true false],[false true],[true true]}
  [x,y,info] = saffron(Sys,E,setfield(binned,'Binning',binning{1})); %#ok<SFLD>
  ok(end+1) = isequal(info.binnedDims,find(binning{1})) && ...
    areequal(x{1},xFull{1},1e-12,'abs') && areequal(x{2},xFull{2},1e-12,'abs') && ...
    areequal(y,yFull,2e-2,'rel'); %#ok<AGROW>
end

% Exact by default (Opt.Binning = 'auto'), also with many time points
E.DetTimeStep = 0.001;  % µs
yFull = saffron(Sys,E,full);
[~,y,info] = saffron(Sys,E,sub);
ok(end+1) = isempty(info.binnedDims) && areequal(y,yFull,tol,'rel');

% Pulse parameter as the indirect dimension (point by point), default time
% step. The pulse frequency must not change the time axis.
E = Exp;
E.Sequence = {p90f 0.1 p180f 0.1};
E.Dim1 = {'p2.Frequency' 10};  % MHz
E.nPoints = 3;
E.DetWindow = [-0.05 0.05];
yFull = saffron(Sys,E,full);
ok(end+1) = areequal(saffron(Sys,E,sub),yFull,tol,'rel');
E = rmfield(E,'DetTimeStep');
E.DetWindow = [-0.005 0.005];
[x,y] = saffron(Sys,E,sub);
ok(end+1) = isequal(size(y),[3 numel(x{2})]);

% Inhomogeneous line, rectangular pulses: average over the line, from
% transients of the full-space engine with shifted g values
lw = 20;  % MHz
SysL = Sys;
SysL.lwAnisoG = lw;
E = Exp;
E.Sequence = {p90f 0.1 p180f 0.1};
E.DetWindow = [-0.1 0.05];
[~,ySub,info] = saffron(SysL,E,direct);
nu0 = Sys.g*bmagn*E.Field/1e3/planck/1e6;  % MHz
offsets = linspace(-1.5,1.5,61)*lw;  % MHz
weights = exp(-4*log(2)*(offsets/lw).^2);
yAvg = 0;
for k = 1:numel(offsets)
  S = Sys;
  S.g = Sys.g*(1+offsets(k)/nu0);
  yAvg = yAvg + weights(k)/sum(weights)*saffron(S,E,full);
end
ok(end+1) = info.nOffsets>1 && areequal(ySub,yAvg,tol,'rel');
ok(end+1) = areequal(saffron(SysL,E,binned),ySub,1e-2,'rel');

% Inhomogeneous line, ideal pulse: Gaussian decay of the FID
SysG.g = 2.005;
SysG.lwAnisoG = lw;
E = Exp;
E.Sequence = {p90};
E.DetWindow = [0 0.1];
[t,y] = saffron(SysG,E,direct);
ok(end+1) = areequal(abs(y),abs(y(1))*exp(-(pi*lw*t).^2/(4*log(2))),1e-10,'rel');

end

function t = saffron_axis(Sys,Exp,Opt)
[t,~] = saffron(Sys,Exp,Opt);
end
