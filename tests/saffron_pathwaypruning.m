function ok = test() %#ok<FNDEF>

% Subspace engine: pathways whose signal the inhomogeneous EPR line
% (Sys.lwAnisoG) has dephased at all points are pruned before the calculation
% - two-pulse echo: all pathways give the same signal as the echo pathway
%   alone, with the same number of offsets, both binned and stepped
% - a pathway that is dephased at some points only is kept
% - no pathway is pruned if the line has zero width for some orientations
% - only dephased pathways: zero signal from a single offset, also for ENDOR
% - separate pathways: a pruned pathway has zero signal

Sys.Nucs = '1H';
Sys.A = [2 6];  % MHz
Sys.lwAnisoG = 60;  % MHz
p90 = struct('Flip',pi/2,'tp',0.016);  % µs
p180 = struct('Flip',pi,'tp',0.032);  % µs
tau = 0.3;  % µs
Exp.Field = 340;  % mT
Exp.mwFreq = Exp.Field*gfree*bmagn/planck/1e12;  % on resonance, GHz
Exp.Sequence = {p90 tau p180 tau};
Exp.Dim1 = {'d1,d2' 0.016};
Exp.nPoints = 16;
Opt.Method = 'subspace';
Opt.GridSize = 7;

% two-pulse echo, binned and stepped
for binning = [true false]
  Opt.Binning = binning;
  [yEcho,infoEcho] = simulate(Sys,Exp,Opt,'+-');
  [yAll,infoAll] = simulate(Sys,Exp,Opt,'all');
  ok(1,1+binning) = areequal(yAll,yEcho,1e-10,'rel') && infoAll.nOffsets==infoEcho.nOffsets; %#ok<AGROW>
end
Opt.Binning = false;

% free induction decay from a short to a long time after the pulse
ExpF = rmfield(Exp,{'Sequence','Dim1'});
ExpF.Sequence = {p90 0};
ExpF.Dim1 = {'d1' 0.01};
yF = simulate(Sys,ExpF,Opt,'-');
OptTight = Opt;
OptTight.OffsetTolerance = 1e-10;
yTight = simulate(Sys,ExpF,OptTight,'-');
ok(3) = max(abs(yF))>1e-3 && areequal(yF,yTight,1e-5,'rel');

% zero line width for orientations perpendicular to zM: all three pathways
% contribute (the runs use different offsets, so they agree to about
% Opt.OffsetTolerance only)
SysZ = Sys;
SysZ.lwAnisoG = [0 0 60];  % MHz
ExpZ = Exp;
ExpZ.nPoints = 4;
[yAll,infoAll] = simulate(SysZ,ExpZ,Opt,'all');
[yEcho,infoEcho] = simulate(SysZ,ExpZ,Opt,'+-');
yOther = simulate(SysZ,ExpZ,Opt,'0-') + simulate(SysZ,ExpZ,Opt,'--');
ok(4) = areequal(yAll,yEcho+yOther,1e-5,'rel') && ...
  ~areequal(yAll,yEcho,1e-4,'rel') && infoAll.nOffsets>infoEcho.nOffsets;

% only dephased pathways
[y,info] = simulate(Sys,Exp,Opt,'--');
ok(5) = all(y==0) && numel(y)==Exp.nPoints && info.nOffsets==1;
rf = struct('Channel','rf','tp',5,'Flip',pi);
ExpE = rmfield(Exp,{'Sequence','Dim1'});
ExpE.rfFreq = 14;  % MHz
ExpE.Sequence = {p90 tau p90 0 rf 0 p90 tau};
ExpE.Dim1 = {'rfFreq' 0.1};
[y,info] = simulate(Sys,ExpE,Opt,'-00-');
ok(6) = all(y==0) && numel(y)==Exp.nPoints && info.nOffsets==1;

% separate pathways of a transient
ExpT = rmfield(Exp,{'Dim1','nPoints'});
ExpT.DetWindow = [-0.05 0.05];  % µs
OptS = Opt;
OptS.separate = 'pathways';
[yS,infoS] = simulate(Sys,ExpT,OptS,'all');
yEcho = simulate(Sys,ExpT,Opt,'+-');
isEcho = strcmp(cellstr(infoS.Pathways),'+-');
ok(7) = nnz(isEcho)==1 && size(yS,1)==3 && ...
  areequal(yS(isEcho,:),yEcho(:).',1e-10,'rel') && all(yS(~isEcho,:)==0,'all');

end

function [y,info] = simulate(Sys,Exp,Opt,pathways)
Exp.Pathways = pathways;
[~,y,info] = saffron(Sys,Exp,Opt);
end
