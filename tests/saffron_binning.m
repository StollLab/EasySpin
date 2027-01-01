function ok = test() %#ok<FNDEF>

% Opt.Binning: delay dimensions computed by binning the peaks in the
% frequency domain, or point by point with fixed delays (exact)
% - binned and point-by-point signals agree within the binning accuracy,
%   for 1D (Carr-Purcell, three incremented intervals), 2D (HYSCORE, both
%   dimensions binned) and mixed choices (one dimension binned)
% - info.binnedDims gives the binned dimensions
% - 'auto': up to 64 points point by point; HYSCORE with many points
%   binned
% - invalid values are rejected: unknown string, wrong number of entries,
%   binning a dimension that is not a delay increment, more than 4
%   incremented intervals

Sys.g = gfree;
Sys.Nucs = '1H';
Sys.A = [0.5 1 2];  % MHz
Sys.AFrame = [0 0.6 0];

Exp.mwFreq = 9.8;  % GHz
Exp.Field = unitconvert(Exp.mwFreq,'GHz->mT',gfree);
Exp.MolFrame = [0.3 0.7 0.1];
Exp.CrystalSymmetry = 1;

p90.Flip = pi/2;
p180.Flip = pi;

% Carr-Purcell, delays tau, 2*tau, tau
CP = Exp;
t = 0.1 + (0:99)*0.01;  % µs
CP.Sequence = {p90 t p180 2*t p180 t};
CP.Pathways = '-+-';
[~,yStep,info] = saffron(Sys,CP,struct('Binning',false));
ok(1) = isempty(info.binnedDims);
[~,yBin,info] = saffron(Sys,CP,struct('Binning',true));
ok(2) = isequal(info.binnedDims,1);
ok(3) = areequal(yBin,yStep,1e-4,'rel');

% HYSCORE: both dimensions binned, one binned, none binned
HY = Exp;
[t1,t2] = ndgrid(0.05+(0:39)*0.016);  % µs
HY.Sequence = {p90 0.136 p90 t1 p180 t2 p90 0.136};
HY.Pathways = '+00-';
[~,yStep,info] = saffron(Sys,HY,struct('Binning',false));
ok(4) = isempty(info.binnedDims);
[~,yBin,info] = saffron(Sys,HY,struct('Binning',true));
ok(5) = isequal(info.binnedDims,[1 2]) && areequal(yBin,yStep,1e-4,'rel');
[~,yMix1,info] = saffron(Sys,HY,struct('Binning',[true false]));
ok(6) = isequal(info.binnedDims,1) && areequal(yMix1,yStep,1e-5,'rel');
[~,yMix2,info] = saffron(Sys,HY,struct('Binning',[false true]));
ok(7) = isequal(info.binnedDims,2) && areequal(yMix2,yStep,1e-5,'rel');

% 'auto': up to 64 points exact, HYSCORE with many points binned
E = CP;
t = 0.1 + (0:63)*0.01;
E.Sequence = {p90 t p180 2*t p180 t};
[~,~,info] = saffron(Sys,E);
ok(8) = isempty(info.binnedDims);
E = HY;
[t1,t2] = ndgrid(0.05+(0:127)*0.016);
E.Sequence = {p90 0.136 p90 t1 p180 t2 p90 0.136};
[~,~,info] = saffron(Sys,E);
ok(9) = isequal(info.binnedDims,[1 2]);

% invalid values
E = HY;
[t1,Flip] = ndgrid(0.05+(0:39)*0.016,pi+(0:39)*pi/40);
pF = p180;
pF.Flip = Flip;  % not a delay
E.Sequence = {p90 0.136 p90 t1 pF 0.05 p90 0.136};
CP5 = Exp;
t = 0.1 + (0:99)*0.01;
CP5.Sequence = {p90 t p180 2*t p180 2*t p180 2*t p180 t};
CP5.Pathways = '-+-+-';
cases = {Sys,HY,struct('Binning','fast'),'must be ''auto''';
  Sys,HY,struct('Binning',[true false true]),'one true/false per dimension';
  Sys,E,struct('Binning',[false true]),'cannot be binned';
  Sys,CP5,struct('Binning',true),'limited to 4 incremented intervals'};
for k = 1:size(cases,1)
  try
    saffron(cases{k,1:3});
    ok(end+1) = false; %#ok<AGROW>
  catch err
    ok(end+1) = contains(err.message,cases{k,4}); %#ok<AGROW>
  end
end

end
