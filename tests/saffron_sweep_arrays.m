function ok = test()  %#ok<FNDEF>

% Sweeps given as arrays in Exp.Sequence and Exp.rfFreq agree with
% simulations of the single points, in both engines, and give the correct
% axes and spectra

Sys.Nucs = '1H';
Sys.A = [2 5];  % MHz
Base.Field = 350;  % mT
Base.mwFreq = 9.8;  % GHz
Base.MolFrame = [0.3 0.7 0];
p90.Flip = pi/2;
p90.tp = 0.016;  % µs
p180.Flip = pi;
p180.tp = 0.032;  % µs
tau = 0.2;  % µs

tol = 1e-9;
ok = logical([]);

% Sequences and the axes of their dimensions
t = 0.1:0.05:0.5;
ph = (0:3)*pi/4;
nut.Amplitude = 10;  % MHz
nut.tp = 0.02:0.01:0.06;
pA = p90; pA.Phase = ph;
pB = p180; pB.Phase = -ph/2;
pF = p180; pF.Frequency = -20:10:20;  % MHz
chirp = struct('Type','quartersin/linear','trise',0.01,'tp',0.05,'Flip',pi);
pC = chirp; pC.Frequency = {[-30 30] [-20 40] [-10 50]};  % moving band
pW = chirp; pW.Frequency = {[-30 30] [-40 40] [-50 50]};  % changing width
pN = struct('Type','sech/tanh','beta',8,'Flip',pi,'tp',0.05,'Frequency',[-30 30],'n',{{[1 1] [1 2] [3 2]}});
p2 = p180; p2.Frequency = {10 20};  % two points
[t1,t2] = ndgrid(0.1:0.05:0.25,0.1:0.04:0.3);
[T,total] = ndgrid(0.1:0.05:0.25,[0.5 0.7 1]);
cases = {
  {p90 t p180 t}            t
  {p90 t.' p180 t}          t
  {p90 t p180 0.6-t}        t
  {p90 [0.1 0.3 0.2] p180 0.2}  [0.1 0.3 0.2]
  {nut tau p180 tau}        nut.tp
  {pA tau pB tau}           ph
  {p90 tau pF tau}          pF.Frequency
  {p90 tau p2 tau}          [10 20]
  {p90 tau pC tau}          [-30 -20 -10]
  {p90 tau pW tau}          1:3
  {p90 tau pN tau}          1:3
  {p90 tau p90 t1 p180 t2 p90 tau}  {t1(:,1).' t2(1,:)}
  {p90 tau p180 T p180 total-T}     {T(:,1).' 1:3}
  {p90 total p180 T p180 total-T}   {T(:,1).' total(1,:)}
  };
for method = {'subspace','fullspace'}
  Opt.Method = method{1};
  if strcmp(method{1},'fullspace')
    Opt.IntTimeStep = 5e-6;  % µs, the same for the sweep and its single points
  end
  for k = 1:size(cases,1)
    E = Base;
    E.Sequence = cases{k,1};
    ok(end+1) = sweepagrees(Sys,E,Opt,tol); %#ok<AGROW>
  end
end
for k = 1:size(cases,1)
  E = Base;
  E.Sequence = cases{k,1};
  [x,~] = saffron(Sys,E);
  x0 = cases{k,2};
  if ~iscell(x), x = {x}; x0 = {x0}; end
  ok(end+1) = isequal(size(x),size(x0)) && ...
    all(cellfun(@(a,b) areequal(a,b,1e-12,'abs'),x,x0)); %#ok<AGROW>
end

% RF frequency: carrier, and carrier and delay along two dimensions
rf = struct('Channel','rf','tp',10,'Flip',pi);
E = Base;
E.Pathways = '+00-';
E.Sequence = {p90 tau p90 0 rf 0.1 p90 tau};
E.rfFreq = 12:0.5:18;  % MHz
[x,y,info] = saffron(Sys,E);
ok(end+1) = strcmp(info.Method,'subspace') && areequal(x,E.rfFreq,tol,'rel') && ...
  isequal(info.f,x) && isequal(info.fd,y);
ok(end+1) = sweepagrees(Sys,E,struct('Method','fullspace'),tol);
[td,E.rfFreq] = ndgrid([0.15 0.2],[12 14 16]);
E.Sequence = {p90 td p90 0 rf 0.1 p90 td};
ok(end+1) = sweepagrees(Sys,E,struct('Method','fullspace'),tol);

% Even steps are recognized: spectrum, and binning for many points
i90.Flip = pi/2;
i180.Flip = pi;
E = struct('Field',350,'Pathways','+-');
t = 0.1:0.01:2;
E.Sequence = {i90 t i180 t};
[~,y,info] = saffron(Sys,E,struct('GridSize',7,'Binning',true));
[~,y0] = saffron(Sys,E,struct('GridSize',7,'Binning',false));
ok(end+1) = isequal(info.binnedDims,1) && areequal(y,y0,1e-3,'rel');
ok(end+1) = numel(info.fd)==2*numel(t) && areequal(info.f,fdaxis(0.01,2*numel(t)),1e-9,'rel');

% User-defined waveforms, one per cell, along the second of two dimensions,
% with one time axis for all of them
tw = 0:1e-5:0.03;  % µs
IQ = @(a) a*exp(2i*pi*Base.mwFreq*1e3*tw);
[td,k] = ndgrid([0.1 0.2 0.3],1:2);
waves = {IQ(8) IQ(16)};
pIQ.IQ = waves(k);
pIQ.t = tw;
E = Base;
E.Sequence = {p90 td pIQ 0.2};
[~,y] = saffron(Sys,E);
for j = 1:2
  pIQ.IQ = waves{j};
  E.Sequence = {p90 [0.1 0.2 0.3] pIQ 0.2};
  [~,y1] = saffron(Sys,E);
  ok(end+1) = areequal(y(:,j).',y1,tol,'rel'); %#ok<AGROW>
end

% One user-defined waveform with one time axis per point
scales = [1 0.5 0.6];
pIQ.IQ = waves{1};
pIQ.t = {tw*scales(1) tw*scales(2) tw*scales(3)};
E.Sequence = {p90 [0.1 0.2 0.3] pIQ 0.2};
[~,y] = saffron(Sys,E);
for j = 1:3
  pIQ.t = tw*scales(j);
  E.Sequence = {p90 j*0.1 pIQ 0.2};
  ok(end+1) = areequal(y(j),saffron(Sys,E),tol,'rel'); %#ok<AGROW>
end

% Frequencies on a grid with two points along the second dimension
[td,f] = ndgrid([0.1 0.2 0.3],[10 20]);
pF = p180;
pF.Frequency = f;  % MHz
E.Sequence = {p90 td pF 0.2};
ok(end+1) = sweepagrees(Sys,E,struct,tol);

end
