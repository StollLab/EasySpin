function ok = test()  %#ok<FNDEF>

% Sweeps along two or three dimensions with values that are not a sum of
% the changes along each dimension (e.g. products): each point agrees with a
% simulation of this point alone, in both engines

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

[x,T] = ndgrid(0:0.25:1,[0.4 0.6 1]);
[x1,T1] = ndgrid(0.2:0.2:1,[0.4 0.6 1]);
[xz,Tz] = ndgrid(0:0.25:1,[0 0.6 1]);  % no change along x at the first T
[xu,Tu] = ndgrid([0.1 0.2 0.5 0.6],[0.4 0.6 1]);  % uneven along both
[x3,T3,a] = ndgrid(0:0.5:1,[0.4 0.6],[0.1 0.2 0.4]);
[Flip,tp] = ndgrid([1 2 3],[0.01 0.02 0.04]);
nut.tp = tp;
nut.Amplitude = Flip./(2*pi*tp);  % MHz
moved = p180;
moved.Frequency = 20*x.*T;  % MHz
mixed = p180;
mixed.Phase = x;  % additive, together with a product in a delay

Sequences = {
  {p90 tau p180 x.*T p180 (1-x).*T}        % moving pulse, window of variable length
  {p90 x1.*T1 p180 x1.*T1}                 % echo
  {p90 tau p180 xz.*Tz p180 0.3}
  {p90 tau p180 xu.*Tu p180 (1-xu).*Tu}
  {p90 a p180 x3.*T3 p180 (1-x3).*T3}      % three dimensions
  {p90 x3.*T3.*a p180 0.3}                 % product of three
  {nut tau p180 tau}                       % pulse parameters
  {p90 tau moved tau}
  {p90 tau mixed x.*T}
  {p90 0.1 x.*T p180 T}                    % two delays in one interval
  };

tol = 1e-9;
ok = logical([]);
for method = {'subspace','fullspace'}
  Opt.Method = method{1};
  if strcmp(method{1},'fullspace')
    Opt.IntTimeStep = 5e-6;  % µs, the same for the sweep and its single points
  end
  for k = 1:numel(Sequences)
    E = Base;
    E.Sequence = Sequences{k};
    ok(end+1) = sweepagrees(Sys,E,Opt,tol); %#ok<AGROW>
  end
end

% Subspace engine: even steps along one dimension at each point of the other
% can be binned. Inhomogeneous line and relaxation.
S = Sys;
S.lwAnisoG = 20;  % MHz
S.T1 = 2;  % µs
S.T2 = 1;  % µs
E = Base;
E.Sequence = {p90 tau p90 x.*T p90 tau};
E.Pathways = '+0-';
[~,~,info] = saffron(S,E,struct('Binning',true));
ok(end+1) = isequal(info.binnedDims,1);
ok(end+1) = sweepagrees(S,E,struct('Binning',false),tol);

% Transient, and echo selection over all points
E = Base;
E.Sequence = {p90 x1.*T1 p180 x1.*T1};
E.DetWindow = [-0.02 0.02];  % µs
E.DetTimeStep = 0.01;  % µs
E.Pathways = 'echo';
[~,y] = saffron(Sys,E);
E.Sequence = {p90 x1(4,3)*T1(4,3) p180 x1(4,3)*T1(4,3)};
[~,y1] = saffron(Sys,E);
ok(end+1) = areequal(reshape(y(4,3,:),1,[]),y1,tol,'rel');
E.Sequence = {p90 0.4 p180 x1.*T1};  % echo outside of the window at some points
try
  saffron(Sys,E);
  ok(end+1) = false;
catch err
  ok(end+1) = contains(err.message,'No pathway has its echo within the detection window');
end

% Excitation window of Opt.IdealPulses, which depends on both dimensions
S = struct('g',[2 2.1 2.2]);
q90.Flip = pi/2;
q90.tp = 0.01*Flip.*tp/0.01;  % µs
E = struct('Field',350,'mwFreq',10);
E.Sequence = {q90 0.1 p180 0.1};
ok(end+1) = sweepagrees(S,E,struct('IdealPulses',true,'GridSize',10),tol);

% A delay that only changes at some points, followed by a waveform that
% changes along one dimension
[a,b] = ndgrid([0 0.1 0.2],[0 1]);
[k,~] = ndgrid(1:3,1:2);
t = 0:1e-5:0.02;  % µs
waves = {8*exp(2i*pi*Base.mwFreq*1e3*t) 9*exp(2i*pi*Base.mwFreq*1e3*t) 10*exp(2i*pi*Base.mwFreq*1e3*t)};
pIQ.IQ = waves(k);
pIQ.t = t;
E = Base;
E.Sequence = {p90 a.*b p180 0.2 pIQ 0.1};
[~,y] = saffron(Sys,E);
pIQ.IQ = waves{3};
E.Sequence = {p90 0.2 p180 0.2 pIQ 0.1};
ok(end+1) = areequal(y(3,2),saffron(Sys,E),tol,'rel');

% Lower edge of a band, with values that have rounding errors
chirp = struct('Type','quartersin/linear','tp',0.05,'trise',0.01,'Flip',pi);
center = linspace(-10/3,10/3,7).';  % MHz
chirp.Frequency = num2cell(center+[-20.1 20.1],2);
E.Sequence = {chirp 0.2};
[xBand,~] = saffron(Sys,E);
ok(end+1) = areequal(xBand,center.'-20.1,1e-12,'rel');

% ENDOR line width with an RF frequency that is a sum over two dimensions
rf = struct('Channel','rf','tp',2,'Flip',pi);
[f,offset] = ndgrid(10:0.5:20,[0 1]);
rf.Frequency = f + offset;  % MHz
E = Base;
E.Pathways = '+00-';
E.Sequence = {p90 tau p90 0 rf 0.1 p90 tau};
S = Sys;
S.lwEndor = 0.5;  % MHz
[~,y] = saffron(S,E);
rf.Frequency = 11:0.5:21;
E.Sequence{5} = rf;
[~,y1] = saffron(S,E,struct('Method','fullspace'));
[~,y0] = saffron(Sys,E,struct('Method','fullspace'));
ok(end+1) = areequal(y(:,2).',y1,tol,'rel') && ~areequal(y1,y0,1e-4,'rel');

% RF frequency: product along two dimensions
rf = struct('Channel','rf','tp',2,'Flip',pi);
[f,s] = ndgrid(10:12,[1 1.2]);
E = Base;
E.Pathways = '+00-';
E.Sequence = {p90 tau p90 0 rf 0.1 p90 tau};
E.rfFreq = f.*s;  % MHz
ok(end+1) = sweepagrees(Sys,E,struct('Method','fullspace'),tol);
Sys.lwEndor = 0.1;  % MHz
try
  saffron(Sys,E);
  ok(end+1) = false;
catch err
  ok(end+1) = contains(err.message,'Sys.lwEndor needs RF frequencies');
end

end
