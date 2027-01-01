% saffron_benchmark  Benchmark of saffron for common pulse experiments
%
%   R = saffron_benchmark
%   R = saffron_benchmark(R0)
%
% Runs ESEEM, HYSCORE and ENDOR experiments (subspace engine) for a set of
% spin systems and variants, and returns run times and signals in R. With a
% baseline R0 (from an earlier run, e.g. on main), it prints the slowdown
% and the largest relative signal difference for each case.
%
% Run from the EasySpin root folder with easyspin/ on the path:
%   addpath('easyspin'); addpath('releasing/benchmarks');
%   R0 = saffron_benchmark; save R0 R0       % on the baseline code
%   R = saffron_benchmark(R0);               % on the new code

function R = saffron_benchmark(R0)

if nargin<1, R0 = []; end

warning('off','all');

% Spin systems
Sys = struct;
Sys(1).name = '14N(Q)+1H';
Sys(1).Sys = struct('Nucs','14N,1H','A',[1.2 0.3 0.4; 3 4 9],'Q',[0.8 0],'g',[2.0 2.01 2.02]);
Sys(2).name = '14N+1H';
Sys(2).Sys = struct('Nucs','14N,1H','A',[1.2 0.3 0.4; 3 4 9],'Q',[0 0],'g',[2.0 2.01 2.02]);
S3 = struct('Nucs','14N','A',[1.2 0.3 0.4],'Q',0,'g',[2.0 2.01 2.02]);
H = {[3 4 9],[1 2 5],[-2 -2 4],[0.5 0.8 3],[2 2 -4]};
for k = 1:3, S3 = nucspinadd(S3,'1H',H{k}); end
Sys(3).name = '14N+3x1H';
Sys(3).Sys = S3;
S5 = S3;
for k = 4:5, S5 = nucspinadd(S5,'1H',H{k}); end
Sys(4).name = '14N+5x1H';
Sys(4).Sys = S5;

p90.Flip = pi/2;
p180.Flip = pi;
tau = 0.136;  % µs
t = (0:511)*0.016;  % µs
[t1,t2] = ndgrid((0:127)*0.016);  % µs

% The detection phases give positive echoes, as in earlier baselines
Exps = {};
Exps{end+1} = {'2pESEEM',{p90 t p180 t},'+-',-pi/2};
Exps{end+1} = {'3pESEEM',{p90 tau p90 t p90 tau},'+0-',-pi/2};
Exps{end+1} = {'4pESEEM',{p90 tau p90 t p180 t p90 tau},'+00-',pi/2};
Exps{end+1} = {'HYSCORE',{p90 tau p90 t1 p180 t2 p90 tau},'+00-',pi/2};

cases = {};
for iS = 1:numel(Sys)
  for iE = 1:numel(Exps)
    name = Exps{iE}{1};
    if iS==4 && ~strcmp(name,'3pESEEM'), continue; end  % large system: 3p only
    E = struct('Field',350);  % mT
    [~,E.Sequence,E.Pathways,E.DetPhase] = Exps{iE}{:};
    O = struct('GridSize',31);
    cases{end+1} = {sprintf('%-10s %-8s plain',Sys(iS).name,name),Sys(iS).Sys,E,O}; %#ok<*AGROW>
    if iS==2
      % orientation selection: ideal pulses with an excitation window of 100 MHz
      Eo = E; Eo.mwFreq = 9.8;
      for k = find(cellfun(@isstruct,Eo.Sequence))
        Eo.Sequence{k}.tp = 1/100;  % µs
      end
      Oo = O; Oo.IdealPulses = true;
      cases{end+1} = {sprintf('%-10s %-8s orisel',Sys(iS).name,name),Sys(iS).Sys,Eo,Oo};
      % relaxation
      Sr = Sys(iS).Sys; Sr.T1 = 5; Sr.T2 = 1;
      cases{end+1} = {sprintf('%-10s %-8s relax',Sys(iS).name,name),Sr,E,O};
      % large grid
      Og = O; Og.GridSize = 91;
      if ~strcmp(name,'HYSCORE')
        cases{end+1} = {sprintf('%-10s %-8s grid91',Sys(iS).name,name),Sys(iS).Sys,E,Og};
      end
    end
  end
end
% Mims ENDOR
Se = struct('Nucs','1H','A',[2 3 9],'g',[2.0 2.01 2.02],'lwEndor',0.1);
rf = struct('Channel','rf','Flip',pi,'tp',20);
Ee = struct('Field',350,'Pathways','+00-','rfFreq',linspace(10,20,1001));
Ee.Sequence = {p90 0.2 p90 0 rf 0 p90 0.2};
cases{end+1} = {sprintf('%-10s %-8s plain','1H','MimsENDOR'),Se,Ee,struct('GridSize',31)};

% Mims ENDOR with several nuclei, weak RF pulse, RF ranges off and on the
% 14N lines, and an RF pulse with a given RF field amplitude (B2)
rf = struct('Channel','rf','tp',20,'B2',0.05);
Eb = struct('Field',350,'Pathways','+00-');
Eb.Sequence = {p90 0.2 p90 0.5 rf 0.5 p90 0.2};
S14N = struct('Nucs','14N','A',[1.2 0.3 0.4],'Q',0.1,'g',[2.0 2.01 2.02]);
S2H = struct('Nucs','1H,1H','A',[2 3 9; 1 2 5],'g',[2.0 2.01 2.02]);
S3H = nucspinadd(S2H,'1H',[-2 -2 4]);
S3H.nn = [0.01 0.01 0.01];
S14N2H = nucspinadd(nucspinadd(S14N,'1H',[2 3 9]),'1H',[1 2 5]);
endorCases = {'2x1H','B2',S2H,[10 20],501,19; ...
  '14N','B2',S14N,[0.5 3],101,10; ...
  '14N+2x1H','B2 1H',S14N2H,[10 20],21,10; ...
  '14N+2x1H','B2 14N',S14N2H,[0.5 3],21,10; ...
  '3x1H','B2 nn',S3H,[12 18],51,7};
for k = 1:size(endorCases,1)
  [name,variant,S,rfRange,nPoints,gridSize] = endorCases{k,:};
  Eb.rfFreq = linspace(rfRange(1),rfRange(2),nPoints);
  cases{end+1} = {sprintf('%-10s %-8s %s',name,'MimsENDOR',variant),S,Eb,struct('GridSize',gridSize)};
end

nCases = numel(cases);
R.names = cell(1,nCases);
R.time = zeros(1,nCases);
R.y = cell(1,nCases);
for c = 1:nCases
  [name,S,E,O] = cases{c}{:};
  saffron(S,E,O);  % warm up
  [~,y] = saffron(S,E,O);
  nReps = 5;
  tic
  for k = 1:nReps
    [~,y] = saffron(S,E,O);
  end
  R.time(c) = toc/nReps;
  R.names{c} = name;
  R.y{c} = y;
  line_ = sprintf('%-32s %8.3f s',name,R.time(c));
  if ~isempty(R0)
    k0 = find(strcmp(R0.names,name));
    if ~isempty(k0)
      y0 = R0.y{k0};
      if isequal(size(y0),size(y))
        d = max(abs(y(:)-y0(:)))/max(abs(y0(:)));
      else
        d = NaN;
      end
      line_ = sprintf('%s   base %8.3f s   ratio %5.2f   diff %8.1e',line_,R0.time(k0),R.time(c)/R0.time(k0),d);
    end
  end
  fprintf('%s\n',line_);
end

end
