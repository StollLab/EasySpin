function ok = test() %#ok<FNDEF>

% Default detection phase (Exp.DetPhase), both engines
% - -pi/2 for the detection of S+: with ideal pulses along x and without
%   nuclear modulation, the two-pulse echo is 1/2, the stimulated echo 1/4,
%   and the four-pulse ESEEM and HYSCORE echoes are -1/4, also off resonance
% - 0 with Exp.DetOperator
% - an empty Exp.DetPhase is the same as none, and a given one is used

Sys.g = gfree;
Exp.mwFreq = 9.5;  % GHz
Exp.Field = unitconvert(Exp.mwFreq-0.005,'GHz->mT',gfree);  % 5 MHz off resonance
Exp.MolFrame = [0 0 0];

p90.Flip = pi/2;
p180.Flip = pi;
t = [0.1 0.12];  % µs
[t1,t2] = ndgrid(t,t);

experiments = {
  {p90 t p180 t},                 '+-',     1/2
  {p90 0.1 p90 t p90 0.1},        '+0-',    1/4
  {p90 0.1 p90 t p180 t p90 0.1}, '+00-',  -1/4
  {p90 0.1 p90 t1 p180 t2 p90 0.1}, '+00-', -1/4
  };

tol = 1e-3;
ok = logical([]);
for method = {'subspace','fullspace'}
  Opt.Method = method{1};
  for k = 1:size(experiments,1)
    E = Exp;
    E.Sequence = experiments{k,1};
    E.Pathways = experiments{k,2};
    [~,y] = saffron(Sys,E,Opt);
    ok(end+1) = areequal(y,experiments{k,3}*ones(size(y)),tol,'abs'); %#ok<AGROW>
  end

  % empty and given detection phases
  E = Exp;
  E.Sequence = {p90 0.1 p180 0.1};
  [~,y0] = saffron(Sys,E,Opt);
  E.DetPhase = [];
  [~,yEmpty,info] = saffron(Sys,E,Opt);
  E.DetPhase = 0;
  [~,yZero] = saffron(Sys,E,Opt);
  ok(end+1) = areequal(yEmpty,y0,1e-12,'rel') && info.Exp.DetPhase==-pi/2; %#ok<AGROW>
  ok(end+1) = areequal(yZero,y0*exp(-1i*pi/2),1e-10,'rel'); %#ok<AGROW>
end

% With a detection operator, the default is 0 (yZero and Opt are from the
% full-space engine)
E = rmfield(E,'DetPhase');
E.DetOperator = '+1';
[~,yOp] = saffron(Sys,E,Opt);
ok(end+1) = areequal(yOp,yZero,1e-10,'rel');
