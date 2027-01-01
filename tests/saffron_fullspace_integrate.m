function ok = test()  %#ok<FNDEF>

% Echo integration (Exp.DetIntegrate) in the full-space engine: the integral
% of the transient over the detection window, for each detection operator,
% with and without relaxation, independent of the detection time step

Sys.g = [2.00 2.01 2.03];
Sys.Nucs = '1H';
Sys.A = [2 6 9];  % MHz

Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.DetFreq = 9.81;  % GHz
Exp.MolFrame = [0.3 0.6 0.2];
Exp.CrystalSymmetry = 1;
Exp.DetWindow = [-0.03 0.05];  % µs
Exp.DetOperator = {'+1','z1','x1'};

p90 = struct('Flip',pi/2,'tp',0);
p180 = struct('Flip',pi,'tp',0);
Exp.Sequence = {p90 0.1 p180 0.1};

Opt.Method = 'fullspace';
Opt.SimFreq = 9.7;  % GHz

% Relaxation: none, scalar times, and matrices with rates that differ for
% the two directions of a transition, without and with an equilibrium state
% that has coherences
SysR = Sys;
SysR.T1 = 1;  % µs
SysR.T2 = 0.3;  % µs
SysM = Sys;
SysM.T1 = [0 1.0 0.5 0.8; 0.4 0 1.1 0.6; 0.9 0.7 0 1.2; 0.5 1.3 0.6 0];  % µs
SysM.T2 = [0 0.2 0.3 0.1; 0 0 0.25 0.15; 0 0 0 0.35; 0 0 0 0];  % µs
SysQ = SysM;
SysQ.eqState = [-1 0.3 0.2 0.1i; 0.3 0.5 0.4 0; 0.2 0.4 -0.2 0.6; -0.1i 0 0.6 0.7];

tol = 1e-4;
ok = false(1,0);
for system = {Sys,SysR,SysM,SysQ}
  ok(end+1) = sameintegral(system{1},Exp,Opt,tol); %#ok<AGROW>
end

% Relaxation only during detection
Opt1 = Opt;
Opt1.Relaxation = [0 0 0 1];
ok(end+1) = sameintegral(SysR,Exp,Opt1,tol);

% Independent of the detection time step
E = Exp;
E.DetIntegrate = true;
y = saffron(SysR,E,Opt);
E.DetTimeStep = 0.01;  % µs
ok(end+1) = areequal(saffron(SysR,E,Opt),y,1e-10,'rel');

% Finite pulses: the detection time step does not affect the propagation of
% the pulses, for an integrated signal and for a single point
E = Exp;
E.Sequence = {struct('Flip',pi/2,'tp',0.01) 0.1 struct('Flip',pi,'tp',0.02) 0.1};
E.DetIntegrate = true;
for window = {Exp.DetWindow,0}  % µs
  E.DetWindow = window{1};
  E1 = E;
  E1.DetTimeStep = 0.00025;  % µs, not a multiple of the default integration time step
  ok(end+1) = isequal(saffron(Sys,E1,Opt),saffron(Sys,E,Opt)); %#ok<AGROW>
end

% Phase cycle, with weights that do not cancel the recovered magnetization,
% and incremented delays
E = Exp;
E.PhaseCycle = [0 0 0; pi 0 0.5; pi/2 0 0];
tau = 0.1 + (0:2)*0.03;  % µs
E.Sequence = {p90 tau p180 tau};
ok(end+1) = sameintegral(SysR,E,Opt,tol);

% RF pulse
E = Exp;
pRF = struct('Channel','rf','tp',5,'Flip',pi);
E.rfFreq = 18;  % MHz
E.Sequence = {p180 1 pRF 1 p90 0.1 p180 0.1};
ok(end+1) = sameintegral(Sys,E,Opt,tol);

% Lab frame, with eigenstates that mix the electron spin manifolds
SysL = SysR;
SysL.g = [2 2.1 2.4];
SysL.A = [20 60 90];  % MHz
E = Exp;
E.Field = 20;  % mT
E.mwFreq = 0.6;  % GHz
E.DetFreq = 0.6;  % GHz
E.DetWindow = [0 0.05];  % µs
E.DetOperator = {'+1','z1'};
E.Sequence = {struct('Flip',pi/2,'tp',0.01) 0.02};
OptL = Opt;
OptL.SimFreq = 0;
OptL.IntTimeStep = 1e-5;  % µs, same pulse propagation for transient and integral
ok(end+1) = sameintegral(SysL,E,OptL,tol);

% Error for detection during the whole sequence
E = Exp;
E.DetIntegrate = true;
E.DetWindow = 'sequence';
try
  saffron(Sys,E,Opt);
  ok(end+1) = false;
catch err
  ok(end+1) = contains(err.message,'Exp.DetIntegrate cannot be used');
end

end

% Compare with the numerical integral of the transient, for each operator
function ok = sameintegral(Sys,Exp,Opt,tol)
Exp.DetTimeStep = 2e-5;  % µs
nDet = numel(Exp.DetOperator);
[t,V] = saffron(Sys,Exp,Opt);
if iscell(t), t = t{end}; end
Exp.DetIntegrate = true;
y = saffron(Sys,Exp,Opt);
yRef = trapz(t,V,ndims(V)-1);
y = reshape(y,[],nDet);
yRef = reshape(yRef,[],nDet);
ok = true;
for iDet = 1:nDet
  ok = ok && areequal(y(:,iDet),yRef(:,iDet),tol*(max(abs(yRef(:,iDet)))+1e-3*max(abs(yRef(:)))),'abs');
end
end
