function ok = test() %#ok<FNDEF>

% Subspace method: relaxation decays multiplied onto the signals
% (T2 over 2*tau, T1 over the population periods)

Sys.Nucs = '1H';
Sys.A = [2 9];

Exp.Field = 350;
p90.Flip = pi/2;
p180.Flip = pi;
tau = 0.1;  % µs
t = (0:49)*0.01;  % µs

Opt.GridSize = 7;

T1 = 2;
T2 = 0.5;
tol = 1e-10;

% Two-pulse ESEEM, T2 over 2*(tau+t)
Exp.Sequence = {p90 tau+t p180 tau+t};
Exp.Pathways = '+-';
[~,y0] = saffron(Sys,Exp,Opt);
SysR = Sys; SysR.T2 = T2;
[~,y] = saffron(SysR,Exp,Opt);
ok(1) = areequal(y,y0.*exp(-2*(tau+t)/T2),tol,'rel');

% Three-pulse ESEEM with only T2: constant factor
T = 0.08;  % µs
Exp.Sequence = {p90 tau p90 T+t p90 tau};
Exp.Pathways = '+0-';
[~,y0] = saffron(Sys,Exp,Opt);
[~,y] = saffron(SysR,Exp,Opt);
ok(2) = areequal(y,y0*exp(-2*tau/T2),tol,'rel');

% Three-pulse ESEEM, T1 over T+t
SysR.T1 = T1;
[~,y] = saffron(SysR,Exp,Opt);
ok(3) = areequal(y,y0*exp(-2*tau/T2).*exp(-(T+t)/T1),tol,'rel');

% Four-pulse ESEEM, T1 over 2*(T+t)
Exp.Sequence = {p90 tau p90 T+t p180 T+t p90 tau};
Exp.Pathways = '+00-';
[~,y0] = saffron(Sys,Exp,Opt);
[~,y] = saffron(SysR,Exp,Opt);
ok(4) = areequal(y,y0*exp(-2*tau/T2).*exp(-2*(T+t)/T1),tol,'rel');

% T1 = T2 = 0: no relaxation
SysR.T1 = 0;
SysR.T2 = 0;
[~,y] = saffron(SysR,Exp,Opt);
ok(5) = areequal(y,y0,tol,'rel');
