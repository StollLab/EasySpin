function ok = test() %#ok<FNDEF>

% Mims ENDOR, isotropic 1H: the echo is positive and has dips
% at the nuclear transition frequencies nuI -+ A/2, and none at the blind
% spots tau = k/A. The ends of the RF range are far from the lines, so the
% echo there is the echo without RF pulse, up to the far wings of the
% lines. These differ slightly between the two lines, whose nutation
% frequencies differ by the hyperfine enhancement.

Sys.Nucs = '1H';
Sys.A = 6;  % MHz
Sys.lwEndor = 0.05;  % MHz

Exp.Field = 350;  % mT
p90.Flip = pi/2;
RF.Channel = 'rf';
RF.Flip = pi;
RF.tp = 20;  % µs
tau = 0.1;  % µs
Exp.Sequence = {p90 tau p90 0 RF 0 p90 tau};
Exp.Pathways = 'echo';
Exp.rfFreq = linspace(8,22,701);  % MHz

Opt.GridSize = 7;

[x,y,info] = saffron(Sys,Exp,Opt);
nuI = larmorfrq('1H',Exp.Field);
echoOff = real(y(1));
endor = echoOff - real(y);  % reduction of the echo by the RF pulse
peaks = x(islocalmax(endor) & endor>0.3*max(endor));

ok(1) = strcmp(info.Method,'subspace');
ok(2) = numel(peaks)==2 && all(abs(peaks-(nuI+[-1 1]*Sys.A/2))<0.05);
ok(3) = echoOff>0 && all(endor>-1e-3*max(endor)) && max(endor)>0.05*echoOff;
ok(4) = areequal(y(end),y(1),1e-5,'rel');

% blind spot: flat spectrum, with a warning
tau = 1/Sys.A;  % µs
Exp.Sequence = {p90 tau p90 0 RF 0 p90 tau};
lastwarn('');
evalc('[~,y] = saffron(Sys,Exp,Opt);');
[~,warnId] = lastwarn;
ok(5) = max(abs(y-y(1)))<1e-10*abs(y(1)) && strcmp(warnId,'EasySpin:saffron:ENDORFlat');
