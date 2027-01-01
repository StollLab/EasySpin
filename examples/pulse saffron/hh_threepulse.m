% Three-pulse ESEEM of two 1H nuclei (saffron)
%==========================================================================

clear

Sys.Nucs = '1H,1H';
Sys.A = [2, -1; 5, 3]; % MHz

p90.Flip = pi/2; % ideal pulse, rad
tau = 0.1; % delay between 1st and 2nd pulse, µs
T = 0.06 + (0:511)*0.010; % swept delay between 2nd and 3rd pulse, µs

Exp.Field = 352.3; % mT
Exp.Sequence = {p90 tau p90 T p90 tau};
Exp.Pathways = 'echo'; % only the stimulated echo

saffron(Sys,Exp);
