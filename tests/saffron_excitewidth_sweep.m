function ok = test() %#ok<FNDEF>

% Opt.IdealPulses with pulse lengths that change along an indirect dimension:
% the excitation window (FWHM 1/tp) changes, and each point gives the same
% signal as a separate simulation with these pulse lengths
% - anisotropic g and inhomogeneous line: orientation selection, also in a
%   two-dimensional experiment with an incremented delay
% - pulse length starting at 0: no excitation window at the first point
% - a nucleus with a hyperfine coupling that exceeds the window at some of
%   the points only: it is moved to the core system at these points
% - automatic grid: equivalent nuclei of which only some are moved to the
%   core system at some of the points lower the symmetry of the grid
% - no signal at the points where the window is so narrow that no
%   transition is excited, with and without nuclei in the core system;
%   also for ENDOR, at all RF frequencies
% - pulse lengths and a flip angle: same signal for both orders of the
%   dimensions

p90 = struct('Flip',pi/2,'tp',0.01);  % µs
p180 = struct('Flip',pi,'tp',0.02);  % µs
Exp.Field = 330;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.Sequence = {p90 0.2 p180 0.2};
Opt = struct('IdealPulses',true,'GridSize',10,'GridSymmetry','Ci','GridFrame',[0 0 0]);
dtp = 0.04;  % µs
tol = 1e-10;

% Orientation selection
Sys.g = [2 2.1 2.2];
Sys.Nucs = '1H';
Sys.A = [2 2 5];  % MHz
Sys.lwAnisoG = 10;  % MHz
E = Exp;
E.nPoints = 3;
E.Dim1 = {'p1.tp,p2.tp' dtp};
[~,y] = saffron(Sys,E,Opt);
for k = 1:3
  yRef(k) = saffron(Sys,lengthen(Exp,(k-1)*dtp),Opt); %#ok<AGROW>
end
ok(1) = areequal(y,yRef,tol,'rel') && abs(yRef(3))<0.5*abs(yRef(1));

% Two dimensions: incremented delay, pulse lengths
E.nPoints = [4 3];
E.Dim1 = {'d2' 0.05};
E.Dim2 = {'p1.tp,p2.tp' dtp};
[~,y2] = saffron(Sys,E,Opt);
yRef2 = zeros(4,3);
for k = 1:3
  Ek = lengthen(Exp,(k-1)*dtp);
  Ek.nPoints = 4;
  Ek.Dim1 = E.Dim1;
  [~,yk] = saffron(Sys,Ek,Opt);
  yRef2(:,k) = yk(:);
end
ok(2) = areequal(y2,yRef2,tol,'rel');

% Pulse lengths starting at 0
E = Exp;
E.Sequence{1}.tp = 0;
E.Sequence{3}.tp = 0;
Exp0 = E;
E.nPoints = 2;
E.Dim1 = {'p1.tp,p2.tp' dtp};
[~,y] = saffron(Sys,E,Opt);
yRef = [saffron(Sys,Exp0,Opt) saffron(Sys,lengthen(Exp0,dtp),Opt)];
ok(3) = areequal(y,yRef,tol,'rel');

% Nucleus that is strongly coupled at the longer pulse lengths only: windows
% 100 and 20 MHz
Sys.Nucs = '1H,1H';
Sys.A = [2 2 5; 30 30 40];  % MHz
E = Exp;
E.nPoints = 2;
E.Dim1 = {'p1.tp,p2.tp' dtp};
[~,y] = saffron(Sys,E,Opt);
yRef = [saffron(Sys,Exp,Opt) saffron(Sys,lengthen(Exp,dtp),Opt)];
ok(4) = areequal(y,yRef,tol,'rel');

% Three 1H related by a C3 axis along z, with largest matrix elements of 12,
% 9.5 and 9.5 MHz: at the second point (window 11 MHz), only the first
% one is moved to the core system
SysC3 = struct('g',2,'Nucs','1H,1H,1H','A',[]);
for phi = [0 2*pi/3 4*pi/3]
  R = erot(phi,0,0);
  SysC3.A = [SysC3.A; R.'*diag([12 2 2])*R];
end
E = Exp;
E.mwFreq = 9.24;  % GHz
E.Sequence = {struct('Flip',pi/2,'tp',1/50) 0.3 struct('Flip',pi,'tp',1/50) 0.3};
E.nPoints = 2;
E.Dim1 = {'p1.tp,p2.tp' 1/11-1/50};
OptG = struct('IdealPulses',true,'GridSize',31);
[~,yAuto] = saffron(SysC3,E,OptG);
OptG.GridSymmetry = 'Ci';
OptG.GridFrame = [0 0 0];
[~,yCi] = saffron(SysC3,E,OptG);
ok(5) = areequal(yAuto,yCi,3e-3,'rel');

% Off resonance, excited only with the shortest pulses
E = Exp;
E.Field = 350;  % mT
E.mwFreq = 9.9;  % GHz
E.Sequence = {struct('Flip',pi/2,'tp',0.005) 0.1 struct('Flip',pi,'tp',0.005) 0.1};
E.nPoints = 3;
E.Dim1 = {'p1.tp,p2.tp' 0.05};
SysW = struct('g',2,'Nucs','1H','A',[2 2 5]);
SysS = struct('g',2,'Nucs','1H,1H','A',[2 2 5; 60 60 60]);
[~,yW] = saffron(SysW,E,Opt);
[~,yS] = saffron(SysS,E,Opt);
ok(6) = abs(yW(1))>0.1 && all(yW(2:3)==0);
ok(7) = abs(yS(1))>0.1 && all(yS(2:3)==0);

% ENDOR, no transition excited
E.Sequence = {struct('Flip',pi/2,'tp',0.05) 0.2 struct('Flip',pi/2,'tp',0.05) 0.5 ...
  struct('Channel','rf','tp',10,'Flip',pi) 0.5 struct('Flip',pi/2,'tp',0.05) 0.2};
E.rfFreq = 12;  % MHz
E.Dim1 = {'rfFreq' 1};
E.Pathways = '+00-';
[~,yW] = saffron(SysW,E,Opt);
[~,yS] = saffron(SysS,E,Opt);
ok(8) = isequal(yW,zeros(1,3)) && isequal(yS,zeros(1,3));

% Pulse lengths and flip angle
E = Exp;
E.nPoints = [3 2];
E.Dim1 = {'p1.tp,p2.tp' dtp};
E.Dim2 = {'p2.Flip' -pi/4};
[~,y12] = saffron(Sys,E,Opt);
E.nPoints = [2 3];
[E.Dim1,E.Dim2] = deal(E.Dim2,E.Dim1);
[~,y21] = saffron(Sys,E,Opt);
ok(9) = areequal(y12,y21.',tol,'rel');

end

% Lengthen both pulses by dtp (µs)
function Exp = lengthen(Exp,dtp)
Exp.Sequence{1}.tp = Exp.Sequence{1}.tp + dtp;
Exp.Sequence{3}.tp = Exp.Sequence{3}.tp + dtp;
end
