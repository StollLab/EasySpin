function ok = test() %#ok<FNDEF>

% Mims ENDOR with NMR transitions that share a level and lie within a few
% nutation frequencies of each other: the subspace engine propagates the RF
% pulse in each manifold, in a rotating frame chosen at each RF frequency,
% and agrees with the
% full-space engine, with and without the hyperfine enhancement (driven as
% separate two-level systems, the transitions give clearly different
% spectra: 4 times the ENDOR effect for the two 1H, 6% for the two 19F,
% 70% for 2H with small Q). Tolerances relative to the largest ENDOR
% effect, about 3 times the measured deviations:
% - two near-equivalent 1H (A = 2 and 2.02 MHz), 10 µs RF pulse: 1e-2
% - the same with a short RF pulse (1.5 µs): 1e-2
% - two 19F with a nuclear-nuclear coupling, tilted crystal: 2e-3
% - 2H with small Q, tilted crystal: 1e-3
% - 2H with larger Q and a weaker RF pulse (isolated transitions): 3e-3
% - 14N with deep ESEEM (A close to 2*nuI, Q mixing), tilted crystal: 0.1.
%   The deviation is the rotating-wave error of the subspace engine (0.004
%   here, the deviation is 1.4 times that relative to the echo, and both
%   shrink with B2), while the full-space engine steps the RF pulse, since
%   its RF frame, fixed for all RF frequencies, leaves out the
%   double-quantum transition. With population transfer alone,
%   without the change of the nuclear coherences by the RF pulse, the
%   deviation was 70 to 140%.

p90.Flip = pi/2;
Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.CrystalSymmetry = 1;
Exp.MolFrame = [0 0 0];
Exp.Pathways = '+00-';
Exp.DetPhase = -pi/2;
B2H = 0.5/(2*0.04258);  % mT, pi pulse of 2 µs for a bare proton

% two near-equivalent 1H
Sys = struct('Nucs','1H,1H','A',[2; 2.02]);
ExpA = Exp;
ExpA.Sequence = {p90 0.25 p90 0 struct('Channel','rf','tp',10,'B2',B2H/5) 0.1 p90 0.25};
ExpA.rfFreq = 13.9;  % MHz
ExpA.Dim1 = {'rfFreq',0.02};
ExpA.nPoints = 61;
ok(1) = compareEngines(Sys,ExpA,1e-2);

% short RF pulse
ExpA.Sequence{5} = struct('Channel','rf','tp',1.5,'Flip',pi);
ExpA.rfFreq = 13;  % MHz
ExpA.Dim1 = {'rfFreq',0.05};
ok(2) = compareEngines(Sys,ExpA,1e-2);

% two 19F with a nuclear-nuclear coupling
Sys = struct('Nucs','19F,19F','A',[1 1 2; 1.2 1.2 2.4],'nn',0.05);
ExpF = Exp;
ExpF.MolFrame = [0 0.4 0];
ExpF.Sequence = {p90 0.3 p90 0 struct('Channel','rf','tp',10,'B2',B2H/5) 0.1 p90 0.3};
ExpF.rfFreq = 12.4;  % MHz
ExpF.Dim1 = {'rfFreq',0.02};
ExpF.nPoints = 61;
ok(3) = compareEngines(Sys,ExpF,2e-3);

% 2H with small Q
Sys = struct('Nucs','2H','A',[-0.3 -0.3 0.6],'Q',[-1 -1 2]*0.02);
ExpD = Exp;
ExpD.MolFrame = [0 0.5 0];
ExpD.Sequence = {p90 0.4 p90 0 struct('Channel','rf','tp',20,'Flip',pi) 0.1 p90 0.4};
ExpD.rfFreq = 1.75;  % MHz
ExpD.Dim1 = {'rfFreq',0.01};
ExpD.nPoints = 61;
ok(4) = compareEngines(Sys,ExpD,1e-3);

% 2H with larger Q, weaker RF pulse: isolated transitions
Sys.Q = [-1 -1 2]*0.4;
ExpD.Sequence{5}.tp = 40;  % µs
ExpD.rfFreq = 2.9;  % MHz
ExpD.Dim1 = {'rfFreq',0.02};
ok(5) = compareEngines(Sys,ExpD,3e-3);

% 14N with deep ESEEM
Sys = struct('Nucs','14N','A',[2 2 3],'Q',[-1 -1 2]*0.8);
ExpN = Exp;
ExpN.MolFrame = [0 0.7 0];
ExpN.Sequence = {p90 0.2 p90 0 struct('Channel','rf','tp',20,'B2',B2H/8) 0.1 p90 0.2};
ExpN.rfFreq = 0.5;  % MHz
ExpN.Dim1 = {'rfFreq',0.1};
ExpN.nPoints = 51;
ok(6) = compareEngines(Sys,ExpN,0.1);

end

% ENDOR effects (reduction of the echo by the RF pulse) of both engines,
% with and without hyperfine enhancement, agree within tol relative to the
% largest ENDOR effect.
function ok = compareEngines(Sys,Exp,tol)
Eoff = Exp;
if isfield(Eoff.Sequence{5},'B2')
  Eoff.Sequence{5}.B2 = 0;
else
  Eoff.Sequence{5}.Flip = 0;
end
Eoff.nPoints = 1;
ok = true;
for enh = [false true]
  Opt = struct('Method','fullspace','rfEnhancement',enh);
  [~,y2] = saffron(Sys,Exp,Opt);
  [~,y2off] = saffron(Sys,Eoff,Opt);
  endor2 = real(y2off-y2);
  Opt.Method = 'subspace';
  [~,y1] = saffron(Sys,Exp,Opt);
  [~,y1off] = saffron(Sys,Eoff,Opt);
  endor1 = real(y1off-y1);
  ok = ok && areequal(endor1,endor2,tol*max(abs(endor2)),'abs');
end
end
