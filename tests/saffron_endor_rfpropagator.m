function ok = test() %#ok<FNDEF>

% RF pulse propagators in the subspace engine:
% - a single spin-1/2 nucleus gives the same signal as with a second
%   nucleus with negligible coupling (a second factor of the RF
%   propagator), with and without the hyperfine enhancement. The deviation
%   scales with the square of the coupling (2e-11 of the ENDOR effect
%   here).
% - uncoupled nuclei (RF propagator as the Kronecker product of those of
%   the nuclei) give the same signal as with a negligible nuclear-nuclear
%   coupling (one propagator for the whole nuclear space, from its
%   eigenvectors), with finite pulses: two equivalent 1H (degenerate
%   levels), and 14N with 1H (frame labels that change with the RF
%   frequency)
% - a 1H powder gives the same signal alone and with a decoupled 14N (with
%   Q) and two decoupled 1H, i.e. with 24 instead of 2 nuclear states
% - 2H with Q in a powder: the field-reversed partners of the orientations
%   (half sphere) give the same signal as the full sphere
% - a strong RF pulse at low NMR frequencies, beyond the rotating-wave
%   approximation: the subspace engine errors and points to the full-space
%   engine, also with Opt.Method = 'auto'
% - the rotating-wave error in a crystal is that of the full-space engine:
%   only the RF field direction y(Lab) counts
% - the product rule (Opt.ProductRule) errors with RF pulses

p90.Flip = pi/2;
Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.CrystalSymmetry = 1;
Exp.MolFrame = [0 0.7 0];
Exp.Pathways = '+00-';
Exp.DetPhase = -pi/2;

% single 1H, tilted hyperfine tensor, against 1H plus a decoupled 13C
Sys = struct('Nucs','1H','A',[-1 -1 5],'AFrame',[0 0.4 0]);
Sys13C = struct('Nucs','1H,13C','A',[-1 -1 5; 1e-4*[1 1 1]],'AFrame',[0 0.4 0; 0 0 0]);
ExpT = Exp;
ExpT.Sequence = {p90 0.2 p90 0 struct('Channel','rf','tp',2,'Flip',pi) 0.1 p90 0.2};
ExpT.rfFreq = 11;  % MHz
ExpT.Dim1 = {'rfFreq',0.1};
ExpT.nPoints = 61;
for enh = [false true]
  Opt = struct('Method','subspace','rfEnhancement',enh);
  [~,y,info] = saffron(Sys,ExpT,Opt);
  [~,y13C] = saffron(Sys13C,ExpT,Opt);
  ok(1+enh) = areequal(y,y13C,1e-9*max(abs(y-y(1))),'abs') && ...
    info.rfRWAError>0 && info.rfRWAError<0.01;
end

% uncoupled nuclei against a negligible nuclear-nuclear coupling
pF = struct('Flip',pi/2,'tp',0.016);
Opt = struct('Method','subspace');
SysH = struct('Nucs','1H,1H','A',[2 2 6; 2 2 6]);
ExpH = Exp;
ExpH.Sequence = {pF 0.2 pF 0 struct('Channel','rf','tp',10,'Flip',pi) 0.1 pF 0.2};
ExpH.rfFreq = 12;  % MHz
ExpH.Dim1 = {'rfFreq',0.1};
ExpH.nPoints = 61;
SysN = struct('Nucs','14N,1H','A',[2 2 3; 3 4 9],'Q',[-1 -1 2; 0 0 0]*0.3);
ExpN = Exp;
ExpN.Sequence = {pF 0.2 pF 0 struct('Channel','rf','tp',20,'B2',0.5) 0.1 pF 0.2};
ExpN.rfFreq = 0.5;  % MHz
ExpN.Dim1 = {'rfFreq',0.05};
ExpN.nPoints = 61;
cases = {SysH,ExpH; SysN,ExpN};
for k = 1:2
  [~,y] = saffron(cases{k,1},cases{k,2},Opt);
  SysJ = cases{k,1};
  SysJ.nn = 1e-12;  % MHz, deviation linear in nn (1e-10 of the effect)
  [~,yJ] = saffron(SysJ,cases{k,2},Opt);
  ok(2+k) = areequal(y,yJ,1e-8*max(abs(yJ-yJ(1))),'abs');
end

% field-reversed partners: half sphere against the full sphere
Sys = struct('Nucs','2H','A',[-0.3 -0.3 0.6],'Q',[-1 -1 2]*0.02);
ExpP = rmfield(Exp,{'CrystalSymmetry','MolFrame'});
ExpP.Sequence = {p90 0.4 p90 0 struct('Channel','rf','tp',20,'Flip',pi) 0.1 p90 0.4};
ExpP.rfFreq = 1.9;  % MHz
ExpP.Dim1 = {'rfFreq',0.04};
ExpP.nPoints = 21;
Opt = struct('Method','subspace','GridSize',7);
[~,yHalf] = saffron(Sys,ExpP,Opt);
Opt.GridSymmetry = 'C1';
Opt.GridFrame = [0 0 0];
[~,yFull] = saffron(Sys,ExpP,Opt);
ok(5) = areequal(yHalf,yFull,1e-8*max(abs(yFull)),'abs');

% strong RF pulse at low NMR frequencies
Sys = struct('Nucs','1H','A',[20 20 36]);  % MHz, lines down to 2 MHz
ExpS = Exp;
ExpS.Sequence = {p90 0.2 p90 0.1 struct('Channel','rf','tp',2,'B2',12) 0.1 p90 0.2};
ExpS.rfFreq = 2;  % MHz
ExpS.Dim1 = {'rfFreq',0.5};
ExpS.nPoints = 11;
ok(6) = errors(Sys,ExpS,struct(),'Opt.Method = ''fullspace''');
ExpS.Sequence{5}.B2 = 4;  % mT, error above 0.01 for an RF field along x(Lab)
[~,~,info1] = saffron(Sys,ExpS,struct('Method','subspace'));
[~,~,info2] = saffron(Sys,ExpS,struct('Method','fullspace'));
ok(7) = areequal(info1.rfRWAError,info2.rfRWAError,0.05,'rel');

% the product rule does not support RF pulses
ok(8) = errors(Sys13C,ExpT,struct('Method','subspace','ProductRule',true),'Opt.ProductRule');

% 1H powder, alone and with decoupled nuclei
Sys = struct('Nucs','1H','A',[-1 -1 5]);
SysDec = struct('Nucs','1H,14N,1H,1H','A',[-1 -1 5; zeros(3)],'Q',[0 0 0; -1 -1 2; zeros(2,3)]*0.3);
ExpD = rmfield(Exp,{'CrystalSymmetry','MolFrame'});
ExpD.Sequence = {p90 0.2 p90 0 struct('Channel','rf','tp',10,'B2',0.5) 0.1 p90 0.2};
ExpD.rfFreq = 13;  % MHz
ExpD.Dim1 = {'rfFreq',0.9};
ExpD.nPoints = 5;
Opt = struct('Method','subspace','GridSize',7);
[~,y] = saffron(Sys,ExpD,Opt);
[~,yDec] = saffron(SysDec,ExpD,Opt);
ok(9) = areequal(y,yDec,1e-9*max(abs(y-y(1))),'abs');

end

% saffron errors, with a message that contains text
function ok = errors(Sys,Exp,Opt,text)
try
  saffron(Sys,Exp,Opt);
  ok = false;
catch err
  ok = contains(err.message,text);
end
end
