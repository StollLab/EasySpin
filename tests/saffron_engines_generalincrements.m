function ok = test() %#ok<FNDEF>

% Linear delay increments of any form are simulated by the subspace engine
% (kind-1 dimensions): each interval gets longer by a fixed multiple of the
% time increment per step. The subspace engine, computing each point with
% fixed delays (Opt.Binning = false, exact), agrees with the full-space
% engine (single orientation, ideal pulses).
% - several incremented delays in one interval: 2p ESEEM with split
%   delays, the same as 2p ESEEM with the summed delays
% - three incremented intervals in one dimension, [1 1 1]
% - two dimensions that increment the same intervals
% - Carr-Purcell with two refocusing pulses, delays tau, 2*tau, tau: steps
%   of different size, [1;2;1]
% - a moving pulse: the delay before it gets longer, the
%   one after it shorter
% - a delay that gets shorter (negative step)
% - an interval that changes along both dimensions
% - all echoes are refocused at the detection point at all points, so that
%   the high-field approximation of the subspace engine does not show up
%   in the phase of the signal
% - five incremented intervals (Carr-Purcell with four refocusing pulses):
%   more than binning allows, so Opt.Binning = 'auto' steps it
% - with Opt.Binning = 'auto', Opt.Method = 'auto' uses the subspace
%   engine

Sys.g = gfree;
Sys.Nucs = '1H';
Sys.A = [0.5 1 2];  % MHz
Sys.AFrame = [0 0.6 0];

Exp.mwFreq = 9.8;  % GHz
Exp.Field = unitconvert(Exp.mwFreq,'GHz->mT',gfree);
Exp.MolFrame = [0.3 0.7 0.1];
Exp.CrystalSymmetry = 1;
Exp.DetPhase = -pi/2;

p90.Flip = pi/2;
p180.Flip = pi;

% several incremented delays in one interval
Exps{1} = Exp;
t = (0:63)*0.01;  % µs
Exps{1}.Sequence = {p90 0.1+t 0.05+t p180 0.1+t 0.05+t};
Exps{1}.Pathways = '+-';

% three incremented intervals in one dimension
Exps{2} = Exp;
t = (0:79)*0.01;  % µs
Exps{2}.Sequence = {p90 0.12+t p90 0.1+t p90 0.12+t};
Exps{2}.Pathways = '+0-';

% two dimensions incrementing the same intervals
Exps{3} = Exp;
[ta,tb] = ndgrid((0:5)*0.04,(0:39)*0.01);  % µs
Exps{3}.Sequence = {p90 0.12+ta+tb p90 0.1 p90 0.12+ta+tb};
Exps{3}.Pathways = '+0-';

% Carr-Purcell, delays tau, 2*tau, tau
Exps{4} = Exp;
t = 0.1 + (0:59)*0.01;  % µs
Exps{4}.Sequence = {p90 t p180 2*t p180 t};
Exps{4}.Pathways = '-+-';

% moving pulse, with the last delay shortened so that the echo stays
% refocused at the detection point
Exps{5} = Exp;
t = (0:9)*0.01;  % µs
Exps{5}.Sequence = {p90 0.1+t p180 0.3-t p180 0.2-2*t};
Exps{5}.Pathways = '-+-';

% a delay that gets shorter (stimulated echo with shrinking mixing time)
Exps{6} = Exp;
t = (0:24)*0.01;  % µs
Exps{6}.Sequence = {p90 0.12+t p90 0.3-t p90 0.12+t};
Exps{6}.Pathways = '+0-';

% an interval that changes along both dimensions
Exps{7} = Exp;
[ta,tb] = ndgrid((0:7)*0.02,(0:9)*0.01);  % µs
Exps{7}.Sequence = {p90 0.12+tb p90 0.1+ta+tb p90 0.12+tb};
Exps{7}.Pathways = '+0-';

% five incremented intervals, more points than the exact limit of 64
Exps{8} = Exp;
t = 0.1 + (0:71)*0.01;  % µs
Exps{8}.Sequence = {p90 t p180 2*t p180 2*t p180 2*t p180 t};
Exps{8}.Pathways = '-+-+-';

tol = 1e-5;  % high-field approximation of the subspace engine
ok = false(numel(Exps),4);
ySubs = cell(1,numel(Exps));
for k = 1:numel(Exps)
  E = Exps{k};
  [seq,reasons] = runprivate('sf_parsesequence',E,runprivate('sf_pulseprogram',E),false);
  ok(k,1) = all(seq.kind==1) && isempty(reasons);
  [~,ySub,info] = saffron(Sys,E,struct('Binning',false));
  ySubs{k} = ySub;
  ok(k,2) = strcmp(info.Method,'subspace') && isempty(info.binnedDims);
  E.DetWindow = 0;
  [~,yFull] = saffron(Sys,E,struct('Method','fullspace'));
  ok(k,3) = areequal(ySub,yFull,tol,'rel');
  % the signal is modulated much more than the tolerance
  ok(k,4) = std(real(ySub(:)))/max(abs(ySub(:))) > 10*tol;
end
ok = ok(:);

% Split delays vs 2p ESEEM with the summed delays
E = Exp;
tau = 0.15 + (0:63)*0.02;  % µs
E.Sequence = {p90 tau p180 tau};
E.Pathways = '+-';
[~,y2p] = saffron(Sys,E);
ok(end+1) = areequal(ySubs{1},y2p,1e-12,'rel');

% Opt.Method = 'auto' and Opt.Binning = 'auto': subspace engine; five
% incremented intervals are stepped, not binned
[~,y5,info] = saffron(Sys,Exps{8});
ok(end+1) = strcmp(info.Method,'subspace') && isempty(info.binnedDims);
ok(end+1) = areequal(y5,ySubs{8},1e-12,'rel');

end
