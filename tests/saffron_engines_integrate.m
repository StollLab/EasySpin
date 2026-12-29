function ok = test()  %#ok<FNDEF>

% Echo integration (Exp.DetIntegrate) in the subspace engine: the integral of
% the transient over the detection window, and the same as the full-space engine

Sys.g = 2.005;
Sys.Nucs = '1H';
Sys.A = [2 6];  % MHz
Sys.T1 = 1;  % µs
Sys.T2 = 0.3;  % µs

Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz, spins 22 MHz off resonance
Exp.DetFreq = 9.82;  % GHz
Exp.MolFrame = [0.3 0.6 0.2];
Exp.CrystalSymmetry = 1;
Exp.DetWindow = [-0.05 0.08];  % µs

p90 = struct('Flip',pi/2,'tp',0);
p180 = struct('Flip',pi,'tp',0);
p90f = struct('Flip',pi/2,'tp',0.01);  % µs
p180f = struct('Flip',pi,'tp',0.02);  % µs

sub = struct('Method','subspace','Binning',false);
full = struct('Method','fullspace','SimFreq',9.7);
tol = 1e-4;
ok = false(1,0);

% Ideal and rectangular pulses, relaxation during all or some delays. The
% full-space engine integrates numerically, and it includes relaxation during
% rectangular pulses, so these are compared without relaxation.
for pulses = {{p90 p180},{p90f p180f}}
  E = Exp;
  E.Sequence = {pulses{1}{1} 0.2 pulses{1}{2} 0.2};
  for relaxation = {true,[1 1 1 0]}
    sub.Relaxation = relaxation{1};
    full.Relaxation = relaxation{1};
    y = integrated(Sys,E,sub);
    ok(end+1) = areequal(y,integralOfTransient(Sys,E,sub),tol,'rel'); %#ok<AGROW>
    if pulses{1}{1}.tp==0
      ok(end+1) = areequal(y,integrated(Sys,setfield(E,'DetTimeStep',5e-4),full),1e-3,'rel'); %#ok<AGROW,SFLD>
    end
  end
end
sub = rmfield(sub,'Relaxation');
full = rmfield(full,'Relaxation');
SysN = rmfield(Sys,{'T1','T2'});
ok(end+1) = areequal(integrated(SysN,E,sub),integrated(SysN,setfield(E,'DetTimeStep',5e-4),full),1e-3,'rel'); %#ok<SFLD>

% Chosen by default, and without a transient axis; the result does not
% depend on the detection time step
E.DetIntegrate = true;
[x,y,info] = saffron(SysN,E);
E.DetTimeStep = 0.01;  % µs
ok(end+1) = strcmp(info.Method,'subspace') && isempty(x) && isscalar(y) && ...
  y==saffron(SysN,E);

% No effect for a single detection point
E.DetWindow = 0.01;  % µs
ok(end+1) = saffron(Sys,E,sub)==saffron(Sys,rmfield(E,'DetIntegrate'),sub);

% Incremented delay: stepped and binned, ideal and rectangular pulses
for pulses = {{p90 p180},{p90f p180f}}
  E = Exp;
  E.Sequence = {pulses{1}{1} 0.1 pulses{1}{2} 0.1};
  E.nPoints = 3;
  E.Dim1 = {'d1,d2' 0.03};  % µs
  yRef = integralOfTransient(Sys,E,sub);
  y = integrated(Sys,E,sub);
  yBin = integrated(Sys,E,struct('Method','subspace','Binning',true,'Expand',12));
  ok(end+1) = areequal(y,yRef,tol,'rel'); %#ok<AGROW>
  ok(end+1) = areequal(yBin,yRef,1e-2,'rel'); %#ok<AGROW>
end

% Pulse parameter as indirect dimension (point by point)
E.Dim1 = {'p2.Flip' pi/8};
ok(end+1) = areequal(integrated(Sys,E,sub),integralOfTransient(Sys,E,sub),tol,'rel');

% Inhomogeneous line, ideal and rectangular pulses
SysL = Sys;
SysL.lwAnisoG = 20;  % MHz
for pulses = {{p90 p180},{p90f p180f}}
  E = Exp;
  E.Sequence = {pulses{1}{1} 0.1 pulses{1}{2} 0.1};
  ok(end+1) = areequal(integrated(SysL,E,sub),integralOfTransient(SysL,E,sub),tol,'rel'); %#ok<AGROW>
end

% Powder with a quadrupole coupling (field-reversed orientations), ideal
% pulses, asymmetric window
SysQ.g = [2.004 2.005 2.007];
SysQ.Nucs = '14N';
SysQ.A = [1 1 2];  % MHz
SysQ.Q = [-0.4 -0.6 1];  % MHz
SysQ.AFrame = [0.4 0.7 0.1];
E = rmfield(Exp,{'MolFrame','CrystalSymmetry'});
E.Sequence = {p90 0.4 p180 0.4};
E.nPoints = 3;
E.Dim1 = {'d1,d2' 0.1};  % µs
opt = sub;
opt.GridSize = 7;
ok(end+1) = areequal(integrated(SysQ,E,opt),integralOfTransient(SysQ,E,opt),tol,'rel');

% On resonance, without decay: signal times the length of the window
Sys0.g = gfree;
E = Exp;
E.Field = unitconvert(E.mwFreq,'GHz->mT',gfree);
E.DetFreq = E.mwFreq;
E.Sequence = {p90 0.1};
y = integrated(Sys0,E,sub);
E.DetWindow = 0;
ok(end+1) = areequal(y,0.13*saffron(Sys0,E,sub),1e-6,'rel');

% The product rule does not apply to integrals
Sys2 = struct('Nucs','1H,1H','A',[2 6; 1 3]);
E = Exp;
E.Sequence = {p90 0.1 p180 0.1};
E.DetIntegrate = true;
try
  saffron(Sys2,E,struct('ProductRule',true));
  ok(end+1) = false;
catch err
  ok(end+1) = contains(err.message,'DetIntegrate');
end

end

function y = integrated(Sys,Exp,Opt)
Exp.DetIntegrate = true;
y = saffron(Sys,Exp,Opt);
y = y(:);
end

% Numerical integral of the transient
function y = integralOfTransient(Sys,Exp,Opt)
Exp.DetTimeStep = 2e-4;  % µs
[t,V] = saffron(Sys,Exp,Opt);
if iscell(t), t = t{end}; end
y = trapz(t,V,2);
end
