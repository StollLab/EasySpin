function ok = test() %#ok<FNDEF>

% Several nuclei without nuclear-nuclear couplings, ideal pulses, single
% orientation: the signal of each coherence pathway is the product of the
% signals of the individual nuclei (product rule)
% - HYSCORE of 1H and 14N: two pathways, in which the electron spin is in the
%   alpha and beta (or beta and alpha) manifold during t1 and t2. The
%   reference is evaluated here from the nuclear propagators.
% - two-pulse echo with one pathway, not refocused, with an anisotropic
%   inhomogeneous line: the signals with one nucleus each give the signal
%   with both

tol = 1e-9;

Sys.g = 2;
Sys.Nucs = '1H,14N';
Sys.A = [1 2 5; 0.8 1.2 3];  % MHz

p90.Flip = pi/2;
p180.Flip = pi;

% Field tilted away from the principal axes of the A tensors
theta = pi/4;
Exp.Field = 350;  % mT
Exp.mwFreq = 9.8;  % GHz
Exp.MolFrame = [0 0 0];
Exp.SampleFrame = [0 theta 0];

% HYSCORE
tau = 0.12;  % µs
t0 = 0.05;  % µs
dt = 0.03;  % µs
nPoints = [6 5];
E = Exp;
E.Sequence = {p90 tau p90 t0 p180 t0 p90 tau};
E.Dim1 = {'d2' dt};
E.Dim2 = {'d3' dt};
E.nPoints = nPoints;
E.Pathways = '+00-';
E.DetPhase = pi/2;
[~,y] = saffron(Sys,E);

yRef = zeros(nPoints);
for k1 = 1:nPoints(1)
  for k2 = 1:nPoints(2)
    t1 = t0 + (k1-1)*dt;
    t2 = t0 + (k2-1)*dt;
    for first = 1:2  % manifold during t1
      V = 1;
      for iNuc = 1:2
        V = V*hyscoreTrace(Sys,iNuc,Exp.Field,theta,tau,t1,t2,first);
      end
      yRef(k1,k2) = yRef(k1,k2) + V/2;
    end
  end
end
yRef = yRef/4;  % echo amplitude without modulation
ok(1) = areequal(y,yRef,tol,'rel');
ok(2) = max(yRef(:))-min(yRef(:))>0.05*max(yRef(:));  % the echo is modulated

% Two-pulse echo, d1 incremented
E = Exp;
E.Sequence = {p90 0.1 p180 0.1};
E.Dim1 = {'d1' 0.02};
E.nPoints = 5;
E.Pathways = '+-';
Sys.lwAnisoG = [3 4 6];  % MHz
[~,y] = saffron(Sys,E);
Sys0 = rmfield(Sys,{'Nucs','A'});
[~,y0] = saffron(Sys0,E);
yProduct = y0;
nuclei = strsplit(Sys.Nucs,',');
for iNuc = 1:2
  Sys1 = Sys0;
  Sys1.Nucs = nuclei{iNuc};
  Sys1.A = Sys.A(iNuc,:);
  [~,y1] = saffron(Sys1,E);
  yProduct = yProduct.*y1./y0;
end
ok(3) = areequal(y,yProduct,tol,'rel');
ok(4) = abs(y0(end))<0.9*abs(y0(1));  % the echo is not refocused

end

% HYSCORE signal of a single nucleus for one pathway, 1 without modulation.
% The electron spin is in the manifold first (1 = alpha, 2 = beta) during
% t1, and in the other one during t2.
function V = hyscoreTrace(Sys,iNuc,B,theta,tau,t1,t2,first)
nuclei = strsplit(Sys.Nucs,',');
[I,gn] = nucdata(nuclei{iNuc});
Ivec = {full(sop(I,'x')),full(sop(I,'y')),full(sop(I,'z'))};
n = [sin(theta) 0 cos(theta)];  % field direction, molecular frame
nuI = -gn*nmagn*B*1e-3/planck/1e6;  % MHz
H = {0,0};
for c = [1 3]
  H{1} = H{1} + n(c)*(nuI + Sys.A(iNuc,c)/2)*Ivec{c};
  H{2} = H{2} + n(c)*(nuI - Sys.A(iNuc,c)/2)*Ivec{c};
end
U = @(m,t) expm(-2i*pi*H{m}*t);
P = U(3-first,t2)*U(first,t1);  % population intervals
V = trace(U(2,tau)*P*U(1,tau)*U(2,tau)'*P'*U(1,tau)')/(2*I+1);
end
