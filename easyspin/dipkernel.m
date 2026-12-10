% dipkernel   Kernel matrix for DEER
%
%  K = dipkernel(t,r)
%  K = dipkernel(t,r,[g1 g2])
%
%  Provides the dipolar kernel matrix for DEER spectroscopy, assuming a
%  complete powder average and no orientation selection.
%
%  Inputs:
%    t ...       array of time values (microseconds)
%    r ...       array of distance values (nanometers)
%    [gA gB] ... the g values of the two spins, assumed 2.002319 if not
%                given
%
%  Output:
%    K ... kernel matrix where K(i,j) is K(t(i),r(j))
%
%  Example: Calculate the DEER signal from a distance distribution P(r)
%
%  r = linspace(0,6,1001);   % distance range
%  P = gaussian(r,3.5,0.3);  % distance distribution
%  t = linspace(-0.2,4,301); % time range
%  K = dipkernel(t,r);       % dipolar kernel
%  V = K*P(:);               % dipolar signal averaged over distribution
%  plot(t,V);
%  

function K = dipkernel(t,r,gAB)

if nargin==0, help(mfilename); return; end

if nargin<2
  error('At least two inputs are required: t and r.')
end
if nargin>3
  error('No more than three inputs (t,r,g12) are accepted.')
end

if nargin>2
  if numel(gAB)~=2
    error('Third input (g12) must be an array with two elements, [g1 g2].');
  end
  gA = gAB(1);
  gB = gAB(2);
else
  gA = gfree;
  gB = gfree;
end

t = t(:);
r = r(:);

D = (mu0/4/pi)*bmagn^2*gA*gB;
D = D/planck*1e21;  % J m^3 -> MHz nm^3
wdd = 2*pi*D./r.^3;

% The kernel is even in the phase, so use its magnitude. This covers negative t
% and a negative product gA*gB.
ph = abs(wdd.'.*t);
ph(t==0,:) = 0;  % also for r=0, where wdd is infinite
kappa = sqrt(6*ph/pi);

[C,S] = fresnel(kappa);
K = (cos(ph).*C + sin(ph).*S)./kappa;

% Zero phase (t=0 or r=Inf): no dipolar evolution, K=1
% Infinite phase (r=0): the infinitely fast oscillation averages to K=0
K(ph==0) = 1;
K(isinf(ph)) = 0;

% Include dr
if numel(r)>1
  dr = r(2)-r(1);
  if abs(dr/mean(diff(r))-1)>1e-8
    error('Distance vector must have equidistant increments.')
  end
  K = dr*K;
end

end

%-------------------------------------------------------------------------------
% Fresnel integrals C(x) = int_0^x cos(pi*t^2/2) dt and S(x) = int_0^x sin(pi*t^2/2) dt
% (Abramowitz & Stegun 7.3.1), for x >= 0. Both are computed together as
% F(x) = C(x) + i*S(x) = int_0^x exp(i*pi*t^2/2) dt.
function [C,S] = fresnel(x)

F = zeros(size(x));

% Large x: use the error function, F(x) = (1+i)/2*erf(sqrt(pi)/2*(1-i)*x)
% (A&S 7.3.22), with erf(z) = 1 - exp(-z^2)*w(i*z) and the Faddeeva function w
% (A&S 7.1.3). For small x, this loses relative precision due to cancellation.
% On the line (1+i)*x, 28 terms in faddeeva give full double precision.
large = x>=1;
xL = x(large);
F(large) = (1+1i)/2*(1 - exp(1i*pi/2*xL.^2).*faddeeva((1+1i)*sqrt(pi)/2*xL,28));

% Small x: use the power series F(x) = sum_n (i*pi/2)^n x^(2n+1)/(n!*(2n+1)),
% obtained by integrating the Taylor series of exp(i*pi*t^2/2) term by term
% (A&S 7.3.11, 7.3.13). For x < 1, 20 terms give full double precision.
xS = x(~large);
q = 1i*pi/2*xS.^2;
term = xS;  % (i*pi/2)^n x^(2n+1)/n!
FS = xS;
for n = 1:20
  term = term.*q/n;
  FS = FS + term/(2*n+1);
end
F(~large) = FS;

C = real(F);
S = imag(F);

end
