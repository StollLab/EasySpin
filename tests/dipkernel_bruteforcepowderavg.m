function ok = test() %#ok<FNDEF>

% Cross-validate the closed-form Fresnel-integral expression against a
% direct numerical powder average of the dipolar oscillation
% cos(wdd*t*(1-3*cos(theta)^2)) over cos(theta) in [0,1], for dipolar
% phases wdd*t from 1e-3 to 1e3.

r = 3.5;  % nm, single distance -> no dr scaling

gA = gfree;
gB = gfree;
D = (mu0/4/pi)*bmagn^2*gA*gB/planck*1e21;  % MHz nm^3
wdd = 2*pi*D/r^3;  % rad/µs

tvec = logspace(-3,3,25)/wdd;  % µs

K_ref = zeros(size(tvec));
for k = 1:numel(tvec)
  ph = wdd*tvec(k);
  % waypoints split the oscillating integrand into a few periods each
  K_ref(k) = integral(@(x) cos(ph*(1-3*x.^2)),0,1,'AbsTol',1e-14,'RelTol',1e-12,...
    'Waypoints',linspace(0,1,ceil(ph/10)+2));
end

K = dipkernel(tvec,r);

ok = areequal(K(:),K_ref(:),1e-12,'rel');

end
