function ok = test() %#ok<FNDEF>

% At r=0, the dipolar oscillation is infinitely fast and averages out, so
% the kernel is 0 for all t except t=0, where it is 1. The values for the
% other distances must not be affected.

t = [-1 0 0.5 2];  % µs
r = [0 1 2];  % nm, dr = 1 -> no effective dr scaling

K = dipkernel(t,r);

ok(1) = isequal(K(:,1),[0;1;0;0]);
ok(2) = areequal(K(:,2:3),dipkernel(t,r(2:3)),1e-14,'rel');

end
