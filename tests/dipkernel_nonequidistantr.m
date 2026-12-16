function ok = test() %#ok<FNDEF>

% For a non-equidistant distance vector, each column of the kernel is
% scaled by the width of the interval between the midpoints to the
% neighboring distances, with the end intervals centered on their
% distance. Then K*P approximates the integral of K(t,r)*P(r) over r, and
% agrees with the result from a fine equidistant grid.

t = linspace(-0.2,3,51);  % us
r = 1.5 + 4.5*linspace(0,1,301).^1.5;  % nm, non-equidistant
P = gaussian(r,3.5,0.3);

% Column scaling
edges = [r(1)-(r(2)-r(1))/2, (r(1:end-1)+r(2:end))/2, r(end)+(r(end)-r(end-1))/2];
K = dipkernel(t,r);
K1 = zeros(numel(t),numel(r));
for j = 1:numel(r)
  K1(:,j) = dipkernel(t,r(j));
end
ok(1) = areequal(K,K1.*diff(edges),1e-12,'rel');

% Signal for a distance distribution, compared to a fine equidistant grid
rfine = linspace(1.5,6,4001);
V = K*P(:);
Vfine = dipkernel(t,rfine)*gaussian(rfine,3.5,0.3).';
ok(2) = areequal(V,Vfine,1e-5,'rel');

end
