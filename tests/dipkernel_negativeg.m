function ok = test() %#ok<FNDEF>

% The kernel depends only on the magnitude of the dipolar phase, so a
% negative g value (negative product gA*gB) must give the same kernel as
% the corresponding positive one. This includes phases small enough for the
% power-series branch of the Fresnel integrals and large enough for the
% Faddeeva branch.

t = [-1 0 0.01 0.1 1 3];  % us
r = 2:0.5:4;  % nm

Kpos = dipkernel(t,r,[gfree gfree]);
Kneg = dipkernel(t,r,[-gfree gfree]);

ok(1) = isreal(Kneg);
ok(2) = areequal(Kneg,Kpos,1e-14,'rel');

end
