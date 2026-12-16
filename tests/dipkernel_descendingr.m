function ok = test() %#ok<FNDEF>

% A distance vector in descending order must give the same kernel as the
% ascending one, with the columns in reverse order. In particular, the dr
% scaling must not flip the sign.

t = linspace(0,2,11);  % us
r = 2:0.25:4;  % nm

Kup = dipkernel(t,r);
Kdown = dipkernel(t,fliplr(r));

ok = areequal(Kdown,fliplr(Kup),1e-14,'rel');

end
