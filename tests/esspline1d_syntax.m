function ok = test() %#ok<FNDEF>

% Check that the different ways of calling esspline1d are consistent

rng(1);
tol = 1e-12;

m = 3;
n = 8;
y = rand(m,n);
y(:,n) = y(:,1);

nn = 41;
xi = linspace(1,n,nn);

% Piecewise polynomial and number of points vs. explicit interpolation points
for EndCon = 2:-1:0
  yi = runprivate('esspline1d',y,EndCon,xi);
  pp = runprivate('esspline1d',y,EndCon);
  ok(EndCon+1,1) = areequal(ppval(pp,xi),yi,tol,'rel');
  ok(EndCon+1,2) = areequal(runprivate('esspline1d',y,EndCon,nn),yi,tol,'rel');
end
ok = ok(:).';

% Default end condition is not-a-knot
pp = runprivate('esspline1d',y);
pp0 = runprivate('esspline1d',y,0);
ok(end+1) = areequal(pp.coefs,pp0.coefs);

end
