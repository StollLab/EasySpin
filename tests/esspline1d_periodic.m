function ok = test() %#ok<FNDEF>

% Periodic end conditions: slope and curvature must be identical at the first
% and the last point, even if the values at these two points differ

rng(1);
tol = 1e-12;

nPoints = [2 3 4 5 12];

for k = numel(nPoints):-1:1
  n = nPoints(k);
  y = rand(1,n);  % y(1) and y(n) differ

  pp = runprivate('esspline1d',y,2);

  % Derivatives of c(1)*t^3 + c(2)*t^2 + c(3)*t + c(4), with t = 0 at the start
  % of the first interval and t = 1 at the end of the last interval
  cFirst = pp.coefs(1,:);
  cLast = pp.coefs(end,:);
  slopes = [cFirst(3), 3*cLast(1)+2*cLast(2)+cLast(3)];
  curvatures = [2*cFirst(2), 6*cLast(1)+2*cLast(2)];

  ok(k,1) = areequal(slopes(1),slopes(2),tol,'abs');
  ok(k,2) = areequal(curvatures(1),curvatures(2),tol,'abs');
  ok(k,3) = areequal(ppval(pp,1:n),y,tol,'rel');
end
ok = ok(:).';

end
