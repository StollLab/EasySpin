function ok = test(opt) %#ok<FNDEF>

% Compare esspline1d to reference splines for all end conditions, including the
% special cases with two and three points, for single and multiple data rows

rng(1);
tol = 1e-12;

nPoints = [2 3 4 5 12];
nRows = [1 4];

idx = 0;
for EndCon = 0:2
  for n = nPoints
    for m = nRows
      y = rand(m,n);
      if EndCon==2
        y(:,n) = y(:,1);
      end
      xi = [1:n 1+(n-1)*rand(1,50)];  % knots and random points

      yi = runprivate('esspline1d',y,EndCon,xi);
      yref = splineref(y,EndCon,xi);

      idx = idx + 1;
      ok(idx) = areequal(yi,yref,tol,'rel');
    end
  end

  if opt.Display
    subplot(3,1,EndCon+1);
    xi = linspace(1,n,501);
    plot(xi,splineref(y,EndCon,xi),'b',xi,runprivate('esspline1d',y,EndCon,xi),'r--',1:n,y,'k.');
    title(sprintf('EndCon = %d',EndCon));
  end
end

end
