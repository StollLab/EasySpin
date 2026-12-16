function ok = test() %#ok<FNDEF>

% Test whether esfit() returns correct parameter uncertainties for models that
% are piecewise constant in their parameters on small scales, because the
% spectrum is binned onto the abscissa.

% (1) garlic's default binning of the stick spectrum onto the field axis.
% The uncertainties should agree with those obtained with explicit lineshapes,
% which give a smooth model.
rng(6);
Sys = struct('g',2,'Nucs','1H,1H','A',[10 3],'lwpp',[0 0.05]);
Exp = struct('mwFreq',9.5,'Field',[338.4 340.2],'nPoints',2048);
[~,spc] = garlic(Sys,Exp);
spc = spc/max(abs(spc)) + 0.01*randn(size(spc));

Vary = struct('A',[1 1],'lwpp',[0 0.02]);
Sys0 = Sys;
Sys0.A = [10.3 2.8];
Sys0.lwpp = [0 0.055];

FitOpt = struct('Method','simplex fcn','Verbosity',0);
OptBinned = struct('AccumMethod','binning');
OptExplicit = struct('AccumMethod','explicit');
resultBinned = esfit(spc,@(S,E)garlic(S,E,OptBinned),{Sys0,Exp},{Vary},FitOpt);
resultExplicit = esfit(spc,@(S,E)garlic(S,E,OptExplicit),{Sys0,Exp},{Vary},FitOpt);

ratio = resultBinned.pstd./resultExplicit.pstd;
ok(1) = areequal(ratio,ones(size(ratio)),0.1,'abs');

% (2) Gaussian line from a stick binned onto the abscissa, with a position
% close to zero and bounds on both sides of zero. The reference uncertainties
% are calculated from the analytical Jacobian of the unbinned Gaussian line.
rng(9);
Range = [-5 5];
N = 2048;
x = linspace(Range(1),Range(2),N).';
w = 0.3;
dx = x(2)-x(1);
kernel = exp(-((-ceil(5*w/dx):ceil(5*w/dx)).'*dx/w).^2);
binnedmodel = @(p) p(2)*conv(reshape(makespec(Range,N,p(1)),[],1),kernel,'same');
smoothmodel = @(p) p(2)*exp(-((x-p(1))/w).^2);
y = smoothmodel([1e-3 1]) + 0.01*randn(N,1);

FitOpt = struct('Method','simplex fcn','Verbosity',0,'AutoScale','none');
result = esfit(y,binnedmodel,[0.02 1.1],[-1 0.5],[1 1.5],FitOpt);

p = result.pfit;
J = [smoothmodel(p).*2.*(x-p(1))/w^2, smoothmodel(p)/p(2)];
residuals = binnedmodel(p) - y;
pinvJTJ = pinv(J.'*J);
covmatrix = pinvJTJ*J.'*diag(N/(N-2)*residuals.^2)*J*pinvJTJ;
pstd_ref = sqrt(diag(covmatrix));

ratio = result.pstd./pstd_ref;
ok(2) = areequal(ratio,ones(size(ratio)),0.1,'abs');

end
