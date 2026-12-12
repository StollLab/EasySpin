function ok = test() %#ok<FNDEF>

% Test whether esfit() returns correct parameter uncertainties when the range
% of a parameter is large compared to the line width: here, the g range shifts
% the spectrum by several line widths. The reference uncertainties are
% calculated from a Jacobian obtained with small finite-difference steps, which
% is accurate here since the model with explicit lineshapes is smooth.

rng(11);
Sys = struct('g',2.003,'Nucs','1H','A',8,'lwpp',[0 0.1]);
Exp = struct('mwFreq',9.5,'Field',[336 342],'nPoints',2048);
Opt = struct('AccumMethod','explicit');
[~,spc] = garlic(Sys,Exp,Opt);
spc = spc(:)/max(abs(spc)) + 0.01*randn(numel(spc),1);

Vary = struct('g',0.002,'A',2,'lwpp',[0 0.05]);
FitOpt = struct('Method','simplex fcn','Verbosity',0,'AutoScale','lsq');
result = esfit(spc,@(S,E)garlic(S,E,Opt),{Sys,Exp},{Vary},FitOpt);

% Residuals with least-squares scaling, as a function of [g A lwpp]
sim = @(p) garlic(struct('g',p(1),'Nucs','1H','A',p(2),'lwpp',[0 p(3)]),Exp,Opt);
residualfun = @(p) abs(sim(p).'\spc)*sim(p).' - spc;

% Reference Jacobian: central differences with small steps, with one
% Richardson extrapolation
p = result.pfit;
h = [1e-6 1e-3 1e-5];
J = zeros(numel(spc),3);
for k = 1:3
  e = zeros(3,1);
  e(k) = h(k);
  D1 = (residualfun(p+e) - residualfun(p-e))/(2*h(k));
  D2 = (residualfun(p+e/2) - residualfun(p-e/2))/h(k);
  J(:,k) = (4*D2-D1)/3;
end

% Reference: heteroscedasticity-consistent covariance matrix (HC1)
residuals = residualfun(p);
[N,M] = size(J);
pinvJTJ = pinv(J.'*J);
covmatrix = pinvJTJ*J.'*diag(N/(N-M)*residuals.^2)*J*pinvJTJ;
pstd_ref = sqrt(diag(covmatrix));

ratio = result.pstd./pstd_ref;
ok = areequal(ratio,ones(size(ratio)),1e-3,'abs');

end
