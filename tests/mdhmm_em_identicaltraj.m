function ok = test() %#ok<FNDEF>

% Several identical trajectories give the same model parameters as one

rng(1)
nDims = 2;
nStates = 3;
nSteps = 500;
mu0 = [0 0; 2 2; -2 0].';
data = mu0(:,randi(nStates,1,nSteps)) + 0.4*randn(nDims,nSteps);
data = mod(data+pi,2*pi) - pi;
Sigma0 = repmat(0.2*eye(nDims),1,1,nStates);
TransProb0 = [0.8 0.1 0.1; 0.2 0.6 0.2; 0.1 0.3 0.6];
initDistr0 = ones(nStates,1)/nStates;

[~,eqDistr1,TransProb1,mu1,Sigma1] = ...
  runprivate('mdhmm_em',data,initDistr0,TransProb0,mu0,Sigma0,0);
[~,eqDistr3,TransProb3,mu3,Sigma3] = ...
  runprivate('mdhmm_em',repmat(data,1,1,3),initDistr0,TransProb0,mu0,Sigma0,0);

tol = 1e-10;
ok(1) = areequal(eqDistr3,eqDistr1,tol,'abs');
ok(2) = areequal(TransProb3,TransProb1,tol,'abs');
ok(3) = areequal(mu3,mu1,tol,'abs');
ok(4) = areequal(Sigma3,Sigma1,tol,'abs');

end
