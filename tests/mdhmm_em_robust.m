function ok = test() %#ok<FNDEF>

% Finite results for a singular initial covariance matrix and for data with
% a transition that the initial transition matrix forbids

rng(1)
nSteps = 30;
initDistr0 = ones(3,1)/3;
TransProb0 = [0.9 0.1 0; 0.1 0.8 0.1; 0 0.1 0.9];
mu0 = [-2 0 2];

% Jumps from state 1 to state 3 and back, with narrow initial states
data = [-2*ones(1,nSteps) 2*ones(1,nSteps) -2*ones(1,nSteps)] + 0.01*randn(1,3*nSteps);
Sigma0 = repmat(1e-4,1,1,3);
[logLik,eqDistr,TransProb,mu,Sigma] = ...
  runprivate('mdhmm_em',data,initDistr0,TransProb0,mu0,Sigma0,0);
ok(1) = allfinite(logLik,eqDistr,TransProb,mu,Sigma);

% Singular initial covariance matrix (e.g. from a state with one data point)
data = mu0(randi(3,1,nSteps)) + 0.3*randn(1,nSteps);
data = mod([data; data+0.1*randn(1,nSteps)]+pi,2*pi) - pi;
mu0 = [mu0; mu0];
Sigma0 = cat(3,zeros(2),0.1*eye(2),0.1*eye(2));
[logLik,eqDistr,TransProb,mu,Sigma] = ...
  runprivate('mdhmm_em',data,initDistr0,TransProb0,mu0,Sigma0,0);
ok(2) = allfinite(logLik,eqDistr,TransProb,mu,Sigma);

end

function ok = allfinite(varargin)
ok = all(cellfun(@(x)all(isfinite(x(:))),varargin));
end
